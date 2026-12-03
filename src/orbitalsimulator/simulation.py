"""End-to-end dead-satellite candidate screening and resource accounting."""
from __future__ import annotations

from dataclasses import dataclass
import math
import resource
import time
from typing import Callable, Iterable

from .collision import CollisionBody
from .constellation import FailureScenario, FailedSatellite
from .conservative import find_collision_candidate_intervals, refine_collision_candidate_intervals
from .interaction import PlaneInteractionGraph
from .orbit import KeplerOrbit
from .pairs import (
    count_candidate_satellite_pairs,
    iter_candidate_satellite_pairs,
    sample_candidate_satellite_pairs,
)


@dataclass(frozen=True, slots=True)
class SimulationConfig:
    horizon_s: float = 7.0*24.0*60.0*60.0
    screening_tolerance_s: float = 10.0
    refinement_tolerance_s: float = 0.625
    numerical_margin_m: float = 1e-6
    max_intervals_per_pair: int = 200_000
    max_pairs: int | None = None
    time_budget_s: float | None = None
    refine_candidates: bool = True
    start_s: float = 0.0

    def __post_init__(self) -> None:
        finite = (self.start_s, self.horizon_s, self.screening_tolerance_s,
                  self.refinement_tolerance_s, self.numerical_margin_m)
        if not all(math.isfinite(value) for value in finite):
            raise ValueError("simulation times, tolerances and margin must be finite")
        if self.start_s < 0.0 or self.horizon_s < 0.0:
            raise ValueError("simulation start and horizon must be non-negative")
        if self.screening_tolerance_s <= 0.0:
            raise ValueError("screening tolerance must be positive")
        if not (0.0 < self.refinement_tolerance_s <= self.screening_tolerance_s):
            raise ValueError("refinement tolerance must be positive and no coarser than screening")
        if self.numerical_margin_m < 0.0 or self.max_intervals_per_pair < 1:
            raise ValueError("margin must be non-negative and interval budget positive")
        if self.max_pairs is not None and self.max_pairs < 0:
            raise ValueError("max_pairs must be non-negative")
        if self.time_budget_s is not None and (
            not math.isfinite(self.time_budget_s) or self.time_budget_s <= 0.0
        ):
            raise ValueError("time_budget_s must be finite and positive")

    @property
    def end_s(self) -> float:
        """End of the closed interval, measured from the orbital epoch."""
        return self.start_s + self.horizon_s


@dataclass(frozen=True, slots=True)
class SimulationProgress:
    """Snapshot emitted periodically while a pair stream is being screened."""

    processed_pairs: int
    total_pairs: int
    proven_clear_pairs: int
    coarse_candidate_pairs: int
    coarse_candidate_intervals: int
    refined_candidate_pairs: int
    refined_candidate_intervals: int
    sampled_contact_pairs: int
    unresolved_pairs: int
    interval_budget_exhaustions: int
    state_propagation_calls: int
    elapsed_seconds: float

    @property
    def pairs_per_second(self) -> float:
        return self.processed_pairs / self.elapsed_seconds if self.elapsed_seconds > 0 else 0.0


ProgressCallback = Callable[[SimulationProgress], None]


@dataclass(frozen=True, slots=True)
class SimulationMetrics:
    scenario_name: str
    failure_count: int
    candidate_plane_edges: int
    theoretical_satellite_pairs: int
    processed_pairs: int
    proven_clear_pairs: int
    coarse_candidate_pairs: int
    coarse_candidate_intervals: int
    refined_candidate_pairs: int
    refined_candidate_intervals: int
    sampled_contact_pairs: int
    unresolved_pairs: int
    interval_budget_exhaustions: int
    state_propagation_calls: int
    elapsed_seconds: float
    peak_rss_mb: float
    completed: bool
    sampled_run: bool
    pair_category: str
    start_s: float
    end_s: float


def _peak_rss_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0


def _run_pair_stream(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig, pairs: Iterable[tuple[FailedSatellite, FailedSatellite]],
    theoretical_pairs: int, sampled_run: bool, pair_category: str,
    progress_callback: ProgressCallback | None = None,
    progress_interval_pairs: int = 1000,
    progress_interval_seconds: float = 5.0,
) -> SimulationMetrics:
    if progress_interval_pairs < 1:
        raise ValueError("progress_interval_pairs must be positive")
    if not math.isfinite(progress_interval_seconds) or progress_interval_seconds <= 0.0:
        raise ValueError("progress_interval_seconds must be finite and positive")

    processed = clear = coarse_pairs = coarse_intervals = 0
    refined_pairs = refined_intervals = sampled_contacts = unresolved = budget_errors = 0
    state_calls = 0
    original_state_at = KeplerOrbit.state_at

    def counted_state_at(orbit: KeplerOrbit, elapsed_s: float):
        nonlocal state_calls
        state_calls += 1
        return original_state_at(orbit, elapsed_s)

    start = time.perf_counter()
    deadline = None if config.time_budget_s is None else start+config.time_budget_s
    exhausted_stream = True
    last_progress_pair = 0
    last_progress_time = start

    def report_progress(force: bool = False) -> None:
        nonlocal last_progress_pair, last_progress_time
        if progress_callback is None:
            return
        if force and processed == last_progress_pair and processed != 0:
            return
        now = time.perf_counter()
        if (
            not force
            and processed - last_progress_pair < progress_interval_pairs
            and now - last_progress_time < progress_interval_seconds
        ):
            return
        elapsed = now - start
        progress_callback(SimulationProgress(
            processed, theoretical_pairs, clear, coarse_pairs, coarse_intervals,
            refined_pairs, refined_intervals, sampled_contacts, unresolved,
            budget_errors, state_calls, elapsed,
        ))
        last_progress_pair = processed
        last_progress_time = now

    KeplerOrbit.state_at = counted_state_at
    try:
        for first, second in pairs:
            if config.max_pairs is not None and processed >= config.max_pairs:
                exhausted_stream = False
                break
            if deadline is not None and time.perf_counter() >= deadline:
                exhausted_stream = False
                break
            processed += 1
            try:
                candidates = find_collision_candidate_intervals(
                    first.orbit, second.orbit, body, body,
                    config.start_s, config.end_s,
                    time_tolerance_s=config.screening_tolerance_s,
                    numerical_margin_m=config.numerical_margin_m,
                    max_intervals=config.max_intervals_per_pair,
                )
            except RuntimeError:
                budget_errors += 1
                unresolved += 1
                report_progress()
                continue
            if not candidates:
                clear += 1
                report_progress()
                continue
            coarse_pairs += 1
            coarse_intervals += len(candidates)
            if not config.refine_candidates:
                if any(candidate.sampled_contact for candidate in candidates):
                    sampled_contacts += 1
                else:
                    unresolved += 1
                report_progress()
                continue
            try:
                refined = refine_collision_candidate_intervals(
                    first.orbit, second.orbit, body, body, candidates,
                    time_tolerance_s=config.refinement_tolerance_s,
                    numerical_margin_m=config.numerical_margin_m,
                    max_intervals=config.max_intervals_per_pair,
                )
            except RuntimeError:
                budget_errors += 1
                unresolved += 1
                report_progress()
                continue
            refined_pairs += 1
            refined_intervals += len(refined)
            if not refined:
                clear += 1
            elif any(candidate.sampled_contact for candidate in refined):
                sampled_contacts += 1
            else:
                unresolved += 1
            report_progress()
    finally:
        KeplerOrbit.state_at = original_state_at

    elapsed = time.perf_counter()-start
    report_progress(force=True)
    return SimulationMetrics(
        scenario.name, scenario.failed_count, graph.retained_cross_plane_pairs,
        theoretical_pairs, processed, clear, coarse_pairs, coarse_intervals,
        refined_pairs, refined_intervals, sampled_contacts, unresolved,
        budget_errors, state_calls, elapsed, _peak_rss_mb(),
        exhausted_stream and processed == theoretical_pairs, sampled_run, pair_category,
        config.start_s, config.end_s,
    )


def run_scenario_screening(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig = SimulationConfig(),
    progress_callback: ProgressCallback | None = None,
    progress_interval_pairs: int = 1000,
    progress_interval_seconds: float = 5.0,
) -> SimulationMetrics:
    total_pairs = count_candidate_satellite_pairs(scenario, graph)
    return _run_pair_stream(
        scenario, graph, body, config,
        iter_candidate_satellite_pairs(scenario, graph), total_pairs, False, "all",
        progress_callback, progress_interval_pairs, progress_interval_seconds,
    )


def run_scenario_sample(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    sample_size: int, seed: int = 42,
    config: SimulationConfig = SimulationConfig(),
    same_plane: bool | None = None,
    progress_callback: ProgressCallback | None = None,
    progress_interval_pairs: int = 1000,
    progress_interval_seconds: float = 5.0,
) -> SimulationMetrics:
    total_pairs = count_candidate_satellite_pairs(scenario, graph, same_plane)
    pairs = sample_candidate_satellite_pairs(scenario, graph, sample_size, seed, same_plane)
    category = "all" if same_plane is None else ("same_plane" if same_plane else "cross_plane")
    return _run_pair_stream(
        scenario, graph, body, config, pairs, total_pairs, True, category,
        progress_callback, progress_interval_pairs, progress_interval_seconds,
    )
