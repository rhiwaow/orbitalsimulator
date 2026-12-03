"""End-to-end dead-satellite candidate screening and resource accounting."""
from __future__ import annotations

from dataclasses import dataclass
import math
import resource
import time
from typing import Iterable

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

    def __post_init__(self) -> None:
        finite = (self.horizon_s, self.screening_tolerance_s,
                  self.refinement_tolerance_s, self.numerical_margin_m)
        if not all(math.isfinite(value) for value in finite):
            raise ValueError("simulation times, tolerances and margin must be finite")
        if self.horizon_s < 0.0 or self.screening_tolerance_s <= 0.0:
            raise ValueError("horizon must be non-negative and screening tolerance positive")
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


def _peak_rss_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0


def _run_pair_stream(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig, pairs: Iterable[tuple[FailedSatellite, FailedSatellite]],
    theoretical_pairs: int, sampled_run: bool, pair_category: str,
) -> SimulationMetrics:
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
                    first.orbit, second.orbit, body, body, 0.0, config.horizon_s,
                    time_tolerance_s=config.screening_tolerance_s,
                    numerical_margin_m=config.numerical_margin_m,
                    max_intervals=config.max_intervals_per_pair,
                )
            except RuntimeError:
                budget_errors += 1
                unresolved += 1
                continue
            if not candidates:
                clear += 1
                continue
            coarse_pairs += 1
            coarse_intervals += len(candidates)
            if not config.refine_candidates:
                if any(candidate.sampled_contact for candidate in candidates):
                    sampled_contacts += 1
                else:
                    unresolved += 1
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
                continue
            refined_pairs += 1
            refined_intervals += len(refined)
            if not refined:
                clear += 1
            elif any(candidate.sampled_contact for candidate in refined):
                sampled_contacts += 1
            else:
                unresolved += 1
    finally:
        KeplerOrbit.state_at = original_state_at

    elapsed = time.perf_counter()-start
    return SimulationMetrics(
        scenario.name, scenario.failed_count, graph.retained_cross_plane_pairs,
        theoretical_pairs, processed, clear, coarse_pairs, coarse_intervals,
        refined_pairs, refined_intervals, sampled_contacts, unresolved,
        budget_errors, state_calls, elapsed, _peak_rss_mb(),
        exhausted_stream and processed == theoretical_pairs, sampled_run, pair_category,
    )


def run_scenario_screening(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig = SimulationConfig(),
) -> SimulationMetrics:
    total_pairs = count_candidate_satellite_pairs(scenario, graph)
    return _run_pair_stream(
        scenario, graph, body, config,
        iter_candidate_satellite_pairs(scenario, graph), total_pairs, False, "all",
    )


def run_scenario_sample(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    sample_size: int, seed: int = 42,
    config: SimulationConfig = SimulationConfig(),
    same_plane: bool | None = None,
) -> SimulationMetrics:
    total_pairs = count_candidate_satellite_pairs(scenario, graph, same_plane)
    pairs = sample_candidate_satellite_pairs(scenario, graph, sample_size, seed, same_plane)
    category = "all" if same_plane is None else ("same_plane" if same_plane else "cross_plane")
    return _run_pair_stream(
        scenario, graph, body, config, pairs, total_pairs, True, category,
    )
