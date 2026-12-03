"""End-to-end dead-satellite candidate screening and resource accounting."""
from __future__ import annotations

from dataclasses import dataclass
from concurrent.futures import FIRST_COMPLETED, Future, ProcessPoolExecutor, ThreadPoolExecutor, wait
from multiprocessing import Manager
from itertools import islice
import math
import resource
import threading
import time
from typing import Callable, Iterable, Iterator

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
    workers: int = 1
    worker_batch_size: int = 8
    cache_state_at: bool = False
    shared_cache_state_at: bool = False
    thread_cache_state_at: bool = False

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
        if self.workers < 1 or self.worker_batch_size < 1:
            raise ValueError("workers and worker_batch_size must be positive")
        cache_modes = (self.cache_state_at, self.shared_cache_state_at, self.thread_cache_state_at)
        if sum(cache_modes) > 1:
            raise ValueError("state_at cache modes are mutually exclusive")
        if (self.shared_cache_state_at or self.thread_cache_state_at) and self.workers < 2:
            raise ValueError("shared and threaded state_at caching require at least two workers")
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
    state_cache_hits: int
    state_cache_misses: int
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
    state_cache_hits: int
    state_cache_misses: int
    elapsed_seconds: float
    peak_rss_mb: float
    peak_worker_rss_mb: float
    completed: bool
    sampled_run: bool
    pair_category: str
    start_s: float
    end_s: float


def _peak_rss_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0



# Worker state is initialised once per child process. Pair batches then contain
# only the two FailedSatellite objects needed for each independent evaluation.
_WORKER_BODY: CollisionBody | None = None
_WORKER_CONFIG: SimulationConfig | None = None
_WORKER_STATE_CACHE: dict[tuple[int, float], object] | None = None
_SHARED_STATE_CACHE = None
_SHARED_STATE_CACHE_LOCK = None
_WORKER_SATELLITE_IDS_BY_ORBIT: dict[int, int] = {}
_THREAD_STATE_CONTEXT = threading.local()
_THREAD_STATE_AT_PATCH_LOCK = threading.Lock()
_THREAD_ORIGINAL_STATE_AT = KeplerOrbit.state_at


def _thread_state_at(orbit: KeplerOrbit, elapsed_s: float):
    context = getattr(_THREAD_STATE_CONTEXT, "context", None)
    if context is None:
        return _THREAD_ORIGINAL_STATE_AT(orbit, elapsed_s)
    return context["counted_state_at"](orbit, elapsed_s)


def _evaluate_pair_batch_thread(
    pairs: tuple[tuple[FailedSatellite, FailedSatellite], ...],
    shared_cache: dict[tuple[int, float], object],
    shared_cache_lock: threading.Lock,
) -> dict[str, int | float]:
    """Evaluate a batch with a thread-local state_at dispatcher."""
    _THREAD_STATE_CONTEXT.context = {
        "cache": shared_cache,
        "lock": shared_cache_lock,
    }
    try:
        return _evaluate_pair_batch(pairs)
    finally:
        del _THREAD_STATE_CONTEXT.context


def _initialise_pair_worker(
    body: CollisionBody, config: SimulationConfig,
    shared_cache=None, shared_cache_lock=None,
) -> None:
    global _WORKER_BODY, _WORKER_CONFIG, _WORKER_STATE_CACHE
    global _SHARED_STATE_CACHE, _SHARED_STATE_CACHE_LOCK
    _WORKER_BODY = body
    _WORKER_CONFIG = config
    _WORKER_STATE_CACHE = {} if config.cache_state_at else None
    _SHARED_STATE_CACHE = shared_cache
    _SHARED_STATE_CACHE_LOCK = shared_cache_lock


def _evaluate_pair_batch(
    pairs: tuple[tuple[FailedSatellite, FailedSatellite], ...],
) -> dict[str, int | float]:
    """Evaluate one bounded batch in a worker and return local counters."""
    if _WORKER_BODY is None or _WORKER_CONFIG is None:
        raise RuntimeError("pair worker was not initialised")
    body, config = _WORKER_BODY, _WORKER_CONFIG
    counts = {
        "processed": 0, "clear": 0, "coarse_pairs": 0,
        "coarse_intervals": 0, "refined_pairs": 0,
        "refined_intervals": 0, "sampled_contacts": 0,
        "unresolved": 0, "budget_errors": 0, "state_calls": 0,
        "state_cache_hits": 0, "state_cache_misses": 0,
    }
    thread_context = getattr(_THREAD_STATE_CONTEXT, "context", None)
    original_state_at = _THREAD_ORIGINAL_STATE_AT if thread_context is not None else KeplerOrbit.state_at
    satellite_ids_by_orbit = {} if thread_context is not None else _WORKER_SATELLITE_IDS_BY_ORBIT
    satellite_ids_by_orbit.clear()
    for first, second in pairs:
        satellite_ids_by_orbit[id(first.orbit)] = first.satellite_id
        satellite_ids_by_orbit[id(second.orbit)] = second.satellite_id

    def counted_state_at(orbit: KeplerOrbit, elapsed_s: float):
        counts["state_calls"] += 1
        key = (satellite_ids_by_orbit[id(orbit)], elapsed_s)
        if thread_context is not None:
            with thread_context["lock"]:
                entry = thread_context["cache"].get(key)
                if entry is None:
                    pending_state = Future()
                    thread_context["cache"][key] = pending_state
                    owns_computation = True
                else:
                    owns_computation = False
            if owns_computation:
                try:
                    state = original_state_at(orbit, elapsed_s)
                except BaseException as error:
                    with thread_context["lock"]:
                        if thread_context["cache"].get(key) is pending_state:
                            del thread_context["cache"][key]
                    pending_state.set_exception(error)
                    raise
                with thread_context["lock"]:
                    thread_context["cache"][key] = state
                pending_state.set_result(state)
                counts["state_cache_misses"] += 1
                return state
            counts["state_cache_hits"] += 1
            return entry.result() if isinstance(entry, Future) else entry
        if _SHARED_STATE_CACHE is not None:
            # Serialize lookup, propagation on a miss, and insertion so two
            # workers cannot compute the same missing key concurrently.
            _SHARED_STATE_CACHE_LOCK.acquire()
            try:
                state = _SHARED_STATE_CACHE.get(key)
                if state is not None:
                    counts["state_cache_hits"] += 1
                    return state
                counts["state_cache_misses"] += 1
                state = original_state_at(orbit, elapsed_s)
                _SHARED_STATE_CACHE[key] = state
                return state
            finally:
                _SHARED_STATE_CACHE_LOCK.release()
        if _WORKER_STATE_CACHE is None:
            return original_state_at(orbit, elapsed_s)
        if key in _WORKER_STATE_CACHE:
            counts["state_cache_hits"] += 1
            return _WORKER_STATE_CACHE[key]
        counts["state_cache_misses"] += 1
        state = original_state_at(orbit, elapsed_s)
        _WORKER_STATE_CACHE[key] = state
        return state

    if thread_context is not None:
        thread_context["counted_state_at"] = counted_state_at
    else:
        KeplerOrbit.state_at = counted_state_at
    try:
        for first, second in pairs:
            counts["processed"] += 1
            try:
                candidates = find_collision_candidate_intervals(
                    first.orbit, second.orbit, body, body,
                    config.start_s, config.end_s,
                    time_tolerance_s=config.screening_tolerance_s,
                    numerical_margin_m=config.numerical_margin_m,
                    max_intervals=config.max_intervals_per_pair,
                )
            except RuntimeError:
                counts["budget_errors"] += 1
                counts["unresolved"] += 1
                continue
            if not candidates:
                counts["clear"] += 1
                continue
            counts["coarse_pairs"] += 1
            counts["coarse_intervals"] += len(candidates)
            if not config.refine_candidates:
                if any(candidate.sampled_contact for candidate in candidates):
                    counts["sampled_contacts"] += 1
                else:
                    counts["unresolved"] += 1
                continue
            try:
                refined = refine_collision_candidate_intervals(
                    first.orbit, second.orbit, body, body, candidates,
                    time_tolerance_s=config.refinement_tolerance_s,
                    numerical_margin_m=config.numerical_margin_m,
                    max_intervals=config.max_intervals_per_pair,
                )
            except RuntimeError:
                counts["budget_errors"] += 1
                counts["unresolved"] += 1
                continue
            counts["refined_pairs"] += 1
            counts["refined_intervals"] += len(refined)
            if not refined:
                counts["clear"] += 1
            elif any(candidate.sampled_contact for candidate in refined):
                counts["sampled_contacts"] += 1
            else:
                counts["unresolved"] += 1
    finally:
        if thread_context is None:
            KeplerOrbit.state_at = original_state_at
    counts["peak_worker_rss_mb"] = _peak_rss_mb()
    return counts


def _pair_batches(
    pairs: Iterable[tuple[FailedSatellite, FailedSatellite]],
    batch_size: int,
    max_pairs: int | None,
) -> Iterator[tuple[tuple[FailedSatellite, FailedSatellite], ...]]:
    iterator = iter(pairs)
    remaining = max_pairs
    while remaining is None or remaining > 0:
        take = batch_size if remaining is None else min(batch_size, remaining)
        batch = tuple(islice(iterator, take))
        if not batch:
            return
        yield batch
        if remaining is not None:
            remaining -= len(batch)


def _run_parallel_pair_stream(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig, pairs: Iterable[tuple[FailedSatellite, FailedSatellite]],
    theoretical_pairs: int, sampled_run: bool, pair_category: str,
    progress_callback: ProgressCallback | None,
    progress_interval_pairs: int, progress_interval_seconds: float,
) -> SimulationMetrics:
    """Bounded process-pool execution; only the parent reports progress."""
    if progress_interval_pairs < 1:
        raise ValueError("progress_interval_pairs must be positive")
    if not math.isfinite(progress_interval_seconds) or progress_interval_seconds <= 0.0:
        raise ValueError("progress_interval_seconds must be finite and positive")

    start = time.perf_counter()
    deadline = None if config.time_budget_s is None else start + config.time_budget_s
    totals = {
        "processed": 0, "clear": 0, "coarse_pairs": 0,
        "coarse_intervals": 0, "refined_pairs": 0,
        "refined_intervals": 0, "sampled_contacts": 0,
        "unresolved": 0, "budget_errors": 0, "state_calls": 0,
        "state_cache_hits": 0, "state_cache_misses": 0,
        "peak_worker_rss_mb": 0.0,
    }
    exhausted_stream = True
    batches = iter(_pair_batches(pairs, config.worker_batch_size, config.max_pairs))
    pending = set()
    exhausted_batches = False
    last_progress_pairs = 0
    last_progress_time = start
    max_pending = max(config.workers, config.workers * 2)

    def report_progress(force: bool = False) -> None:
        nonlocal last_progress_pairs, last_progress_time
        if progress_callback is None or totals["processed"] == 0:
            return
        if force and totals["processed"] == last_progress_pairs:
            return
        now = time.perf_counter()
        if not force and (
            totals["processed"] - last_progress_pairs < progress_interval_pairs
            and now - last_progress_time < progress_interval_seconds
        ):
            return
        progress_callback(SimulationProgress(
            totals["processed"], theoretical_pairs, totals["clear"],
            totals["coarse_pairs"], totals["coarse_intervals"],
            totals["refined_pairs"], totals["refined_intervals"],
            totals["sampled_contacts"], totals["unresolved"],
            totals["budget_errors"], totals["state_calls"],
            totals["state_cache_hits"], totals["state_cache_misses"], now - start,
        ))
        last_progress_pairs = totals["processed"]
        last_progress_time = now

    manager = Manager() if config.shared_cache_state_at else None
    shared_cache = manager.dict() if manager is not None else None
    shared_cache_lock = manager.Lock() if manager is not None else None
    with ProcessPoolExecutor(
        max_workers=config.workers,
        initializer=_initialise_pair_worker,
        initargs=(body, config, shared_cache, shared_cache_lock),
    ) as executor:
        while pending or not exhausted_batches:
            while not exhausted_batches and len(pending) < max_pending:
                if deadline is not None and time.perf_counter() >= deadline:
                    exhausted_stream = False
                    exhausted_batches = True
                    break
                try:
                    batch = next(batches)
                except StopIteration:
                    exhausted_batches = True
                    break
                pending.add(executor.submit(_evaluate_pair_batch, batch))
            if not pending:
                break
            done, pending = wait(
                pending, timeout=progress_interval_seconds,
                return_when=FIRST_COMPLETED,
            )
            if not done:
                report_progress()
                continue
            for future in done:
                result = future.result()
                for key, value in result.items():
                    if key == "peak_worker_rss_mb":
                        totals[key] = max(totals[key], value)
                    else:
                        totals[key] += value
                report_progress()

    if manager is not None:
        manager.shutdown()
    elapsed = time.perf_counter() - start
    if config.max_pairs is not None and totals["processed"] < min(config.max_pairs, theoretical_pairs):
        exhausted_stream = False
    report_progress(force=True)
    return SimulationMetrics(
        scenario.name, scenario.failed_count, graph.retained_cross_plane_pairs,
        theoretical_pairs, totals["processed"], totals["clear"],
        totals["coarse_pairs"], totals["coarse_intervals"],
        totals["refined_pairs"], totals["refined_intervals"],
        totals["sampled_contacts"], totals["unresolved"],
        totals["budget_errors"], totals["state_calls"],
        totals["state_cache_hits"], totals["state_cache_misses"], elapsed,
        _peak_rss_mb(), totals["peak_worker_rss_mb"], exhausted_stream and totals["processed"] == theoretical_pairs,
        sampled_run, pair_category, config.start_s, config.end_s,
    )



def _run_threaded_pair_stream(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig, pairs: Iterable[tuple[FailedSatellite, FailedSatellite]],
    theoretical_pairs: int, sampled_run: bool, pair_category: str,
    progress_callback: ProgressCallback | None,
    progress_interval_pairs: int, progress_interval_seconds: float,
) -> SimulationMetrics:
    """Bounded thread-pool execution with one exact cache shared by all threads."""
    if progress_interval_pairs < 1:
        raise ValueError("progress_interval_pairs must be positive")
    if not math.isfinite(progress_interval_seconds) or progress_interval_seconds <= 0.0:
        raise ValueError("progress_interval_seconds must be finite and positive")

    start = time.perf_counter()
    deadline = None if config.time_budget_s is None else start + config.time_budget_s
    totals = {
        "processed": 0, "clear": 0, "coarse_pairs": 0,
        "coarse_intervals": 0, "refined_pairs": 0,
        "refined_intervals": 0, "sampled_contacts": 0,
        "unresolved": 0, "budget_errors": 0, "state_calls": 0,
        "state_cache_hits": 0, "state_cache_misses": 0,
    }
    exhausted_stream = True
    batches = iter(_pair_batches(pairs, config.worker_batch_size, config.max_pairs))
    pending = set()
    exhausted_batches = False
    last_progress_pairs = 0
    last_progress_time = start
    max_pending = config.workers * 2
    shared_cache: dict[tuple[int, float], object] = {}
    shared_cache_lock = threading.Lock()

    def report_progress(force: bool = False) -> None:
        nonlocal last_progress_pairs, last_progress_time
        if progress_callback is None or totals["processed"] == 0:
            return
        if force and totals["processed"] == last_progress_pairs:
            return
        now = time.perf_counter()
        if not force and (
            totals["processed"] - last_progress_pairs < progress_interval_pairs
            and now - last_progress_time < progress_interval_seconds
        ):
            return
        progress_callback(SimulationProgress(
            totals["processed"], theoretical_pairs, totals["clear"],
            totals["coarse_pairs"], totals["coarse_intervals"],
            totals["refined_pairs"], totals["refined_intervals"],
            totals["sampled_contacts"], totals["unresolved"],
            totals["budget_errors"], totals["state_calls"],
            totals["state_cache_hits"], totals["state_cache_misses"], now - start,
        ))
        last_progress_pairs = totals["processed"]
        last_progress_time = now

    with _THREAD_STATE_AT_PATCH_LOCK:
        _initialise_pair_worker(body, config)
        original_state_at = KeplerOrbit.state_at
        global _THREAD_ORIGINAL_STATE_AT
        _THREAD_ORIGINAL_STATE_AT = original_state_at
        KeplerOrbit.state_at = _thread_state_at
        try:
            with ThreadPoolExecutor(max_workers=config.workers) as executor:
                while pending or not exhausted_batches:
                    while not exhausted_batches and len(pending) < max_pending:
                        if deadline is not None and time.perf_counter() >= deadline:
                            exhausted_stream = False
                            exhausted_batches = True
                            break
                        try:
                            batch = next(batches)
                        except StopIteration:
                            exhausted_batches = True
                            break
                        pending.add(executor.submit(
                            _evaluate_pair_batch_thread, batch,
                            shared_cache, shared_cache_lock,
                        ))
                    if not pending:
                        break
                    done, pending = wait(
                        pending, timeout=progress_interval_seconds,
                        return_when=FIRST_COMPLETED,
                    )
                    if not done:
                        report_progress()
                        continue
                    for future in done:
                        result = future.result()
                        for key, value in result.items():
                            if key == "peak_worker_rss_mb":
                                continue
                            totals[key] += value
                        report_progress()
        finally:
            KeplerOrbit.state_at = original_state_at

    elapsed = time.perf_counter() - start
    if config.max_pairs is not None and totals["processed"] < min(config.max_pairs, theoretical_pairs):
        exhausted_stream = False
    report_progress(force=True)
    return SimulationMetrics(
        scenario.name, scenario.failed_count, graph.retained_cross_plane_pairs,
        theoretical_pairs, totals["processed"], totals["clear"],
        totals["coarse_pairs"], totals["coarse_intervals"],
        totals["refined_pairs"], totals["refined_intervals"],
        totals["sampled_contacts"], totals["unresolved"],
        totals["budget_errors"], totals["state_calls"],
        totals["state_cache_hits"], totals["state_cache_misses"], elapsed,
        _peak_rss_mb(), 0.0, exhausted_stream and totals["processed"] == theoretical_pairs,
        sampled_run, pair_category, config.start_s, config.end_s,
    )

def _run_pair_stream(
    scenario: FailureScenario, graph: PlaneInteractionGraph, body: CollisionBody,
    config: SimulationConfig, pairs: Iterable[tuple[FailedSatellite, FailedSatellite]],
    theoretical_pairs: int, sampled_run: bool, pair_category: str,
    progress_callback: ProgressCallback | None = None,
    progress_interval_pairs: int = 1000,
    progress_interval_seconds: float = 5.0,
) -> SimulationMetrics:
    if config.thread_cache_state_at:
        return _run_threaded_pair_stream(
            scenario, graph, body, config, pairs, theoretical_pairs,
            sampled_run, pair_category, progress_callback,
            progress_interval_pairs, progress_interval_seconds,
        )
    if config.workers > 1:
        return _run_parallel_pair_stream(
            scenario, graph, body, config, pairs, theoretical_pairs,
            sampled_run, pair_category, progress_callback,
            progress_interval_pairs, progress_interval_seconds,
        )
    if progress_interval_pairs < 1:
        raise ValueError("progress_interval_pairs must be positive")
    if not math.isfinite(progress_interval_seconds) or progress_interval_seconds <= 0.0:
        raise ValueError("progress_interval_seconds must be finite and positive")

    processed = clear = coarse_pairs = coarse_intervals = 0
    refined_pairs = refined_intervals = sampled_contacts = unresolved = budget_errors = 0
    state_calls = state_cache_hits = state_cache_misses = 0
    original_state_at = KeplerOrbit.state_at
    satellite_ids_by_orbit = {
        id(satellite.orbit): satellite.satellite_id
        for satellite in scenario.failures
    }
    state_cache = {}

    def counted_state_at(orbit: KeplerOrbit, elapsed_s: float):
        nonlocal state_calls, state_cache_hits, state_cache_misses
        state_calls += 1
        if not config.cache_state_at:
            return original_state_at(orbit, elapsed_s)
        key = (satellite_ids_by_orbit[id(orbit)], elapsed_s)
        if key in state_cache:
            state_cache_hits += 1
            return state_cache[key]
        state_cache_misses += 1
        state = original_state_at(orbit, elapsed_s)
        state_cache[key] = state
        return state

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
            budget_errors, state_calls, state_cache_hits, state_cache_misses, elapsed,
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
        budget_errors, state_calls, state_cache_hits, state_cache_misses,
        elapsed, _peak_rss_mb(), 0.0,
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
