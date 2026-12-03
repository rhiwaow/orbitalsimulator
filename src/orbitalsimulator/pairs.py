"""Scenario-specific candidate-pair enumeration using the static plane graph."""
from __future__ import annotations

from itertools import combinations, product
import random
from typing import Iterator

from .constellation import FailureScenario, FailedSatellite, failures_by_plane
from .interaction import PlaneInteractionGraph


def iter_candidate_satellite_pairs(
    scenario: FailureScenario, graph: PlaneInteractionGraph,
) -> Iterator[tuple[FailedSatellite, FailedSatellite]]:
    by_plane = failures_by_plane(scenario)
    for first_id, second_id in graph.edges:
        first = by_plane.get(first_id, ())
        if not first:
            continue
        if first_id == second_id:
            yield from combinations(first, 2)
            continue
        second = by_plane.get(second_id, ())
        if second:
            yield from product(first, second)


def count_candidate_satellite_pairs(
    scenario: FailureScenario, graph: PlaneInteractionGraph,
) -> int:
    by_plane = failures_by_plane(scenario)
    count = 0
    for first_id, second_id in graph.edges:
        first_count = len(by_plane.get(first_id, ()))
        if first_id == second_id:
            count += first_count*(first_count-1)//2
        else:
            count += first_count*len(by_plane.get(second_id, ()))
    return count


def sample_candidate_satellite_pairs(
    scenario: FailureScenario, graph: PlaneInteractionGraph,
    sample_size: int, seed: int = 42,
) -> tuple[tuple[FailedSatellite, FailedSatellite], ...]:
    """Uniform reservoir sample from the full candidate-pair stream."""
    if sample_size < 0:
        raise ValueError("sample_size must be non-negative")
    rng = random.Random(seed)
    sample = []
    for index, pair in enumerate(iter_candidate_satellite_pairs(scenario, graph)):
        if index < sample_size:
            sample.append(pair)
        elif sample_size:
            replacement = rng.randrange(index+1)
            if replacement < sample_size:
                sample[replacement] = pair
    return tuple(sample)
