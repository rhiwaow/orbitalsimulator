"""Reference closest-approach search for a pair of Kepler orbits.

This is deliberately a correctness-oriented, sampled reference algorithm.
It refines sampled local minima, but a finite sampling interval cannot
mathematically guarantee that every possible narrow minimum is bracketed.
The caller must choose max_step_s small enough for the orbital cases under
study. A later conservative broad phase / adaptive event detector can be
validated against this implementation.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

from orbitalsimulator.collision import CollisionBody, collision_distance
from orbitalsimulator.orbit import KeplerOrbit


@dataclass(frozen=True, slots=True)
class Encounter:
    """A refined local closest approach between two orbit trajectories."""

    time_s: float
    separation_m: float
    relative_speed_m_s: float
    collision_distance_m: float
    is_collision: bool


def _separation_squared(first: KeplerOrbit, second: KeplerOrbit, time_s: float) -> float:
    state_a = first.state_at(time_s)
    state_b = second.state_at(time_s)
    return sum(
        (a - b) ** 2
        for a, b in zip(state_a.position_m, state_b.position_m)
    )


def _relative_speed(first: KeplerOrbit, second: KeplerOrbit, time_s: float) -> float:
    state_a = first.state_at(time_s)
    state_b = second.state_at(time_s)
    return math.sqrt(
        sum(
            (a - b) ** 2
            for a, b in zip(state_a.velocity_m_s, state_b.velocity_m_s)
        )
    )


def _golden_section_minimum(
    function,
    lower_s: float,
    upper_s: float,
    tolerance_s: float,
) -> float:
    """Minimise a unimodal function inside an already-bracketed interval."""
    ratio = (math.sqrt(5.0) - 1.0) / 2.0
    left = upper_s - ratio * (upper_s - lower_s)
    right = lower_s + ratio * (upper_s - lower_s)
    f_left = function(left)
    f_right = function(right)

    while upper_s - lower_s > tolerance_s:
        if f_left <= f_right:
            upper_s, right, f_right = right, left, f_left
            left = upper_s - ratio * (upper_s - lower_s)
            f_left = function(left)
        else:
            lower_s, left, f_left = left, right, f_right
            right = lower_s + ratio * (upper_s - lower_s)
            f_right = function(right)

    return (lower_s + upper_s) / 2.0


def find_closest_approach(
    first: KeplerOrbit,
    second: KeplerOrbit,
    first_body: CollisionBody,
    second_body: CollisionBody,
    start_s: float,
    end_s: float,
    max_step_s: float,
    time_tolerance_s: float = 1e-6,
) -> Encounter:
    """Find the closest sampled-and-refined approach over a closed interval.

    The interval is divided into steps no larger than max_step_s. Every
    sampled interior local minimum is refined with golden-section search.
    Interval endpoints are also candidates.

    This method can miss a minimum if multiple extrema occur between
    adjacent samples. It is a transparent reference method, not a
    mathematically conservative collision guarantee.
    """
    values = (start_s, end_s, max_step_s, time_tolerance_s)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("time bounds and tolerances must be finite")
    if end_s < start_s:
        raise ValueError("end_s must be greater than or equal to start_s")
    if max_step_s <= 0.0 or time_tolerance_s <= 0.0:
        raise ValueError("step and time tolerance must be positive")

    contact_distance = collision_distance(first_body, second_body)
    if end_s == start_s:
        best_time = start_s
    else:
        interval_count = max(1, math.ceil((end_s - start_s) / max_step_s))
        step = (end_s - start_s) / interval_count
        times = [start_s + index * step for index in range(interval_count + 1)]
        distances_squared = [
            _separation_squared(first, second, time_s) for time_s in times
        ]

        candidates = [start_s, end_s]
        for index in range(1, interval_count):
            current = distances_squared[index]
            if (
                current <= distances_squared[index - 1]
                and current <= distances_squared[index + 1]
                and (
                    current < distances_squared[index - 1]
                    or current < distances_squared[index + 1]
                )
            ):
                candidates.append(
                    _golden_section_minimum(
                        lambda t: _separation_squared(first, second, t),
                        times[index - 1],
                        times[index + 1],
                        time_tolerance_s,
                    )
                )

        best_time = min(
            candidates,
            key=lambda time_s: _separation_squared(first, second, time_s),
        )

    separation = math.sqrt(_separation_squared(first, second, best_time))
    relative_speed = _relative_speed(first, second, best_time)
    return Encounter(
        time_s=best_time,
        separation_m=separation,
        relative_speed_m_s=relative_speed,
        collision_distance_m=contact_distance,
        is_collision=separation <= contact_distance,
    )
