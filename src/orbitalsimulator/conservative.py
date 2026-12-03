"""Conservative interval screening for possible Kepler-orbit collisions.

Each interval is either proven clear by a relative-motion lower bound or
retained as a possible-contact interval. Retained intervals are not
automatically confirmed collisions: callers must refine or otherwise resolve
them. The bound assumes ideal two-body Kepler propagation.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

from orbitalsimulator.collision import CollisionBody, collision_distance
from orbitalsimulator.orbit import KeplerOrbit


@dataclass(frozen=True, slots=True)
class CollisionCandidateInterval:
    """An interval that could not be proven free of contact."""

    start_s: float
    end_s: float
    sampled_contact: bool
    minimum_sampled_separation_m: float


def _norm(vector: tuple[float, float, float]) -> float:
    return math.sqrt(sum(component * component for component in vector))


def _relative_state(
    first: KeplerOrbit, second: KeplerOrbit, time_s: float
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    state_a = first.state_at(time_s)
    state_b = second.state_at(time_s)
    return (
        tuple(a - b for a, b in zip(state_a.position_m, state_b.position_m)),
        tuple(a - b for a, b in zip(state_a.velocity_m_s, state_b.velocity_m_s)),
    )


def _linear_segment_minimum(
    position: tuple[float, float, float],
    velocity: tuple[float, float, float],
    half_width_s: float,
) -> float:
    """Minimum |r + v*t| for t in the symmetric interval [-h, h]."""
    speed_squared = sum(value * value for value in velocity)
    if speed_squared == 0.0:
        return _norm(position)
    projection_time = -sum(
        p * v for p, v in zip(position, velocity)
    ) / speed_squared
    projection_time = min(half_width_s, max(-half_width_s, projection_time))
    linear_position = tuple(
        p + v * projection_time for p, v in zip(position, velocity)
    )
    return _norm(linear_position)


def _relative_acceleration_bound(
    first: KeplerOrbit,
    second: KeplerOrbit,
    relative_position: tuple[float, float, float],
    relative_velocity: tuple[float, float, float],
    half_width_s: float,
) -> float:
    """Bound relative acceleration throughout an interval centred at its midpoint.

    The sum of the individual periapsis acceleration bounds first gives a
    bound on how far apart the trajectories can get during the interval.
    When both orbits use the same gravitational parameter and that distance
    is smaller than the minimum periapsis radius, the gravity-field Jacobian
    gives a tighter bound: its operator norm is at most 2*mu/r_min^3.
    Otherwise the original sum-of-accelerations bound is retained.
    """
    first_periapsis = first.semi_major_axis_m * (1.0 - first.eccentricity)
    second_periapsis = second.semi_major_axis_m * (1.0 - second.eccentricity)
    first_bound = first.mu_m3_s2 / (first_periapsis * first_periapsis)
    second_bound = second.mu_m3_s2 / (second_periapsis * second_periapsis)
    global_bound = first_bound + second_bound

    if first.mu_m3_s2 != second.mu_m3_s2:
        return global_bound

    # Taylor's theorem and |r_rel''| <= global_bound bound the separation
    # everywhere in this interval, using state values at its midpoint.
    maximum_separation = (
        _norm(relative_position)
        + _norm(relative_velocity) * half_width_s
        + 0.5 * global_bound * half_width_s * half_width_s
    )
    minimum_periapsis = min(first_periapsis, second_periapsis)
    if maximum_separation >= minimum_periapsis:
        return global_bound

    # Every point on the segment joining the two satellite positions is at
    # least minimum_periapsis - maximum_separation from Earth's centre.
    # The Jacobian of -mu*r/|r|^3 has operator norm <= 2*mu/|r|^3.
    clearance = minimum_periapsis - maximum_separation
    local_bound = (
        2.0 * first.mu_m3_s2 * maximum_separation / (clearance**3)
    )
    return min(global_bound, local_bound)


def find_collision_candidate_intervals(
    first: KeplerOrbit,
    second: KeplerOrbit,
    first_body: CollisionBody,
    second_body: CollisionBody,
    start_s: float,
    end_s: float,
    time_tolerance_s: float = 1e-3,
    numerical_margin_m: float = 1e-6,
    max_intervals: int = 1_000_000,
) -> tuple[CollisionCandidateInterval, ...]:
    """Conservatively retain intervals that may contain envelope contact.

    At each interval midpoint, relative motion is bounded by its tangent-line
    approximation plus 0.5*A_max*tau^2. A_max starts with the global
    periapsis-based bound and, for equal-mu orbits that remain sufficiently
    close, is tightened using the gravity-field Jacobian.

    If the resulting lower bound on separation exceeds the pair contact
    distance plus numerical_margin_m, the entire interval is discarded.
    Otherwise it is bisected until time_tolerance_s, then returned as a
    candidate. A candidate is not proof of collision; it may be a near miss.

    This is conservative with respect to the stated acceleration bound in
    exact arithmetic. The numerical margin is a practical floating-point
    guard, not a formal interval-arithmetic error proof. If max_intervals is
    exhausted, RuntimeError is raised rather than silently dropping work.
    """
    values = (start_s, end_s, time_tolerance_s, numerical_margin_m)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("time bounds, tolerance and margin must be finite")
    if end_s < start_s:
        raise ValueError("end_s must be greater than or equal to start_s")
    if time_tolerance_s <= 0.0:
        raise ValueError("time_tolerance_s must be positive")
    if numerical_margin_m < 0.0:
        raise ValueError("numerical_margin_m must be non-negative")
    if max_intervals < 1:
        raise ValueError("max_intervals must be positive")

    contact_distance = collision_distance(first_body, second_body)
    candidates: list[CollisionCandidateInterval] = []
    visited = 0

    def inspect(lower_s: float, upper_s: float) -> None:
        nonlocal visited
        visited += 1
        if visited > max_intervals:
            raise RuntimeError(
                "maximum interval budget exhausted; result is incomplete"
            )

        midpoint_s = (lower_s + upper_s) / 2.0
        relative_position, relative_velocity = _relative_state(
            first, second, midpoint_s
        )
        half_width_s = (upper_s - lower_s) / 2.0
        acceleration_bound = _relative_acceleration_bound(
            first, second, relative_position, relative_velocity, half_width_s
        )

        linear_minimum = _linear_segment_minimum(
            relative_position, relative_velocity, half_width_s
        )
        curvature_allowance = (
            0.5 * acceleration_bound * half_width_s * half_width_s
        )
        separation_lower_bound = linear_minimum - curvature_allowance

        if separation_lower_bound > contact_distance + numerical_margin_m:
            return

        if upper_s - lower_s <= time_tolerance_s or midpoint_s in (
            lower_s, upper_s
        ):
            # Parent samples are discarded when an interval is subdivided.
            # Defer endpoint sampling until this interval becomes a leaf.
            sampled_distances = [
                _norm(_relative_state(first, second, sample_s)[0])
                for sample_s in (lower_s, midpoint_s, upper_s)
            ]
            candidates.append(
                CollisionCandidateInterval(
                    start_s=lower_s,
                    end_s=upper_s,
                    sampled_contact=min(sampled_distances) <= contact_distance,
                    minimum_sampled_separation_m=min(sampled_distances),
                )
            )
            return

        inspect(lower_s, midpoint_s)
        inspect(midpoint_s, upper_s)

    if start_s == end_s:
        separation = _norm(_relative_state(first, second, start_s)[0])
        if separation <= contact_distance:
            candidates.append(
                CollisionCandidateInterval(start_s, end_s, True, separation)
            )
    else:
        inspect(start_s, end_s)

    return tuple(candidates)



def refine_collision_candidate_intervals(
    first: KeplerOrbit,
    second: KeplerOrbit,
    first_body: CollisionBody,
    second_body: CollisionBody,
    intervals: tuple[CollisionCandidateInterval, ...],
    time_tolerance_s: float,
    numerical_margin_m: float = 1e-6,
    max_intervals: int = 1_000_000,
) -> tuple[CollisionCandidateInterval, ...]:
    """Refine existing candidate intervals using one shared work budget.

    Each supplied interval is recursively screened at the finer time
    tolerance. Intervals whose lower separation bound is sufficient are
    discarded; the remaining leaves are returned chronologically. The
    max_intervals limit applies to the complete refinement operation, not
    separately to each input interval.
    """
    if not math.isfinite(time_tolerance_s) or time_tolerance_s <= 0.0:
        raise ValueError("time_tolerance_s must be finite and positive")
    if not math.isfinite(numerical_margin_m) or numerical_margin_m < 0.0:
        raise ValueError("numerical_margin_m must be finite and non-negative")
    if max_intervals < 1:
        raise ValueError("max_intervals must be positive")

    contact_distance = collision_distance(first_body, second_body)
    refined: list[CollisionCandidateInterval] = []
    visited = 0

    def inspect(lower_s: float, upper_s: float) -> None:
        nonlocal visited
        visited += 1
        if visited > max_intervals:
            raise RuntimeError(
                "maximum refinement interval budget exhausted; "
                "result is incomplete"
            )

        midpoint_s = (lower_s + upper_s) / 2.0
        relative_position, relative_velocity = _relative_state(
            first, second, midpoint_s
        )
        half_width_s = (upper_s - lower_s) / 2.0
        acceleration_bound = _relative_acceleration_bound(
            first, second, relative_position, relative_velocity, half_width_s
        )
        linear_minimum = _linear_segment_minimum(
            relative_position, relative_velocity, half_width_s
        )
        curvature_allowance = (
            0.5 * acceleration_bound * half_width_s * half_width_s
        )
        separation_lower_bound = linear_minimum - curvature_allowance

        if separation_lower_bound > contact_distance + numerical_margin_m:
            return

        if upper_s - lower_s <= time_tolerance_s or midpoint_s in (
            lower_s, upper_s
        ):
            # Parent samples are discarded when an interval is subdivided.
            # Defer endpoint sampling until this interval becomes a leaf.
            sampled_distances = [
                _norm(_relative_state(first, second, sample_s)[0])
                for sample_s in (lower_s, midpoint_s, upper_s)
            ]
            refined.append(
                CollisionCandidateInterval(
                    start_s=lower_s,
                    end_s=upper_s,
                    sampled_contact=min(sampled_distances) <= contact_distance,
                    minimum_sampled_separation_m=min(sampled_distances),
                )
            )
            return

        inspect(lower_s, midpoint_s)
        inspect(midpoint_s, upper_s)

    previous_end = -math.inf
    for interval in intervals:
        if (
            not math.isfinite(interval.start_s)
            or not math.isfinite(interval.end_s)
            or interval.end_s < interval.start_s
            or interval.start_s < previous_end
        ):
            raise ValueError("candidate intervals must be finite and ordered")
        previous_end = interval.end_s
        if interval.start_s == interval.end_s:
            # Degenerate input intervals still consume work and must count
            # against the same refinement budget as recursively inspected ones.
            visited += 1
            if visited > max_intervals:
                raise RuntimeError(
                    "maximum refinement interval budget exhausted; "
                    "result is incomplete"
                )
            separation = _norm(
                _relative_state(first, second, interval.start_s)[0]
            )
            if separation <= contact_distance:
                refined.append(
                    CollisionCandidateInterval(
                        interval.start_s, interval.end_s, True, separation
                    )
                )
        else:
            inspect(interval.start_s, interval.end_s)

    return tuple(refined)
