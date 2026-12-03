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


def _implicit_relative_separation_bound(
    gravitational_parameter: float,
    minimum_periapsis_m: float,
    relative_position: tuple[float, float, float],
    relative_velocity: tuple[float, float, float],
    half_width_s: float,
) -> float | None:
    """Find a conservative bound on relative separation, or return None.

    Let D be the maximum relative separation in the interval. If D is known,
    the segment joining the two spacecraft remains at least rp-D from the
    central body, where rp is the smaller periapsis radius. The gravity-field
    Jacobian then bounds relative acceleration by 2*mu*D/(rp-D)^3.

    Taylor's theorem gives the self-consistency condition

        D >= |p| + |v|*h + mu*D*h^2/(rp-D)^3.

    This routine solves for a value satisfying that condition. A first-exit
    argument then establishes the interval-wide separation bound in exact
    arithmetic. If no safely verifiable solution is found, None requests the
    conservative global-acceleration fallback.
    """
    if (
        not math.isfinite(gravitational_parameter)
        or gravitational_parameter <= 0.0
        or not math.isfinite(minimum_periapsis_m)
        or minimum_periapsis_m <= 0.0
        or not math.isfinite(half_width_s)
        or half_width_s < 0.0
    ):
        return None

    position_norm = _norm(relative_position)
    velocity_norm = _norm(relative_velocity)
    if not math.isfinite(position_norm) or not math.isfinite(velocity_norm):
        return None

    # Identical midpoint position and velocity imply identical Kepler
    # trajectories for equal-mu orbits, so their relative acceleration is 0.
    if position_norm == 0.0 and velocity_norm == 0.0:
        return 0.0

    # Round the initial straight-line estimate outward before solving.
    initial_separation = position_norm + velocity_norm * half_width_s
    if not math.isfinite(initial_separation):
        return None
    initial_separation = math.nextafter(initial_separation, math.inf)
    if initial_separation >= minimum_periapsis_m:
        return None
    if half_width_s == 0.0:
        return initial_separation

    # Dimensionless form avoids mixing orbital-scale lengths and powers.
    x0 = initial_separation / minimum_periapsis_m
    alpha = (
        gravitational_parameter * half_width_s * half_width_s
        / (minimum_periapsis_m ** 3)
    )
    if not math.isfinite(alpha) or alpha <= 0.0:
        return None
    x0 = math.nextafter(x0, 1.0)
    if x0 >= 1.0:
        return None

    def derivative(x: float) -> float:
        gap = 1.0 - x
        try:
            return 1.0 - alpha * (1.0 + 2.0 * x) / (gap ** 4)
        except (OverflowError, ZeroDivisionError):
            return -math.inf

    def residual(x: float) -> float:
        gap = 1.0 - x
        try:
            return x - x0 - alpha * x / (gap ** 3)
        except (OverflowError, ZeroDivisionError):
            return -math.inf

    # The residual is concave. Its derivative decreases monotonically, so
    # there is at most one maximum. If we cannot safely bracket that maximum,
    # decline the tightening rather than guessing.
    critical_lower = x0
    critical_upper = 1.0 - 1e-6
    if derivative(critical_lower) <= 0.0:
        return None
    if derivative(critical_upper) >= 0.0:
        return None

    for _ in range(32):
        midpoint = (critical_lower + critical_upper) / 2.0
        if derivative(midpoint) > 0.0:
            critical_lower = midpoint
        else:
            critical_upper = midpoint
    critical = (critical_lower + critical_upper) / 2.0
    maximum_residual = residual(critical)
    if not math.isfinite(maximum_residual) or maximum_residual <= 1e-13:
        return None

    # Locate the first root while maintaining residual(low)<0 and
    # residual(high)>0. The upper endpoint is therefore the safe side.
    root_lower = x0
    root_upper = critical
    for _ in range(32):
        midpoint = (root_lower + root_upper) / 2.0
        if residual(midpoint) >= 0.0:
            root_upper = midpoint
        else:
            root_lower = midpoint

    padding = max(16.0 * math.ulp(root_upper), 1e-14)
    safe_root = min(critical, root_upper + padding)
    if residual(safe_root) < 0.0:
        safe_root = critical
    if residual(safe_root) <= 0.0 or safe_root >= 1.0:
        return None

    separation_bound = safe_root * minimum_periapsis_m
    if not math.isfinite(separation_bound):
        return None
    return math.nextafter(separation_bound, math.inf)


def _relative_acceleration_bound(
    first: KeplerOrbit,
    second: KeplerOrbit,
    relative_position: tuple[float, float, float],
    relative_velocity: tuple[float, float, float],
    half_width_s: float,
    linear_minimum_m: float | None = None,
    contact_distance_m: float | None = None,
    numerical_margin_m: float = 0.0,
) -> float:
    """Bound relative acceleration over a midpoint-centred interval.

    The original sum of periapsis acceleration bounds is always available.
    The inexpensive PR #10 separation estimate is tried first and avoids
    further work whenever it already proves the interval clear. Otherwise,
    equal-mu orbits may use an implicit interval-wide separation bound to
    establish a tighter gravity-field Jacobian bound. Any uncertain or
    numerically marginal case falls back to the best previously established
    conservative bound.
    """
    first_periapsis = first.semi_major_axis_m * (1.0 - first.eccentricity)
    second_periapsis = second.semi_major_axis_m * (1.0 - second.eccentricity)
    first_bound = first.mu_m3_s2 / (first_periapsis * first_periapsis)
    second_bound = second.mu_m3_s2 / (second_periapsis * second_periapsis)
    global_bound = first_bound + second_bound

    if first.mu_m3_s2 != second.mu_m3_s2:
        return global_bound

    minimum_periapsis = min(first_periapsis, second_periapsis)

    # Keep the inexpensive PR #10 bound as the first choice. If it already
    # proves this interval clear, there is no reason to solve the implicit
    # separation inequality at all.
    initial_separation = (
        _norm(relative_position)
        + _norm(relative_velocity) * half_width_s
        + 0.5 * global_bound * half_width_s * half_width_s
    )
    existing_bound = global_bound
    if initial_separation < minimum_periapsis:
        clearance = minimum_periapsis - initial_separation
        existing_bound = min(
            global_bound,
            2.0 * first.mu_m3_s2 * initial_separation / (clearance ** 3),
        )
        if (
            linear_minimum_m is not None
            and contact_distance_m is not None
            and linear_minimum_m
            - 0.5 * existing_bound * half_width_s * half_width_s
            > contact_distance_m + numerical_margin_m
        ):
            return existing_bound

    separation_bound = _implicit_relative_separation_bound(
        first.mu_m3_s2,
        minimum_periapsis,
        relative_position,
        relative_velocity,
        half_width_s,
    )
    if separation_bound is None:
        return existing_bound
    if separation_bound == 0.0:
        return 0.0

    clearance = minimum_periapsis - separation_bound
    if clearance <= 0.0:
        return existing_bound
    try:
        local_bound = (
            2.0 * first.mu_m3_s2 * separation_bound / (clearance ** 3)
        )
    except (OverflowError, ZeroDivisionError):
        return existing_bound
    if not math.isfinite(local_bound) or local_bound < 0.0:
        return existing_bound
    return min(existing_bound, local_bound)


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
        linear_minimum = _linear_segment_minimum(
            relative_position, relative_velocity, half_width_s
        )
        acceleration_bound = _relative_acceleration_bound(
            first,
            second,
            relative_position,
            relative_velocity,
            half_width_s,
            linear_minimum,
            contact_distance,
            numerical_margin_m,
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
        linear_minimum = _linear_segment_minimum(
            relative_position, relative_velocity, half_width_s
        )
        acceleration_bound = _relative_acceleration_bound(
            first,
            second,
            relative_position,
            relative_velocity,
            half_width_s,
            linear_minimum,
            contact_distance,
            numerical_margin_m,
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
