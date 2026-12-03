"""Controlled PR #10 / PR #11 encounter benchmark.

Run from the repository root:
    PYTHONPATH=src python experiments/controlled_orbit_encounters.py

The PR #10 and PR #11 acceleration-bound functions are reconstructed from
their respective PR implementations. PR #11 uses the repository's implicit
separation helper. The later precondition-skip experiment is excluded.
Private functions are monkeypatched only during each measurement; production
source is not modified.
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
import time

from orbitalsimulator.collision import DEPLOYED_BODY
from orbitalsimulator.encounter import find_closest_approach
from orbitalsimulator.orbit import KeplerOrbit
import orbitalsimulator.conservative as conservative

MU = 3.986004418e14
EARTH_RADIUS_M = 6_378_137.0
A0 = EARTH_RADIUS_M + 700_000.0
TARGET_TIME = 3.5 * 86_400.0
HORIZON = 7.0 * 86_400.0
SCREEN_TOL = 10.0
REFINE_TOL = 0.625
MARGIN = 1e-6
MAX_INTERVALS = 200_000


def norm(v):
    return math.sqrt(sum(x * x for x in v))


def pr10_bound(first, second, p, v, h, linear_minimum_m=None,
               contact_distance_m=None, numerical_margin_m=0.0, profile=None):
    """PR #10 bound reconstructed from its implementation."""
    rp1 = first.semi_major_axis_m * (1 - first.eccentricity)
    rp2 = second.semi_major_axis_m * (1 - second.eccentricity)
    b1 = first.mu_m3_s2 / rp1**2
    b2 = second.mu_m3_s2 / rp2**2
    global_bound = b1 + b2
    if first.mu_m3_s2 != second.mu_m3_s2:
        return global_bound
    d = norm(p) + norm(v) * h + 0.5 * global_bound * h**2
    rp = min(rp1, rp2)
    if d >= rp:
        return global_bound
    return min(global_bound, 2 * first.mu_m3_s2 * d / (rp - d)**3)


def pr11_bound(first, second, p, v, h, linear_minimum_m=None,
               contact_distance_m=None, numerical_margin_m=0.0, profile=None):
    """PR #11 bound reconstructed without the later precondition-skip."""
    rp1 = first.semi_major_axis_m * (1 - first.eccentricity)
    rp2 = second.semi_major_axis_m * (1 - second.eccentricity)
    global_bound = first.mu_m3_s2 / rp1**2 + second.mu_m3_s2 / rp2**2
    if first.mu_m3_s2 != second.mu_m3_s2:
        return global_bound
    rp = min(rp1, rp2)
    d0 = norm(p) + norm(v) * h + 0.5 * global_bound * h**2
    existing = global_bound
    if d0 < rp:
        clearance = rp - d0
        existing = min(global_bound, 2 * first.mu_m3_s2 * d0 / clearance**3)
        if (linear_minimum_m is not None and contact_distance_m is not None
                and linear_minimum_m - 0.5 * existing * h**2
                > contact_distance_m + numerical_margin_m):
            return existing
    d = conservative._implicit_relative_separation_bound(
        first.mu_m3_s2, rp, p, v, h
    )
    if d is None:
        return existing
    if d == 0:
        return 0.0
    clearance = rp - d
    if clearance <= 0:
        return existing
    try:
        local = 2 * first.mu_m3_s2 * d / clearance**3
    except (OverflowError, ZeroDivisionError):
        return existing
    if not math.isfinite(local) or local < 0:
        return existing
    return min(existing, local)


def make_pair(delta_a, phase_bias=0.0):
    a1, a2 = A0, A0 + delta_a
    n1, n2 = math.sqrt(MU / a1**3), math.sqrt(MU / a2**3)
    m1 = 0.2
    m2 = m1 + (n1 - n2) * TARGET_TIME + phase_bias
    common = dict(
        eccentricity=0.0,
        inclination_rad=math.radians(53),
        raan_rad=math.radians(17),
        argument_of_periapsis_rad=0.0,
        mu_m3_s2=MU,
    )
    return (
        KeplerOrbit(a1, mean_anomaly_at_epoch_rad=m1, **common),
        KeplerOrbit(a2, mean_anomaly_at_epoch_rad=m2, **common),
    )


def run_policy(first, second, coarse_bound, refine_bound, repeats):
    original_bound = conservative._relative_acceleration_bound
    original_implicit = conservative._implicit_relative_separation_bound
    original_state = KeplerOrbit.state_at
    samples, expected = [], None

    for _ in range(repeats):
        phase, active_bound = "coarse", coarse_bound
        coarse_intervals = refinement_intervals = implicit_calls = state_calls = 0

        def counted_bound(*args, **kwargs):
            nonlocal coarse_intervals, refinement_intervals
            if phase == "coarse":
                coarse_intervals += 1
            else:
                refinement_intervals += 1
            return active_bound(*args, **kwargs)

        def counted_implicit(*args, **kwargs):
            nonlocal implicit_calls
            implicit_calls += 1
            return original_implicit(*args, **kwargs)

        def counted_state(orbit, elapsed_s):
            nonlocal state_calls
            state_calls += 1
            return original_state(orbit, elapsed_s)

        try:
            conservative._relative_acceleration_bound = counted_bound
            conservative._implicit_relative_separation_bound = counted_implicit
            KeplerOrbit.state_at = counted_state

            start = time.perf_counter()
            candidates = conservative.find_collision_candidate_intervals(
                first, second, DEPLOYED_BODY, DEPLOYED_BODY, 0.0, HORIZON,
                time_tolerance_s=SCREEN_TOL, numerical_margin_m=MARGIN,
                max_intervals=MAX_INTERVALS,
            )
            coarse_seconds = time.perf_counter() - start
            coarse_calls, coarse_implicit = state_calls, implicit_calls

            phase, active_bound = "refinement", refine_bound
            start = time.perf_counter()
            refined = conservative.refine_collision_candidate_intervals(
                first, second, DEPLOYED_BODY, DEPLOYED_BODY, candidates,
                time_tolerance_s=REFINE_TOL, numerical_margin_m=MARGIN,
                max_intervals=MAX_INTERVALS,
            )
            refinement_seconds = time.perf_counter() - start
            output = (candidates, refined)
            if expected is None:
                expected = output
            elif output != expected:
                raise AssertionError("candidate/refinement output changed between repeats")

            samples.append(dict(
                coarse_seconds=coarse_seconds,
                refinement_seconds=refinement_seconds,
                coarse_state_calls=coarse_calls,
                total_state_calls=state_calls,
                coarse_intervals=coarse_intervals,
                refinement_intervals=refinement_intervals,
                coarse_implicit_calls=coarse_implicit,
                total_implicit_calls=implicit_calls,
            ))
        finally:
            conservative._relative_acceleration_bound = original_bound
            conservative._implicit_relative_separation_bound = original_implicit
            KeplerOrbit.state_at = original_state

    result = {
        key: statistics.median(sample[key] for sample in samples)
        for key in samples[0]
    }
    result["candidate_leaves"] = len(expected[0])
    result["refined_leaves"] = len(expected[1])
    result["_output"] = expected
    return result


def cases():
    result = []
    for delta_a in (10.0, 30.0, 60.0, 80.0, 100.0, 150.0, 300.0):
        result.append((f"delta_a_{delta_a:g}m", delta_a, 0.0, *make_pair(delta_a)))
    for bias in (2e-5, 5e-5, 1e-4):
        result.append((f"phase_bias_{bias:g}rad", 30.0, bias, *make_pair(30.0, bias)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least 1")

    rows = []
    for name, delta_a, bias, first, second in cases():
        reference = find_closest_approach(
            first, second, DEPLOYED_BODY, DEPLOYED_BODY, 0.0, HORIZON,
            max_step_s=20.0, time_tolerance_s=1e-3,
        )
        pr10 = run_policy(first, second, pr10_bound, pr10_bound, args.repeats)
        pr11 = run_policy(first, second, pr11_bound, pr11_bound, args.repeats)
        hybrid = run_policy(first, second, pr11_bound, pr10_bound, args.repeats)
        if not (pr10["_output"] == pr11["_output"] == hybrid["_output"]):
            raise AssertionError(f"candidate/refinement mismatch in {name}")
        for result in (pr10, pr11, hybrid):
            del result["_output"]
        rows.append(dict(
            case=name,
            semi_major_axis_difference_m=delta_a,
            phase_bias_rad=bias,
            reference_closest_approach=dict(
                time_s=reference.time_s,
                separation_m=reference.separation_m,
                relative_speed_m_s=reference.relative_speed_m_s,
                is_collision=reference.is_collision,
            ),
            PR10_all=pr10,
            PR11_all=pr11,
            PR11_coarse_PR10_refinement=hybrid,
            outputs_identical=True,
        ))

    print(json.dumps(dict(
        configuration=dict(
            orbit_altitude_m=700_000.0,
            eccentricity=0.0,
            inclination_deg=53.0,
            raan_deg=17.0,
            target_encounter_s=TARGET_TIME,
            horizon_s=HORIZON,
            collision_area_m2_per_satellite=5000.0,
            contact_distance_m=2 * DEPLOYED_BODY.radius_m,
            screening_tolerance_s=SCREEN_TOL,
            refinement_tolerance_s=REFINE_TOL,
            numerical_margin_m=MARGIN,
            max_intervals_per_pass=MAX_INTERVALS,
            repeats=args.repeats,
        ),
        cases=rows,
    ), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
