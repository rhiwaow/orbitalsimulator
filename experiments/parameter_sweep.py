"""Controlled PR10/PR11 parameter sweep for near-miss and contact geometry.

Run from the repository root:
    PYTHONPATH=src python experiments/parameter_sweep.py --repeats 3

This imports the reconstructed policies and measurement harness from
controlled_orbit_encounters.py. No production source is modified.
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
import time

import orbitalsimulator.conservative as conservative

from controlled_orbit_encounters import (
    MU, A0, TARGET_TIME, HORIZON, SCREEN_TOL, REFINE_TOL, MARGIN,
    MAX_INTERVALS, DEPLOYED_BODY, pr10_bound, pr11_bound, run_policy,
)
from orbitalsimulator.encounter import find_closest_approach
from orbitalsimulator.orbit import KeplerOrbit

INCLINATION_DELTAS_DEG = (0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0)
ECCENTRICITIES = (0.0, 0.1, 0.2)
# Nominal along-track offsets initialize the phase bias. The independent
# reference search records the actual 3-D closest approach, which can differ
# after relative orbital drift.
NEAR_BOUNDARY_OFFSETS_M = {0.0: 200.0, 0.1: 250.0, 0.2: 300.0}
FAR_ALONG_TRACK_OFFSET_M = 750.0


def make_pair(eccentricity: float, inclination_delta_deg: float,
              nominal_along_track_offset_m: float):
    periapsis_radius = A0 * (1.0 - eccentricity)
    a1 = A0
    a2 = a1 + 30.0  # small radial-family separation; avoids identical orbits
    e1 = eccentricity
    e2 = 1.0 - periapsis_radius / a2  # retain the same periapsis radius
    n1 = math.sqrt(MU / a1**3)
    n2 = math.sqrt(MU / a2**3)
    mean_to_true_anomaly_rate = (
        math.sqrt(1.0 - eccentricity**2) / (1.0 - eccentricity)**2
    )
    phase_bias = nominal_along_track_offset_m / (
        periapsis_radius * mean_to_true_anomaly_rate
    )
    common = dict(
        raan_rad=math.radians(17.0),
        argument_of_periapsis_rad=0.0,
        mu_m3_s2=MU,
    )
    first = KeplerOrbit(
        semi_major_axis_m=a1, eccentricity=e1,
        inclination_rad=math.radians(53.0),
        mean_anomaly_at_epoch_rad=(-n1 * TARGET_TIME) % math.tau,
        **common,
    )
    second = KeplerOrbit(
        semi_major_axis_m=a2, eccentricity=e2,
        inclination_rad=math.radians(53.0 + inclination_delta_deg),
        mean_anomaly_at_epoch_rad=(-n2 * TARGET_TIME + phase_bias) % math.tau,
        **common,
    )
    return first, second, phase_bias


def run_coarse_policy(first, second, bound, repeats):
    """Measure coarse screening only; the dense sweep includes many contacts."""
    original_bound = conservative._relative_acceleration_bound
    original_implicit = conservative._implicit_relative_separation_bound
    original_state = KeplerOrbit.state_at
    samples = []
    expected = None
    for _ in range(repeats):
        interval_calls = implicit_calls = state_calls = 0

        def counted_bound(*args, **kwargs):
            nonlocal interval_calls
            interval_calls += 1
            return bound(*args, **kwargs)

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
            started = time.perf_counter()
            candidates = conservative.find_collision_candidate_intervals(
                first, second, DEPLOYED_BODY, DEPLOYED_BODY, 0.0, HORIZON,
                time_tolerance_s=SCREEN_TOL,
                numerical_margin_m=MARGIN,
                max_intervals=MAX_INTERVALS,
            )
            elapsed = time.perf_counter() - started
            if expected is None:
                expected = candidates
            elif candidates != expected:
                raise AssertionError("coarse candidate output changed between repeats")
            samples.append({
                "coarse_seconds": elapsed,
                "coarse_intervals": interval_calls,
                "coarse_state_calls": state_calls,
                "coarse_implicit_calls": implicit_calls,
                "candidate_leaves": len(candidates),
            })
        finally:
            conservative._relative_acceleration_bound = original_bound
            conservative._implicit_relative_separation_bound = original_implicit
            KeplerOrbit.state_at = original_state
    result = {key: statistics.median(sample[key] for sample in samples)
              for key in samples[0]}
    result["output"] = expected
    return result


def policy_output(policy):
    # PR #15's harness names this private result _output; the local PR #14
    # compatibility copy used output. Accept either spelling.
    return policy["_output"] if "_output" in policy else policy["output"]


def summarize(policy):
    return {k: v for k, v in policy.items() if k not in ("output", "_output")}


def run_case(inclination_delta, eccentricity, offset, repeats):
    first, second, phase_bias = make_pair(eccentricity, inclination_delta, offset)
    # The reference check covers one first-orbit period centered on the
    # designed periapsis epoch; it is not a minimum-over-the-full-7-day proof.
    start = TARGET_TIME - first.period_s / 2.0
    end = TARGET_TIME + first.period_s / 2.0
    reference = find_closest_approach(
        first, second, DEPLOYED_BODY, DEPLOYED_BODY, start, end,
        max_step_s=5.0, time_tolerance_s=1e-4,
    )
    pr10 = run_coarse_policy(first, second, pr10_bound, repeats)
    pr11 = run_coarse_policy(first, second, pr11_bound, repeats)
    # The hybrid uses PR11 in coarse screening, so its coarse pass is the
    # same measurement as PR11_both_phases; its distinct refinement behavior
    # is covered by --refine-selected below.
    identical = pr10["output"] == pr11["output"]
    if not identical:
        raise AssertionError("coarse candidate output mismatch")
    return {
        "inclination_delta_deg": inclination_delta,
        "nominal_eccentricity": eccentricity,
        "nominal_along_track_offset_m": offset,
        "phase_bias_rad": phase_bias,
        "first_orbit_eccentricity": first.eccentricity,
        "second_orbit_eccentricity": second.eccentricity,
        "semi_major_axis_difference_m": second.semi_major_axis_m - first.semi_major_axis_m,
        "reference_closest_approach": {
            "time_s": reference.time_s,
            "separation_m": reference.separation_m,
            "relative_speed_m_s": reference.relative_speed_m_s,
            "geometric_contact": reference.is_collision,
        },
        "PR10_coarse": summarize(pr10),
        "PR11_coarse": summarize(pr11),
        "coarse_candidate_outputs_identical": identical,
    }


def run_refinement_validation(repeats):
    """Full coarse+refinement checks for a small representative subset."""
    selected = (
        (0.1, 0.0, 0.0), (5.0, 0.0, 0.0),
        (0.1, 0.1, 0.0), (5.0, 0.1, 0.0),
        (0.1, 0.2, 0.0), (5.0, 0.2, 0.0),
        (0.1, 0.0, 200.0), (0.1, 0.2, 300.0),
    )
    rows = []
    for inclination, eccentricity, offset in selected:
        first, second, phase_bias = make_pair(eccentricity, inclination, offset)
        policies = (
            run_policy(first, second, pr10_bound, pr10_bound, repeats),
            run_policy(first, second, pr11_bound, pr11_bound, repeats),
            run_policy(first, second, pr11_bound, pr10_bound, repeats),
        )
        identical = (
            policy_output(policies[0])
            == policy_output(policies[1])
            == policy_output(policies[2])
        )
        if not identical:
            raise AssertionError("full candidate/refinement outputs differ")
        rows.append({
            "inclination_delta_deg": inclination,
            "nominal_eccentricity": eccentricity,
            "nominal_along_track_offset_m": offset,
            "phase_bias_rad": phase_bias,
            "first_orbit_eccentricity": first.eccentricity,
            "second_orbit_eccentricity": second.eccentricity,
            "semi_major_axis_difference_m": second.semi_major_axis_m - first.semi_major_axis_m,
            "PR10_both_phases": summarize(policies[0]),
            "PR11_both_phases": summarize(policies[1]),
            "PR11_coarse_PR10_refinement": summarize(policies[2]),
            "candidate_and_refinement_outputs_identical": identical,
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--refine-selected", action="store_true",
                        help="run full refinement on eight representative cases")
    parser.add_argument("--quick", action="store_true",
                        help="run a smaller smoke-test subset")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least one")

    if args.refine_selected:
        print(json.dumps(
            {"refinement_validation": run_refinement_validation(args.repeats)},
            indent=2, sort_keys=True,
        ))
        return

    inclinations = INCLINATION_DELTAS_DEG
    eccentricities = ECCENTRICITIES
    if args.quick:
        inclinations = (0.0, 0.1, 1.0, 5.0)
        eccentricities = (0.0, 0.1)
    rows = []
    for e in eccentricities:
        offsets = (0.0, NEAR_BOUNDARY_OFFSETS_M[e], FAR_ALONG_TRACK_OFFSET_M)
        for inclination in inclinations:
            for offset in offsets:
                rows.append(run_case(inclination, e, offset, args.repeats))

    print(json.dumps({
        "configuration": {
            "nominal_periapsis_altitude_m": 700_000.0,
            "eccentricity_cases": list(eccentricities),
            "inclination_deltas_deg": list(inclinations),
            "near_boundary_nominal_offsets_m_by_eccentricity": NEAR_BOUNDARY_OFFSETS_M,
            "far_nominal_along_track_offset_m": FAR_ALONG_TRACK_OFFSET_M,
            "horizon_s": HORIZON,
            "collision_area_m2_per_satellite": 5_000.0,
            "pair_contact_distance_m": 2.0 * DEPLOYED_BODY.radius_m,
            "screening_tolerance_s": SCREEN_TOL,
            "refinement_tolerance_s": REFINE_TOL,
            "numerical_margin_m": MARGIN,
            "max_intervals_per_phase": MAX_INTERVALS,
            "timing_repetitions": args.repeats,
            "case_count": len(rows),
        },
        "cases": rows,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
