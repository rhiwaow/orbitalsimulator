"""Extended controlled Kepler encounters: inclination and eccentricity.

Run from the repository root:
    PYTHONPATH=src python experiments/extended_orbit_encounters.py

This builds on controlled_orbit_encounters.py in the same experiments
directory. It reuses that script's reconstructed PR #10 / PR #11 bounds
and comparison harness; no production simulator code is changed.
"""
from __future__ import annotations

import argparse
import json
import math

from controlled_orbit_encounters import (
    MU,
    A0,
    TARGET_TIME,
    HORIZON,
    SCREEN_TOL,
    REFINE_TOL,
    MARGIN,
    MAX_INTERVALS,
    DEPLOYED_BODY,
    pr10_bound,
    pr11_bound,
    run_policy,
)
from orbitalsimulator.encounter import find_closest_approach
from orbitalsimulator.orbit import KeplerOrbit


def make_pair(
    eccentricity_1: float = 0.0,
    eccentricity_2: float = 0.0,
    inclination_1_deg: float = 53.0,
    inclination_2_deg: float = 53.0,
    phase_bias_rad: float = 0.0,
) -> tuple[KeplerOrbit, KeplerOrbit]:
    """Make two orbits whose periapsis radius is the nominal 700 km radius.

    Both satellites are at periapsis at TARGET_TIME when phase_bias_rad=0.
    Their periapsis directions share the ascending-node line (RAAN=17 deg,
    argument of periapsis=0), so different inclinations still meet at that
    point. Different eccentricities retain the same periapsis radius while
    changing semi-major axis and periapsis speed.
    """
    a1 = A0 / (1.0 - eccentricity_1)
    a2 = A0 / (1.0 - eccentricity_2)
    n1 = math.sqrt(MU / a1**3)
    n2 = math.sqrt(MU / a2**3)
    common = dict(
        raan_rad=math.radians(17.0),
        argument_of_periapsis_rad=0.0,
        mu_m3_s2=MU,
    )
    first = KeplerOrbit(
        a1, eccentricity_1, math.radians(inclination_1_deg),
        mean_anomaly_at_epoch_rad=(-n1 * TARGET_TIME) % math.tau,
        **common,
    )
    second = KeplerOrbit(
        a2, eccentricity_2, math.radians(inclination_2_deg),
        mean_anomaly_at_epoch_rad=(-n2 * TARGET_TIME + phase_bias_rad) % math.tau,
        **common,
    )
    return first, second


CASES = (
    ("inclination_delta_0.1deg", dict(inclination_1_deg=53, inclination_2_deg=53.1)),
    ("inclination_delta_5deg", dict(inclination_1_deg=53, inclination_2_deg=58)),
    ("inclination_delta_20deg", dict(inclination_1_deg=53, inclination_2_deg=73)),
    ("inclination_delta_60deg", dict(inclination_1_deg=30, inclination_2_deg=90)),
    ("eccentricity_0_vs_0.05", dict(eccentricity_1=0, eccentricity_2=0.05)),
    ("eccentricity_0_vs_0.1", dict(eccentricity_1=0, eccentricity_2=0.1)),
    ("eccentricity_0.05_vs_0.15", dict(eccentricity_1=0.05, eccentricity_2=0.15)),
    ("eccentricity_0.1_vs_0.2", dict(eccentricity_1=0.1, eccentricity_2=0.2)),
    ("inclined_eccentric_5deg", dict(
        eccentricity_1=0.05, eccentricity_2=0.1,
        inclination_1_deg=53, inclination_2_deg=58,
    )),
    ("inclined_eccentric_20deg", dict(
        eccentricity_1=0.05, eccentricity_2=0.1,
        inclination_1_deg=53, inclination_2_deg=73,
    )),
    ("near_miss_coplanar_2e-5", dict(phase_bias_rad=2e-5)),
    ("near_miss_coplanar_1e-4", dict(phase_bias_rad=1e-4)),
    ("near_miss_inclined_5deg", dict(
        inclination_1_deg=53, inclination_2_deg=58, phase_bias_rad=2e-5,
    )),
    ("near_miss_eccentric_e0.1", dict(
        eccentricity_1=0.1, eccentricity_2=0.1, phase_bias_rad=2e-5,
    )),
)


def run_case(name: str, elements: dict, repeats: int) -> dict:
    first, second = make_pair(**elements)
    # The independent reference search covers one complete period around the
    # designed encounter epoch. The conservative detector still uses 7 days.
    reference_start = TARGET_TIME - first.period_s / 2.0
    reference_end = TARGET_TIME + first.period_s / 2.0
    reference = find_closest_approach(
        first, second, DEPLOYED_BODY, DEPLOYED_BODY,
        reference_start, reference_end,
        max_step_s=2.0, time_tolerance_s=1e-4,
    )

    pr10, output_10 = run_policy(
        first, second, pr10_bound, pr10_bound, repeats
    )
    pr11, output_11 = run_policy(
        first, second, pr11_bound, pr11_bound, repeats
    )
    hybrid, output_hybrid = run_policy(
        first, second, pr11_bound, pr10_bound, repeats
    )
    outputs_identical = output_10 == output_11 == output_hybrid

    for result in (pr10, pr11, hybrid):
        result.pop("_output", None)

    return {
        "case": name,
        "orbital_elements": elements,
        "reference_closest_approach": {
            "time_s": reference.time_s,
            "separation_m": reference.separation_m,
            "relative_speed_m_s": reference.relative_speed_m_s,
            "geometric_contact": reference.is_collision,
        },
        "PR10_both_phases": pr10,
        "PR11_both_phases": pr11,
        "PR11_coarse_PR10_refinement": hybrid,
        "candidate_and_refinement_outputs_identical": outputs_identical,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least one")

    results = [
        run_case(name, elements, args.repeats)
        for name, elements in CASES
    ]
    print(json.dumps({
        "configuration": {
            "nominal_periapsis_altitude_m": 700_000.0,
            "earth_mu_m3_s2": MU,
            "collision_area_m2_per_satellite": 5_000.0,
            "pair_contact_distance_m": 2.0 * DEPLOYED_BODY.radius_m,
            "target_periapsis_time_s": TARGET_TIME,
            "screening_horizon_s": HORIZON,
            "screening_tolerance_s": SCREEN_TOL,
            "refinement_tolerance_s": REFINE_TOL,
            "numerical_margin_m": MARGIN,
            "max_intervals_per_phase": MAX_INTERVALS,
            "timing_repetitions": args.repeats,
        },
        "cases": results,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
