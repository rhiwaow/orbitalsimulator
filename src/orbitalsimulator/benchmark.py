"""Command-line full-constellation prototype benchmark.

Example:
    PYTHONPATH=src python -m orbitalsimulator.benchmark --sample-pairs 1000

Use --sample-pairs 0 to screen every graph-filtered failed-satellite pair.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json
import time

from .collision import CollisionBody
from .constellation import (
    ConstellationConfig, batch_failure_scenario, build_constellation,
    random_failure_scenario, total_satellites,
)
from .interaction import build_plane_interaction_graph
from .pairs import count_candidate_satellite_pairs
from .simulation import SimulationConfig, run_scenario_sample, run_scenario_screening


def _scenario_summary(scenario) -> dict:
    populated_planes = len({sat.plane_id for sat in scenario.failures})
    within_batch_pairs = sum(
        len(batch.failed_slots)*(len(batch.failed_slots)-1)//2
        for batch in scenario.batches
    )
    return {
        "name": scenario.name,
        "failures": scenario.failed_count,
        "deployment_batches": len(scenario.batches),
        "populated_planes": populated_planes,
        "within_batch_failure_pairs": within_batch_pairs,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--failure-count", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--sample-pairs", type=int, default=1000,
                        help="uniform reservoir sample size; 0 means all pairs")
    parser.add_argument("--geometry", choices=("deployed", "stowed", "both"), default="deployed")
    parser.add_argument("--horizon-days", type=float, default=7.0)
    parser.add_argument("--screening-tolerance-s", type=float, default=10.0)
    parser.add_argument("--refinement-tolerance-s", type=float, default=0.625)
    parser.add_argument("--max-intervals", type=int, default=200000)
    parser.add_argument("--time-budget-s", type=float, default=None,
                        help="soft limit checked between pairs; one pair may overrun it")
    parser.add_argument("--no-refine", action="store_true")
    args = parser.parse_args()

    start = time.perf_counter()
    model_config = ConstellationConfig(seed=args.seed)
    planes = build_constellation(model_config)
    random_scenario = random_failure_scenario(planes, args.failure_count, args.seed, model_config)
    batch_scenario = batch_failure_scenario(planes, args.failure_count, args.seed, model_config)
    setup_seconds = time.perf_counter()-start

    bodies = {
        "deployed": CollisionBody.from_projected_area(5000.0),
        "stowed": CollisionBody.from_projected_area(80.0),
    }
    selected = bodies if args.geometry == "both" else {args.geometry: bodies[args.geometry]}
    simulation_config = SimulationConfig(
        horizon_s=args.horizon_days*86400.0,
        screening_tolerance_s=args.screening_tolerance_s,
        refinement_tolerance_s=args.refinement_tolerance_s,
        max_intervals_per_pair=args.max_intervals,
        time_budget_s=args.time_budget_s,
        refine_candidates=not args.no_refine,
    )

    graphs = {}
    scenarios = {}
    for geometry_name, body in selected.items():
        graph_start = time.perf_counter()
        graph = build_plane_interaction_graph(planes, 2.0*body.radius_m, model_config)
        graphs[geometry_name] = {
            "plane_count": graph.plane_count,
            "total_possible_cross_plane_pairs": graph.total_possible_cross_plane_pairs,
            "retained_cross_plane_pairs": graph.retained_cross_plane_pairs,
            "eliminated_cross_plane_pairs": graph.eliminated_cross_plane_pairs,
            "elimination_fraction": graph.elimination_fraction,
            "fallback_pair_count": graph.fallback_pair_count,
            "self_edges": graph.plane_count,
            "graph_build_seconds": time.perf_counter()-graph_start,
        }
        for scenario in (random_scenario, batch_scenario):
            theoretical_pairs = count_candidate_satellite_pairs(scenario, graph)
            same_plane_pairs = count_candidate_satellite_pairs(scenario, graph, True)
            cross_plane_pairs = count_candidate_satellite_pairs(scenario, graph, False)
            if args.sample_pairs == 0:
                metrics = run_scenario_screening(scenario, graph, body, simulation_config)
                screening = {"all": asdict(metrics)}
            else:
                seed_offset = 0 if scenario.name == "random" else 1000
                screening = {}
                for category, same_plane in (("same_plane", True), ("cross_plane", False)):
                    metrics = run_scenario_sample(
                        scenario, graph, body, args.sample_pairs,
                        args.seed + seed_offset + (1 if same_plane else 2),
                        simulation_config, same_plane,
                    )
                    screening[category] = asdict(metrics)
            scenarios[f"{geometry_name}_{scenario.name}"] = {
                "scenario": _scenario_summary(scenario),
                "candidate_satellite_pairs": theoretical_pairs,
                "same_plane_candidate_pairs": same_plane_pairs,
                "cross_plane_candidate_pairs": cross_plane_pairs,
                "screening": screening,
            }

    output = {
        "model": {
            "plane_count": len(planes),
            "satellite_count": total_satellites(planes),
            "failure_count": args.failure_count,
            "seed": args.seed,
            "eccentricity_range": [model_config.eccentricity_min, model_config.eccentricity_max],
            "semi_major_axis_deviation_m": model_config.semi_major_axis_deviation_m,
            "individual_eccentricity_deviation": model_config.eccentricity_deviation,
            "individual_omega_deviation_rad": model_config.argument_of_periapsis_deviation_rad,
            "individual_inclination_deviation_rad": model_config.inclination_deviation_rad,
            "individual_raan_deviation_rad": model_config.raan_deviation_rad,
            "satellite_population_is_implicit": True,
        },
        "setup_seconds": setup_seconds,
        "graphs": graphs,
        "scenarios": scenarios,
        "total_elapsed_seconds": time.perf_counter()-start,
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
