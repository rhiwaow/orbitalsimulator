"""Command-line full-constellation simulation runner.

Example:
    PYTHONPATH=src python -m orbitalsimulator.benchmark --sample-pairs 0 --progress
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from .collision import CollisionBody
from .constellation import (
    ConstellationConfig, batch_failure_scenario, build_constellation,
    random_failure_scenario, total_satellites,
)
from .interaction import build_plane_interaction_graph
from .pairs import count_candidate_satellite_pairs
from .simulation import (
    SimulationConfig, SimulationProgress, run_scenario_sample,
    run_scenario_screening,
)


def _source_revision() -> dict:
    """Identify the source checkout when the runner is executed from Git."""
    root = Path(__file__).resolve().parents[2]
    try:
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=root, check=True,
            capture_output=True, text=True,
        ).stdout.strip()
        dirty = bool(subprocess.run(
            ["git", "status", "--porcelain"], cwd=root, check=True,
            capture_output=True, text=True,
        ).stdout.strip())
        return {"commit": revision, "working_tree_dirty": dirty}
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "working_tree_dirty": None}


def _scenario_summary(scenario) -> dict:
    populated_planes = len({sat.plane_id for sat in scenario.failures})
    within_batch_pairs = sum(
        len(batch.failed_slots)*(len(batch.failed_slots)-1)//2
        for batch in scenario.batches
    )
    return {
        "name": scenario.name,
        "seed": scenario.seed,
        "failures": scenario.failed_count,
        "deployment_batches": len(scenario.batches),
        "populated_planes": populated_planes,
        "within_batch_failure_pairs": within_batch_pairs,
    }


def _progress_report(label: str):
    def report(progress: SimulationProgress) -> None:
        total = progress.total_pairs
        percent = 100.0 * progress.processed_pairs / total if total else 100.0
        print(
            f"\r{label}: {progress.processed_pairs:,}/{total:,} pairs "
            f"({percent:5.1f}%) | {progress.pairs_per_second:,.1f} pairs/s | "
            f"{progress.elapsed_seconds:,.1f}s | "
            f"clear {progress.proven_clear_pairs:,} | "
            f"candidates {progress.coarse_candidate_pairs:,} | "
            f"unresolved {progress.unresolved_pairs:,} | "
            f"state calls {progress.state_propagation_calls:,} | "
            f"cache hits {progress.state_cache_hits:,} | "
            f"misses {progress.state_cache_misses:,}",
            file=sys.stderr, end="", flush=True,
        )
        if progress.processed_pairs == total:
            print(file=sys.stderr, flush=True)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--failure-count", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=42,
                        help="constellation and failure-scenario seed")
    parser.add_argument("--workers", type=int, default=1,
                        help="number of worker processes (default: 1)")
    parser.add_argument("--worker-batch-size", type=int, default=8,
                        help="pairs submitted per worker task (default: 8)")
    cache_group = parser.add_mutually_exclusive_group()
    cache_group.add_argument("--cache-state-at", action="store_true",
                             help="use one independent exact state_at cache per worker")
    cache_group.add_argument("--shared-cache-state-at", action="store_true",
                             help="use one exact state_at cache shared by all worker processes")
    cache_group.add_argument("--thread-cache-state-at", action="store_true",
                             help="use worker threads with one exact state_at cache shared in-process")
    parser.add_argument("--sample-pairs", type=int, default=1000,
                        help="uniform reservoir sample size; 0 means all pairs")
    parser.add_argument("--geometry", choices=("deployed", "stowed", "both"), default="deployed")
    parser.add_argument("--start-days", type=float, default=0.0,
                        help="start of the checked interval, measured from the orbital epoch")
    parser.add_argument("--horizon-days", type=float, default=7.0,
                        help="duration of the checked interval")
    parser.add_argument("--screening-tolerance-s", type=float, default=10.0)
    parser.add_argument("--refinement-tolerance-s", type=float, default=0.625)
    parser.add_argument("--max-intervals", type=int, default=200000)
    parser.add_argument("--time-budget-s", type=float, default=None,
                        help="soft limit checked between pairs; one pair may overrun it")
    parser.add_argument("--no-refine", action="store_true")
    parser.add_argument("--progress", action="store_true",
                        help="show periodic progress on stderr (full runs only)")
    parser.add_argument("--progress-interval-pairs", type=int, default=1000)
    parser.add_argument("--progress-interval-seconds", type=float, default=5.0)
    parser.add_argument("--output", type=Path, default=None,
                        help="also write the JSON report to this path")
    args = parser.parse_args()

    if args.workers < 1 or args.worker_batch_size < 1:
        parser.error("--workers and --worker-batch-size must be positive")
    if args.sample_pairs < 0:
        parser.error("--sample-pairs must be non-negative")
    if not math.isfinite(args.start_days) or not math.isfinite(args.horizon_days):
        parser.error("--start-days and --horizon-days must be finite")
    if args.start_days < 0.0 or args.horizon_days < 0.0:
        parser.error("--start-days and --horizon-days must be non-negative")
    if args.progress_interval_pairs < 1:
        parser.error("--progress-interval-pairs must be positive")
    if not math.isfinite(args.progress_interval_seconds) or args.progress_interval_seconds <= 0.0:
        parser.error("--progress-interval-seconds must be finite and positive")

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
        start_s=args.start_days*86400.0,
        workers=args.workers,
        worker_batch_size=args.worker_batch_size,
        cache_state_at=args.cache_state_at,
        shared_cache_state_at=args.shared_cache_state_at,
        thread_cache_state_at=args.thread_cache_state_at,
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
                callback = (
                    _progress_report(f"{geometry_name}/{scenario.name}")
                    if args.progress else None
                )
                metrics = run_scenario_screening(
                    scenario, graph, body, simulation_config,
                    callback, args.progress_interval_pairs,
                    args.progress_interval_seconds,
                )
                if args.progress and not metrics.completed:
                    print(file=sys.stderr)
                screening = {"all": asdict(metrics)}
            else:
                if args.progress:
                    print(
                        "Progress display is available for exhaustive runs; "
                        "sampled runs report their results at completion.",
                        file=sys.stderr,
                    )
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
        "run": {
            "schema_version": 1,
            "constellation_seed": args.seed,
            "failure_scenario_seeds": {
                "random": random_scenario.seed,
                "batch": batch_scenario.seed,
                "batch_placement_seed": args.seed + 1,
                "batch_orbit_seed": args.seed + 2,
            },
            "failure_count": args.failure_count,
            "geometry": args.geometry,
            "simulation_config": asdict(simulation_config),
            "sample_pairs": args.sample_pairs,
            "sample_seeds": {
                f"{scenario}_{category}": args.seed + scenario_offset + category_offset
                for scenario, scenario_offset in (("random", 0), ("batch", 1000))
                for category, category_offset in (("same_plane", 1), ("cross_plane", 2))
            },
            "source": _source_revision(),
            "sampled_run": args.sample_pairs != 0,
        },
        "model": {
            "plane_count": len(planes),
            "satellite_count": total_satellites(planes),
            "failure_count": args.failure_count,
            "seed": args.seed,
            "shells": [asdict(shell) for shell in model_config.shells],
            "earth_radius_m": model_config.earth_radius_m,
            "gravitational_parameter_m3_s2": model_config.gravitational_parameter_m3_s2,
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
    rendered = json.dumps(output, indent=2, sort_keys=True)
    if args.output is not None:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
