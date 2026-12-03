import threading
import unittest
from unittest.mock import patch

from orbitalsimulator.collision import CollisionBody
from orbitalsimulator.constellation import FailedSatellite, FailureScenario
from orbitalsimulator.interaction import PlaneInteractionGraph
from orbitalsimulator.orbit import KeplerOrbit
from orbitalsimulator.conservative import find_collision_candidate_intervals
from orbitalsimulator.simulation import (
    SimulationConfig,
    SimulationProgress,
    run_scenario_screening,
    _evaluate_pair_batch,
    _initialise_pair_worker,
    _run_pair_stream,
)


class SimulationRunnerTests(unittest.TestCase):
    def _scenario_and_graph(self):
        mu = 3.986004418e14
        first_orbit = KeplerOrbit(7_000_000.0, 0.0, 0.0, 0.0, 0.0, 0.0, mu)
        second_orbit = KeplerOrbit(7_000_000.0, 0.0, 0.0, 0.0, 0.0, 3.141592653589793, mu)
        failures = (
            FailedSatellite(0, 0, 0, None, first_orbit),
            FailedSatellite(1, 0, 1, None, second_orbit),
        )
        scenario = FailureScenario("test", 42, failures, ())
        body = CollisionBody.from_projected_area(1.0)
        graph = PlaneInteractionGraph(1, ((0, 0),), 2.0 * body.radius_m, 0, 0)
        return scenario, graph, body

    def test_config_exposes_explicit_closed_interval(self):
        config = SimulationConfig(start_s=86_400.0, horizon_s=86_400.0)
        self.assertEqual(config.start_s, 86_400.0)
        self.assertEqual(config.end_s, 172_800.0)

    def test_screening_uses_configured_interval_and_reports_progress(self):
        scenario, graph, body = self._scenario_and_graph()
        config = SimulationConfig(
            start_s=86_400.0,
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
        )
        updates = []

        with patch(
            "orbitalsimulator.simulation.find_collision_candidate_intervals",
            wraps=find_collision_candidate_intervals,
        ) as detector:
            metrics = run_scenario_screening(
                scenario, graph, body, config,
                progress_callback=updates.append,
                progress_interval_pairs=1,
            )

        self.assertEqual(detector.call_args.args[4:6], (86_400.0, 86_410.0))
        self.assertEqual(metrics.start_s, 86_400.0)
        self.assertEqual(metrics.end_s, 86_410.0)
        self.assertEqual(metrics.processed_pairs, 1)
        self.assertTrue(metrics.completed)
        self.assertEqual(len(updates), 1)
        self.assertIsInstance(updates[0], SimulationProgress)
        self.assertEqual(updates[0].processed_pairs, 1)
        self.assertEqual(updates[0].total_pairs, 1)

    def test_exact_state_cache_counts_hits_and_misses(self):
        scenario, graph, body = self._scenario_and_graph()

        def repeated_state_queries(first, second, *args, **kwargs):
            first.state_at(123.0)
            first.state_at(123.0)
            second.state_at(456.0)
            second.state_at(456.0)
            return []

        with patch(
            "orbitalsimulator.simulation.find_collision_candidate_intervals",
            side_effect=repeated_state_queries,
        ):
            metrics = run_scenario_screening(
                scenario, graph, body,
                SimulationConfig(
                    horizon_s=10.0,
                    screening_tolerance_s=1.0,
                    refinement_tolerance_s=0.5,
                    cache_state_at=True,
                ),
            )

        self.assertEqual(metrics.state_propagation_calls, 4)
        self.assertEqual(metrics.state_cache_hits, 2)
        self.assertEqual(metrics.state_cache_misses, 2)

    def test_worker_cache_persists_across_pair_batches(self):
        scenario, graph, body = self._scenario_and_graph()
        config = SimulationConfig(
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
            workers=2,
            cache_state_at=True,
        )

        def repeated_state_queries(first, second, *args, **kwargs):
            first.state_at(123.0)
            first.state_at(123.0)
            second.state_at(456.0)
            second.state_at(456.0)
            return []

        _initialise_pair_worker(body, config)
        try:
            with patch(
                "orbitalsimulator.simulation.find_collision_candidate_intervals",
                side_effect=repeated_state_queries,
            ):
                first_batch = _evaluate_pair_batch(((scenario.failures[0], scenario.failures[1]),))
                second_batch = _evaluate_pair_batch(((scenario.failures[0], scenario.failures[1]),))
        finally:
            _initialise_pair_worker(body, SimulationConfig())

        self.assertEqual(first_batch["state_cache_misses"], 2)
        self.assertEqual(first_batch["state_cache_hits"], 2)
        self.assertEqual(second_batch["state_cache_misses"], 0)
        self.assertEqual(second_batch["state_cache_hits"], 4)

    def test_shared_worker_cache_reuses_values_across_batches(self):
        scenario, graph, body = self._scenario_and_graph()
        config = SimulationConfig(
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
            workers=2,
            shared_cache_state_at=True,
        )
        from multiprocessing import Manager

        def repeated_state_queries(first, second, *args, **kwargs):
            first.state_at(123.0)
            first.state_at(123.0)
            second.state_at(456.0)
            second.state_at(456.0)
            return []

        with Manager() as manager:
            shared_cache = manager.dict()
            shared_lock = manager.Lock()
            _initialise_pair_worker(body, config, shared_cache, shared_lock)
            try:
                with patch(
                    "orbitalsimulator.simulation.find_collision_candidate_intervals",
                    side_effect=repeated_state_queries,
                ):
                    first_batch = _evaluate_pair_batch(((scenario.failures[0], scenario.failures[1]),))
                    second_batch = _evaluate_pair_batch(((scenario.failures[0], scenario.failures[1]),))
            finally:
                _initialise_pair_worker(body, SimulationConfig())

        self.assertEqual(first_batch["state_cache_misses"], 2)
        self.assertEqual(first_batch["state_cache_hits"], 2)
        self.assertEqual(second_batch["state_cache_misses"], 0)
        self.assertEqual(second_batch["state_cache_hits"], 4)

    def test_shared_cache_is_used_by_parallel_pair_stream(self):
        scenario, graph, body = self._scenario_and_graph()
        config = SimulationConfig(
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
            workers=2,
            worker_batch_size=1,
            shared_cache_state_at=True,
        )

        def repeated_state_queries(first, second, *args, **kwargs):
            first.state_at(123.0)
            first.state_at(123.0)
            second.state_at(456.0)
            second.state_at(456.0)
            return []

        with patch(
            "orbitalsimulator.simulation.find_collision_candidate_intervals",
            side_effect=repeated_state_queries,
        ):
            metrics = _run_pair_stream(
                scenario, graph, body, config,
                ((scenario.failures[0], scenario.failures[1]),) * 2,
                2, False, "all",
            )

        self.assertEqual(metrics.state_propagation_calls, 8)
        self.assertEqual(metrics.state_cache_misses, 2)
        self.assertEqual(metrics.state_cache_hits, 6)

    def test_thread_cache_is_shared_across_batches(self):
        scenario, graph, body = self._scenario_and_graph()
        config = SimulationConfig(
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
            workers=2,
            worker_batch_size=1,
            thread_cache_state_at=True,
        )

        barrier = threading.Barrier(2)

        def repeated_state_queries(first, second, *args, **kwargs):
            barrier.wait(timeout=5.0)
            first.state_at(123.0)
            first.state_at(123.0)
            second.state_at(456.0)
            second.state_at(456.0)
            return []

        with patch(
            "orbitalsimulator.simulation.find_collision_candidate_intervals",
            side_effect=repeated_state_queries,
        ):
            metrics = _run_pair_stream(
                scenario, graph, body, config,
                ((scenario.failures[0], scenario.failures[1]),) * 2,
                2, False, "all",
            )

        self.assertEqual(metrics.processed_pairs, 2)
        self.assertEqual(metrics.state_propagation_calls, 8)
        self.assertEqual(metrics.state_cache_misses, 2)
        self.assertEqual(metrics.state_cache_hits, 6)
        self.assertEqual(
            metrics.state_cache_hits + metrics.state_cache_misses,
            metrics.state_propagation_calls,
        )

    def test_cache_modes_are_mutually_exclusive(self):
        with self.assertRaises(ValueError):
            SimulationConfig(cache_state_at=True, shared_cache_state_at=True)
        with self.assertRaises(ValueError):
            SimulationConfig(shared_cache_state_at=True, thread_cache_state_at=True)
        with self.assertRaises(ValueError):
            SimulationConfig(cache_state_at=True, thread_cache_state_at=True)
        with self.assertRaises(ValueError):
            SimulationConfig(workers=1, shared_cache_state_at=True)
        with self.assertRaises(ValueError):
            SimulationConfig(workers=1, thread_cache_state_at=True)

    def test_state_cache_can_be_enabled_with_multiple_processes(self):
        config = SimulationConfig(workers=2, cache_state_at=True)
        self.assertTrue(config.cache_state_at)

    def test_parallel_screening_matches_serial_metrics(self):
        scenario, graph, body = self._scenario_and_graph()
        base = SimulationConfig(
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
        )
        serial = run_scenario_screening(scenario, graph, body, base)
        parallel_config = SimulationConfig(
            horizon_s=10.0,
            screening_tolerance_s=1.0,
            refinement_tolerance_s=0.5,
            workers=2,
            worker_batch_size=1,
        )
        parallel = run_scenario_screening(scenario, graph, body, parallel_config)
        parallel_cached = run_scenario_screening(
            scenario, graph, body,
            SimulationConfig(
                horizon_s=10.0,
                screening_tolerance_s=1.0,
                refinement_tolerance_s=0.5,
                workers=2,
                worker_batch_size=1,
                cache_state_at=True,
            ),
        )
        for field in (
            "processed_pairs", "proven_clear_pairs", "coarse_candidate_pairs",
            "coarse_candidate_intervals", "refined_candidate_pairs",
            "refined_candidate_intervals", "sampled_contact_pairs",
            "unresolved_pairs", "interval_budget_exhaustions",
            "state_propagation_calls", "completed",
        ):
            self.assertEqual(getattr(parallel, field), getattr(serial, field), field)
            self.assertEqual(
                getattr(parallel_cached, field), getattr(serial, field), field
            )
        self.assertEqual(
            parallel_cached.state_cache_hits + parallel_cached.state_cache_misses,
            parallel_cached.state_propagation_calls,
        )
        self.assertGreater(parallel_cached.state_cache_misses, 0)
        self.assertGreaterEqual(parallel_cached.peak_worker_rss_mb, 0.0)

    def test_progress_interval_must_be_positive(self):
        scenario, graph, body = self._scenario_and_graph()
        with self.assertRaises(ValueError):
            run_scenario_screening(
                scenario, graph, body,
                progress_callback=lambda progress: None,
                progress_interval_pairs=0,
            )
        with self.assertRaises(ValueError):
            run_scenario_screening(
                scenario, graph, body,
                progress_callback=lambda progress: None,
                progress_interval_seconds=0.0,
            )


if __name__ == "__main__":
    unittest.main()
