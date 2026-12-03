import unittest

from orbitalsimulator.collision import CollisionBody
from orbitalsimulator.constellation import FailureScenario, FailedSatellite
from orbitalsimulator.interaction import PlaneInteractionGraph
from orbitalsimulator.orbit import KeplerOrbit
from orbitalsimulator.pairs import count_candidate_satellite_pairs, iter_candidate_satellite_pairs
from orbitalsimulator.simulation import SimulationConfig, run_scenario_screening


def satellite(sid, plane_id, phase):
    orbit = KeplerOrbit(7_000_000.0, 0.0, 0.0, 0.0, 0.0, phase, 3.986004418e14)
    return FailedSatellite(sid, plane_id, sid, None, orbit)


class CandidatePairTests(unittest.TestCase):
    def test_self_edges_and_cross_edges_enumerate_each_pair_once(self):
        scenario = FailureScenario("test", 1, (
            satellite(0, 0, 0.0), satellite(1, 0, 0.1), satellite(2, 1, 0.2),
        ), ())
        graph = PlaneInteractionGraph(2, ((0, 0), (1, 1), (0, 1)), 80.0, 1, 0)
        pairs = list(iter_candidate_satellite_pairs(scenario, graph))
        ids = {tuple(sorted((a.satellite_id, b.satellite_id))) for a, b in pairs}
        self.assertEqual(ids, {(0, 1), (0, 2), (1, 2)})
        self.assertEqual(count_candidate_satellite_pairs(scenario, graph), 3)
        self.assertEqual(count_candidate_satellite_pairs(scenario, graph, same_plane=True), 1)
        self.assertEqual(count_candidate_satellite_pairs(scenario, graph, same_plane=False), 2)
        self.assertEqual(len(list(iter_candidate_satellite_pairs(scenario, graph, same_plane=True))), 1)
        self.assertEqual(len(list(iter_candidate_satellite_pairs(scenario, graph, same_plane=False))), 2)


class SimulationPrototypeTests(unittest.TestCase):
    def test_simulation_config_rejects_invalid_tolerances(self):
        with self.assertRaises(ValueError):
            SimulationConfig(screening_tolerance_s=0.0)
        with self.assertRaises(ValueError):
            SimulationConfig(screening_tolerance_s=1.0, refinement_tolerance_s=2.0)
        with self.assertRaises(ValueError):
            SimulationConfig(max_intervals_per_pair=0)

    def test_temporal_screening_runs_over_graph_filtered_pairs(self):
        mu = 3.986004418e14
        a = KeplerOrbit(7_000_000.0, 0.0, 0.0, 0.0, 0.0, 0.0, mu)
        b = KeplerOrbit(7_000_000.0, 0.0, 0.0, 0.0, 0.0, 3.14159, mu)
        scenario = FailureScenario("test", 1, (
            FailedSatellite(0, 0, 0, None, a),
            FailedSatellite(1, 1, 0, None, b),
        ), ())
        graph = PlaneInteractionGraph(2, ((0, 0), (1, 1), (0, 1)), 80.0, 1, 0)
        metrics = run_scenario_screening(
            scenario, graph, CollisionBody(40.0),
            SimulationConfig(horizon_s=100.0, screening_tolerance_s=1.0,
                             max_intervals_per_pair=1000, refine_candidates=False),
        )
        self.assertTrue(metrics.completed)
        self.assertEqual(metrics.processed_pairs, 1)
        self.assertEqual(metrics.proven_clear_pairs, 1)
        self.assertEqual(metrics.coarse_candidate_pairs, 0)
        self.assertGreater(metrics.state_propagation_calls, 0)


if __name__ == "__main__":
    unittest.main()
