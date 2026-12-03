import math
import unittest

from orbitalsimulator.constellation import ConstellationConfig, OrbitalPlane
from orbitalsimulator.interaction import (
    PlaneEnvelope, _cross, _dot, _norm, build_plane_interaction_graph,
)


def plane(plane_id, inclination=0.5, raan=0.2, a=7_000_000.0, e=0.0, omega=0.0):
    return OrbitalPlane(plane_id, "T", 0, plane_id, a, a, inclination, raan,
                        e, omega, 0.0, 20, plane_id*20)


def basis_without_omega(inclination, raan):
    ci, si, co, so = math.cos(inclination), math.sin(inclination), math.cos(raan), math.sin(raan)
    return (co, so, 0.0), (-so*ci, co*ci, si), (si*so, -si*co, ci)


class InteractionGraphTests(unittest.TestCase):
    def test_node_radial_interval_contains_parameter_variations(self):
        p = plane(0, e=0.01, omega=0.4)
        config = ConstellationConfig(
            semi_major_axis_deviation_m=100.0,
            eccentricity_deviation=0.002,
            argument_of_periapsis_deviation_rad=0.05,
        )
        envelope = PlaneEnvelope.from_plane(p, config)
        f0 = 1.1
        direction = tuple(math.cos(f0)*x+math.sin(f0)*y
                          for x, y in zip(envelope.periapsis_axis, envelope.transverse_axis))
        lower, upper = envelope.radial_interval_near_node(direction, 0.03)
        for ai in range(5):
            a = envelope.a_min_m+(envelope.a_max_m-envelope.a_min_m)*ai/4
            for ei in range(5):
                e = envelope.e_min+(envelope.e_max-envelope.e_min)*ei/4
                for fi in range(11):
                    f = f0-0.08+0.16*fi/10
                    radius = a*(1-e*e)/(1+e*math.cos(f))
                    self.assertLessEqual(lower, radius)
                    self.assertGreaterEqual(upper, radius)

    def test_self_edges_are_present_and_disjoint_planes_are_removed(self):
        planes = (plane(0, a=7_000_000.0), plane(1, a=8_000_000.0))
        graph = build_plane_interaction_graph(
            planes, 80.0, ConstellationConfig(semi_major_axis_deviation_m=0.0)
        )
        self.assertEqual(graph.edges, ((0, 0), (1, 1)))
        self.assertEqual(graph.retained_cross_plane_pairs, 0)
        self.assertEqual(graph.total_possible_cross_plane_pairs, 1)
        self.assertEqual(graph.elimination_fraction, 1.0)

    def test_crossing_circular_planes_are_retained(self):
        planes = (plane(0, inclination=0.3, raan=0.1),
                  plane(1, inclination=1.1, raan=2.0))
        graph = build_plane_interaction_graph(
            planes, 80.0, ConstellationConfig(semi_major_axis_deviation_m=0.0)
        )
        self.assertIn((0, 1), graph.edges)

    def test_coplanar_planes_use_full_envelope_fallback(self):
        planes = (plane(0, inclination=0.4, raan=0.7),
                  plane(1, inclination=0.4, raan=0.7))
        graph = build_plane_interaction_graph(
            planes, 80.0, ConstellationConfig(semi_major_axis_deviation_m=0.0)
        )
        self.assertEqual(graph.fallback_pair_count, 1)
        self.assertIn((0, 1), graph.edges)

    def test_orientation_uncertainty_uses_conservative_fallback(self):
        planes = (plane(0), plane(1, inclination=1.0, raan=1.5))
        config = ConstellationConfig(inclination_deviation_rad=1e-4,
                                     raan_deviation_rad=1e-4,
                                     semi_major_axis_deviation_m=0.0)
        graph = build_plane_interaction_graph(planes, 80.0, config)
        self.assertEqual(graph.fallback_pair_count, 1)

    def test_node_filter_rejects_periapsis_to_apoapsis_mismatch(self):
        i1, o1, i2, o2 = 0.3, 0.1, 1.1, 2.0
        p1, q1, n1 = basis_without_omega(i1, o1)
        p2, q2, n2 = basis_without_omega(i2, o2)
        cross = _cross(n1, n2)
        direction = tuple(x/_norm(cross) for x in cross)
        u1 = math.atan2(_dot(direction, q1), _dot(direction, p1))
        u2 = math.atan2(_dot(direction, q2), _dot(direction, p2))
        first = plane(0, inclination=i1, raan=o1, e=0.01, omega=u1)
        second = plane(1, inclination=i2, raan=o2, e=0.01, omega=u2-math.pi)
        graph = build_plane_interaction_graph(
            (first, second), 80.0,
            ConstellationConfig(semi_major_axis_deviation_m=0.0),
        )
        self.assertNotIn((0, 1), graph.edges)


if __name__ == "__main__":
    unittest.main()
