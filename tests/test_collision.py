import math
import unittest

from orbitalsimulator.collision import (
    CollisionBody,
    DEPLOYED_BODY,
    DEPLOYED_PAIR_DISTANCE_M,
    STOWED_BODY,
    STOWED_PAIR_DISTANCE_M,
    collision_distance,
    is_collision,
)


class CollisionGeometryTests(unittest.TestCase):
    def test_area_is_converted_to_individual_radius(self):
        self.assertAlmostEqual(STOWED_BODY.radius_m, math.sqrt(80.0 / math.pi))
        self.assertAlmostEqual(DEPLOYED_BODY.radius_m, math.sqrt(5000.0 / math.pi))

    def test_equal_satellites_use_sum_of_radii(self):
        self.assertAlmostEqual(STOWED_PAIR_DISTANCE_M, 2 * math.sqrt(80.0 / math.pi))
        self.assertAlmostEqual(DEPLOYED_PAIR_DISTANCE_M, 2 * math.sqrt(5000.0 / math.pi))

    def test_50m_is_collision_for_deployed_but_not_stowed(self):
        self.assertTrue(is_collision(50.0, DEPLOYED_BODY, DEPLOYED_BODY))
        self.assertFalse(is_collision(50.0, STOWED_BODY, STOWED_BODY))

    def test_contact_boundary_counts_as_contact(self):
        threshold = collision_distance(DEPLOYED_BODY, DEPLOYED_BODY)
        self.assertTrue(is_collision(threshold, DEPLOYED_BODY, DEPLOYED_BODY))
        self.assertFalse(is_collision(math.nextafter(threshold, math.inf), DEPLOYED_BODY, DEPLOYED_BODY))

    def test_unequal_bodies_use_sum_of_distinct_radii(self):
        small = CollisionBody(2.0)
        large = CollisionBody(7.0)
        self.assertEqual(collision_distance(small, large), 9.0)
        self.assertTrue(is_collision(8.99, small, large))
        self.assertFalse(is_collision(9.01, small, large))

    def test_invalid_values_are_rejected(self):
        for value in (-1.0, math.inf, math.nan):
            with self.subTest(value=value), self.assertRaises(ValueError):
                CollisionBody(value)
            with self.subTest(area=value), self.assertRaises(ValueError):
                CollisionBody.from_projected_area(value)
            with self.subTest(separation=value), self.assertRaises(ValueError):
                is_collision(value, STOWED_BODY, STOWED_BODY)


if __name__ == "__main__":
    unittest.main()
