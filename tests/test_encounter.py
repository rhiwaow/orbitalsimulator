import math
import unittest

from orbitalsimulator.collision import CollisionBody
from orbitalsimulator.encounter import find_closest_approach
from orbitalsimulator.orbit import KeplerOrbit

MU_EARTH = 3.986004418e14
ALTITUDE_RADIUS_M = 7_000_000.0


def orbit(**overrides):
    values = dict(
        semi_major_axis_m=ALTITUDE_RADIUS_M,
        eccentricity=0.0,
        inclination_rad=0.0,
        raan_rad=0.0,
        argument_of_periapsis_rad=0.0,
        mean_anomaly_at_epoch_rad=0.0,
        mu_m3_s2=MU_EARTH,
    )
    values.update(overrides)
    return KeplerOrbit(**values)


class EncounterDetectorTests(unittest.TestCase):
    def setUp(self):
        self.body = CollisionBody(1.0)

    def test_perpendicular_circular_orbits_cross_between_samples(self):
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )

        result = find_closest_approach(
            first, second, self.body, self.body,
            start_s=0.0, end_s=300.0, max_step_s=20.0,
        )

        self.assertAlmostEqual(result.time_s, encounter_time, delta=1e-4)
        self.assertLess(result.separation_m, 0.01)
        self.assertTrue(result.is_collision)
        expected_relative_speed = math.sqrt(2.0) * math.sqrt(
            MU_EARTH / ALTITUDE_RADIUS_M
        )
        self.assertAlmostEqual(
            result.relative_speed_m_s, expected_relative_speed, places=6
        )

    def test_close_pass_outside_contact_distance_is_not_collision(self):
        first = orbit()
        # Same circular orbit, but a small fixed angular separation. The
        # minimum separation is constant and remains outside the 2 m limit.
        second = orbit(mean_anomaly_at_epoch_rad=1e-5)
        result = find_closest_approach(
            first, second, self.body, self.body,
            start_s=0.0, end_s=100.0, max_step_s=10.0,
        )
        self.assertGreater(result.separation_m, 2.0)
        self.assertFalse(result.is_collision)

    def test_different_semi_major_axes_produce_relative_motion(self):
        first = orbit()
        second = orbit(semi_major_axis_m=ALTITUDE_RADIUS_M + 500.0)
        result = find_closest_approach(
            first, second, self.body, self.body,
            start_s=0.0, end_s=1000.0, max_step_s=20.0,
        )
        self.assertGreater(result.relative_speed_m_s, 0.0)
        self.assertFalse(result.is_collision)

    def test_endpoint_is_considered(self):
        first = orbit()
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=math.pi / 2.0,
        )
        result = find_closest_approach(
            first, second, self.body, self.body,
            start_s=0.0, end_s=0.0, max_step_s=1.0,
        )
        self.assertAlmostEqual(result.time_s, 0.0)
        self.assertGreater(result.separation_m, 0.0)

    def test_invalid_interval_and_step_are_rejected(self):
        first = orbit()
        for start, end, step in (
            (2.0, 1.0, 1.0),
            (0.0, 1.0, 0.0),
            (0.0, math.inf, 1.0),
        ):
            with self.subTest(start=start, end=end, step=step):
                with self.assertRaises(ValueError):
                    find_closest_approach(
                        first, first, self.body, self.body, start, end, step
                    )


if __name__ == "__main__":
    unittest.main()
