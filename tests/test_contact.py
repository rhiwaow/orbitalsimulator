import math
import unittest

from orbitalsimulator.collision import CollisionBody
from orbitalsimulator.contact import find_first_contact
from orbitalsimulator.orbit import KeplerOrbit

MU_EARTH = 3.986004418e14
RADIUS_M = 7_000_000.0


def orbit(**overrides):
    values = dict(
        semi_major_axis_m=RADIUS_M,
        eccentricity=0.0,
        inclination_rad=0.0,
        raan_rad=0.0,
        argument_of_periapsis_rad=0.0,
        mean_anomaly_at_epoch_rad=0.0,
        mu_m3_s2=MU_EARTH,
    )
    values.update(overrides)
    return KeplerOrbit(**values)


class FirstContactTests(unittest.TestCase):
    def setUp(self):
        self.body = CollisionBody(1.0)

    def test_far_separated_orbits_prove_no_contact(self):
        result = find_first_contact(
            orbit(),
            orbit(mean_anomaly_at_epoch_rad=math.pi),
            self.body,
            self.body,
            0.0,
            100.0,
            time_tolerance_s=1e-3,
        )
        self.assertTrue(result.proven_no_contact)
        self.assertIsNone(result.first_observed_contact_bracket_s)
        self.assertIsNone(result.earliest_unresolved_interval)

    def test_contact_already_present_at_start_is_immediate(self):
        first = orbit()
        result = find_first_contact(
            first, first, self.body, self.body, 0.0, 10.0,
            time_tolerance_s=1e-3,
        )
        self.assertEqual(result.first_observed_contact_bracket_s, (0.0, 0.0))
        self.assertIsNone(result.earliest_unresolved_interval)

    def test_crossing_between_coarse_samples_gets_contact_bracket(self):
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )
        result = find_first_contact(
            first, second, self.body, self.body, 0.0, 300.0,
            time_tolerance_s=1e-3,
        )
        self.assertIsNotNone(result.first_observed_contact_bracket_s)
        lower, upper = result.first_observed_contact_bracket_s
        self.assertFalse(result.proven_no_contact)
        self.assertEqual(
            result.earliest_unresolved_interval,
            result.unresolved_intervals[0] if result.unresolved_intervals else None,
        )
        self.assertTrue(all(
            interval.end_s <= lower
            for interval in result.unresolved_intervals
        ))
        expected_entry = encounter_time - math.asin(
            math.sqrt(2.0) / RADIUS_M
        ) / reference.mean_motion_rad_s
        expected_exit = encounter_time + math.asin(
            math.sqrt(2.0) / RADIUS_M
        ) / reference.mean_motion_rad_s
        self.assertLessEqual(upper - lower, 1e-3)
        self.assertLessEqual(lower, expected_exit)
        self.assertLessEqual(expected_entry, upper)
        self.assertTrue(any(
            candidate.start_s <= expected_entry <= candidate.end_s
            for candidate in result.candidate_intervals
        ))
        # An earlier unresolved leaf may still contain an unsampled contact.
        if result.earliest_unresolved_interval is not None:
            self.assertLessEqual(
                result.earliest_unresolved_interval.start_s, lower
            )

    def test_constant_near_miss_proves_no_contact(self):
        result = find_first_contact(
            orbit(),
            orbit(mean_anomaly_at_epoch_rad=1e-5),
            self.body,
            self.body,
            0.0,
            100.0,
            time_tolerance_s=1e-3,
        )
        self.assertTrue(result.proven_no_contact)
        self.assertEqual(result.unresolved_intervals, ())

    def test_invalid_interval_is_rejected(self):
        first = orbit()
        with self.assertRaises(ValueError):
            find_first_contact(
                first, first, self.body, self.body, 2.0, 1.0
            )


if __name__ == "__main__":
    unittest.main()
