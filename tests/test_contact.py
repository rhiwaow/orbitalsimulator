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
        self.assertFalse(result.has_globally_earliest_contact_bracket)
        self.assertIsNone(result.first_observed_contact_bracket_s)
        self.assertIsNone(result.earliest_unresolved_interval)

    def test_contact_already_present_at_start_is_immediate(self):
        first = orbit()
        result = find_first_contact(
            first, first, self.body, self.body, 0.0, 10.0,
            time_tolerance_s=1e-3,
        )
        self.assertEqual(result.first_observed_contact_bracket_s, (0.0, 0.0))
        self.assertTrue(result.has_globally_earliest_contact_bracket)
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
        self.assertEqual(
            result.has_globally_earliest_contact_bracket,
            not result.unresolved_intervals,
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
        self.assertFalse(result.has_globally_earliest_contact_bracket)
        self.assertEqual(result.unresolved_intervals, ())

    def test_invalid_interval_is_rejected(self):
        first = orbit()
        with self.assertRaises(ValueError):
            find_first_contact(
                first, first, self.body, self.body, 2.0, 1.0
            )

    def test_earlier_tangency_remains_unresolved_before_later_contact(self):
        first = orbit(
            semi_major_axis_m=7_000_072.446512922,
            eccentricity=0.016260340054834545,
            inclination_rad=0.28483492056414017,
            mean_anomaly_at_epoch_rad=4.416868978674767,
        )
        second = orbit(
            semi_major_axis_m=7_000_104.180656956,
            eccentricity=0.018306983602107103,
            inclination_rad=0.34132107074606804,
            raan_rad=0.43166291390372175,
            argument_of_periapsis_rad=1.3507788847735416,
            mean_anomaly_at_epoch_rad=2.817929312470674,
        )
        tangent_separation_m = 1_407_632.957021973
        body = CollisionBody(tangent_separation_m / 2.0)

        result = find_first_contact(
            first,
            second,
            body,
            body,
            0.0,
            2_000.0,
            time_tolerance_s=10.0,
            refinement_time_tolerance_s=0.1,
            max_intervals=100_000,
        )

        self.assertIsNotNone(result.first_observed_contact_bracket_s)
        lower, upper = result.first_observed_contact_bracket_s
        self.assertGreater(lower, 1_300.0)
        self.assertLess(upper, 1_400.0)
        self.assertFalse(result.has_globally_earliest_contact_bracket)
        self.assertTrue(result.unresolved_intervals)
        self.assertTrue(any(
            interval.start_s <= 446.518156 <= interval.end_s
            for interval in result.unresolved_intervals
        ))
        self.assertTrue(all(
            interval.end_s <= lower
            for interval in result.unresolved_intervals
        ))
        self.assertIsNotNone(result.earliest_unresolved_interval)
        self.assertFalse(result.proven_no_contact)


    def test_contact_at_closed_search_endpoint_is_retained(self):
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )
        result = find_first_contact(
            first, second, self.body, self.body,
            0.0, encounter_time, time_tolerance_s=1e-3,
        )
        self.assertIsNotNone(result.first_observed_contact_bracket_s)
        lower, upper = result.first_observed_contact_bracket_s
        self.assertLessEqual(lower, encounter_time)
        self.assertLessEqual(upper, encounter_time)
        self.assertTrue(any(
            candidate.start_s <= encounter_time <= candidate.end_s
            for candidate in result.candidate_intervals
        ))

    def test_search_start_exactly_at_contact_entry_is_immediate(self):
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )
        entry_time = encounter_time - math.asin(
            math.sqrt(2.0) / RADIUS_M
        ) / reference.mean_motion_rad_s
        result = find_first_contact(
            first, second, self.body, self.body,
            entry_time, 300.0, time_tolerance_s=1e-3,
        )
        self.assertEqual(
            result.first_observed_contact_bracket_s,
            (entry_time, entry_time),
        )
        self.assertTrue(result.has_globally_earliest_contact_bracket)
        self.assertEqual(result.unresolved_intervals, ())

    def test_later_contact_window_does_not_replace_first_window(self):
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )
        wide_body = CollisionBody(1_000.0)
        period = math.tau / reference.mean_motion_rad_s
        result = find_first_contact(
            first, second, wide_body, wide_body,
            0.0, period, time_tolerance_s=0.05,
            refinement_time_tolerance_s=0.003125,
        )
        self.assertIsNotNone(result.first_observed_contact_bracket_s)
        lower, upper = result.first_observed_contact_bracket_s
        second_crossing = encounter_time + period / 2.0
        self.assertLess(upper, second_crossing)
        self.assertTrue(any(
            candidate.start_s <= second_crossing <= candidate.end_s
            for candidate in result.candidate_intervals
        ))
        self.assertTrue(result.has_globally_earliest_contact_bracket)


if __name__ == "__main__":
    unittest.main()
