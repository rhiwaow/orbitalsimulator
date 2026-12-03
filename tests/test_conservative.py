import math
import unittest

from orbitalsimulator.collision import CollisionBody
from orbitalsimulator.conservative import (\n    CollisionCandidateInterval,\n    find_collision_candidate_intervals,\n    refine_collision_candidate_intervals,\n)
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


class ConservativeEncounterTests(unittest.TestCase):
    def setUp(self):
        self.body = CollisionBody(1.0)

    def test_far_separated_orbits_are_proven_clear(self):
        first = orbit()
        second = orbit(mean_anomaly_at_epoch_rad=math.pi)
        result = find_collision_candidate_intervals(
            first, second, self.body, self.body, 0.0, 100.0,
            time_tolerance_s=0.01,
        )
        self.assertEqual(result, ())

    def test_crossing_between_coarse_samples_is_retained(self):
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )
        result = find_collision_candidate_intervals(
            first, second, self.body, self.body, 0.0, 300.0,
            time_tolerance_s=1e-3,
        )
        self.assertTrue(result)
        self.assertTrue(any(
            candidate.start_s <= encounter_time <= candidate.end_s
            for candidate in result
        ))

    def test_constant_near_miss_is_eventually_proven_clear(self):
        first = orbit()
        second = orbit(mean_anomaly_at_epoch_rad=1e-5)
        result = find_collision_candidate_intervals(
            first, second, self.body, self.body, 0.0, 100.0,
            time_tolerance_s=1e-3,
        )
        self.assertEqual(result, ())

    def test_zero_duration_contact_is_reported(self):
        first = orbit()
        result = find_collision_candidate_intervals(
            first, first, self.body, self.body, 0.0, 0.0
        )
        self.assertEqual(len(result), 1)
        self.assertTrue(result[0].sampled_contact)

    def test_budget_exhaustion_is_not_silently_reported_as_clear(self):
        first = orbit()
        second = orbit(mean_anomaly_at_epoch_rad=1e-5)
        with self.assertRaises(RuntimeError):
            find_collision_candidate_intervals(
                first, second, self.body, self.body, 0.0, 100.0,
                time_tolerance_s=1e-12, max_intervals=1,
            )

    def test_zero_width_inputs_consume_refinement_budget(self):
        first = orbit()
        intervals = (
            CollisionCandidateInterval(0.0, 0.0, True, 0.0),
            CollisionCandidateInterval(1.0, 1.0, True, 0.0),
        )
        with self.assertRaises(RuntimeError):
            refine_collision_candidate_intervals(
                first,
                first,
                self.body,
                self.body,
                intervals,
                time_tolerance_s=1e-3,
                max_intervals=1,
            )

    def test_invalid_inputs_are_rejected(self):
        first = orbit()
        for kwargs in (
            {"time_tolerance_s": 0.0},
            {"numerical_margin_m": -1.0},
            {"max_intervals": 0},
        ):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                find_collision_candidate_intervals(
                    first, first, self.body, self.body, 0.0, 1.0, **kwargs
                )


if __name__ == "__main__":
    unittest.main()
