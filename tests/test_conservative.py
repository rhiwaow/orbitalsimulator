import math
import unittest

from orbitalsimulator.collision import CollisionBody
from orbitalsimulator.conservative import (
    CollisionCandidateInterval,
    _implicit_relative_separation_bound,
    _norm,
    _relative_acceleration_bound,
    _relative_state,
    find_collision_candidate_intervals,
    refine_collision_candidate_intervals,
)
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
        reference = orbit()
        encounter_time = 123.456
        mean_anomaly = -reference.mean_motion_rad_s * encounter_time
        first = orbit(mean_anomaly_at_epoch_rad=mean_anomaly)
        second = orbit(
            inclination_rad=math.pi / 2.0,
            mean_anomaly_at_epoch_rad=mean_anomaly,
        )
        with self.assertRaises(RuntimeError):
            find_collision_candidate_intervals(
                first, second, self.body, self.body, 0.0, 300.0,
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

    def test_nearby_equal_mu_orbits_get_a_tighter_valid_bound(self):
        first = orbit()
        second = orbit(mean_anomaly_at_epoch_rad=1e-4)
        midpoint_s = 10.0
        half_width_s = 50.0
        relative_position, relative_velocity = _relative_state(
            first, second, midpoint_s
        )
        bound = _relative_acceleration_bound(
            first, second, relative_position, relative_velocity, half_width_s
        )

        periapsis = RADIUS_M
        global_bound = 2.0 * MU_EARTH / (periapsis * periapsis)
        self.assertLess(bound, global_bound)

        # Check the proposed interval-wide bound against the actual relative
        # gravitational acceleration at a dense set of points in the interval.
        for index in range(101):
            time_s = midpoint_s - half_width_s + index * half_width_s / 50.0
            state_a = first.state_at(time_s)
            state_b = second.state_at(time_s)

            def acceleration(position):
                radius = _norm(position)
                return tuple(
                    -MU_EARTH * component / radius**3
                    for component in position
                )

            accel_a = acceleration(state_a.position_m)
            accel_b = acceleration(state_b.position_m)
            relative_acceleration = _norm(tuple(
                a - b for a, b in zip(accel_a, accel_b)
            ))
            self.assertLessEqual(relative_acceleration, bound * (1.0 + 1e-12))

    def test_implicit_separation_bound_contains_propagated_separation(self):
        first = orbit()
        second = orbit(mean_anomaly_at_epoch_rad=1e-4)
        midpoint_s = 10.0
        half_width_s = 50.0
        relative_position, relative_velocity = _relative_state(
            first, second, midpoint_s
        )
        separation_bound = _implicit_relative_separation_bound(
            MU_EARTH,
            RADIUS_M,
            relative_position,
            relative_velocity,
            half_width_s,
        )
        self.assertIsNotNone(separation_bound)
        for index in range(101):
            time_s = midpoint_s - half_width_s + index * half_width_s / 50.0
            separation = _norm(_relative_state(first, second, time_s)[0])
            self.assertLessEqual(separation, separation_bound)

    def test_implicit_separation_bound_declines_unsafe_intervals(self):
        # The linear estimate already reaches beyond periapsis, so no
        # segment-clearance argument is available.
        bound = _implicit_relative_separation_bound(
            MU_EARTH,
            RADIUS_M,
            (RADIUS_M, 0.0, 0.0),
            (0.0, 0.0, 0.0),
            10.0,
        )
        self.assertIsNone(bound)

    def test_identical_states_have_zero_relative_acceleration_bound(self):
        first = orbit()
        relative_position, relative_velocity = _relative_state(first, first, 0.0)
        bound = _relative_acceleration_bound(
            first, first, relative_position, relative_velocity, 100.0
        )
        self.assertEqual(bound, 0.0)

    def test_implicit_bound_falls_back_when_no_safe_root_is_found(self):
        first = orbit()
        # A long interval and a large relative velocity make the implicit
        # clearance condition unavailable; the global bound remains valid.
        second = orbit(mean_anomaly_at_epoch_rad=math.pi)
        relative_position, relative_velocity = _relative_state(first, second, 0.0)
        bound = _relative_acceleration_bound(
            first, second, relative_position, relative_velocity, 10_000.0
        )
        global_bound = (
            first.mu_m3_s2 / RADIUS_M**2
            + second.mu_m3_s2 / RADIUS_M**2
        )
        self.assertEqual(bound, global_bound)

    def test_different_mu_uses_original_global_bound(self):
        first = orbit()
        second = orbit(mu_m3_s2=MU_EARTH * 1.0001)
        relative_position, relative_velocity = _relative_state(
            first, second, 0.0
        )
        bound = _relative_acceleration_bound(
            first, second, relative_position, relative_velocity, 1.0
        )
        expected = (
            first.mu_m3_s2 / RADIUS_M**2
            + second.mu_m3_s2 / RADIUS_M**2
        )
        self.assertEqual(bound, expected)


if __name__ == "__main__":
    unittest.main()
