import math
import unittest

from orbitalsimulator.orbit import KeplerOrbit

MU_EARTH = 3.986004418e14


def circular_orbit(**overrides):
    values = dict(
        semi_major_axis_m=7_000_000.0,
        eccentricity=0.0,
        inclination_rad=0.0,
        raan_rad=0.0,
        argument_of_periapsis_rad=0.0,
        mean_anomaly_at_epoch_rad=0.0,
        mu_m3_s2=MU_EARTH,
    )
    values.update(overrides)
    return KeplerOrbit(**values)


class KeplerOrbitTests(unittest.TestCase):
    def test_circular_orbit_epoch_state(self):
        orbit = circular_orbit()
        state = orbit.state_at(0.0)
        speed = math.sqrt(MU_EARTH / orbit.semi_major_axis_m)
        self.assertAlmostEqual(state.position_m[0], orbit.semi_major_axis_m, places=7)
        self.assertAlmostEqual(state.position_m[1], 0.0, places=7)
        self.assertAlmostEqual(state.position_m[2], 0.0, places=7)
        self.assertAlmostEqual(state.velocity_m_s[0], 0.0, places=10)
        self.assertAlmostEqual(state.velocity_m_s[1], speed, places=10)
        self.assertAlmostEqual(state.velocity_m_s[2], 0.0, places=10)

    def test_circular_quarter_period_state(self):
        orbit = circular_orbit()
        state = orbit.state_at(orbit.period_s / 4.0)
        speed = math.sqrt(MU_EARTH / orbit.semi_major_axis_m)
        self.assertAlmostEqual(state.position_m[0], 0.0, places=6)
        self.assertAlmostEqual(state.position_m[1], orbit.semi_major_axis_m, places=6)
        self.assertAlmostEqual(state.velocity_m_s[0], -speed, places=9)
        self.assertAlmostEqual(state.velocity_m_s[1], 0.0, places=9)

    def test_state_repeats_after_one_period(self):
        orbit = circular_orbit(eccentricity=0.001, argument_of_periapsis_rad=0.7)
        first = orbit.state_at(1234.5)
        repeated = orbit.state_at(1234.5 + orbit.period_s)
        for actual, expected in zip(repeated.position_m, first.position_m):
            self.assertAlmostEqual(actual, expected, places=5)
        for actual, expected in zip(repeated.velocity_m_s, first.velocity_m_s):
            self.assertAlmostEqual(actual, expected, places=9)

    def test_specific_orbital_energy_is_conserved_by_state_formula(self):
        orbit = circular_orbit(
            eccentricity=0.01,
            inclination_rad=0.4,
            raan_rad=1.2,
            argument_of_periapsis_rad=0.8,
        )
        expected_energy = -MU_EARTH / (2.0 * orbit.semi_major_axis_m)
        for time_s in (0.0, 1000.0, 5000.0, 20000.0):
            state = orbit.state_at(time_s)
            radius = math.sqrt(sum(x * x for x in state.position_m))
            speed_squared = sum(x * x for x in state.velocity_m_s)
            energy = 0.5 * speed_squared - MU_EARTH / radius
            self.assertAlmostEqual(energy, expected_energy, delta=1e-5)

    def test_semi_major_axis_difference_changes_mean_motion(self):
        lower = circular_orbit(semi_major_axis_m=7_000_000.0)
        higher = circular_orbit(semi_major_axis_m=7_000_500.0)
        self.assertLess(higher.mean_motion_rad_s, lower.mean_motion_rad_s)
        self.assertGreater(
            abs(lower.mean_motion_rad_s - higher.mean_motion_rad_s) * 86400.0,
            0.0,
        )

    def test_invalid_elements_and_time_are_rejected(self):
        for kwargs in (
            {"semi_major_axis_m": 0.0},
            {"eccentricity": 1.0},
            {"eccentricity": -0.1},
            {"mu_m3_s2": -1.0},
            {"inclination_rad": math.nan},
        ):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                circular_orbit(**kwargs)
        with self.assertRaises(ValueError):
            circular_orbit().state_at(math.inf)


if __name__ == "__main__":
    unittest.main()
