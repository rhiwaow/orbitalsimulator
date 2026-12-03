"""Ideal two-body Kepler orbit propagation in an inertial Cartesian frame.

Angles are in radians, distances in metres, time in seconds, and the
standard gravitational parameter in m^3/s^2. This module models elliptic
orbits only; perturbations and manoeuvres belong to later layers.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

Vector3 = tuple[float, float, float]


@dataclass(frozen=True, slots=True)
class OrbitState:
    """Position and velocity in an inertial Cartesian frame."""

    position_m: Vector3
    velocity_m_s: Vector3


@dataclass(frozen=True, slots=True)
class KeplerOrbit:
    """Classical elements for an elliptic two-body orbit at an epoch."""

    semi_major_axis_m: float
    eccentricity: float
    inclination_rad: float
    raan_rad: float
    argument_of_periapsis_rad: float
    mean_anomaly_at_epoch_rad: float
    mu_m3_s2: float

    def __post_init__(self) -> None:
        numeric_values = (
            self.semi_major_axis_m,
            self.eccentricity,
            self.inclination_rad,
            self.raan_rad,
            self.argument_of_periapsis_rad,
            self.mean_anomaly_at_epoch_rad,
            self.mu_m3_s2,
        )
        if not all(math.isfinite(value) for value in numeric_values):
            raise ValueError("all orbital elements must be finite")
        if self.semi_major_axis_m <= 0.0:
            raise ValueError("semi_major_axis_m must be positive")
        if not 0.0 <= self.eccentricity < 1.0:
            raise ValueError("eccentricity must be in [0, 1) for an elliptic orbit")
        if self.mu_m3_s2 <= 0.0:
            raise ValueError("mu_m3_s2 must be positive")

    @property
    def mean_motion_rad_s(self) -> float:
        """Mean angular motion in radians per second."""
        return math.sqrt(self.mu_m3_s2 / self.semi_major_axis_m**3)

    @property
    def period_s(self) -> float:
        """Orbital period in seconds."""
        return math.tau / self.mean_motion_rad_s

    def state_at(self, elapsed_s: float) -> OrbitState:
        """Propagate from the element epoch by elapsed_s seconds."""
        if not math.isfinite(elapsed_s):
            raise ValueError("elapsed_s must be finite")

        mean_anomaly = math.remainder(
            self.mean_anomaly_at_epoch_rad + self.mean_motion_rad_s * elapsed_s,
            math.tau,
        )
        eccentric_anomaly = _solve_kepler(mean_anomaly, self.eccentricity)

        e = self.eccentricity
        a = self.semi_major_axis_m
        cos_e = math.cos(eccentric_anomaly)
        sin_e = math.sin(eccentric_anomaly)
        beta = math.sqrt(1.0 - e * e)

        # Position and velocity in the perifocal (orbital) frame.
        x_p = a * (cos_e - e)
        y_p = a * beta * sin_e
        velocity_scale = self.mean_motion_rad_s * a / (1.0 - e * cos_e)
        vx_p = -velocity_scale * sin_e
        vy_p = velocity_scale * beta * cos_e

        # Rotate perifocal coordinates into the inertial frame:
        # Rz(RAAN) * Rx(inclination) * Rz(argument of periapsis).
        cos_o = math.cos(self.raan_rad)
        sin_o = math.sin(self.raan_rad)
        cos_i = math.cos(self.inclination_rad)
        sin_i = math.sin(self.inclination_rad)
        cos_w = math.cos(self.argument_of_periapsis_rad)
        sin_w = math.sin(self.argument_of_periapsis_rad)

        p_x = cos_o * cos_w - sin_o * sin_w * cos_i
        p_y = sin_o * cos_w + cos_o * sin_w * cos_i
        p_z = sin_w * sin_i
        q_x = -cos_o * sin_w - sin_o * cos_w * cos_i
        q_y = -sin_o * sin_w + cos_o * cos_w * cos_i
        q_z = cos_w * sin_i

        position = (
            p_x * x_p + q_x * y_p,
            p_y * x_p + q_y * y_p,
            p_z * x_p + q_z * y_p,
        )
        velocity = (
            p_x * vx_p + q_x * vy_p,
            p_y * vx_p + q_y * vy_p,
            p_z * vx_p + q_z * vy_p,
        )
        return OrbitState(position, velocity)


def _solve_kepler(mean_anomaly_rad: float, eccentricity: float) -> float:
    """Solve E - e sin(E) = M with Newton iteration."""
    if eccentricity == 0.0:
        return mean_anomaly_rad

    estimate = (
        mean_anomaly_rad
        if eccentricity < 0.8
        else math.copysign(math.pi, mean_anomaly_rad or 1.0)
    )
    for _ in range(50):
        residual = estimate - eccentricity * math.sin(estimate) - mean_anomaly_rad
        derivative = 1.0 - eccentricity * math.cos(estimate)
        correction = residual / derivative
        estimate -= correction
        if abs(correction) <= 1e-13:
            return estimate
    raise ArithmeticError("Kepler equation solver did not converge")
