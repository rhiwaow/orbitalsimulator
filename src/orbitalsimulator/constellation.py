"""Representative constellation and deterministic failure-scenario generation."""
from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass
import math
import random
from typing import Iterable

from .orbit import KeplerOrbit

EARTH_MU_M3_S2 = 3.986004418e14
EARTH_RADIUS_M = 6_378_137.0


@dataclass(frozen=True, slots=True)
class ShellSpec:
    group: str
    altitude_min_km: float
    altitude_max_km: float
    inclination_min_deg: float
    inclination_max_deg: float
    shell_count: int
    planes_per_shell: int
    satellites_per_plane: int
    plane_layout: str

    def __post_init__(self) -> None:
        numeric = (self.altitude_min_km, self.altitude_max_km,
                   self.inclination_min_deg, self.inclination_max_deg)
        if not all(math.isfinite(value) for value in numeric):
            raise ValueError("shell orbital ranges must be finite")
        if self.altitude_min_km > self.altitude_max_km:
            raise ValueError("altitude_min_km must not exceed altitude_max_km")
        if not (0.0 <= self.inclination_min_deg <= self.inclination_max_deg <= 180.0):
            raise ValueError("invalid inclination range")
        if min(self.shell_count, self.planes_per_shell, self.satellites_per_plane) < 1:
            raise ValueError("shell, plane and satellite counts must be positive")
        if self.plane_layout not in ("prograde", "retrograde"):
            raise ValueError("plane_layout must be prograde or retrograde")


DEFAULT_SHELLS = (
    ShellSpec("G1", 686.0, 718.0, 29.32, 30.50, 25, 30, 333, "prograde"),
    ShellSpec("G3", 707.0, 744.0, 97.13, 98.22, 22, 1, 11131, "retrograde"),
    ShellSpec("G2", 946.0, 978.0, 29.36, 30.50, 25, 30, 333, "prograde"),
    ShellSpec("G4", 967.0, 1002.0, 99.36, 99.45, 22, 1, 11539, "retrograde"),
)


@dataclass(frozen=True, slots=True)
class ConstellationConfig:
    shells: tuple[ShellSpec, ...] = DEFAULT_SHELLS
    earth_radius_m: float = EARTH_RADIUS_M
    gravitational_parameter_m3_s2: float = EARTH_MU_M3_S2
    eccentricity_min: float = 0.0001
    eccentricity_max: float = 0.001
    semi_major_axis_deviation_m: float = 1000.0
    eccentricity_deviation: float = 0.0
    argument_of_periapsis_deviation_rad: float = 0.0
    inclination_deviation_rad: float = 0.0
    raan_deviation_rad: float = 0.0
    seed: int = 42

    def __post_init__(self) -> None:
        positive = (self.earth_radius_m, self.gravitational_parameter_m3_s2)
        if not all(math.isfinite(value) and value > 0.0 for value in positive):
            raise ValueError("Earth radius and gravitational parameter must be finite and positive")
        if not (0 <= self.eccentricity_min <= self.eccentricity_max < 1):
            raise ValueError("invalid nominal eccentricity range")
        deviations = (self.semi_major_axis_deviation_m, self.eccentricity_deviation,
                      self.argument_of_periapsis_deviation_rad,
                      self.inclination_deviation_rad, self.raan_deviation_rad)
        if not all(math.isfinite(value) and value >= 0.0 for value in deviations):
            raise ValueError("orbital deviations must be finite and non-negative")


@dataclass(frozen=True, slots=True)
class OrbitalPlane:
    plane_id: int
    group: str
    shell_index: int
    plane_index: int
    nominal_altitude_m: float
    semi_major_axis_m: float
    inclination_rad: float
    raan_rad: float
    eccentricity: float
    argument_of_periapsis_rad: float
    mean_anomaly_offset_rad: float
    satellite_count: int
    first_satellite_id: int

    @property
    def last_satellite_id_exclusive(self) -> int:
        return self.first_satellite_id + self.satellite_count


@dataclass(frozen=True, slots=True)
class FailedSatellite:
    satellite_id: int
    plane_id: int
    slot_index: int
    batch_id: int | None
    orbit: KeplerOrbit


@dataclass(frozen=True, slots=True)
class DeploymentBatch:
    batch_id: int
    plane_id: int
    first_slot: int
    deployed_slots: int
    failed_slots: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class FailureScenario:
    name: str
    seed: int
    failures: tuple[FailedSatellite, ...]
    batches: tuple[DeploymentBatch, ...]

    @property
    def failed_count(self) -> int:
        return len(self.failures)


def build_constellation(config: ConstellationConfig = ConstellationConfig()) -> tuple[OrbitalPlane, ...]:
    """Build all orbital planes; satellite populations remain implicit slots."""
    rng = random.Random(config.seed)
    planes: list[OrbitalPlane] = []
    next_satellite_id = 0
    plane_id = 0
    for spec in config.shells:
        for shell_index in range(spec.shell_count):
            fraction = shell_index / max(1, spec.shell_count - 1)
            altitude_km = spec.altitude_min_km + fraction * (spec.altitude_max_km - spec.altitude_min_km)
            inclination_deg = spec.inclination_min_deg + fraction * (spec.inclination_max_deg - spec.inclination_min_deg)
            inclination_rad = math.radians(inclination_deg)
            shell_raan_offset = rng.random() * math.tau
            for plane_index in range(spec.planes_per_shell):
                if spec.plane_layout == "prograde":
                    raan_rad = (shell_raan_offset + math.tau * plane_index / spec.planes_per_shell) % math.tau
                else:
                    raan_rad = rng.random() * math.tau
                eccentricity = rng.uniform(config.eccentricity_min, config.eccentricity_max)
                omega = rng.random() * math.tau
                mean_offset = rng.random() * math.tau
                altitude_m = altitude_km * 1000.0
                planes.append(OrbitalPlane(
                    plane_id, spec.group, shell_index, plane_index, altitude_m,
                    config.earth_radius_m + altitude_m, inclination_rad, raan_rad,
                    eccentricity, omega, mean_offset, spec.satellites_per_plane,
                    next_satellite_id,
                ))
                next_satellite_id += spec.satellites_per_plane
                plane_id += 1
    return tuple(planes)


def total_satellites(planes: Iterable[OrbitalPlane]) -> int:
    return sum(plane.satellite_count for plane in planes)


def _build_failed_satellite(
    plane: OrbitalPlane, slot_index: int, batch_id: int | None,
    rng: random.Random, config: ConstellationConfig,
) -> FailedSatellite:
    a = plane.semi_major_axis_m + rng.uniform(
        -config.semi_major_axis_deviation_m, config.semi_major_axis_deviation_m
    )
    if a <= 0.0:
        raise ValueError("semi-major-axis variation produced a non-positive orbit")
    e = min(0.999999, max(0.0, plane.eccentricity + rng.uniform(
        -config.eccentricity_deviation, config.eccentricity_deviation
    )))
    inc = min(math.pi, max(0.0, plane.inclination_rad + rng.uniform(
        -config.inclination_deviation_rad, config.inclination_deviation_rad
    )))
    raan = (plane.raan_rad + rng.uniform(
        -config.raan_deviation_rad, config.raan_deviation_rad
    )) % math.tau
    omega = (plane.argument_of_periapsis_rad + rng.uniform(
        -config.argument_of_periapsis_deviation_rad,
        config.argument_of_periapsis_deviation_rad,
    )) % math.tau
    mean_anomaly = plane.mean_anomaly_offset_rad + math.tau * slot_index / plane.satellite_count
    orbit = KeplerOrbit(
        a, e, inc, raan, omega, mean_anomaly,
        config.gravitational_parameter_m3_s2,
    )
    return FailedSatellite(plane.first_satellite_id + slot_index,
                           plane.plane_id, slot_index, batch_id, orbit)


def random_failure_scenario(
    planes: tuple[OrbitalPlane, ...], count: int = 5000, seed: int = 42,
    config: ConstellationConfig = ConstellationConfig(),
) -> FailureScenario:
    total = total_satellites(planes)
    if count < 0 or count > total:
        raise ValueError("failure count must be between zero and constellation size")
    rng = random.Random(seed)
    selected_ids = sorted(rng.sample(range(total), count))
    ends = [plane.last_satellite_id_exclusive for plane in planes]
    failures = []
    for satellite_id in selected_ids:
        plane = planes[bisect_left(ends, satellite_id + 1)]
        failures.append(_build_failed_satellite(
            plane, satellite_id - plane.first_satellite_id, None, rng, config
        ))
    return FailureScenario("random", seed, tuple(failures), ())


def batch_failure_scenario(
    planes: tuple[OrbitalPlane, ...], count: int = 5000, seed: int = 42,
    config: ConstellationConfig = ConstellationConfig(),
) -> FailureScenario:
    """Create 15-slot deployment batches with 3-10 failures per batch.

    Deployment windows are non-overlapping within each plane, but a plane
    may host more than one batch. The final batch is clipped to the remaining
    failure count. Non-failed deployed slots are represented by batch metadata
    but are not collision targets.
    """
    total = total_satellites(planes)
    if count < 0 or count > total:
        raise ValueError("failure count must be between zero and constellation size")
    if count and any(plane.satellite_count < 15 for plane in planes):
        raise ValueError("every plane must have at least 15 slots for batch scenario")

    size_rng = random.Random(seed)
    placement_rng = random.Random(seed + 1)
    orbit_rng = random.Random(seed + 2)
    batch_sizes = []
    remaining = count
    while remaining > 0:
        failed_in_batch = min(size_rng.randint(3, 10), remaining)
        batch_sizes.append(failed_in_batch)
        remaining -= failed_in_batch

    reserved_windows: dict[int, list[tuple[int, int]]] = {}
    failures = []
    batches = []
    for batch_id, failed_in_batch in enumerate(batch_sizes):
        placement = None
        for _ in range(1000):
            plane = placement_rng.choice(planes)
            first_slot = placement_rng.randrange(plane.satellite_count - 15 + 1)
            end_slot = first_slot + 15
            occupied = reserved_windows.setdefault(plane.plane_id, [])
            if all(end_slot <= old_start or first_slot >= old_end
                   for old_start, old_end in occupied):
                placement = (plane, first_slot)
                occupied.append((first_slot, end_slot))
                break
        if placement is None:
            raise RuntimeError("could not place a non-overlapping 15-slot deployment batch")
        plane, first_slot = placement
        offsets = tuple(sorted(placement_rng.sample(range(15), failed_in_batch)))
        failed_slots = tuple(first_slot + offset for offset in offsets)
        batches.append(DeploymentBatch(batch_id, plane.plane_id, first_slot, 15, failed_slots))
        for slot in failed_slots:
            failures.append(_build_failed_satellite(plane, slot, batch_id, orbit_rng, config))
    failures.sort(key=lambda satellite: satellite.satellite_id)
    return FailureScenario("batch", seed, tuple(failures), tuple(batches))


def failures_by_plane(scenario: FailureScenario) -> dict[int, tuple[FailedSatellite, ...]]:
    grouped: dict[int, list[FailedSatellite]] = {}
    for satellite in scenario.failures:
        grouped.setdefault(satellite.plane_id, []).append(satellite)
    return {plane_id: tuple(values) for plane_id, values in grouped.items()}
