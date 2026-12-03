"""Conservative static interaction graph between orbital planes."""
from __future__ import annotations

from dataclasses import dataclass
import math

from .constellation import ConstellationConfig, OrbitalPlane

Vector3 = tuple[float, float, float]


def _dot(a: Vector3, b: Vector3) -> float:
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def _cross(a: Vector3, b: Vector3) -> Vector3:
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _norm(v: Vector3) -> float:
    return math.sqrt(_dot(v, v))


def _scale(v: Vector3, factor: float) -> Vector3:
    return (v[0]*factor, v[1]*factor, v[2]*factor)


def _cosine_range(lower: float, upper: float) -> tuple[float, float]:
    if upper - lower >= math.tau:
        return -1.0, 1.0
    values = [math.cos(lower), math.cos(upper)]
    if math.ceil(lower / math.tau) * math.tau <= upper:
        values.append(1.0)
    first_min = math.ceil((lower - math.pi) / math.tau)
    if math.pi + first_min * math.tau <= upper:
        values.append(-1.0)
    return min(values), max(values)


def _radial_factor_extrema(e_min: float, e_max: float, cosine: float) -> tuple[float, float]:
    candidates = [e_min, e_max]
    if cosine < 0.0:
        root = -cosine / (1.0 + math.sqrt(max(0.0, 1.0 - cosine*cosine)))
        if e_min < root < e_max:
            candidates.append(root)
    values = [(1.0-e*e)/(1.0+e*cosine) for e in candidates]
    return min(values), max(values)


@dataclass(frozen=True, slots=True)
class PlaneEnvelope:
    plane: OrbitalPlane
    a_min_m: float
    a_max_m: float
    e_min: float
    e_max: float
    omega_deviation_rad: float
    normal: Vector3
    periapsis_axis: Vector3
    transverse_axis: Vector3
    full_radial_min_m: float
    full_radial_max_m: float

    @classmethod
    def from_plane(cls, plane: OrbitalPlane, config: ConstellationConfig) -> "PlaneEnvelope":
        a_min = plane.semi_major_axis_m - config.semi_major_axis_deviation_m
        a_max = plane.semi_major_axis_m + config.semi_major_axis_deviation_m
        if a_min <= 0.0:
            raise ValueError("semi-major-axis envelope must remain positive")
        e_min = max(0.0, plane.eccentricity-config.eccentricity_deviation)
        e_max = min(0.999999, plane.eccentricity+config.eccentricity_deviation)
        i, O, w = plane.inclination_rad, plane.raan_rad, plane.argument_of_periapsis_rad
        ci, si, cO, sO, cw, sw = math.cos(i), math.sin(i), math.cos(O), math.sin(O), math.cos(w), math.sin(w)
        p = (cO*cw-sO*sw*ci, sO*cw+cO*sw*ci, sw*si)
        q = (-cO*sw-sO*cw*ci, -sO*sw+cO*cw*ci, cw*si)
        normal = (si*sO, -si*cO, ci)
        return cls(plane, a_min, a_max, e_min, e_max,
                   config.argument_of_periapsis_deviation_rad, normal, p, q,
                   a_min*(1.0-e_max), a_max*(1.0+e_max))

    def radial_interval_near_node(self, direction: Vector3, half_angle_rad: float) -> tuple[float, float]:
        f0 = math.atan2(_dot(direction, self.transverse_axis),
                        _dot(direction, self.periapsis_axis))
        half_width = half_angle_rad + self.omega_deviation_rad
        cos_min, cos_max = _cosine_range(f0-half_width, f0+half_width)
        min_factor, _ = _radial_factor_extrema(self.e_min, self.e_max, cos_max)
        _, max_factor = _radial_factor_extrema(self.e_min, self.e_max, cos_min)
        return self.a_min_m*min_factor, self.a_max_m*max_factor


def _interval_gap(first: tuple[float, float], second: tuple[float, float]) -> float:
    if first[1] < second[0]:
        return second[0]-first[1]
    if second[1] < first[0]:
        return first[0]-second[1]
    return 0.0


@dataclass(frozen=True, slots=True)
class PlaneInteractionGraph:
    plane_count: int
    edges: tuple[tuple[int, int], ...]
    collision_distance_m: float
    total_possible_cross_plane_pairs: int
    fallback_pair_count: int

    @property
    def retained_cross_plane_pairs(self) -> int:
        return len(self.edges)-self.plane_count

    @property
    def eliminated_cross_plane_pairs(self) -> int:
        return self.total_possible_cross_plane_pairs-self.retained_cross_plane_pairs

    @property
    def elimination_fraction(self) -> float:
        return self.eliminated_cross_plane_pairs/self.total_possible_cross_plane_pairs if self.total_possible_cross_plane_pairs else 0.0


def build_plane_interaction_graph(
    planes: tuple[OrbitalPlane, ...], collision_distance_m: float,
    config: ConstellationConfig, nearly_parallel_threshold: float = 1e-10,
) -> PlaneInteractionGraph:
    """Retain plane pairs whose finite-radius node neighbourhoods may overlap.

    Each non-parallel plane pair is tested at both antipodal intersection
    nodes. A conservative angular neighbourhood is derived from the pair
    contact distance and plane angle. Non-zero inclination/RAAN uncertainty,
    nearly parallel planes, and wide node neighbourhoods use full radial
    envelopes instead. Self-edges represent within-plane pairs.
    """
    if not math.isfinite(collision_distance_m) or collision_distance_m < 0.0:
        raise ValueError("collision distance must be finite and non-negative")
    if not math.isfinite(nearly_parallel_threshold) or nearly_parallel_threshold <= 0.0:
        raise ValueError("nearly_parallel_threshold must be finite and positive")
    ids = [plane.plane_id for plane in planes]
    if len(set(ids)) != len(ids):
        raise ValueError("plane IDs must be unique")

    envelopes = tuple(PlaneEnvelope.from_plane(plane, config) for plane in planes)
    edges = [(plane.plane_id, plane.plane_id) for plane in planes]
    fallback_pairs = 0
    total = len(planes)*(len(planes)-1)//2
    orientation_uncertain = config.inclination_deviation_rad > 0.0 or config.raan_deviation_rad > 0.0

    for index, first in enumerate(envelopes):
        for second in envelopes[index+1:]:
            keep = False
            full_fallback = orientation_uncertain
            node_direction = None
            if not full_fallback:
                cross = _cross(first.normal, second.normal)
                sin_angle = _norm(cross)
                if sin_angle <= nearly_parallel_threshold:
                    full_fallback = True
                else:
                    node_direction = _scale(cross, 1.0/sin_angle)
                    minimum_radius = min(first.full_radial_min_m, second.full_radial_min_m)
                    ratio = collision_distance_m/(minimum_radius*sin_angle)
                    if ratio >= 1.0:
                        full_fallback = True
                    else:
                        node_half_angle = math.asin(ratio)

            if full_fallback:
                fallback_pairs += 1
                keep = _interval_gap(
                    (first.full_radial_min_m, first.full_radial_max_m),
                    (second.full_radial_min_m, second.full_radial_max_m),
                ) <= collision_distance_m
            else:
                for direction in (node_direction, _scale(node_direction, -1.0)):
                    radial_a = first.radial_interval_near_node(direction, node_half_angle)
                    radial_b = second.radial_interval_near_node(direction, node_half_angle)
                    if _interval_gap(radial_a, radial_b) <= collision_distance_m:
                        keep = True
                        break
            if keep:
                edges.append((first.plane.plane_id, second.plane.plane_id))

    return PlaneInteractionGraph(len(planes), tuple(edges), collision_distance_m, total, fallback_pairs)
