"""Collision geometry for circular-equivalent satellite envelopes.

The configured area is the projected cross-sectional area of ONE satellite.
For a circular-equivalent envelope, r = sqrt(A / pi). Two satellites
contact when their centre separation is <= r1 + r2.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


@dataclass(frozen=True, slots=True)
class CollisionBody:
    """A satellite's circular-equivalent collision radius, in metres."""

    radius_m: float

    def __post_init__(self) -> None:
        if not math.isfinite(self.radius_m) or self.radius_m < 0.0:
            raise ValueError("radius_m must be finite and non-negative")

    @classmethod
    def from_projected_area(cls, area_m2: float) -> "CollisionBody":
        """Build a circular-equivalent body from its own projected area."""
        if not math.isfinite(area_m2) or area_m2 < 0.0:
            raise ValueError("area_m2 must be finite and non-negative")
        return cls(math.sqrt(area_m2 / math.pi))


def collision_distance(first: CollisionBody, second: CollisionBody) -> float:
    """Centre-to-centre distance at contact (sum of individual radii)."""
    return first.radius_m + second.radius_m


def is_collision(
    separation_m: float, first: CollisionBody, second: CollisionBody
) -> bool:
    """Return whether the two circular-equivalent envelopes touch/overlap."""
    if not math.isfinite(separation_m) or separation_m < 0.0:
        raise ValueError("separation_m must be finite and non-negative")
    return separation_m <= collision_distance(first, second)


# Working assumption: these projected areas apply to each satellite
# individually, not to the combined pairwise encounter cross-section.
STOWED_BODY = CollisionBody.from_projected_area(80.0)
DEPLOYED_BODY = CollisionBody.from_projected_area(5_000.0)

STOWED_PAIR_DISTANCE_M = collision_distance(STOWED_BODY, STOWED_BODY)
DEPLOYED_PAIR_DISTANCE_M = collision_distance(DEPLOYED_BODY, DEPLOYED_BODY)
