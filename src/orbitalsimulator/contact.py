"""Resolve conservative collision candidates into first-contact bounds.

Earlier candidate intervals are refined before a contact is called globally
earliest. Any interval that remains unresolved is reported explicitly.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

from orbitalsimulator.collision import CollisionBody, collision_distance
from orbitalsimulator.conservative import (
    CollisionCandidateInterval,
    _norm,
    _relative_state,
    find_collision_candidate_intervals,
    refine_collision_candidate_intervals,
)
from orbitalsimulator.orbit import KeplerOrbit


@dataclass(frozen=True, slots=True)
class ContactSearchResult:
    """Outcome of conservative screening and first-contact refinement.

    first_observed_contact_bracket_s encloses a sampled contact. It encloses
    the globally earliest possible contact only when
    has_globally_earliest_contact_bracket is true.
    """

    first_observed_contact_bracket_s: tuple[float, float] | None
    earliest_unresolved_interval: CollisionCandidateInterval | None
    candidate_intervals: tuple[CollisionCandidateInterval, ...]
    proven_no_contact: bool
    unresolved_intervals: tuple[CollisionCandidateInterval, ...]

    @property
    def has_globally_earliest_contact_bracket(self) -> bool:
        """Whether the observed bracket is also a bracket for global first contact.

        Earlier candidate intervals must all have been proven clear. The
        bracket itself may still have non-zero width; this property does not
        claim an exact contact timestamp.
        """
        return (
            self.first_observed_contact_bracket_s is not None
            and not self.unresolved_intervals
        )


def find_first_contact(
    first: KeplerOrbit,
    second: KeplerOrbit,
    first_body: CollisionBody,
    second_body: CollisionBody,
    start_s: float,
    end_s: float,
    time_tolerance_s: float = 1e-3,
    refinement_time_tolerance_s: float | None = None,
    numerical_margin_m: float = 1e-6,
    max_intervals: int = 1_000_000,
) -> ContactSearchResult:
    """Find a conservative first-contact bracket.

    Initial screening produces coarse candidate intervals. Those intervals
    are then recursively screened at refinement_time_tolerance_s (default:
    one sixteenth of time_tolerance_s), with one shared interval-work budget
    for the refinement pass.

    Refined candidates are examined chronologically. A candidate containing
    a sampled point inside the pair envelope gives a bracket from the
    candidate start to its earliest sampled inside point. Earlier candidates
    that remain possible contacts are retained in unresolved_intervals.
    Consequently, the observed bracket encloses the globally earliest
    possible contact only when has_globally_earliest_contact_bracket is true.

    Tangencies and contacts shorter than the final sampling spacing may
    remain unresolved. They are never treated as proof of no contact.
    max_intervals applies independently to initial screening and refinement.
    """
    values = (start_s, end_s, time_tolerance_s, numerical_margin_m)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("time bounds, tolerance and margin must be finite")
    if end_s < start_s:
        raise ValueError("end_s must be greater than or equal to start_s")
    if time_tolerance_s <= 0.0:
        raise ValueError("time_tolerance_s must be positive")
    if numerical_margin_m < 0.0:
        raise ValueError("numerical_margin_m must be non-negative")
    if max_intervals < 1:
        raise ValueError("max_intervals must be positive")

    if refinement_time_tolerance_s is None:
        refinement_time_tolerance_s = time_tolerance_s / 16.0
    if (
        not math.isfinite(refinement_time_tolerance_s)
        or refinement_time_tolerance_s <= 0.0
    ):
        raise ValueError("refinement_time_tolerance_s must be finite and positive")
    if refinement_time_tolerance_s > time_tolerance_s:
        raise ValueError(
            "refinement_time_tolerance_s must not exceed time_tolerance_s"
        )

    threshold = collision_distance(first_body, second_body)
    start_separation = _norm(_relative_state(first, second, start_s)[0])
    if start_separation <= threshold:
        immediate = CollisionCandidateInterval(
            start_s, start_s, True, start_separation
        )
        return ContactSearchResult(
            (start_s, start_s), None, (immediate,), False, ()
        )

    coarse_candidates = find_collision_candidate_intervals(
        first,
        second,
        first_body,
        second_body,
        start_s,
        end_s,
        time_tolerance_s=time_tolerance_s,
        numerical_margin_m=numerical_margin_m,
        max_intervals=max_intervals,
    )
    if not coarse_candidates:
        return ContactSearchResult(None, None, (), True, ())

    candidates = refine_collision_candidate_intervals(
        first,
        second,
        first_body,
        second_body,
        coarse_candidates,
        time_tolerance_s=refinement_time_tolerance_s,
        numerical_margin_m=numerical_margin_m,
        max_intervals=max_intervals,
    )
    if not candidates:
        return ContactSearchResult(None, None, (), True, ())

    unresolved: list[CollisionCandidateInterval] = []
    first_bracket: tuple[float, float] | None = None

    for candidate in candidates:
        midpoint_s = (candidate.start_s + candidate.end_s) / 2.0
        sample_times = (candidate.start_s, midpoint_s, candidate.end_s)
        inside_times = [
            time_s
            for time_s in sample_times
            if _norm(_relative_state(first, second, time_s)[0]) <= threshold
        ]

        if inside_times:
            first_inside_s = min(inside_times)
            first_bracket = (candidate.start_s, first_inside_s)
            break

        unresolved.append(candidate)

    unresolved_intervals = tuple(unresolved)
    return ContactSearchResult(
        first_observed_contact_bracket_s=first_bracket,
        earliest_unresolved_interval=(
            unresolved_intervals[0] if unresolved_intervals else None
        ),
        candidate_intervals=candidates,
        proven_no_contact=not candidates,
        unresolved_intervals=unresolved_intervals,
    )
