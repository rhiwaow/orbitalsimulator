"""Resolve conservative collision candidates into first-contact bounds.

A returned bracket encloses an observed outside-to-inside transition, or is a
zero-width interval when contact is already present at the requested start.
Candidate intervals preceding that bracket but lacking sampled contact remain
explicitly unresolved: they may contain an unsampled tangency or short contact.
"""

from __future__ import annotations

from dataclasses import dataclass

from orbitalsimulator.collision import CollisionBody, collision_distance
from orbitalsimulator.conservative import (
    CollisionCandidateInterval,
    _norm,
    _relative_state,
    find_collision_candidate_intervals,
)
from orbitalsimulator.orbit import KeplerOrbit


@dataclass(frozen=True, slots=True)
class ContactSearchResult:
    """Outcome of conservative screening and sampled contact resolution.

    first_observed_contact_bracket_s encloses the earliest *observed* contact sample
    transition. It is not necessarily the globally earliest contact if an
    earlier unresolved candidate interval exists.
    """

    first_observed_contact_bracket_s: tuple[float, float] | None
    earliest_unresolved_interval: CollisionCandidateInterval | None
    candidate_intervals: tuple[CollisionCandidateInterval, ...]
    proven_no_contact: bool


def find_first_contact(
    first: KeplerOrbit,
    second: KeplerOrbit,
    first_body: CollisionBody,
    second_body: CollisionBody,
    start_s: float,
    end_s: float,
    time_tolerance_s: float = 1e-3,
    numerical_margin_m: float = 1e-6,
    max_intervals: int = 1_000_000,
) -> ContactSearchResult:
    """Find a time-tolerance bracket for first observed envelope contact.

    Conservative interval screening first excludes intervals whose separation
    lower bound is above the pair contact distance. Remaining intervals are
    examined chronologically. If a candidate starts inside the envelope,
    contact is immediate. Otherwise, its earliest sampled inside point gives
    a bracket from the candidate's start to that sample.

    A candidate interval before the first observed contact that contains no
    inside sample is reported as unresolved. This matters for tangencies and
    contacts shorter than the sampling spacing: absence of an inside sample
    is not proof of no contact.

    If no candidate intervals remain, no contact is possible under the
    screening bound (subject to its documented floating-point qualification).
    """
    candidates = find_collision_candidate_intervals(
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
    if not candidates:
        return ContactSearchResult(None, None, (), True)

    threshold = collision_distance(first_body, second_body)
    first_bracket: tuple[float, float] | None = None
    earliest_unresolved: CollisionCandidateInterval | None = None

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
            if first_inside_s == candidate.start_s:
                first_bracket = (candidate.start_s, candidate.start_s)
            else:
                # The candidate's start is outside whenever the earliest
                # inside sample is later. The whole bracket is no wider than
                # the configured candidate interval tolerance.
                first_bracket = (candidate.start_s, first_inside_s)
            break

        if earliest_unresolved is None:
            earliest_unresolved = candidate

    return ContactSearchResult(
        first_observed_contact_bracket_s=first_bracket,
        earliest_unresolved_interval=earliest_unresolved,
        candidate_intervals=candidates,
        proven_no_contact=False,
    )
