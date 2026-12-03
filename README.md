# Orbital Simulator

A reusable orbital encounter and collision simulation project.

## Collision geometry convention

CollisionBody.from_projected_area(A) interprets A as the projected
cross-sectional area of **one satellite** and converts it to a circular-
equivalent radius:

r = sqrt(A / pi)

Two satellites touch/overlap when their centre-to-centre separation is less
than or equal to the sum of their individual radii:

d <= r1 + r2

The current working values are 80 m² per stowed satellite and 5,000 m² per
deployed satellite. For equal satellites this gives centre-distance limits
of approximately 10.09 m and 79.79 m, respectively.

These are modelling assumptions, not verified physical dimensions. If the
80 m² and 5,000 m² values were intended to describe an already-combined
pairwise collision cross-section instead, the input convention must be changed
rather than applying the radii twice.

## Orbital propagation baseline

KeplerOrbit represents an elliptic orbit using classical orbital elements
at an epoch. state_at(elapsed_s) returns inertial Cartesian position and
velocity, using the supplied gravitational parameter.

- Angles are radians; distance is metres; time is seconds.
- Mean motion is derived from the semi-major axis, so differences in
  semi-major axis naturally produce phase drift.
- Propagation is ideal two-body Kepler motion only.
- Perturbations, manoeuvres, and debris evolution are not implemented.
- Only elliptic orbits (0 <= eccentricity < 1) are supported.

This is the reference propagator for validating later high-throughput
propagation and encounter-detection algorithms.

## Reference encounter search

find_closest_approach samples the relative trajectory at intervals no
larger than the caller-supplied max_step_s, identifies sampled local
minima, and refines each bracketed minimum with golden-section minimisation.
It also considers both ends of the requested closed time interval.

The result includes the time and distance of the selected closest approach,
relative speed at that time, the sum of the two individual collision radii,
and whether the circular-equivalent envelopes touch or overlap.

**Resolution limitation:** this is a reference search, not a conservative
collision guarantee. If multiple extrema occur between adjacent samples, a
narrow minimum can be missed. The caller must choose a sufficiently small
step for the orbital cases being studied.

## Conservative interval screening

find_collision_candidate_intervals provides a separate conservative
screening path. For each interval it evaluates the relative state at the
midpoint and compares the straight-line relative trajectory against a bound
on the curvature of the true relative trajectory.

For an elliptic Kepler orbit, the acceleration magnitude is bounded by
mu / (a * (1 - e))^2, because the orbital radius cannot fall below
periapsis. The relative acceleration is therefore bounded by the sum of the
two individual bounds. Over a half-interval of duration h, the maximum
position deviation from the midpoint tangent line is bounded by
0.5 * A_max * h^2. The implementation subtracts this allowance from the
minimum separation of the tangent-line segment. If the resulting lower
bound is greater than the pair contact distance (plus a numerical margin),
the interval is proven clear under the stated model and can be discarded.

Intervals that cannot be proven clear are bisected. At the requested time
tolerance they are returned as candidate intervals, not automatically
declared collisions. This intentionally permits false positives rather than
silently discarding a possible contact. If the interval-work budget is
exhausted, the function raises an error instead of returning an incomplete
result as if it were clear.

The geometric bound is conservative in exact arithmetic for ideal two-body
Kepler motion. The configurable numerical margin is a practical floating-
point guard, **not** a formal interval-arithmetic proof of all numerical
rounding errors. Perturbations and manoeuvres are outside this bound.

This function screens for possible envelope contact; it does not yet compute
the first contact time, classify collision energy, or replace the reference
closest-approach result.

## Tests

From the repository root:

    PYTHONPATH=src python -m unittest discover -s tests -v

## First-contact resolution

\`find_first_contact\` builds on the conservative candidate intervals and
examines them in chronological order. If a candidate contains a sampled
position inside the pair collision envelope, it returns a time bracket from
that candidate's start to the earliest inside sample. The bracket is no wider
than the configured candidate time tolerance. If contact is already present
at the requested start, the bracket is the single instant at the start time.

The result deliberately distinguishes an **observed contact bracket** from
an **earliest unresolved interval**. A candidate interval before the observed
contact that has no inside sample may still contain an unsampled tangency or a
short contact. Such an interval is not silently treated as clear. Therefore
the observed bracket is not claimed to be the globally earliest contact when
an earlier unresolved interval exists. The full candidate interval list is
retained in the result so callers can continue refining it.

If conservative screening returns no candidates, the result reports no
possible contact under the screening bound (subject to the floating-point
qualification above). A future refinement can recursively resolve earlier
uncertain intervals and isolate contact boundaries more tightly.
