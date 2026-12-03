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

For each elliptic Kepler orbit, the acceleration magnitude is bounded by
mu / (a * (1 - e))^2, because the orbital radius cannot fall below
periapsis. The sum of the two individual bounds provides a global upper
bound on relative acceleration.

For equal-gravitational-parameter orbits, the implementation can sometimes
derive a much tighter bound. It first solves an implicit inequality for the
maximum relative separation D over the interval:

    D >= |p| + |v| * h + mu * D * h^2 / (rp - D)^3

Here p and v are relative position and velocity at the interval midpoint,
h is the half-interval duration, and rp is the smaller periapsis radius.
This bound uses the fact that nearby satellites experience nearly the same
central gravitational acceleration. Once D is bounded below rp, the
gravity-field Jacobian gives a relative-acceleration bound of
2 * mu * D / (rp - D)^3. The implementation uses the smaller of this and
the original global bound. If a safe solution cannot be established, it
falls back to the global bound.

Over a half-interval of duration h, the maximum position deviation from the
midpoint tangent line is bounded by 0.5 * A_max * h^2. The implementation
subtracts this allowance from the minimum separation of the tangent-line
segment. If the resulting lower bound is greater than the pair contact
distance (plus a numerical margin), the interval is proven clear under the
stated model and can be discarded.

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

find_first_contact first screens the requested interval using the conservative
candidate detector. It then recursively refines the retained candidate
intervals using a finer time tolerance (one sixteenth of the screening
tolerance by default). The refinement operation has a shared interval-work
budget, and raises rather than returning an incomplete result if that budget
is exhausted.

Refined candidates are examined chronologically. If a candidate contains a
sampled position inside the pair collision envelope, the function returns a
bracket from that candidate's start to the earliest sampled inside point.
This bracket is no wider than the refinement tolerance. If contact is already
present at the requested start, the function returns the zero-width bracket
at that instant without subdividing the interval.

The result also includes all unresolved candidate intervals before the
observed contact bracket. Such an interval may contain an unsampled tangency
or a short contact. The observed bracket can therefore be called a bracket
for the globally earliest possible contact only when
ContactSearchResult.has_globally_earliest_contact_bracket is true. That
property does not claim an exact contact timestamp: it means all earlier
candidate intervals have been proven clear, and the reported bracket encloses
the earliest contact.

If no sampled contact is found, all remaining candidates are reported as
unresolved; they are not treated as proof of no contact. If conservative
screening and refinement return no candidates, the result reports no possible
contact under the screening bound (subject to the floating-point qualification
above). The interval budget applies separately to initial screening and the
refinement pass.
