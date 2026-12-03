# Orbital Simulator

A reusable orbital encounter and collision simulation project.

## Collision geometry convention

`CollisionBody.from_projected_area(A)` interprets `A` as the projected
cross-sectional area of **one satellite** and converts it to a circular-
equivalent radius:

`r = sqrt(A / pi)`

Two satellites touch/overlap when their centre-to-centre separation is less
than or equal to the sum of their individual radii:

`d <= r1 + r2`

The current working values are 80 m² per stowed satellite and 5,000 m² per
deployed satellite. For equal satellites this gives centre-distance limits
of approximately 10.09 m and 79.79 m, respectively.

These are modelling assumptions, not verified physical dimensions. If the
80 m² and 5,000 m² values were intended to describe an already-combined
pairwise collision cross-section instead, the input convention must be changed
rather than applying the radii twice.

## Orbital propagation baseline

`KeplerOrbit` represents an elliptic orbit using classical orbital elements
at an epoch. `state_at(elapsed_s)` returns inertial Cartesian position and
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

`find_closest_approach` samples the relative trajectory at intervals no
larger than the caller-supplied `max_step_s`, identifies sampled local
minima, and refines each bracketed minimum with golden-section minimisation.
It also considers both ends of the requested closed time interval.

The result includes the time and distance of the selected closest approach,
relative speed at that time, the sum of the two individual collision radii,
and whether the circular-equivalent envelopes touch or overlap.

**Resolution limitation:** this is a reference search, not a conservative
collision guarantee. If multiple extrema occur between adjacent samples, a
narrow minimum can be missed. The caller must choose a sufficiently small
step for the orbital cases being studied. A later adaptive/conservative event
detector must be validated against this baseline and must address this
limitation explicitly.

## Tests

From the repository root:

```sh
PYTHONPATH=src python -m unittest discover -s tests -v
```
