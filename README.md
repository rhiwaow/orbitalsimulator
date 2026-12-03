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

## Tests

From the repository root:

```sh
PYTHONPATH=src python -m unittest discover -s tests -v
```
