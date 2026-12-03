# Java implementation

This directory contains a Java implementation of the orbital simulator. It is
kept separate from the Python reference implementation so both can coexist
without changing the existing Python package or its experiments.

## Current scope

- Immutable elliptic Kepler orbital elements.
- Inertial Cartesian position and velocity propagation.
- An exact-time, thread-safe state-at cache that coalesces concurrent requests
  for the same satellite and time.
- Focused tests for orbital propagation and cache semantics.

The implementation uses Java 21 and Maven. From this directory, run:

    mvn test

Angles are radians, distances are metres, time is seconds, and the standard
gravitational parameter is in m^3/s^2. Only ideal two-body elliptic orbits
(0 <= eccentricity < 1) are supported in this layer. Perturbations and
manoeuvres are outside the current model.

The Python implementation remains the behavioural reference while the Java
port is developed. Numerical comparisons should use identical orbital
elements and elapsed-time inputs; the two languages' math libraries may differ
slightly in their final floating-point rounding.
