package org.orbitalsimulator;

/** Position and velocity in an inertial Cartesian frame. */
public record OrbitState(Vector3 positionM, Vector3 velocityMS) {
}
