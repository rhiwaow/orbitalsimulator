package org.orbitalsimulator;

/** Immutable Cartesian vector. */
public record Vector3(double x, double y, double z) {
    public double norm() {
        return Math.sqrt(x * x + y * y + z * z);
    }
}
