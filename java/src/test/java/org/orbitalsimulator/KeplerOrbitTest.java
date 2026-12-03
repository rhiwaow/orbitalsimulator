package org.orbitalsimulator;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class KeplerOrbitTest {
    private static final double EARTH_MU = 3.986004418e14;

    @Test
    void circularEquatorialOrbitHasExpectedEpochState() {
        double a = 7_000_000.0;
        KeplerOrbit orbit = new KeplerOrbit(a, 0.0, 0.0, 0.0, 0.0, 0.0, EARTH_MU);
        OrbitState state = orbit.stateAt(0.0);
        assertEquals(a, state.positionM().x(), 1e-8);
        assertEquals(0.0, state.positionM().y(), 1e-8);
        assertEquals(0.0, state.positionM().z(), 1e-8);
        assertEquals(0.0, state.velocityMS().x(), 1e-12);
        assertEquals(Math.sqrt(EARTH_MU / a), state.velocityMS().y(), 1e-10);
        assertEquals(0.0, state.velocityMS().z(), 1e-12);
    }

    @Test
    void circularOrbitReturnsToEpochStateAfterOnePeriod() {
        KeplerOrbit orbit = new KeplerOrbit(
                7_000_000.0, 0.0, 0.0, 0.0, 0.0, 0.7, EARTH_MU);
        OrbitState initial = orbit.stateAt(0.0);
        OrbitState afterPeriod = orbit.stateAt(orbit.periodS());
        assertVectorEquals(initial.positionM(), afterPeriod.positionM(), 1e-7);
        assertVectorEquals(initial.velocityMS(), afterPeriod.velocityMS(), 1e-10);
    }

    @Test
    void rejectsNonEllipticAndNonFiniteInputs() {
        assertThrows(IllegalArgumentException.class, () -> new KeplerOrbit(
                7_000_000.0, 1.0, 0.0, 0.0, 0.0, 0.0, EARTH_MU));
        KeplerOrbit orbit = new KeplerOrbit(
                7_000_000.0, 0.1, 0.0, 0.0, 0.0, 0.0, EARTH_MU);
        assertThrows(IllegalArgumentException.class, () -> orbit.stateAt(Double.NaN));
    }

    private static void assertVectorEquals(Vector3 expected, Vector3 actual, double tolerance) {
        assertEquals(expected.x(), actual.x(), tolerance);
        assertEquals(expected.y(), actual.y(), tolerance);
        assertEquals(expected.z(), actual.z(), tolerance);
    }
}
