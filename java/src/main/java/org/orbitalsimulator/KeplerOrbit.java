package org.orbitalsimulator;

/** Classical elements for an elliptic two-body orbit at an epoch. */
public record KeplerOrbit(
        double semiMajorAxisM,
        double eccentricity,
        double inclinationRad,
        double raanRad,
        double argumentOfPeriapsisRad,
        double meanAnomalyAtEpochRad,
        double muM3S2) {

    public KeplerOrbit {
        double[] values = {semiMajorAxisM, eccentricity, inclinationRad, raanRad,
                argumentOfPeriapsisRad, meanAnomalyAtEpochRad, muM3S2};
        for (double value : values) {
            if (!Double.isFinite(value)) {
                throw new IllegalArgumentException("all orbital elements must be finite");
            }
        }
        if (semiMajorAxisM <= 0.0) {
            throw new IllegalArgumentException("semiMajorAxisM must be positive");
        }
        if (eccentricity < 0.0 || eccentricity >= 1.0) {
            throw new IllegalArgumentException("eccentricity must be in [0, 1) for an elliptic orbit");
        }
        if (muM3S2 <= 0.0) {
            throw new IllegalArgumentException("muM3S2 must be positive");
        }
    }

    /** Mean angular motion in radians per second. */
    public double meanMotionRadS() {
        return Math.sqrt(muM3S2 / Math.pow(semiMajorAxisM, 3.0));
    }

    /** Orbital period in seconds. */
    public double periodS() {
        return (2.0 * Math.PI) / meanMotionRadS();
    }

    /** Propagate from the element epoch by elapsedSeconds. */
    public OrbitState stateAt(double elapsedSeconds) {
        if (!Double.isFinite(elapsedSeconds)) {
            throw new IllegalArgumentException("elapsedSeconds must be finite");
        }

        double meanAnomaly = Math.IEEEremainder(
                meanAnomalyAtEpochRad + meanMotionRadS() * elapsedSeconds, Math.tau);
        double eccentricAnomaly = solveKepler(meanAnomaly, eccentricity);

        double cosE = Math.cos(eccentricAnomaly);
        double sinE = Math.sin(eccentricAnomaly);
        double beta = Math.sqrt(1.0 - eccentricity * eccentricity);

        double xP = semiMajorAxisM * (cosE - eccentricity);
        double yP = semiMajorAxisM * beta * sinE;
        double velocityScale = meanMotionRadS() * semiMajorAxisM
                / (1.0 - eccentricity * cosE);
        double vxP = -velocityScale * sinE;
        double vyP = velocityScale * beta * cosE;

        // Rz(RAAN) * Rx(inclination) * Rz(argument of periapsis).
        double cosO = Math.cos(raanRad), sinO = Math.sin(raanRad);
        double cosI = Math.cos(inclinationRad), sinI = Math.sin(inclinationRad);
        double cosW = Math.cos(argumentOfPeriapsisRad);
        double sinW = Math.sin(argumentOfPeriapsisRad);

        double pX = cosO * cosW - sinO * sinW * cosI;
        double pY = sinO * cosW + cosO * sinW * cosI;
        double pZ = sinW * sinI;
        double qX = -cosO * sinW - sinO * cosW * cosI;
        double qY = -sinO * sinW + cosO * cosW * cosI;
        double qZ = cosW * sinI;

        Vector3 position = new Vector3(
                pX * xP + qX * yP, pY * xP + qY * yP, pZ * xP + qZ * yP);
        Vector3 velocity = new Vector3(
                pX * vxP + qX * vyP, pY * vxP + qY * vyP, pZ * vxP + qZ * vyP);
        return new OrbitState(position, velocity);
    }

    private static double solveKepler(double meanAnomalyRad, double eccentricity) {
        if (eccentricity == 0.0) return meanAnomalyRad;

        double estimate = eccentricity < 0.8
                ? meanAnomalyRad
                : Math.copySign(Math.PI, meanAnomalyRad == 0.0 ? 1.0 : meanAnomalyRad);
        for (int iteration = 0; iteration < 50; iteration++) {
            double residual = estimate - eccentricity * Math.sin(estimate) - meanAnomalyRad;
            double derivative = 1.0 - eccentricity * Math.cos(estimate);
            double correction = residual / derivative;
            estimate -= correction;
            if (Math.abs(correction) <= 1e-13) return estimate;
        }
        throw new ArithmeticException("Kepler equation solver did not converge");
    }
}
