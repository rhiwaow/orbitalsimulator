# Orbital Simulator

A project for modelling ideal two-body orbital motion and screening possible
satellite encounters.

## Java implementation

The initial Java implementation lives in [java/](java/). It uses Java 21 and
Maven:

    cd java
    mvn test

The Java port is being developed as a separate implementation so it can be
validated against the Python reference algorithms without disturbing the
existing experiments.
