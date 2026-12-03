# Controlled Kepler-orbit encounter experiment

This experiment compares the PR #10 and PR #11 conservative acceleration bounds on deliberately constructed orbit pairs. It bypasses constellation generation, failure selection, and candidate-pair sampling.

## Reproduction

From the repository root:

```bash
PYTHONPATH=src python experiments/controlled_orbit_encounters.py
```

The script runs five timing repetitions per policy and reports median elapsed times. It instruments interval-bound invocations, implicit-solver calls, and `KeplerOrbit.state_at` calls without enabling the optional profiling counters.

The PR #10 bound is reconstructed from the PR #10 implementation. The PR #11 bound is reconstructed from the PR #11 implementation and calls the repository's `_implicit_relative_separation_bound` helper. The script intentionally excludes the later, unmerged implicit-solver precondition-skip experiment. It temporarily monkeypatches private functions for measurement; it does not change production code.

## Scenario construction

All pairs use two circular, coplanar Kepler orbits:

- Earth gravitational parameter: 3.986004418e14 m³/s².
- Nominal altitude: 700 km.
- Inclination: 53°.
- RAAN: 17°.
- Eccentricity: 0.
- Seven-day propagation horizon.
- Mean anomalies chosen so conjunction occurs near day 3.5.
- Deployed collision envelope: 5,000 m² projected area per satellite, represented by circular-equivalent radii. Pair contact distance: 79.788456 m.

Seven cases vary semi-major-axis difference from 10 m to 300 m. Three additional cases use a 30 m semi-major-axis difference and vary the initial phase bias. The independent reference closest-approach routine uses 20-second sampling followed by its local-minimum refinement. For these circular coplanar cases, the designed conjunction geometry also gives an easily interpretable closest separation.

This is a deliberately controlled family, not a representative sample of the full constellation.

## Results

All ten cases returned exactly identical coarse candidate tuples and exactly identical refined candidate tuples under PR #10, PR #11, and the hybrid policy (PR #11 for coarse screening, PR #10 for refinement).

| Case | Reference minimum | Contact? | PR #10 coarse intervals | PR #11 coarse intervals | Reduction |
| --- | ---: |:---:| ---: | ---: | ---: |
| Δa = 10 m | 10 m | yes | 10,747 | 4,187 | 61.0% |
| Δa = 30 m | 30 m | yes | 6,283 | 2,723 | 56.7% |
| Δa = 60 m | 60 m | yes | 5,107 | 2,295 | 55.1% |
| Δa = 80 m | 80 m | no | 4,719 | 2,063 | 56.3% |
| Δa = 100 m | 100 m | no | 4,567 | 2,051 | 55.1% |
| Δa = 150 m | 150 m | no | 4,407 | 2,047 | 53.6% |
| Δa = 300 m | 300 m | no | 3,951 | 2,047 | 48.2% |
| Δa = 30 m, phase bias 2e-5 rad | 30 m | yes | 6,281 | 2,723 | 56.6% |
| Δa = 30 m, phase bias 5e-5 rad | 30 m | yes | 6,279 | 2,723 | 56.6% |
| Δa = 30 m, phase bias 1e-4 rad | 30 m | yes | 6,283 | 2,725 | 56.6% |

Across the ten cases, coarse interval examinations fell from 58,624 to 25,584 (56.4%). Coarse propagation calls fell from 132,530 to 66,450. Total propagation calls, including refinement, fell from 534,210 to 468,130 (12.4%).

### Refinement

Refinement interval examinations were identical in every case. Across the six contact cases, the PR #11 bound invoked the implicit solver 78,812 times during refinement—almost once per refinement interval—without reducing the number of intervals or refined leaves.

That is the key cost: PR #11's implicit solve is useful for pruning coarse intervals, but in this controlled set it adds substantial work during refinement without pruning any additional refinement work.

### Timing

Median elapsed times (seconds) from five repetitions per case, summed across the ten cases:

| Policy | Coarse screening | Refinement | Total |
| --- | ---: | ---: | ---: |
| PR #10 in both phases | 0.439 | 1.122 | 1.561 |
| PR #11 in both phases | 0.447 | 2.000 | 2.447 |
| PR #11 coarse, PR #10 refinement | 0.445 | 1.113 | 1.558 |

The PR #11-only policy was about 57% slower in this combined set, almost entirely because refinement became more expensive. The hybrid policy recovered the PR #10 timing while retaining PR #11's reduced coarse interval and propagation counts. Timing differences are small absolute values and machine-specific; counts are the more robust result.

## Interpretation

1. PR #11's implicit bound generalizes across this family of deliberately close, same-plane circular encounters: it reduced coarse interval examinations by 48–61%, for both contacts and near misses.
2. It did not reduce refinement work in any of these cases.
3. Applying PR #11 indiscriminately to refinement is counterproductive here: it performs thousands of implicit solves that do not reduce refinement intervals.
4. A phase-specific policy—PR #11 during coarse screening and PR #10 during refinement—is a promising experiment. It preserved exact candidate/refinement outputs and recovered approximately PR #10's measured total runtime in this dataset.
5. The hybrid result is not yet a production recommendation. These ten pairs share one simple orbital family; inclined-plane crossings, eccentric orbits, different relative geometries, and the batch-derived encounter remain to be tested.

No exhaustive constellation run was performed. No collision-energy or significance classification is implied by the geometric contact labels. The reference closest-approach search is sampled and is not a formal guarantee for arbitrary trajectories.
