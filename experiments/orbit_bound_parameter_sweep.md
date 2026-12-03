# PR #10 / PR #11 orbital-bound parameter sweep

This experiment maps how the PR #11 implicit relative-separation bound changes coarse-screening work across inclination, eccentricity, and phase offset. It extends the controlled encounter experiments in PRs #14 and #15. It changes no production simulator code.

## Reproduction

From the repository root:

```bash
PYTHONPATH=src python experiments/parameter_sweep.py --repeats 3 > parameter_sweep_results.json
PYTHONPATH=src python experiments/parameter_sweep.py --refine-selected --repeats 3 > parameter_sweep_refinement_results.json
```

The first command runs the 81-case coarse-screening grid. The second runs full coarse screening and refinement for eight representative cases. `--quick` runs a smaller smoke-test subset. Both commands emit JSON, which can be retained using the redirections shown above.

The PR #10 and PR #11 bounds are reconstructed in `controlled_orbit_encounters.py`, and PR #11 calls the prototype's `_implicit_relative_separation_bound` helper. The later precondition-skip experiment is excluded. The hybrid policy (PR #11 coarse, PR #10 refinement) has the same coarse pass as PR #11, so the dense sweep compares PR #10 and PR #11 once each; the selected full-refinement subset compares all three policies.

## Construction

All cases use two-body Kepler propagation and the same nominal 700 km periapsis altitude:

- Earth gravitational parameter: 3.986004418e14 m³/s².
- First orbit semi-major axis: Earth radius + 700 km.
- Second orbit semi-major axis: 30 m larger.
- The second orbit's eccentricity is adjusted slightly so both orbits retain the same periapsis radius. The `nominal_eccentricity` label is the first orbit's eccentricity; the actual first and second eccentricities are included in the JSON.
- Inclinations: 53° and 53° + Δi, with Δi in {0°, 0.01°, 0.05°, 0.1°, 0.25°, 0.5°, 1°, 2°, 5°}.
- RAAN: 17°; argument of periapsis: 0°.
- The nominal encounter epoch is day 3.5. Both spacecraft are at periapsis at that epoch when the phase bias is zero.
- Nominal along-track offsets are 0 m plus an eccentricity-dependent near-boundary offset (200 m at e=0, 250 m at e=0.1, 300 m at e=0.2) and a 750 m offset.
- Seven-day detector horizon; 10 s coarse tolerance; 0.625 s refinement tolerance; 1e-6 m numerical margin; 200,000 interval budget.
- Each satellite uses the deployed 5,000 m² projected-area envelope. The circular-equivalent pair contact distance is approximately 79.788 m.

The nominal along-track offset is used to initialize mean-anomaly bias; it is **not** the measured minimum separation. Relative orbital drift changes the closest approach. The JSON therefore records an independent sampled closest-approach result over one first-orbit period centered on the designed encounter epoch. This is a numerical classification check for these cases, not a proof of the minimum over the full seven-day horizon or a formal guarantee for arbitrary trajectories.

## Coarse-screening results

All 81 cases produced identical coarse candidate-interval outputs under PR #10 and PR #11. The grid contained 27 sampled geometric contacts (zero phase offset) and 54 sampled near misses. The near-boundary cases had measured closest approaches of approximately 83.9 m (nominal e=0), 97.4 m (e=0.1), and 103.7 m (e=0.2), just outside the 79.788 m pair threshold. The farther near misses were approximately 389–612 m.

Median reduction in coarse interval examinations from PR #10 to PR #11, across the three phase offsets for each eccentricity:

| Inclination difference | nominal e=0 | nominal e=0.1 | nominal e=0.2 |
| ---: | ---: | ---: | ---: |
| 0° | 58.3% | 61.2% | 68.5% |
| 0.01° | 62.4% | 68.5% | 75.2% |
| 0.05° | 58.9% | 66.4% | 74.2% |
| 0.1° | 58.2% | 59.7% | 72.7% |
| 0.25° | 55.7% | 54.1% | 61.4% |
| 0.5° | 53.9% | 51.3% | 52.5% |
| 1° | 47.4% | 45.0% | 45.1% |
| 2° | 27.8% | 41.2% | 41.4% |
| 5° | 15.4% | 28.3% | 32.7% |

Across all 81 cases, the median reduction was **55.5%** (range **15.2–75.3%**). Median coarse propagation-call reduction was approximately **53.9%**. The median interval reduction was similar for the sampled contact and near-miss subsets: 54.2% for contacts and 55.7% for near misses.

The main pattern is a gradual weakening as the inclination difference grows, not a sharp cutoff. The implicit bound still reduced coarse work at 5° in every eccentricity group, but the reduction was much smaller than at sub-degree differences. Increasing nominal eccentricity strengthened the reduction in several low-inclination bands, but the effect is not uniform enough to infer a simple eccentricity rule.

Timing was collected once per policy and case in this 81-case sweep. PR #11 was faster in 52 of 81 measured coarse passes, but one timing sample per case is too noisy to support a wall-clock policy decision. Interval and propagation-call counts are the stronger result.

## Full refinement checks

Eight representative cases were run through the complete coarse + refinement pipeline under all three policies. All eight produced identical candidate and refined interval outputs under PR #10, PR #11, and the hybrid.

For the six contact cases, PR #11 reduced coarse interval examinations by:

| Inclination difference | nominal e=0 | nominal e=0.1 | nominal e=0.2 |
| ---: | ---: | ---: | ---: |
| 0.1° | 58.1% | 59.6% | 72.6% |
| 5° | 15.4% | 28.2% | 32.8% |

Refinement interval examinations were identical between PR #10 and PR #11 in all six contact cases: 50 or 46 at 0.1°, and 18 at 5°, depending on eccentricity. PR #11 therefore saved coarse work but did not prune additional refinement work in this sample. The hybrid retained PR #11's coarse counts while using PR #10 for refinement.

The two selected near misses add a useful distinction:

- At nominal e=0 and 0.1° inclination difference, the measured closest approach was 83.9 m. Both policies proved the pair clear without candidate intervals (4,517 → 1,881 coarse interval examinations).
- At nominal e=0.2 and 0.1° difference, the measured closest approach was 103.7 m. Both policies retained candidate intervals; refinement returned 15 leaves under each policy (7,885 → 2,155 coarse interval examinations). This is a false-positive candidate result, not a classified collision.

As before, geometric contact does not imply a significant/high-energy collision. No energy threshold is applied here.

## Interpretation

1. **PR #11's coarse-screening benefit is not restricted to near misses.** It reduced coarse interval work substantially in the sampled contact cases too.
2. **Inclination remains the strongest visible modifier.** Savings are largest at small inclination differences and decline progressively as the planes diverge; 5° still shows measurable but smaller reductions.
3. **Eccentricity does not remove the benefit.** In this controlled family, e=0.1–0.2 often produced larger coarse reductions than circular cases, especially at very small inclination differences.
4. **The refinement-stage limitation remains.** PR #11 did not reduce refinement interval counts in the selected contact cases. The hybrid avoids using the implicit solve during refinement.
5. **There is no defensible conditional-policy threshold yet.** The sweep suggests a continuous trend, and one-repetition timings are not sufficient to choose a wall-clock crossover. This remains an algorithm experiment, not a production recommendation.

## Measurement limitations

- Measurements used the uploaded PR #12 prototype source and a local reconstruction of the PR #14 / PR #15 comparison harness and PR #10 / PR #11 bounds; the complete PR #15 branch was not checked out byte-for-byte in the measurement environment.
- The dense 81-case sweep used one timing repetition per policy/case. Counts are more reliable than elapsed times.
- Full refinement was run only for the eight listed cases, also with one repetition.
- The reference closest-approach check is sampled and spans one first-orbit period around the designed epoch, not the entire seven-day detector horizon.
- The model includes only two-body Kepler propagation. It excludes J2, drag, SRP, manoeuvres, collision cascades, and debris evolution.
- No exhaustive constellation run was performed.
