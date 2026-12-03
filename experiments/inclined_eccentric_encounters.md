# Extended controlled encounters: inclination and eccentricity

This experiment extends [the circular, coplanar controlled encounter benchmark](controlled_orbit_encounters.md). It tests whether the PR #11 implicit relative-separation bound retains its coarse-screening advantage when orbital planes differ and/or orbits are eccentric.

## Reproduction

From the repository root:

```bash
PYTHONPATH=src python experiments/extended_orbit_encounters.py
```

The script imports the comparison harness and reconstructed PR #10 / PR #11 bounds from `controlled_orbit_encounters.py`. It defaults to five timing repetitions per policy and emits JSON metrics. It changes no production simulator code.

The experiment was run against the uploaded PR #12 prototype source, using a local reconstruction of the PR #14 comparison harness and the PR #11 implicit-separation helper. The PR #10 and PR #11 outer acceleration-bound functions were reconstructed from their respective implementations. The extended script is committed for reproducibility, but the complete GitHub branch was not checked out byte-for-byte in the measurement environment.

## Configuration and construction

- Earth gravitational parameter: 3.986004418e14 m³/s².
- Nominal periapsis radius: Earth radius + 700 km.
- RAAN: 17°; argument of periapsis: 0°.
- Equal-μ Kepler orbits.
- Seven-day screening horizon.
- Deployed collision envelope: 5,000 m² projected area per satellite; circular-equivalent pair contact distance approximately 79.788 m.
- Coarse screening tolerance: 10 s.
- Refinement tolerance: 0.625 s.
- Numerical margin: 1e-6 m.
- Maximum intervals per phase: 200,000.

The inclination cases place both orbits on the same ascending-node line. For zero phase bias, both spacecraft pass through the common periapsis point at the designed encounter epoch. Inclination differences therefore produce controlled plane-crossing encounters with different relative velocities.

The eccentricity cases keep the periapsis radius fixed while changing eccentricity and semi-major axis. Both spacecraft are at their common periapsis point at the designed epoch. Mixed cases combine eccentricity differences with inclination differences.

Near misses use a small mean-anomaly bias. The eccentric near miss uses two otherwise identical e=0.1 orbits with a phase bias, so the trajectories remain distinct rather than crossing at a shared periapsis.

An independent sampled closest-approach search covers one complete orbital period around the designed epoch. This is a numerical classification check for these controlled cases, not a formal guarantee for arbitrary trajectories.

## Results

All 14 cases returned identical candidate-interval tuples and identical refined-interval tuples under:
- PR #10 for coarse screening and refinement;
- PR #11 for both phases;
- PR #11 for coarse screening and PR #10 for refinement (hybrid).

### Inclined-plane contacts

| Inclination difference | PR #10 coarse bound calls | PR #11 coarse bound calls | PR #10 total state calls | PR #11 total state calls |
| --- | ---: | ---: | ---: | ---: |
| 0.1° | 7,783 | 4,899 | 65,670 | 59,902 |
| 5° | 4,963 | 4,619 | 16,886 | 16,198 |
| 20° | 4,867 | 4,855 | 16,070 | 16,046 |
| 60° | 4,211 | 4,211 | 14,630 | 14,630 |

The tighter bound's effect falls away as the orbital planes diverge. At 60° there is no reduction at all. Even at 0.1°, the coarse interval reduction does not translate into a wall-clock win: median total time across coarse screening and refinement was approximately 0.200 s for PR #10, 0.327 s for PR #11 throughout, and 0.218 s for the hybrid.

### Eccentric contacts

| Eccentricities (first / second) | PR #10 coarse bound calls | PR #11 coarse bound calls | PR #10 total state calls | PR #11 total state calls |
| --- | ---: | ---: | ---: | ---: |
| 0 / 0.05 | 959 | 935 | 1,978 | 1,930 |
| 0 / 0.1 | 955 | 951 | 1,970 | 1,962 |
| 0.05 / 0.15 | 919 | 903 | 1,898 | 1,866 |
| 0.1 / 0.2 | 911 | 911 | 1,882 | 1,882 |

Mixed eccentric/inclined contacts also showed no meaningful coarse-screening reduction. In these cases the PR #11 implicit solver adds work without eliminating significant numbers of intervals.

### Near misses

| Case | Closest approach | PR #10 coarse calls | PR #11 coarse calls | Reduction |
| --- | ---: | ---: | ---: | ---: |
| Circular, coplanar, phase bias 2e-5 rad | 141.8 m | 16,383 | 2,047 | 87.5% |
| Circular, coplanar, phase bias 1e-4 rad | 708.8 m | 8,191 | 2,047 | 75.0% |
| Circular, 5° inclination difference, phase bias 2e-5 rad | 141.6 m | 4,055 | 3,531 | 12.9% |
| Eccentric, both e=0.1, phase bias 2e-5 rad | 142.5 m | 16,383 | 2,047 | 87.5% |

All four near misses were proven clear by both algorithms; neither produced candidate intervals or refinement work.

For the coplanar circular 141.8 m near miss, median coarse-screening time fell from approximately 0.117 s to 0.035 s. For the eccentric 142.5 m near miss, it fell from approximately 0.128 s to 0.035 s. The inclined 141.6 m near miss is a counterexample: despite 12.9% fewer coarse intervals and propagation calls, PR #11 took about 0.040 s versus 0.028 s for PR #10.

### Refinement and hybrid policy

As in the earlier controlled experiment, PR #11 did not reduce refinement interval counts in any case. For the contact cases, it repeatedly invokes the implicit solver during refinement without pruning additional work.

Using PR #11 only during coarse screening and PR #10 during refinement avoids that refinement overhead. However, the hybrid is not a general wall-clock win for contacts: its extra coarse-bound calculations still cost more than the propagation calls they save in most of these cases. For near misses, there is no refinement phase, so the hybrid naturally behaves like PR #11.

## Interpretation

1. **The PR #11 bound is highly effective for proving clear, near-coplanar near misses.** The 75–87.5% reduction in coarse interval work persisted for both circular and eccentric examples.
2. **The advantage weakens as the orbital planes diverge.** A 5° inclined near miss showed only a 12.9% reduction and was slower in wall-clock time; the 60° contact showed no reduction.
3. **Eccentricity alone does not appear to remove the benefit.** The eccentric near miss behaved much like the circular coplanar case. But eccentric contact cases offered little opportunity for additional pruning.
4. **The implicit solve is poorly placed in refinement.** It does not reduce refinement intervals in this dataset and increases refinement time.
5. **The hybrid is a useful diagnostic policy, not yet a production recommendation.** It preserves the reduced coarse propagation counts but the additional bound work often outweighs those savings for actual contacts.

The strongest signal so far is that PR #11 is particularly valuable when the detector can prove a pair clear and the relative geometry remains sufficiently close for the implicit separation bound to tighten the acceleration limit. The current tests are deliberately constructed examples, not a statistically representative distribution of constellation encounters.

No exhaustive constellation run was performed. Geometric contact labels do not imply significant/high-energy collisions. The reference closest-approach routine is sampled and is used only as a check on these designed cases.
