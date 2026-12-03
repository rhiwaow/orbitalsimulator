# PR #11 bound comparison: sampled batch contact pair

This experiment compares the PR #10 relative-acceleration bound with the PR #11 implicit relative-separation bound on one batch same-plane pair that produces sampled geometric contact.

## Reproduction context

- Repository source baseline: PR #12 head `c0e50873d83edde53766667e3e23a2bee59183ce`.
- Local source: uploaded `orbitalsimulator-profiling-precheck-experiment.zip` archive, including optional profiling counters and the safe implicit-solver precondition skip.
- Constellation/failure scenario: seed 42, 5,000 batch failures.
- Pair selection: reservoir sample of 1,000 same-plane candidate pairs, seed 43; the selected pair was sample index 689.
- Pair: satellite IDs 371155 and 371162, plane 760, slots 10095 and 10102, deployment batch 79.
- Collision geometry: deployed envelope, 5,000 m² projected area per satellite (circular-equivalent pair contact distance approximately 79.79 m).
- Horizon: 604,800 s (seven days).
- Coarse screening tolerance: 10 s.
- Refinement tolerance: 0.625 s.
- Numerical margin: 1e-6 m.
- Per-pass interval budget: 200,000.

## Results

| Measurement | PR #10 bound | PR #11 bound |
| --- | ---: | ---: |
| Coarse intervals examined | 4,979 | 2,243 |
| Coarse candidate intervals | 92 | 92 |
| Refinement intervals examined | 2,850 | 2,850 |
| Refined candidate intervals | 1,468 | 1,468 |

PR #11 reduced coarse interval examinations by 54.96%. Both versions returned exactly equal coarse candidate interval tuples and exactly equal refined candidate interval tuples.

The PR #11 coarse profile recorded 2,240 implicit-bound calls, of which 1,729 succeeded. The PR #10 comparison used the PR #10 bound implementation directly. The safe precondition skip did not trigger for this particular pair.

The closest sampled point among the refined intervals was at approximately 267,544.47 s, with separation 66.31 m and relative speed 0.03497 m/s. This is a sampled geometric contact under the chosen deployed circular-equivalent envelopes. It is not a classification of collision significance or energy.

## Timing

Five unprofiled coarse-screening repetitions gave:

| Version | Median elapsed time |
| --- | ---: |
| PR #10 bound | 0.04193 s |
| PR #11 bound | 0.04190 s |

These timings are effectively indistinguishable at this scale. The implicit solve's extra arithmetic offsets much of the reduction in interval work for this pair. Refinement timings were also noisy and are not used to claim a speedup.

## Interpretation

This is evidence that PR #11 can substantially reduce the *number of coarse intervals examined* for a close same-plane batch encounter, while preserving the exact candidate/refinement outputs in this case.

It did not reduce refinement work for this pair: the same 92 coarse candidates led to the same 2,850 refinement examinations and 1,468 refined leaves. It also did not produce a measurable wall-clock improvement in this small isolated run.

This is one deliberately selected pair, not a representative workload sample. It does not justify extrapolating a 55% reduction to the complete simulation or changing the earlier 2–3 hour exhaustive-run estimate. More contact-producing and near-miss pairs should be profiled before drawing broader conclusions.

## Validation

The uploaded profiling/precheck source archive passed its test suite locally: 53 tests and 20 subtests passed. The PR #10 and PR #11 pair comparison was performed against the same orbit pair and configuration. No exhaustive constellation simulation was run.
