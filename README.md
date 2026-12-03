# Orbital Simulator

A reusable orbital encounter and collision simulation project.

## Collision geometry convention

CollisionBody.from_projected_area(A) interprets A as the projected
cross-sectional area of **one satellite** and converts it to a circular-
equivalent radius:

r = sqrt(A / pi)

Two satellites touch/overlap when their centre-to-centre separation is less
than or equal to the sum of their individual radii:

d <= r1 + r2

The current working values are 80 m² per stowed satellite and 5,000 m² per
deployed satellite. For equal satellites this gives centre-distance limits
of approximately 10.09 m and 79.79 m, respectively.

These are modelling assumptions, not verified physical dimensions. If the
80 m² and 5,000 m² values were intended to describe an already-combined
pairwise collision cross-section instead, the input convention must be changed
rather than applying the radii twice.

## Orbital propagation baseline

KeplerOrbit represents an elliptic orbit using classical orbital elements
at an epoch. state_at(elapsed_s) returns inertial Cartesian position and
velocity, using the supplied gravitational parameter.

- Angles are radians; distance is metres; time is seconds.
- Mean motion is derived from the semi-major axis, so differences in
  semi-major axis naturally produce phase drift.
- Propagation is ideal two-body Kepler motion only.
- Perturbations, manoeuvres, and debris evolution are not implemented.
- Only elliptic orbits (0 <= eccentricity < 1) are supported.

This is the reference propagator for validating later high-throughput
propagation and encounter-detection algorithms.

## Reference encounter search

find_closest_approach samples the relative trajectory at intervals no
larger than the caller-supplied max_step_s, identifies sampled local
minima, and refines each bracketed minimum with golden-section minimisation.
It also considers both ends of the requested closed time interval.

The result includes the time and distance of the selected closest approach,
relative speed at that time, the sum of the two individual collision radii,
and whether the circular-equivalent envelopes touch or overlap.

**Resolution limitation:** this is a reference search, not a conservative
collision guarantee. If multiple extrema occur between adjacent samples, a
narrow minimum can be missed. The caller must choose a sufficiently small
step for the orbital cases being studied.

## Conservative interval screening

find_collision_candidate_intervals provides a separate conservative
screening path. For each interval it evaluates the relative state at the
midpoint and compares the straight-line relative trajectory against a bound
on the curvature of the true relative trajectory.

For each elliptic Kepler orbit, the acceleration magnitude is bounded by
mu / (a * (1 - e))^2, because the orbital radius cannot fall below
periapsis. The sum of the two individual bounds provides a global upper
bound on relative acceleration.

For equal-gravitational-parameter orbits, the implementation can sometimes
derive a much tighter bound. It first solves an implicit inequality for the
maximum relative separation D over the interval:

    D >= |p| + |v| * h + mu * D * h^2 / (rp - D)^3

Here p and v are relative position and velocity at the interval midpoint,
h is the half-interval duration, and rp is the smaller periapsis radius.
This bound uses the fact that nearby satellites experience nearly the same
central gravitational acceleration. Once D is bounded below rp, the
gravity-field Jacobian gives a relative-acceleration bound of
2 * mu * D / (rp - D)^3. The implementation uses the smaller of this and
the original global bound. If a safe solution cannot be established, it
falls back to the global bound.

Over a half-interval of duration h, the maximum position deviation from the
midpoint tangent line is bounded by 0.5 * A_max * h^2. The implementation
subtracts this allowance from the minimum separation of the tangent-line
segment. If the resulting lower bound is greater than the pair contact
distance (plus a numerical margin), the interval is proven clear under the
stated model and can be discarded.

Intervals that cannot be proven clear are bisected. At the requested time
tolerance they are returned as candidate intervals, not automatically
declared collisions. This intentionally permits false positives rather than
silently discarding a possible contact. If the interval-work budget is
exhausted, the function raises an error instead of returning an incomplete
result as if it were clear.

The geometric bound is conservative in exact arithmetic for ideal two-body
Kepler motion. The configurable numerical margin is a practical floating-
point guard, **not** a formal interval-arithmetic proof of all numerical
rounding errors. Perturbations and manoeuvres are outside this bound.

This function screens for possible envelope contact; it does not yet compute
the first contact time, classify collision energy, or replace the reference
closest-approach result.

## Tests

From the repository root:

    PYTHONPATH=src python -m unittest discover -s tests -v

## First-contact resolution

find_first_contact first screens the requested interval using the conservative
candidate detector. It then recursively refines the retained candidate
intervals using a finer time tolerance (one sixteenth of the screening
tolerance by default). The refinement operation has a shared interval-work
budget, and raises rather than returning an incomplete result if that budget
is exhausted.

Refined candidates are examined chronologically. If a candidate contains a
sampled position inside the pair collision envelope, the function returns a
bracket from that candidate's start to the earliest sampled inside point.
This bracket is no wider than the refinement tolerance. If contact is already
present at the requested start, the function returns the zero-width bracket
at that instant without subdividing the interval.

The result also includes all unresolved candidate intervals before the
observed contact bracket. Such an interval may contain an unsampled tangency
or a short contact. The observed bracket can therefore be called a bracket
for the globally earliest possible contact only when
ContactSearchResult.has_globally_earliest_contact_bracket is true. That
property does not claim an exact contact timestamp: it means all earlier
candidate intervals have been proven clear, and the reported bracket encloses
the earliest contact.

If no sampled contact is found, all remaining candidates are reported as
unresolved; they are not treated as proof of no contact. If conservative
screening and refinement return no candidates, the result reports no possible
contact under the screening bound (subject to the floating-point qualification
above). The interval budget applies separately to initial screening and the
refinement pass.


## Representative constellation prototype

The constellation generator builds the representative four-group configuration as 1,544 orbital planes containing 998,240 satellite slots. The satellite population is kept implicit: the model stores plane parameters and slot ranges, then materializes only the failed satellites selected for a scenario.

The baseline shell configuration is:

| Group | Altitude (km) | Inclination (degrees) | Shells | Planes per shell | Satellites per plane |
| --- | ---: | ---: | ---: | ---: | ---: |
| G1 | 686–718 | 29.32–30.50 | 25 | 30 | 333 |
| G3 | 707–744 | 97.13–98.22 | 22 | 1 | 11,131 |
| G2 | 946–978 | 29.36–30.50 | 25 | 30 | 333 |
| G4 | 967–1,002 | 99.36–99.45 | 22 | 1 | 11,539 |

Shell altitude and inclination are distributed evenly across each group's ranges. Prograde planes have evenly spaced RAANs with a seeded shell offset; each retrograde shell has one seeded random RAAN. Each plane receives one nominal eccentricity, argument of periapsis, and mean-anomaly offset. Satellite slots are evenly phased in mean anomaly within their plane.

The working orbital-uncertainty defaults are eccentricity 0.0001–0.001 per plane and an individual semi-major-axis deviation of ±1 km. Individual eccentricity, periapsis, inclination, and RAAN deviations are configurable and default to zero. These are scenario assumptions, not verified insertion tolerances.

### Failure scenarios

Two deterministic 5,000-failure scenarios are generated:

- **Random:** 5,000 satellite slots selected uniformly without replacement.
- **Batch:** deployment groups of 15 neighbouring slots in one plane, with 3–10 failed slots selected from each group. The final batch is clipped to reach exactly 5,000 failures. Deployment windows do not overlap within a plane, but multiple batches may be assigned to the same plane.

Only failed satellites are collision targets in this initial dead-satellite baseline. The surviving members of a deployment batch remain represented in the batch metadata but are not included as collision targets.

### Conservative plane interaction graph

`build_plane_interaction_graph` first builds a static graph of geometrically compatible plane pairs. Each plane is represented by a radial envelope derived from its semi-major-axis and eccentricity uncertainty.

For non-parallel planes, the intersection line has two antipodal nodes. The filter expands each node by a finite-radius angular neighbourhood. For plane angle `theta`, minimum possible orbital radius `r_min`, and pair contact distance `R`, the half-angle is bounded by:

```
delta = asin(R / (r_min * sin(theta)))
```

The radial ranges of both orbits are then bounded over those node neighbourhoods, including argument-of-periapsis uncertainty. A plane pair is retained if the two radial intervals can approach within `R` at either node.

Nearly parallel planes, neighbourhoods too wide for a useful node bound, and any non-zero inclination/RAAN uncertainty use the broader full radial-envelope fallback. Every plane also has a self-edge for within-plane pairs. The graph is a conservative broad phase: it can retain false positives, but it must not discard a possible encounter under the configured ideal-orbit and uncertainty assumptions. It does not account for satellite phase; the temporal stage does that.

The scenario-specific graph combines the static plane edges with the failed satellites actually present in each plane. Candidate satellite pairs are generated lazily, without materializing the full pair list.

### End-to-end resource benchmark

Run from the repository root:

```bash
PYTHONPATH=src python -m orbitalsimulator.benchmark --sample-pairs 1000
```

The default takes a uniform reservoir sample of 1,000 same-plane pairs and 1,000 cross-plane pairs per scenario, so the more concentrated batch interactions are not hidden by the larger cross-plane population. Use `--sample-pairs 0` to process every graph-filtered pair. Other useful options include:

- `--geometry deployed|stowed|both`
- `--horizon-days 7`
- `--screening-tolerance-s 10`
- `--refinement-tolerance-s 0.625`
- `--max-intervals 200000`
- `--time-budget-s 60` (a soft limit checked between pairs; one pair can overrun it)
- `--no-refine` to measure the initial conservative screening stage only

The JSON report includes plane-pair and satellite-pair counts, work completed, candidate and unresolved pairs, interval-budget exhaustion, propagation-call count, elapsed time, and process peak resident memory.

A sampled run is an estimate, not a complete simulation. Even a complete run only establishes the result of the configured conservative screening and refinement stages. Remaining candidate intervals are unresolved rather than declared collisions. This prototype does not yet classify collision significance by relative energy, establish a global earliest contact across all pairs, generate debris, or model perturbations such as J2 and atmospheric drag.


## Local simulation runner

Run an exhaustive seven-day screening with live progress:

```bash
PYTHONPATH=src python -m orbitalsimulator.benchmark --sample-pairs 0 --progress
```

The runner writes its machine-readable JSON report to stdout. Use `--output run.json`
to save the same report to a file while retaining progress on stderr. The report
records the constellation and failure-scenario seeds, shell/model parameters,
collision geometry, simulation settings, and checked time interval so that a
run can be reconstructed.

The checked interval is a closed interval measured from the orbital epoch.
`--start-days` selects its start and `--horizon-days` its duration. For example,
to check days 3 through 4:

```bash
PYTHONPATH=src python -m orbitalsimulator.benchmark --sample-pairs 0 --progress \
    --start-days 3 --horizon-days 1 --output day-3-to-4.json
```

Use `--workers 5` to evaluate pairs in five separate worker processes (the default is one process). `--worker-batch-size 8` controls how many pairs are sent in each task. The pair stream remains lazy and only a bounded number of batches are in flight. Progress and aggregate counters are collected by the parent process. With multiprocessing, the soft time budget is checked before submitting more batches, so already-running batches can extend the run beyond the requested limit. The report records `peak_rss_mb` for the parent process and `peak_worker_rss_mb` for the maximum peak RSS reported by any worker process. These are per-process peaks, not a sum of simultaneous process memory.

For an exact `state_at` cache experiment, add `--cache-state-at --horizon-days 0.5`. The cache key is `(satellite_id, exact_elapsed_time)`. Each worker process owns an independent cache that persists across its assigned pair batches. To compare against one process-shared cache, use `--shared-cache-state-at` instead (the two modes are mutually exclusive). The shared mode uses a manager-backed dictionary and a process-shared lock; lookup, propagation on a miss, and insertion are serialized to prevent duplicate computation. This is intentionally a synchronization-heavy comparison, not an assumed performance improvement. Cache hits and misses are aggregated in the report. Worker RSS does not include the separate manager process.

For a thread-pool comparison with one in-process cache shared by all workers, use `--thread-cache-state-at` instead. This selects `ThreadPoolExecutor` rather than worker processes and shares an ordinary dictionary. Per-key in-flight futures prevent duplicate propagation for simultaneous requests without holding the cache lock while orbit propagation runs. The reported `peak_rss_mb` includes the shared cache because threads live in the parent process; `peak_worker_rss_mb` is zero because threads do not have separate process RSS. Python's GIL may limit speedup if orbit propagation is CPU-bound Python code, so this mode is an experiment rather than an assumed improvement.

Progress is emitted periodically to stderr (every 1,000 pairs or 5 seconds
by default; configure with `--progress-interval-pairs` and
`--progress-interval-seconds`). Sampled benchmark runs continue
to report their results at completion; live progress is intended for exhaustive
runs. The current runner does not yet persist resumable checkpoints or stop at
a detected contact. A sampled contact is a sampled point inside the geometric
envelope, not a fully resolved first-contact event; remaining candidate
intervals are reported as unresolved.
