# Joint likelihood fitting: reliability and verification

This pass fixes false numerical-derivative rejections in joint branch-length and
substitution-parameter fitting. It does not add topology restarts, increase search
budgets, change supported models, or establish global optimality. Public fitting
signatures and defaults are unchanged.

See [recorded outcomes and timing tables](RESULTS.md) for the saved-case summary.

## Development and testing plan

1. Reproduce the 30-tip search endpoint failure and 60-tip initial-fit failure
   with the preceding verifier, recording the actual failing check.
2. Separate optimizer convergence, finite results, numerical derivative resolution,
   analytic/numerical agreement, projected-gradient stationarity, feasible
   improvement, nonworsening, and flatness diagnostics.
3. Replace the single finite-difference step with bounded adaptive refinement.
   Select numerical steps without consulting the analytic gradient. Retain the
   existing acceptance thresholds and optimizer fallback.
4. Inject failures in tests, retain the existing independent likelihood/gradient
   references, refit the saved endpoint and all its NNI neighbors, and broaden
   coverage to larger and less balanced trees.
5. Measure complete fitting cost with isolated, single-threaded repetitions;
   publish both successful and unfinished cases. Execute the two affected
   tutorials and inspect their rendered output.

## Implementation contract

The old checker used one centered step of `5e-5 * max(1, abs(coordinate))`, only
checking interior coordinates. This is too coarse for some short fitted branches.
The new checker starts at that scale and halves it, using a centered stencil when
feasible or a second-order one-sided stencil near a bound. It checks boundary
coordinates too. It requires two consecutive stable refinements, with both the
change between numerical estimates and an arithmetic roundoff estimate at most
one tenth of the existing derivative tolerance. At most nine estimates are tried.
Unresolved numerical estimates cause rejection; agreement with the analytic score
never determines the chosen step.

The analytic/numerical agreement and projected-gradient thresholds remain
`max(1e-5, 10 * tol)`. Feasible-improvement and nonworsening thresholds remain
`1e-9`, and the existing wide-probe flatness threshold remains `1e-12`.
Stationarity and the decision to try the existing SLSQP fallback use a freshly
computed objective gradient, rather than the optimizer's cached gradient.
The initial flat-likelihood preflight remains in place.

For joint `fit_sequence_tree(..., full=True)` results, `solver['attempts']`
records each deterministic start and optimizer stage, and
`solver['verification']` describes the selected fit. Coordinate records identify
branch versus model coordinates, values, bounds, stencil, step, refinements,
numerical convergence, analytic score, discrepancy, and threshold. Rejected joint
fits raise the existing `ToytreeError` with a `diagnostics` attribute. Joint
search results retain later failures in `failure_diagnostics`, including cycle
and stage, while preserving the last verified tree/model pair. Initial failures
still raise because there is no verified fallback.

## Reproduction

Use the repository's `toytree-dev` environment. No external phylogenetic program
is required for these runs; existing reference-fixture tests remain in the suite.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python validation/joint_fit_reliability/study.py recovery
python validation/joint_fit_reliability/endpoint_refit.py
python validation/joint_fit_reliability/study.py broad
python validation/joint_fit_reliability/study.py benchmark
python validation/joint_fit_reliability/summarize.py
python validation/joint_fit_reliability/profile_fit.py legacy
python validation/joint_fit_reliability/profile_fit.py current
python -m pytest tests/infer tests/core tests/distance tests/mod tests/rtree tests/io -q
```

The study resumes saved case files. Move a study's JSON files aside before
regenerating it with another implementation. `reference.py` freezes the preceding
joint fitter and finite-difference checker. Failure classification instruments
only its rejected-candidate reporting; acceptance mathematics is unchanged.
Benchmark runs disable that instrumentation. `source-hashes.json` identifies the
production sources and `environment.json` records Python, NumPy, SciPy, platform,
thread count, and time limit.
`machine.json` identifies the CPU reported by the execution environment.

The optional full current-search replay uses `study.run('endpoint-current',
dict(task='endpoint', implementation='current', n=30))` from a Python session
with this directory on the import path; its limits match the original search.

The recovery data use 30 or 60 tips, 500 simulated sites, HKY85 with generating
kappa 3 and frequencies (0.3, 0.2, 0.2, 0.3), seed 17, and initial kappa 2 and equal
frequencies. The original 30-tip search uses the recorded random starting tree,
20 cycles, 2 rounds, 1,500 proposals, and 200 full fits. Each of its 54 sorted NNI
neighbors is refitted from the same saved endpoint and model for both verifiers.
Every accepted fit is independently rescored by full pruning; score agreement
must be within `1e-7`. The input tree and alignment are checked for mutation.

Broader cases cross 30/60/100 tips with correct and random starting topologies.
Balanced cases use 500 homogeneous-rate sites and seed 17; ladder cases use
2,000 sites, four gamma categories, fitted alpha, and seed 29. These settings
provide coverage, not a factorial experiment: tree shape, sequence length, gamma,
and seed differ together. A five-minute limit applies to each case. Recovery and
broader studies ran concurrently, so their elapsed times are not performance
comparisons.

Performance runs use balanced correct-topology starts with 30 or 100 tips and 500
sites, both homogeneous and four-category gamma models. Each implementation gets
one warm-up followed by three measured fresh processes, with single-threaded
numerical libraries and no other study running. Timing covers complete fitting
and independent rescoring, excluding simulation/setup. Peak process RSS includes
imports, setup, and fitting. Unfinished cases are retained explicitly.

Eight of the twelve broader cases completed and passed independent rescoring.
The four 60/100-tip ladder cases with 2,000 sites and fitted gamma variation
reached the five-minute limit; they have no accepted or rejected numerical result.
They must not be counted as verified fits or as derivative-check failures.

## Recorded cause of the original failures

At the 60-tip endpoint, a branch coordinate near 0.00245150 had analytic score
`4.5109e-7`. The old numerical score was `-1.56136e-5`, exceeding the `1e-5`
agreement tolerance. Smaller steps stabilized near the analytic score. The fresh
projected gradient was `2.03469e-6`, with no improving feasible perturbation.

The 30-tip search stopped during its cycle-eight parameter fit. A branch near
0.00307436 had a numerical discrepancy around `2.936e-5`; both starts failed only
derivative agreement, not stationarity or the feasible-improvement check. These
are false verification rejections, not evidence that larger search budgets were
needed.

The saved endpoint now refits successfully, and all **54/54** neighboring
topologies pass joint fitting and independent full-pruning rescoring, compared
with **4/54** under the preceding verifier. Those four common accepted fits have
identical rescored likelihoods. The recovered 60-tip initial fit has log
likelihood `-26940.682444393486` and maximum derivative discrepancy about
`8.76e-8`, below the unchanged `1e-5` threshold. These checks establish numerical
fit validity, not completed topology searches or optimal biological models.

Replaying the full 30-tip search with its original limits now stops at
`max_evaluations`, with no numerical errors and a rescored log likelihood of
`-12227.013663152247`. The preceding run stopped at `numerical_failure` with
`-12680.459952789868`. The newer run performed more search work, so their elapsed
times are not a speed comparison. Its budget stop still means the search is
incomplete.

## Verification cost and next implementation target

All 24 measured benchmark fits (three repetitions for each of eight settings)
passed. Each before/after pair has identical independently rescored likelihoods.
Median runtime increases range from **30.3% to 60.2%**: 1.45 → 2.29 seconds and
11.21 → 17.96 seconds for homogeneous 30/100-tip fits, and 14.15 → 18.43 seconds
and 86.66 → 136.63 seconds with four gamma categories. Median whole-process peak
RSS differs by less than 0.3 MiB in these comparisons. This is a reliability fix
with a material runtime cost, not a speed improvement.

Adaptive verification deliberately evaluates more objective values. In the
representative 30-tip homogeneous-rate profile, complete-fit likelihood
evaluations increase from 444 to 689. Most additional work is repeated pruning
during numerical verification; recording Python dictionaries is not the dominant
cost. These profiles ran alongside coverage jobs and are evidence about call
counts and cost distribution, not benchmark speed ratios.

The additional work is retained to avoid accepting an unresolved derivative or
rejecting a fit using an unconverged numerical estimate. A subsequent performance
pass can reuse unchanged subtree calculations for branch-coordinate probes at a
fixed fitted model, with full-pruning differential checks. It should preserve the
adaptive convergence rule, parameter probes, independent stationarity checks,
and final full-tree rescoring. Do not trade weaker tolerances for speed.

This pass removes the observed verification blocker to later fitted-model
restart development, but does not establish that large joint searches are fast
enough for routine use. Longer ladder-tree/gamma workloads exceed the study's
five-minute limit. Resolve or explicitly budget that cost before recommending
large repeated searches. Completed fits do not establish parameter identifiability,
global optimality, or confidence in the inferred topology.

## Tests and documentation

The new focused test module covers centered and one-sided stencils, short-branch
refinement, cancellation that must remain unresolved, transformed model
coordinates, incorrect analytic gradients, nonstationarity, flatness, worsening,
nonfinite results, optimizer failure, stale cached optimizer gradients, and
preservation of structured later-search failures and verified fallback results.

The inference, core, distance, modification, simulation, and I/O regression run
passed **2,504 tests**, with one intentional skip and one pre-existing unrelated
failure: `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`
expects “Compatibility only” in the time-tree overview. See `regressions.log`.
The two sequence fitting/search notebooks were executed and published; the docs
build succeeded. Their new diagnostics example and explanations were inspected
at 1280-pixel desktop and 430-pixel narrow widths.

A temporary study-harness indentation error affected seven subprocess launches.
Those execution errors are preserved separately in `harness-errors.json`; the
cases were rerun after correction. They are not scientific fitting failures.
Early legacy recovery records used tracing to classify failures, so their times
must not be compared against current recovery times.
