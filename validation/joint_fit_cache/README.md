# Cached verification for joint sequence fits

This pass reduces repeated pruning during verification of joint branch-length,
substitution-parameter, and gamma-shape fits. It retains the adaptive numerical
checks introduced in [the reliability pass](../joint_fit_reliability/README.md).
No public signatures, defaults, model definitions, optimizer controls, search
budgets, or scientific acceptance thresholds are changed.

## Development and testing plan

1. Reuse the already validated `FixedEdgeLikelihood` cache for single stored-edge
   groups, constructing a fresh cache at each optimizer endpoint.
2. Keep model-parameter and gamma-shape probes on full pruning, and preserve full
   pruning for multi-edge groups such as binary drawing-root and unary allocations.
3. Restore the fitted model and rate mixture before each cached branch probe;
   full parameter probes mutate the shared pruning context. Release each cache
   before the next start.
4. Check cached baseline likelihoods against the fresh full objective, then run
   unchanged adaptive derivatives, feasible perturbations, stationarity,
   nonworsening, and flatness checks. Final returned scores still use full pruning.
5. Differentially compare complete fits and the previously failing larger cases,
   run regressions, measure runtime and peak process memory, and execute and
   inspect the affected tutorials.

## Implementation and diagnostics

A private probe factory supplies branch-coordinate likelihoods to `joint_fit`.
It captures the fitted model and rate mixture immediately after a fresh full
objective/gradient evaluation. Unchanged subtree partial likelihoods are built
once for that starting point. Parameter-coordinate probes retain the full
objective. Before every branch probe, the factory restores the captured model
and mixture, including for multi-edge groups that use full pruning.

Each cached baseline must agree with the fresh mean negative log likelihood
within `1e-10` per site. A mismatch is reported as
`cached_likelihood_disagreement`, preventing constant cache errors from escaping
centered-derivative checks. The existing derivative and stationarity tolerance
`max(1e-5, 10 * tol)`, adaptive refinement rules, `1e-9` feasible-improvement and
nonworsening thresholds, and `1e-12` flatness check are unchanged.

Full joint results add `branch_probe_backend` and `cached_baseline_tolerance`
to the existing verification record, and `cached_baseline_error` to coordinate
records. The backend describes the branch-probe strategy; grouped stored edges
still use full pruning even when the strategy is cached. The factory is private;
there is no new user-facing tuning option. Caches are released between starts,
not retained in result dictionaries. The existing last-verified-result behavior
of joint searches remains unchanged.

## Validation design

`tests/infer/test_joint_cache.py` compares cached and full-pruning joint fits
across K80, F81, HKY85, TN93, and GTR, with and without fitted gamma shape and
binary drawing roots. It compares fitted trees, parameter and edge tables,
likelihoods, projected gradients, numerical stencils, and derivative estimates.
It checks model restoration after parameter probes, unary/basal multi-edge
allocations, cache lifetimes across two starts, independent final rescoring, and
rejection of both slope and constant-offset cache corruption. Existing edge-cache
tests also cover ambiguity, zero-rate categories, zero and tiny lengths,
polytomies, stems, and independent ancestral-state enumeration.

The recovery study repeats the 60-tip initial fit and all 54 sorted NNI neighbors
of the saved 30-tip endpoint from the reliability study, then replays the bounded
30-tip joint search. Every accepted fit is independently rescored. Comparisons
use the same saved inputs, seeds, starting models, and budgets; recovery-run
elapsed times include concurrent regression work and are not speed benchmarks.

Performance cases have 30 or 100 tips, 500 sites, a balanced known starting
topology with altered lengths, and fitted HKY85 kappa/frequencies, with or without
four gamma categories and fitted shape. The full-pruning baseline is frozen in
`parameters_before.py`; its hash matches the preceding reliability record.
`tree_before.py` records the preceding integration. The baseline wrapper drops
only the new private probe-factory argument. It does not relax checks or use the
older, defective single-step verifier.

Each implementation receives one warm-up and three measured repetitions in
fresh, single-threaded processes. These benchmarks run after the recovery and
regression jobs finish. Elapsed time covers fitting and independent rescoring,
not simulation/setup. Peak RSS covers the entire process, including imports,
setup, model fitting, and verification. A five-minute cap applies to each process;
failed or unfinished runs are saved. Larger 2,000-site ladder/gamma cases that
timed out in the preceding study are not claimed to be resolved by this pass.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python validation/joint_fit_cache/study.py recovery
python validation/joint_fit_cache/study.py benchmark
python validation/joint_fit_cache/summarize.py
python -m pytest tests/infer tests/core tests/distance tests/mod tests/rtree tests/io -q
```

The runner resumes completed JSON files. Move outputs aside to regenerate them.
`environment.json`, `machine.json`, and `source-hashes.json` describe the execution
environment and source state. Exploratory recovery outputs preceding the extra
baseline-agreement guard are retained separately in `exploratory/`; the final
recovery cases were rerun with the guard. `regressions-pre-guard.log` is likewise
superseded by `regressions.log`.

The final regression run reports **2,527 passed, one skipped, one failed**.
The failure is the existing time-tree documentation assertion
`test_public_docs_have_scoped_statuses_without_selector_claims`, which expects
the phrase "Compatibility only" in the ultrametric overview. The intentional
skip concerns alien-tree tests pending redesign. All inference tests pass.
Overlapping initial benchmark runs were discarded and retained under
`exploratory/overlapping-benchmarks`; final performance runs use one runner.

## Documentation and limits

See [the results](RESULTS.md) for numerical comparisons and median complete-fit
runtime and peak memory. The recovered 60-tip fit and all 54 neighbor fits retain
their full-pruning likelihoods. The bounded 30-tip search retains its fitted tree
and `max_evaluations` stop; its search remains incomplete.

The sequence-tree and sequence-search tutorials were executed, published, and
rebuilt. The cache explanation was inspected at desktop (1280 pixels) and narrow
(430 pixels) widths. Existing right-facing figures, independent scales, comments,
and separation of method calls from displays were retained.

The optimization trades temporary memory for less repeated computation. Storage
grows with observable edges, distinct site patterns, and rate categories. It does
not accelerate optimizer iterations or full model/gamma probes, establish global
optimality, or provide confidence values. Rate/model estimation on long or
poorly conditioned datasets can still dominate runtime. Measured complete-fit
improvements should not be generalized to all trees, alignments, or searches.

The next performance stage should profile full joint objective/gradient evaluation
and model/gamma probes. These calculations are unchanged here, and the remaining
cost of gamma fits makes them a useful target. Keep larger ladder/long-alignment
cases in that study before increasing default search budgets or recommending
larger production workloads. Separate broader search-recovery experiments from
numerical-verification changes so improved speed is not mistaken for improved
topology-search coverage.
