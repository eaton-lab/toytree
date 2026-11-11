# Full-neighbor checks and bounded perturbation searches

This stage addresses the two distinct limitations recorded in
[MULTISTART.md](MULTISTART.md): screening can miss a fully refitted improvement,
and a completed NNI search can occupy a genuinely inferior local optimum under
the tested numerical branch fits. The substitution model, mixture, likelihood
formulas, and numerical tolerances remain unchanged.

## Behavior and work accounting

`search_sequence_tree(..., verify_neighbors=True)` fully refits every neighbor
when a complete local scan stalls. It reuses locally optimized lengths and
already-refitted proposals. Every candidate is independently checked with full
pruning before and after fitting. The best verified audited improvement is
retained even if a later audit fit fails or the fit budget ends. Only a complete
nonimproving audit of the returned endpoint sets `neighborhood_verified=True`
and `stop_reason="no_improving_refitted_nni"`. This verifies the tested numerical
fits, not a mathematical optimum over branch lengths or topology.

The default remains `verify_neighbors=False`. `max_refits=None` preserves the
previous absence of a separate full-fit limit. A finite positive `max_refits`
counts the initial fit and every attempted full fit, including failed fits.
Local proposals continue to count against `max_evaluations`, without counting
an audited proposal twice. Numerical cache failures after the initial fit now
return that verified fallback and its accumulated counts.

`search_sequence_tree_perturb` first refines the supplied tree, then takes seeded
NNI walks from the best verified tree and refines each challenger. Each move is
uniform over the sorted unique one-NNI neighbors; inverse moves and duplicate
starting topologies are allowed and recorded. Walk length is not topology
distance. A challenger may initially be worse, but replaces the best only after
a verified improvement exceeding `improvement_tol`. Tip metadata remain
independently owned, and the supplied observations/tree are unchanged.

Unlike independent multi-start searches, its proposal and full-fit budgets are
shared across the initial run and all perturbations. Rounds remain limited per
run and each optimizer is bounded by `max_iter`. There are at most
`n_perturbations * perturbation_steps` random moves. Failed perturbed initial
fits consume one fit attempt and remain in the report. Failed first fits raise.
The report preserves per-run results, duplicate flags, random-walk topology IDs,
acceptance, warnings/errors, and the monotone best-so-far score. `complete`
requires completion of every requested run, not a global optimum. Full reports
retain per-run fit/site outputs and therefore use memory proportional to retained
runs. The perturbation generator currently enumerates one-step neighborhoods;
it is not intended as a claim of large-tree efficiency.

## Independent checks

`tests/infer/test_sequence_perturb.py` covers exact and insufficient audit budgets,
independently refitted terminal neighbors, explicit seeded walk reproduction,
public likelihood checks, default behavior, no-perturbation equivalence, total
work caps, failures, fixed K80/gamma assumptions, and independent ownership.
A controlled truthful local screen keeps lengths fixed at a fitted unresolved
quartet: it sees no improvement, while the audit finds the improving refit.
This checks acceptance through the audit path without inventing likelihood
scores. Existing exact-cache, gradient, independent phangorn, and saved
screening-counterexample tests remain in place.

## Difficult-case experiment

Run `escape_study.py` with the repository environment and
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Results are saved in
`escape_study.json`; versions and controls are in `escape_metadata.json`. Run
`escape_summary.py` to check work accounting and the exhaustive reference
agreement. The experiment compares ordinary screening, stalled-neighbor
auditing, and eight three-step perturbations with seed 17. Every strategy gets
40 rounds per run, 2,000 total local proposals, and 200 total full fits. Models
and simulated observations match the earlier saved cases. Complete pruning
independently checks each final score. These are diagnostic single runs, not a
repeated timing benchmark or a comparison against another software package.

- The saved 12-tip gamma endpoint scores approximately -1635.611. A full audit
  confirms no improving one-NNI neighbor under these fits. Perturbation reaches
  -1516.885 (a gain of 118.726), matching the previous best multi-start score.
  Its last attempt exhausts the full-fit budget; the improved result is retained
  without claiming that all requested checks completed.
- The saved six-tip gamma endpoint scores approximately -964.121. Auditing alone
  again makes no improvement. Perturbation reaches -963.117, agreeing within
  numerical precision with the best of all 105 fully fitted topologies in the
  earlier exhaustive reference. All requested attempts complete. Enumeration
  covers every topology, but branch optimization remains numerical.
- The 30-tip example uses 500 JC69 sites simulated on a balanced tree and an
  independent random Yule starting tree. Its initial search uses the entire
  2,000-proposal budget. No perturbations are attempted: equal resulting scores
  demonstrate the shared limit, not evidence that perturbations cannot help.

See the raw records for exact scores, counts, runtimes, and per-attempt stopping
conditions. Larger-workload timings vary and should not be read as speedups from
these correctness features. The full audit can add many full-tree fits and
perturbations increase exploration cost.

## Regression and documentation verification

The inference, core, distance, random-tree, and modification regression run is
saved in `escape-regressions.log`: **2,101 passed, one skipped, one unrelated
failure**. The 25 new search tests pass. The pre-existing
`test_public_docs_have_scoped_statuses_without_selector_claims` assertion still
fails because it expects “Compatibility only” in unrelated time-tree docs;
`test_alien_tree.py` remains intentionally skipped. The existing independent search and multi-start regressions also pass.

The canonical `infer-sequence-search.ipynb` was executed and saved, published,
and the documentation rebuilt. Desktop (1280 × 920) and narrow (430 × 880)
inspection verified the new calls, outputs, tables, and explanations. Wide code
and tables scroll within their containers. The existing right-facing figures
and independent scales remain unchanged.

## Remaining priorities

These cases demonstrate useful escape, not universal recovery. The 30-tip case
shows that a global budget can be consumed before any restart. Before claiming
large-tree search reliability, measure policies that reserve work for restarts,
compare perturbation sizes and independent starts at equal total work, and
profile full-refit cost. Changing model parameters during topology search is a
separate statistical/optimization step and remains deferred.

The subsequent [work-allocation study](allocation/README.md) adds optional
per-attempt limits, compares restart strategies at matched total budgets on
30–100-tip cases, and profiles full branch-length refits.
