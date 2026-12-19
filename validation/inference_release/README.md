> Subsequent [empirical search validation](../empirical_search) compares budgets,
> starting trees and matched phangorn likelihoods, and records a separate branch-fit
> restart failure. The historical assessment below is unchanged.

> Follow-up: the historical woodmouse false rejection is diagnosed and corrected
> in [local NNI verification](../local_nni_verification). The rerun stops at its
> refit budget without numerical errors. Results below retain the original assessment.

# Current inference capability and release assessment

This record consolidates the supported interface and assesses the new explicit
likelihood workflow. It is not a blanket release certification. In particular,
the empirical probe below exposes an unresolved local-search verification failure.
Existing `infer_sequence_tree` defaults and distance bootstrap behavior are unchanged.

## Supported surface

`public_api.json` is tested against `toytree.infer.__all__`.

| Task | Public components | Evidence and limits |
|---|---|---|
| Alignment input and simulation | `Alignment`, native I/O, sequence simulation in `pcm` | [Alignment](../alignment), [models](../sequence_likelihood), [site rates](../site_rates); aligned DNA only |
| Distance topology inference | NJ, BIONJ, UPGMA | [Independent reference matrices](../distance_inference); model and clock assumptions still apply |
| Distances and length fitting | Analytical/ML sequence distances, least squares, diagnostics | [Distance/fit](../sequence_distance_fit), [likelihood distances](../sequence_likelihood); undefined distances remain errors |
| Likelihood and model fitting | Per-site pruning, branch/parameter/gamma fitting, profiles and model comparison | [Reversible parameters](../reversible_parameters), [joint-fit checks](../joint_fit_reliability), [branch fitting](../branch_fit_reliability); fixed topology unless search explicitly requested |
| Topology searches | Fixed/joint NNI, multistart, perturbation and adaptive allocation | [Recovery](../search_recovery), [strategy study](../search_strategy_comparison), [sampling optimization](../perturbation_sampling); bounded local searches, no global certificate |
| Simple workflows | `infer_sequence_tree`, new `infer_sequence_tree_ml` | Component-equivalent distance or explicit joint-search pipelines; the new route uses a JC69/BIONJ nonnegative starting fit |
| Support | Distance bootstrap, new `bootstrap_sequence_tree_ml`, consensus | Independently rebuilt searched replicates and independently counted split support; exclusions can bias the accepted set |
| Supertrees | MRP encoding and heuristic inference | [MRP references and search](../mrp); overlapping source trees, not a species-tree/coalescent estimator |
| Compatibility | `consistency_and_retention_indices` | Deprecated alias retained; supported owner is `pcm` |

Source-only symbolic `maximum_likelihood`, alien-tree, max-cut, old supertree,
multi-labelled-tree, reconciliation and other unfinished modules are not public
validated estimators. Their presence in `src` is not an export or support promise.
The obsolete SymPy-only likelihood guidance was removed from the initializer.

## Workflow and support contracts

`infer_sequence_tree_ml` composes the existing distance workflow and joint search.
It preserves the starting report and detailed search reports, plus the fitted
model and rate mixture required to rescore the final tree. Its summary separates
verified numerical output, completion of requested search checks, neighborhood
verification, budgets and stopping reasons. Global optimality is always uncertified.
It uses a single distance start; use component restart tools for start sensitivity.
Zero-length starting polytomies are explicitly resolved with a fixed seed for NNI.
This resolution is not an inferred supported clade.

`bootstrap_sequence_tree_ml` independently samples columns, rebuilds the starting
tree and fits/searches it using the original supplied model settings. Selected
parameters are reestimated within each draw. Primary estimates are not reused as
replicate model parameters. Work budgets apply per search, with distance starting
work additional; neither budget is a wall-clock guarantee.

Incomplete endpoints are excluded by default. Explicit `on_incomplete='include'`
allows verified budget-limited endpoints, but never numerical-failure endpoints.
Default failure behavior raises after collecting records, attaching the report to
`exception.diagnostics`. Reporting instead retains all outcomes without redrawing.
The support denominator counts accepted replicates; none accepted means no consensus
and undefined primary support. Support mapping preserves primary lengths/topology.
Consensus is separate with unit drawing lengths. Reports retain fitted parameters,
warnings and failures; their storage cost grows with replicate count.

## New end-to-end assessment

`study.py` uses new seeds 202611/202613 at 6 and 12 tips across weak internal
signal, 12% randomly missing observations, unequal generating composition and
misspecified homogeneous rates for gamma-generated data. Each has 500 sites.
An additional 30-tip gamma case uses seed 202617. The 16 smaller cases completed;
the 30-tip case returned a verified endpoint at its 100-proposal limit. This is a
small controlled matrix, not a broad empirical accuracy study. `study.json` records
normalized RF to generating trees without equating a likelihood endpoint with
correct topology. All returned trees are independently rescored and checked for
tip labels, lengths, links and unchanged alignment input.

The empirical input is the 15-taxon, 965-site `ape::woodmouse` cytochrome-b dataset,
exported from ape 5.8.1 by `export_empirical.R`. It is a subset of Michaux et al.
(2003), described in the [ape dataset documentation](https://search.r-project.org/CRAN/refmans/ape/html/woodmouse.html).
The source describes GenBank accessions AJ511877–AJ511987 for the full study.
No generating topology is assumed, so RF is not reported for this case.

With HKY85 frequency/kappa fitting, the empirical probe returns a verified score
of -1759.4588502683512 but stops after five proposals because a local NNI derivative
or optimality check fails. The score independently reproduces; the topology search
is incomplete. This is an unresolved release limitation and a prioritized follow-up,
not evidence to relax verification tolerances. No ML bootstrap coverage is claimed
for this empirical dataset.

`strategies.py` reassesses single, fixed-third and adaptive fixed-model searches
on four new short-internal-edge dataset/start pairs (6/12 tips, seeds 202621/202623).
Each has the same 120-proposal and 50-fit total limits. All endpoints are independently
rescored. `strategies.json` records outcomes and incomplete checks; these small
held-out probes do not select a universally best default. The original frozen
comparison remains untouched and documents the earlier implementation.

## Numerical and performance work

`profile.txt` identifies pruning normalization and state reductions as costs in
20 gradient evaluations of a 100-tip, 1,000-site JC69 workload. Reusing the normalization
scratch array was tried but not retained: observed gains were small and inconsistent.
The selected experiment unrolls four-state sums, retaining NumPy's short-reduction
addition order. `pruning_reference.py` preserves the old category kernel and
normalization. Tests compare likelihoods and gradients exactly, including missing
and partial data, gamma mixtures and extreme signed four-state values.

`benchmark_pruning.py` records warm-up plus three repetitions of 20 gradient
evaluations at 30/100 tips, 1,000 sites, with and without four gamma categories.
Timings are kernel measurements, not whole-search speedups. Public tolerances,
optimizers and independent derivative checks are unchanged. Final timing assessment
and retention decision are recorded below.

## Reproduce

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python validation/inference_release/study.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python validation/inference_release/strategies.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python validation/inference_release/benchmark_pruning.py
python -m pytest tests/infer/test_sequence_ml_workflow.py tests/infer/test_inference_public_api.py tests/infer/test_release_pruning.py -q
```

Ordinary tests use the saved data/reference and require no R. No new compiled
runtime or external dependency was introduced. Full regressions and executed
notebook checks are recorded below after completion.

## Final checks and performance decision

Retain the four-state reduction optimization. A quieter recheck after the broad
regressions alternated old/new order across three repetitions, with excluded
warm-ups and exact likelihood/gradient equality checks. BLAS/OpenMP/MKL were set
to one thread. No other numerical workload was launched by this task during that
recheck. The earlier noisy measurements are preserved separately in
`profile-benchmark-exploratory.json`; one showed a slowdown that did not reproduce.

| Tips | Gamma | Old median (20 gradients), seconds | New median, seconds | Reduction |
|---|---|---:|---:|---:|
| 30 | False | 0.1288 | 0.1119 | 13.1% |
| 30 | True | 0.6628 | 0.5927 | 10.6% |
| 100 | False | 0.4493 | 0.3906 | 13.1% |
| 100 | True | 2.3000 | 2.0595 | 10.5% |

These are 10–13% kernel improvements on the measured workloads, not whole-search
claims. Normalization, matrix products, full fitting/verification and repeated
search remain substantial costs. A compiled implementation remains deferred;
this arithmetic-preserving reference/test boundary can support a future backend.

The broad inference/core/distance/modification/rtree/I/O regression run passed
2,887 tests with one intentional alien-tree skip and the previously recorded
unrelated `test_public_docs_have_scoped_statuses_without_selector_claims` failure
(missing “Compatibility only” time-tree wording). See `regressions.txt`.
After the explicit-import cleanup, all 58 focused public-API, legacy/new workflow
and pruning checks passed. No new numerical failures occurred in the regression suite.

The overview, workflow and bootstrap notebooks were executed and saved, with no
error outputs. The primary ML demonstration stops at coordinate_stall with log
likelihood -7183.829; all ten pilot ML bootstrap searches complete. Ten is a
teaching example, not a recommended final replicate count. Documentation builds
successfully; visual checks are recorded after inspection.

## Release decision and next work

The distance workflow and composable DNA toolkit goals are implemented. The new
bounded ML workflow and ML bootstrap are supported with explicit limits. Do not
claim robust general-purpose empirical ML search from this assessment: the local
NNI verification failure on woodmouse remains unresolved. Diagnose and preserve
that case before expanding search heuristics or relaxing any verification check.
The current held-out strategy comparison gives no basis for a universal restart
policy: three dataset/start pairs tie in score, and single/adaptive outperform
fixed thirds on the fourth; larger comparisons remain incomplete at their limits.

Desktop and 390-pixel browser checks verified the new workflow figure, completion
summary, bootstrap table and responsive text/code rendering. The primary and
searched trees face right with independent rulers and 14-point labels.
