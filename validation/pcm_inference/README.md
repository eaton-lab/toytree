# PCM inference hardening and validation

This developer roadmap tracks work on `fix/pcm-inference-hardening`, branched
from local `main`. The original baseline was 217 passing PCM tests. Existing working notebooks
`docs/pcm-fit-discrete.ipynb` and `docs/make-ultrametric-old.ipynb` are protected.

## Current checkpoint and remaining work (2026-10-06)

Commit `ae43cf9` preserves the accumulated inference, metadata, documentation and
validation work. The Gaussian, signal, discrete, PGLM audit and character-model
milestones below are historical completion records, not an outstanding task list.
Threshold BM and OU, supplied regimes, conditional root probabilities, parallel
execution and checkpoint continuation are implemented. Gibbs remains the default;
blocked sampling is optional. Retired experiments stay outside the public API.

The latest [root confirmation](README-threshold-root.md#fresh-ou-confirmation)
completed all 48 fits: 43 passed coordinate checks and 35 passed all probability
checks at the frozen initial budget. Four prespecified extensions gave 44 and 36
passes when substituted for their initial runs. Neither completion nor adequate
parameter sampling establishes precision of every ancestral category probability.

Today's [saved-warning audit](results-threshold-warning-audit.json) separates five
initial coordinate failures from eight probability-only failures. All three
unresolved extensions pass coordinate checks; their seven remaining probability
flags are at the root. Saved summaries cannot distinguish empty conditional
support, floating-point saturation and unexplored posterior regions. Independent
rare-root and tail-integral checks found no numerical defect requiring a change
to production calculations. Existing flags and diagnostic thresholds are retained.
See the [audit interpretation](README-threshold-root.md#follow-up-warning-audit-2026-10-06).

Remaining scientific limitations include difficult/rare-category sampling,
large-tree posterior calibration, limited correlated-model bootstrap calibration,
and conditional multivariate interval undercoverage. They are not resolved by
successful execution or a favorable demonstration. The OU tutorial now uses the
completed 100-tip, alpha-four example; stronger evidence within OU is not a formal
BM-versus-OU model probability.

The [paired BM–OU tutorial](../../docs/src/pcm-fit-discrete-threshold-ou.ipynb)
now fits the same 100-tip observations under comparable root-location and cut
priors. Both 80,000-sweep fits pass coordinate checks and all 297 nonfixed
ancestral-probability checks. Both models' predictive ranges include the observed
category counts and close-tip discordance. The most-probable category agrees at
all 99 internal nodes, while median total variation between their probability
vectors is 0.102 (maximum 0.216). The
[compact execution record](results-threshold-bm-ou-tutorial.json) retains settings,
seeds, summaries and notebook source hashes. This example demonstrates model
sensitivity, not a formal model-selection procedure or a new calibration study.

The [2026-10-06 verification record](results-hardening-20261006.json) reports the
full default baseline: **3,239 passed, 12 skipped, 212 deselected, and one existing
network-parser failure** (`test_single_admixture_edge`, gamma 0.49 versus 0.51).
No PCM test failed. The new rare-root checks and existing root/diagnostic checks
passed separately: **45 tests**, including 12 added checks. The documentation
build, 344 local article links/anchors, and desktop/tablet/phone rendering checks
passed. These counts are separate runs, not an inflated combined suite total.

### Compatibility notes for this checkpoint

- Rename discrete `state_names` keywords and result attributes to `state_labels`.
  Preserve the declared state order, especially for ordered thresholds.
- Ordinary CTMC `fit.qmatrix` is a labeled pandas DataFrame: use `.loc` for state
  identities, `.iloc` for positions or `.to_numpy()` for numerical arrays.
  The fitted `relative_rates` attribute and ancestral-state CLI JSON field were
  removed; the simulator's `relative_rates` parameter remains available.
- Node feature metadata carries category order and probability component labels
  through pandas, copies and native binary V2 transport. V1 remains readable;
  text tree formats do not preserve this metadata.
- Checkpoint continuation requires matching data, model, sampler provenance and
  numerical environment. In particular, OU blocked-v1 stores cannot silently
  continue under blocked-v2; retired research stores require their archived
  dispatcher. Do not edit manifests to bypass compatibility checks.
- Normalize tree height explicitly before fitting when using the tutorial's
  liability/prior convention. Automatic normalization is not part of the API.

The user-facing [changelog](../../docs/pages/change_log.md) records the API
changes. [Default tests](../../tests/README.md) cover the supported implementation;
`threshold_research` tests are opt-in and do not replace public release checks.

## Contract

Keep public method names, simulator contracts, and result types. Labeled data
align by explicit node identity; arrays remain positional where supported.
Reject duplicate/ambiguous identities and invalid branches before transforming
trees. Continuous single-trait observations must be complete; CTMC missing
observations are marginalized; regression uses formula-based row filtering.
Zero branches are valid, while explicit epsilon floors are approximations.
Singular Gaussian covariance must raise an actionable error, without hidden
adaptive jitter. Keep root conventions and distinguish conditional ancestral
variance from uncertainty in fitted parameters.

## Ordered milestones

1. Shared validation, regression tests for K alignment and CTMC underflow;
   covariance, BM, PIC, PGLS and Gaussian ancestral conditioning checked against
   independent dense calculations. Preserve root-height normalization in PGLS.
2. Stable OU/EB kernels, validated bounds and boundary evaluation; K and Pagel's
   covariance lambda with observation error; seeded corrected permutation tests.
3. Log-domain CTMC likelihood and posterior messages, ER/SYM/ARD constraints,
   state order, separate root prior, optimizer diagnostics and independent
   enumeration checks; stochastic-map uniformization and rejection regressions.
4. Bounded PGLM family/link, IRLS, dispersion, penalty, convergence and uncertainty
   audit. Report latent simulator/fitter mismatch separately; do not replace the
   estimator or call its approximate objective an integrated likelihood.
5. Reproducible fit/score studies, stored external reference fixtures, executed
   canonical notebooks and published pages for all eight inference topics;
   focused tests, docs build, coherent commits and full-suite integration.

Failed fits remain inspectable but cannot receive normalized model weights.
Undefined AICc must be explicit. Exact correctness gates are separate from
empirical bias, RMSE, coverage, convergence, boundaries and timing diagnostics.
Include balanced/asymmetric/polytomous/non-ultrametric trees, reordered and
missing data, zero edges, constant traits, weak signal, saturation and rescaling.

## Reproducible evidence

The runner will provide suite selection, quick/confirmation modes, separate
fit/score stages and task-level multiprocessing. Each task uses independent
deterministic streams and is cached with configuration and numerical-source
provenance. Documentation edits must not invalidate fits. Track compact scored
summaries; bulky fit caches stay ignored. Scoring must never refit.

Independent references include dense Gaussian equations and exhaustive CTMC
enumeration. External comparisons target ape PIC, phytools signal and geiger
continuous fitting after matching root, units, error and bounds. Never label
unexecuted or unmatched external comparisons as verified parity.

## Remote execution protocol

Before a substantial remote study, finish local focused tests and commit the
reviewable implementation, then explicitly push the study branch:

```bash
git switch fix/pcm-inference-hardening
git status --short
git add -p  # Review and stage only study-related changes.
git diff --cached
git commit -m "Validate PCM inference study"
git push -u origin fix/pcm-inference-hardening
# On the remote checkout (with its own clean working tree):
git fetch origin
git switch --track origin/fix/pcm-inference-hardening
git pull --ff-only
python -m pip install -e '.[test,docs]'
python validation/pcm_inference/run_validation.py --mode confirmation --stage fit --ncores 8
python validation/pcm_inference/run_validation.py --mode confirmation --stage score
```

Record `git rev-parse HEAD` and runner provenance. Return compact result JSON
and logs using scp/rsync into this directory; transfer caches separately only
when needed. For example, from the local checkout:

```bash
rsync -av remote-host:/path/to/toytree/validation/pcm_inference/results-confirmation.json validation/pcm_inference/
git diff -- validation/pcm_inference/results-confirmation.json
```

Inspect returned results before committing them locally. Do not
switch branches over uncommitted changes or sync over the protected notebooks.
This protocol does not initiate a remote run or publish changes automatically.

## Progress

- Baseline confirmed: 217 PCM tests pass.
- Implementation and evidence are recorded below as milestones complete.

## Running exact gates and recovery studies

```bash
# All exact numerical tests (no R installation needed):
python -m pytest tests/pcm/test_inference_hardening.py -q
# Select one or more suites: exact, gaussian, signal, discrete, pglm, all.
python validation/pcm_inference/run_validation.py --suite all --mode quick --stage fit --ncores 4
python validation/pcm_inference/run_validation.py --suite all --mode quick --stage score
python validation/pcm_inference/run_validation.py --mode confirmation --stage fit --ncores 4
python validation/pcm_inference/run_validation.py --mode confirmation --stage score
```

Quick mode has eight replicates per model at 24 tips; confirmation has 64 at 64
tips. Each includes one cached exact-gate task. Shape cycles through balanced,
pectinate, star, and non-ultrametric trees. Branch units cycle through 1, 0.01,
and 100; reported continuous/CTMC rate errors convert back to common units.
Gaussian data are generated independently from path-incidence covariance and
analytic kernels. Signal studies include covariance lambda 0, 0.5 and 1.
Discrete fits include a missing-observation scenario. PGLM uses all five
implemented family/link paths with fixed lambda 0.6 and fixed family dispersion;
zero and positive latent variances are summarized separately across all shapes.
Dispersion optimization is exercised in the focused family regression tests.

`--seed` sets the study stream; task identities deterministically derive separate
SeedSequence children for data, trees, and simulations/permutations. Changing
suite selection or worker count does not change any task. Every cached task
stores its configuration, source hash, dependency versions, estimates, truth,
standard errors, numerical diagnostics and elapsed time. Failed tasks are also
cached and retained in the scored report. Recovery summaries use **all finite
estimates**, including unconverged estimates, and report convergence separately;
coverage is a Wald diagnostic over those same finite estimates, not a claim of
calibrated intervals. K is descriptive and has no artificial recovery target
of equality to the generating covariance lambda.

The cache key hashes executable Python syntax after stripping docstrings, and
excludes notebook/Markdown files. Scoring reads saved fits only, refuses missing
tasks and never calls a fitter. Default caches match the repository's existing
`validation/**/cache-v*/` ignore rule. Numerical gates are assertion-based tests;
empirical summaries deliberately have no favorable-recovery pass threshold.

## External references and matched conventions

Run `Rscript validation/pcm_inference/generate_r_references.R` from the repository
root to regenerate the compact CSV fixtures. The recorded versions are in
[fixtures/r_versions.csv](fixtures/r_versions.csv); no R installation is needed
to consume these stored fixtures in Python tests.

- [ape PIC](https://rdrr.io/cran/ape/man/pic.html): named tip traits, original
  branch units, scaled contrasts. Compare sorted squared contrasts because
  internal-node numbering and child order differ.
- [phytools phylosig](https://rdrr.io/cran/phytools/man/phylosig.html): compare K
  with/without SE, preserving its n/(n−1) rate correction. Error-aware K's
  reported log likelihood is the optimum **before** rate correction. Compare
  lambda likelihoods at fixed lambda 0, 0.7 and 1, with and without absolute
  measurement error. These fixed evaluations do not assert optimizer parity
  across different bounds, tolerances or boundary conventions.
- [geiger fitContinuous](https://rdrr.io/cran/geiger/man/fitContinuous.html):
  evaluate BM/OU/EB at explicitly given root state 0.3 and diffusion 0.7, with
  OU alpha 0.4 and EB `a=-0.2` (`r` in ToyTree). Both balanced and non-ultrametric
  fixtures match the conditional-root ToyTree kernels. This comparison does
  not use geiger's default search bounds to claim matching optimized fits.

The stored references are generated by the external packages themselves.
Gaussian dense equations and exhaustive CTMC assignments provide additional
independent checks, including internal evidence, missing observations and root
priors. The 1,200-tip polytomy regression checks a likelihood below ordinary
floating-point probability range and normalized ancestral posteriors.

## PGLM audit scope and findings

The estimator is unchanged in kind: pruning-based weighted IRLS, an approximate
phylogenetic Firth adjustment for binomial/Poisson, and a Beta quasi-score.
Its observation log-density sum is not an integrated latent GLMM likelihood.
The audit corrected candidate-dependent penalty evaluation, final-iterate
information/uncertainty, Gamma dispersion in working variance, and the old
practice of declaring a stalled update converged. Invalid iteration controls,
nonfinite/rank-deficient designs, invalid branches and duplicate observations
now produce explicit errors. Numerical family checks compare observation log
densities to independent SciPy distributions and final information to dense
calculations; existing tests exercise separation and dispersion optimization.

The approximate score and objective can disagree on correlated observations.
A line-search stall therefore remains possible and is reported as
nonconvergence. This is an estimator limitation, not a reason to hide failed
fits or alter the simulator. Recovery evidence keeps this behavior visible.
Gamma inverse-link fitting remains unimplemented; no new inference family or
replacement estimator was introduced.

## Documentation

Eight executed canonical notebooks and their published Markdown pages cover
continuous fitting, discrete fitting, PGLS, PGLM, PIC, signal, covariance and
ancestral reconstruction. The older canonical discrete-ASR notebook now points
to the consolidated reconstruction page. Navigation placeholders for these
methods have been replaced. The two user notebooks remain untouched.

## Recorded evidence (2026-09-12)

- The two initial regression tests failed on local main: K changed under
  reordered labels, and CTMC returned −690.7755 instead of the analytic
  −842.8679 for a 1,200-tip star. Both now pass.
- Exact gates include independent BM likelihood/conditioning, PGLS coefficients
  and standard errors with/without absolute error, near-BM kernels, endpoint
  checks, valid joint ancestral lambda covariance, CTMC enumeration and
  impossible/underflow cases, label/branch validation, corrected seeded K,
  all implemented PGLM family densities and final information, and stored R
  fixtures. The focused PCM suite increased from 217 to 281 tests.
- [results-quick.json](results-quick.json) contains 121 tasks with no task errors.
  [results-confirmation.json](results-confirmation.json) contains 961 tasks:
  one exact-gate task plus 64 replicates for each of 15 model paths.
- All Gaussian, signal and discrete confirmation fits converged. Weak designs
  remain consequential: OU alpha and EB r have large upper tails, ER has a
  median rate near its generating value but enormous mean/RMSE from saturation,
  and PGLS conditional Wald coverage is below nominal in the pooled designs.
  PGLS coefficient bias was 0.006 (intercept) and 0.009 (slope); its nominal
  95% Wald coverage was 0.75 and 0.844. These are diagnostics, not a claim of
  calibrated coverage or successful identification on every shape.
- PGLM convergence fractions ranged from 0.25 to 0.531 across the family and
  latent-variance groups. This reflects the newly honest stalled-step flag,
  and is retained as an estimator limitation. One positive-latent-variance
  Beta realization (`pglm/beta/53`) produced a floating-point endpoint response
  rejected by the fitter's strict (0,1) policy. The task error is retained;
  it was not squeezed or resimulated to improve the study outcome. Accordingly
  confirmation scoring exits 1 to flag this recorded task error; exact gates
  passed. The failed task's deterministic configuration remains in its cache.
- Score-only execution was checked by comparing every cache file's modification
  time before and after scoring: no task was changed or refitted.
- Eight notebooks executed successfully and nine paired Markdown pages were
  published (including the consolidated-ASR pointer). Zensical built
  successfully with three existing unrelated documentation link/anchor issues.

The recovery reports pool shapes and branch-unit designs. Individual cached
records retain shape, units, seed and estimates for further stratified analysis.
They are deliberately not used to conceal weak identification with medians or
select only converged replicates. A new integrated PGLM estimator, covariance
parameter uncertainty corrections, and more extensive calibration studies are
separate work.

## Completed milestones and integration

| Milestone | Commit | Verification |
| --- | --- | --- |
| Shared/Gaussian foundation, BM, OU/EB, PIC, PGLS and ancestral conditioning | `7c00593` | Dense Gaussian equations, explicit branch transforms, focused simulator/regression tests, executed covariance/PIC/PGLS/continuous notebooks |
| Signal alignment, corrected permutation RNG and error likelihoods | `39dea2c` | Seed/reordering checks, absolute Gaussian error equations, matched stored R fixtures, executed signal notebook |
| CTMC fitting and reconstruction | `6640f4d` | Analytic underflow test, exhaustive enumeration, internal evidence, uniformization/rejection regressions, CLI tests, executed discrete/ASR notebooks |
| Bounded PGLM audit | `3e9ec36` | Independent family densities/information, control/rank checks, family/separation/dispersion regressions, executed PGLM notebook |

Final integration: **1,797 passed, 7 skipped**, with no failures. The skips are
existing optional/live/performance paths. The CLI stationary-frequency assertion
now uses numerical tolerance for the mathematically equivalent values 0.5 and
0.5000000000000001. Static undefined-name checks and `git diff --check` pass.
The documentation build succeeded; its three existing issues concern unrelated
pages, not the new inference pages. Local study execution is complete; no remote
run, push, or deployment was initiated.

The local dependency versions used for all recorded checks are preserved in
[environment.json](environment.json), including Patsy and statsmodels versions
used by regression fitting.

## Didactic notebook revision (2026-09-12)

The eight canonical inference notebooks retain their notebook format and now
explain the purpose, assumptions, options, and interpretation of each method.
The examples include trait-on-tree plots before fitting, a three-state ER model
comparison, an irreversible no-regain model motivated by Dollo’s law, CTMC rate
and waiting-time interpretation, and ancestral probability/uncertainty plots.
Each notebook ends with a method-specific validation section and cited references.
R agreement is restricted to the stored, matched comparisons; no unsupported
optimizer, coverage, or runtime superiority is claimed.

All 88 code cells executed successfully and produced 26 figures across the eight
notebooks. Their paired Markdown pages and SVG figure outputs were regenerated, and
the documentation build passed with the same three unrelated existing link
issues. The 64 independent hardening checks, including stored R fixtures, passed.
This revision changes documentation only; the numerical study caches and results
were reused. The two user working notebooks remain untouched.

Figures use Toyplot’s default HTML/SVG autorendering, following the curated
drawing and tip-annotation notebooks. Labeled trait tiles and count bars with
a separate data scale connect observations to tips. Notebook execution checks
that all figures render once, at readable dimensions, without explicit display
calls or PNG fallbacks that could omit ancestral pie wedges.

## Phylogenetic ANOVA validation

`pgls_anova` adds adjusted additive-term tests and explicit nested-model
comparisons to Gaussian PGLS. Fixed lambda without observation error uses the
exact Gaussian F reference. Estimated lambda or absolute observation error uses
a fitted-null parametric bootstrap of the ML likelihood ratio. It does not
implement Garland's OLS simulation ANOVA, RRPP, PGLM tests, post-hoc contrasts,
or automatic interaction ANOVA conventions.

The new exact tests in `tests/pcm/test_pgls_anova.py` use independent path
covariance and dense Cholesky/QR calculations. They cover group blocks,
covariates, nested interactions, common missing-row filtering, categorical
coding, branch-unit and observation-order invariance, invalid designs, zero
branches, bootstrap moments, ML variance scaling, finite-simulation p-values,
and failure retention. A matched fixed-covariance bootstrap is checked against
the analytic F tail within predeclared Monte Carlo tolerance.

Two numerical prerequisites were reproduced before correction: a singular
lambda endpoint could be selected with nonfinite coefficient SEs; and a single
bounded search could miss a second profile-likelihood maximum. PGLS now rejects
numerically singular pruning variances and invalid coefficient information,
uses a profile grid and local searches including boundary neighborhoods, and
ANOVA also evaluates competing models' fitted lambdas as additional candidates.
The stored `pgls_multimodal` fixture is the first failing draw from the original
quick `anova/estimated_null/5` bootstrap at seed 20260912, before the search
correction. It is a regression case, not a selected favorable recovery example.

### Matched R calculations

```bash
Rscript validation/pcm_inference/generate_r_anova_references.R
python -m pytest tests/pcm/test_pgls_anova.py -q
```

The separate `r_anova_*` fixtures record R/package versions, trees, data, and
72 values from ape/nlme. There are balanced, non-ultrametric, and multifurcating
trees; lambda is fixed at 0, 0.6, or 1. R's `corSymm` plus `varFixed` specifies
exactly the same covariance, including non-ultrametric tip variances. The
marginal F comparison uses a REML fit and `adjustSigma=FALSE` to match residual
degrees-of-freedom scaling without version-dependent ML adjustment behavior.
Separate ML full/reduced fits provide likelihood ratios. No R installation is
needed to consume these fixtures. These checks establish numerical agreement
under matched conventions, not estimated-lambda optimizer parity, bootstrap
parity, or statistical/runtime superiority to R.

### Replicated study

```bash
# Run in the toytree-dev environment, or an equivalent documented environment.
python validation/pcm_inference/run_validation.py --suite anova --mode quick \
    --stage all --ncores 8 --output validation/pcm_inference/results-anova-quick.json
python validation/pcm_inference/run_validation.py --suite anova --mode confirmation \
    --stage fit --ncores 8
python validation/pcm_inference/run_validation.py --suite anova --mode confirmation \
    --stage score --output validation/pcm_inference/results-anova-confirmation.json
```

The eight paths combine null/nonzero group effects with fixed-covariance F,
fixed-covariance bootstrap, estimated-lambda bootstrap, and estimated-lambda
bootstrap with known observation SEs. Each path has 8 datasets at 24 tips in
quick mode, or 64 at 64 tips in confirmation mode. Bootstrap tests use 99 and
499 draws respectively. Each tests `y ~ C(group) + x` against `y ~ x`.

The generator is independent of `simulate_pgls_trait`: it constructs Gaussian
covariance from root-to-node path incidence. Lambda cycles through 0, 0.5, and
1, tree shapes and branch units follow the existing runner, and grouping
alternates between dispersed labels and contiguous clade-associated tip
blocks. The nonzero group effects are +0.7 and -0.5, the covariate coefficient
is 0.3, and normalized process variance is 0.7. Observation SEs range from 0.1
to 0.4 on error paths. Every task has deterministic independent random streams.

The fit stage caches each dataset's p-value, statistic, fitted lambdas,
convergence, boundary status, runtime, bootstrap failure messages, and Monte
Carlo SE. The score stage reuses those fits without rerunning a test. Reports
keep unavailable tests in their denominators and separately report rejection
rates among available tests with exact binomial 95% intervals. Null rejection
and nonzero-effect power are empirical diagnostics, not favorable-recovery
release gates. Subgroups are small and designs are heterogeneous; pooled
fractions cannot guarantee calibrated inference in every setting. The public
result retains individual bootstrap statistics; bulky study caches remain
untracked while scored evidence stays compact.

### Completed ANOVA study

[Quick results](results-anova-quick.json) contain 64 completed datasets.
[Confirmation results](results-anova-confirmation.json) contain all 512 datasets,
with no task errors, unavailable tests, or failed bootstrap draws. The 384
bootstrap datasets each used 499 draws, for 191,616 completed null replicates.
At a 5% threshold, the pooled confirmation results were:

| Calibration | Null rejections | Null rate, exact 95% interval | Nonzero-effect rejections (power) |
| --- | ---: | --- | ---: |
| Fixed covariance, F | 3/64 | 4.69% (0.98–13.09%) | 60/64 (93.75%) |
| Fixed covariance, bootstrap | 1/64 | 1.56% (0.04–8.40%) | 63/64 (98.44%) |
| Estimated lambda, bootstrap | 1/64 | 1.56% (0.04–8.40%) | 63/64 (98.44%) |
| Estimated lambda and observation SEs, bootstrap | 0/64 | 0% (0–5.60%) | 61/64 (95.31%) |

The scored report includes exact intervals for power and separate summaries
for dispersed and clade-associated groups. These paths use independent data
streams, so differences between their power fractions are not paired method
comparisons. The low observed null rejection fractions and broad intervals do
not establish uniformly exact calibration. In particular, zero rejections in
64 datasets is compatible with a true rejection rate up to about 5.6%.

Estimated-lambda boundary fractions were 68.75–75% without observation error
and 65.63–81.25% with it. The design includes true boundary values and star
trees, where lambda is not identified; these fractions do not by themselves
indicate optimizer failure. Known-covariance paths also record boundary values,
which are supplied parameters rather than fitted boundary estimates. Inspect
shape and grouping as well as convergence when interpreting these diagnostics.

Mean task runtimes were approximately 6–7 seconds for fixed-covariance
bootstrap, 173–174 seconds for estimated lambda, and 243 seconds with
observation error, under eight concurrent local workers. These are workload
measurements, not portable benchmarks or comparisons with R. Scoring reused
saved fits only; numerical-source provenance matches the final batched PGLS
implementation. No remote run or push was performed.

### Integration checks

The final ANOVA-focused tests and regenerated R fixtures pass. Both the new
ANOVA notebook and the linked PGLS notebook execute with saved HTML figures.
An isolated Zensical build succeeds; isolation avoids a concurrent writer to
the workspace's shared `site` output directory.

The final integration run after batching passed **1,856 tests with six skips**.
An earlier run encountered the existing intermittent network-parser test
`tests/network/test_major_tree_parser.py::TestMajorTreeParser::test_single_admixture_edge`:
it expected gamma 0.51 while the parser returned 0.49. That same result was
reproduced from pre-ANOVA revision `5fa210f` in an isolated source extraction.
Network implementation/tests remain unchanged; the final integration run
passed that test as well.

The confirmation workload also motivated batching the PGLS design-column
bilinear products into one pruning traversal. This uses the same scalar
message equations and retains a separate direct residual-RSS calculation to
avoid subtracting large Gram terms. Nine additional tests compare every batch
entry with both the original scalar recursion and independent dense matrices.
A local 64-tip, 19-draw benchmark took 5.42 seconds before batching and 1.89
seconds afterwards, with the same observed LR and p-value (one run; not a
cross-language performance claim). Both study modes use this numerical revision; cache provenance separates
their fits from earlier implementations.

## Parsimony trait indices

Following the [independent plan](parsimony-plan.md), implementation began after
ANOVA's confirmation study was scored and committed. The method now belongs to
PCM because it studies characters on a supplied tree; it does not infer trees.
Both `toytree.pcm.consistency_and_retention_indices(tree, ...)` and
`tree.pcm.consistency_and_retention_indices(...)` are available. The old infer
entry point forwards with a DeprecationWarning; its previously importable
normalization and scoring helpers remain available from the old source module.
The recognizable method name, positional signature, four DataFrame rows, five
columns, and existing permutation metadata are preserved.

### Correctness and behavior changes

Regression checks reproduced the three-state-star score of 1 instead of 2,
the AABB-star score of 1 instead of 2, node-feature mutation during permutations,
duplicate resolved tip aliases and Series labels, tuple-state failures,
permissive count coercion, and fabricated values for undefined ratios.

The implementation uses exact equal-cost unordered Sankoff scoring, including
hard polytomies. It ignores branch lengths and does not choose a favorable
binary resolution. It validates complete tip identities and atomic hashable
states, rejects missing/nonfinite numeric observations, and leaves every input
and node feature untouched. Arrays, DataFrames, internal/foreign nodes, and
ambiguous or duplicate identities are errors.

For K states and n tips, m=K-1, g=n-max(state frequency), and s is the minimum
score on the supplied topology. CI=m/s and RI=(g-s)/(g-m) retain NaN when their
denominators vanish; RCI and undefined null summaries propagate NaN. Score
bounds are checked instead of concealing invalid scores with clipping.
`npermutations=0` requests descriptive indices only. Inclusive permutation tails
retain `(exceedances+1)/(B+1)` and the shared simulation RNG contract.

One private scorer batches permutations in bounded workspace. The internal
batch is at most 64, with a 16 MiB DP-workspace target; at least one replicate
must fit, so this is not an absolute process-memory limit. Each replicate still
makes exactly one Generator.permutation call. When g=m, the bounds prove the
score cannot vary; the implementation skips DP but preserves all requested RNG
advancement. No new public tuning parameter, dependency, or parallelism was
introduced.

### Independent evidence and reproduction

```bash
# Stored R references are regenerated only when R and its packages are installed:
Rscript validation/pcm_inference/generate_r_parsimony_references.R
# Python tests consume the stored fixtures without requiring R:
python -m pytest tests/pcm/test_parsimony_indices.py tests/infer/test_parsimony.py -q
# Exact suite now includes the parsimony checks alongside Gaussian/CTMC/ANOVA gates:
python validation/pcm_inference/run_validation.py --suite exact --stage all \
    --output validation/pcm_inference/results-parsimony-exact.json
# Run this benchmark as a module from the repository root:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.benchmark_parsimony \
    --output validation/pcm_inference/results-parsimony-benchmark.json
```

The independent oracle enumerates internal-state assignments and directly counts
changed edges. It checks all binary and three-state tip assignments on four
small binary/asymmetric/multifurcating topologies. Additional tests cover both
permutation tails, ties and null means, input/feature preservation, exact node
identity, rooting and branch changes, tuple/numeric labels, zero permutations,
single-tip and singleton cases, undefined ratios, adaptive batches, and RNG
advancement. The new PCM test file contains 50 tests, including parameterized
cases and exhaustive loops.

The `r_parsimony_*` fixtures contain 30 cases: five tree shapes crossed with
clustered, interleaved, three-state, constant, singleton, and all-distinct
patterns. Generated by phangorn 2.12.1 and ape 5.8.1, they match equal-cost
`parsimony(method="sankoff")`, `CI`, `RI`, and the product of the R indices.
Literal USER states and hard-polytomy treatment match on both sides. This is
matched numerical agreement, not a superiority claim or a comparison of R's
weighted costs, ambiguity handling, or tree-search methods. Recorded package
versions and all trees/traits are included with the fixtures.

[Exact-runner evidence](results-parsimony-exact.json) records a completed gate
task with **154 passing numerical tests** and no errors. The focused PCM and
legacy parsimony run passed **379 tests**. Full integration passed **1,906 tests
with six existing skips** and two expected legacy-entry-point deprecation
warnings. No new full-suite failures were introduced.

[Local benchmark evidence](results-parsimony-benchmark.json) records source and
environment provenance for 10,000 permutations at 100 and 500 tips with two and
four states. The final implementation took about 0.2 seconds at 100 tips and
about one second at 500 tips in this local run. These timings are descriptive,
without a CI timing threshold or a comparison against R. The benchmark fixes
tree and RNG seeds and preserves the measured results rather than selecting
favorable timings.

### Documentation

The canonical `pcm-parsimony-CI-RI` notebook retains its URL and moves from infer
to PCM in navigation. All 13 code cells execute and produce four automatically
rendered HTML/SVG tree figures: the original seeded three-state simulation,
observed versus shuffled assignments, clustered versus interleaved states, and
a hard-polytomy example. Smaller examples explain undefined constant/singleton
indices. References are cited throughout and collected at the end, with a
separate validation section describing the matched R scope.

The original seeds are retained. Under the current simulator, that main
realization has m=2, s=8, g=9 and a signal-tail p-value near 0.57; the explanation
reports its lack of evidence against the permutation null rather than changing
the simulation to obtain significance. Figures were inspected, the published
Markdown was regenerated, and an isolated Zensical build verifies the page and
PCM navigation. The two protected user notebooks remain untouched.


## Additional character-model implementations

The [character-model roadmap](character-model-roadmap.md) proposes fitting,
ancestral reconstruction and paired simulation APIs for hidden-rate CTMCs,
supplied continuous regimes, correlated discrete characters, multivariate
BM/OU and ordered threshold traits. It specifies implementation order, root
and identifiability conventions, independent numerical gates, matched R
comparisons and recovery studies. All five implementations and their confirmation
studies and dedicated executed documentation pages are complete within their
recorded model structures and validation limits.

The revised ancestral-reconstruction notebook introduces its three current
methods explicitly, compares ER/SYM/ARD node probabilities with a common
uniform root prior, and compares BM/OU/EB conditional means and intervals on
the same observations. It preserves the original tree and simulation seeds,
truth and tip plots, internal-evidence example and PGLS demonstration. The
validation discussion continues to distinguish exact conditional checks from
parameter uncertainty and from direct R ASR comparisons that are not yet stored.


Verification of this documentation revision: all 18 code cells execute, nine
HTML/SVG figures are saved, and the new comparison figures were inspected.
Notebook-specific checks confirm posterior normalization, fixed observed
states (including internal evidence), nonnegative Gaussian variances and
conditioned root values. The 136 focused fitting/reconstruction tests pass,
local page links resolve, and an isolated Zensical build succeeds.

Full integration reported **1,905 passed, six skipped, and one failure**:
`TestMajorTreeParser.test_single_admixture_edge` again returned gamma 0.49
where the test expects 0.51. This is the same intermittent network-parser
failure previously reproduced from pre-ANOVA revision `5fa210f` and recorded
above. This revision changes only documentation and the roadmap; numerical
implementation and network tests are unchanged. The earlier 1,906-pass run
remains historical evidence, not the result of this integration run.


### Character-model implementation progress

The implementation goal is active. The first internal milestone extracts
fixed-Q likelihood/conditioning into a shared log-domain observation-mask
engine. Ordinary ER/SYM/ARD fitting delegates to that engine without changing
its public contracts. Eight new checks compare compound observed/hidden masks
with exhaustive assignments on binary, multifurcating and zero-edge trees,
and preserve impossible transitions and very small positive probabilities.
The focused core, CTMC, simulator, stochastic-mapping and hardening run passes
145 tests. Hidden-rate public methods, studies and documentation follow next;
the remaining character families still have proposed APIs only.


#### Hidden-rate CTMC fitting and reconstruction

The public hidden-rate fitter, reconstructor and paired simulator are now
implemented. The observed-major compound Q uses independent ER/SYM/ARD rates
within each regime and hidden switching shared across observed states. Exact
fixed zeros, missing/internal evidence, explicit root priors, seeded restarts,
all-start diagnostics and fingerprint-checked reuse are supported. Observed,
hidden and compound posterior tuples retain their declared order.

The focused run passes **198 tests**, including 53 hidden-model checks.
`generate_r_hidden_references.R` generated 36 corHMM 2.8 fixed-parameter
likelihood and internal-posterior fixtures spanning two/three observed states,
three rate constraints, two root priors and three tree shapes. All agree after
explicit ordering conversion. corHMM's root-only star reconstruction raised
a dimension-dropping error, so the matched multifurcating fixtures have two
internal nodes; independent large-star tests remain present. This comparison
does not establish optimizer parity or a statistical/runtime advantage.

The independent study generator uses exponential event waiting times, with
homogeneous, weak, strong and misspecified hidden-rate scenarios. Its 32-task
[quick study](results-hidden-quick.json) completed without task errors; all
selected fits converged. The small study does not show a universal ancestral
accuracy benefit. Homogeneous and weak scenarios had slightly poorer pooled
Brier/log scores under the hidden model, while the misspecified scenario had
lower classification error but poorer probability scores. Nodes within a tree
are dependent, and node-depth summaries and calibration bins remain available.
Confirmation and the dedicated documentation page are still in progress.

```bash
python validation/pcm_inference/run_validation.py --suite hidden --mode quick --stage fit --ncores 4
python validation/pcm_inference/run_validation.py --suite hidden --mode quick --stage score --output validation/pcm_inference/results-hidden-quick.json
python validation/pcm_inference/run_validation.py --suite hidden --mode confirmation --stage fit --ncores 4
python validation/pcm_inference/run_validation.py --suite hidden --mode confirmation --stage score --output validation/pcm_inference/results-hidden-confirmation.json
```


#### Completed hidden-rate study and documentation

[Confirmation results](results-hidden-confirmation.json) contain all 256 binary
64-tip datasets (64 per scenario), with no task errors and 254 converged fits.
The two unconverged fits are retained in summaries. Lower probability scores
and lower classification errors do not always coincide: under strong hidden
heterogeneity, the hidden model improved pooled Brier score (0.1855 vs 0.1967)
and log loss (0.2831 vs 0.3029), but classification error was slightly higher
(14.38% vs 13.88%). The advantage is not universal; the misspecified model had
poorer Brier/classification scores but better log loss than homogeneous ER.

The report includes calibration bins and depth strata. Each scenario has
3,040 internal-node predictions, but nodes from one tree are dependent; these
pooled scores are descriptive. Fitted rate distributions have very large
upper tails under saturation and weak identifiability, sometimes even when
the generating process is homogeneous. Median rates alone conceal this;
bias/RMSE and optimizer-start disagreement remain recorded. Boundary fractions
range from 6.25% to 20.31%. There is no matched empirical superiority claim
against R and no parameter-interval coverage claim.

Confirmation was fitted/scored at numerical revision `7095951`. A subsequent
failure-path regression reproduced a NaN first optimizer start hiding a valid
later result. The selection rule now excludes nonfinite objectives when a
finite candidate exists and retains unsuccessful starts in diagnostics.
The [selection audit](results-hidden-selection-audit.json) replays that rule
on all 2,560 saved starts: every score was finite and no selected likelihood
or convergence status changed. This narrowly verifies the selection safeguard;
it does not claim arbitrary numerical revisions preserve a historical study.
Reproduce it with `python -m validation.pcm_inference.audit_hidden_selection`.
The final quick study is rerun on the guarded implementation with its own
numerical-source provenance; confirmation retains its original provenance.

The dedicated `pcm-fit-discrete-hidden` notebook has 13 executed code cells
and four HTML/SVG figures. It plots simulated character/regime truth and the
observed tips before fitting; interprets the fitted Q, start diagnostics and
AIC comparison; separates joint and marginal probabilities; and demonstrates
missing observations, one-regime reduction and fixed-rate sensitivity. Its
main realization is intentionally retained despite saturated fitted rates,
with the weak-identification lesson explained rather than hidden by a new seed.
The ASR and simulation outlines link to this page. Local links and figures
were checked and an isolated Zensical build succeeds.


Final hidden-milestone checks: the 57 hidden-model tests and eight shared
compound-pruning checks pass after the nonfinite-start safeguard. The final
32-task quick rerun has no task errors and all selected fits converge. The
notebook executes on the final code and the documentation build passes. Full
integration reports **1,970 passed, six skipped, and the same one pre-existing
network-parser failure** (`test_single_admixture_edge`, gamma 0.49 vs 0.51).
No new full-suite failure was introduced. Supplied-regime continuous models
are the next implementation milestone.

### Supplied continuous regimes: implementation and exact gates

The second family now provides `fit_continuous_regime_ml` and
`infer_ancestral_states_continuous_regime_ml`, with the existing
`simulate_continuous_trait` as its generative partner. BM supports separate
or shared diffusion rates. OU supports separate or shared optima, with common
attraction and diffusion; other sharing patterns require later validation.
The incoming child's regime applies to the entire branch. A known root is
fixed; otherwise BM estimates a root mean and OU ties it to the root regime's
optimum. No stationary root variance or branch-height normalization is added.

The 46 focused Gaussian/regime tests include independent dense structural
covariances, profiled means and likelihoods, noisy all-node conditioning,
one-regime reductions, rate-design and mean-design rank failures, branch-unit
rescaling, missing/duplicate identities, valid zero diffusion and zero edges,
and simulator moments. Fitting allocates only tip covariance; reconstruction
creates the required all-node covariance. Boundary likelihood ties within
floating-point precision prefer an explicitly evaluated endpoint.

`generate_r_regime_references.R` stores 48 OUwie 3.0.2 comparisons spanning
balanced, asymmetric and multifurcating trees, two branch-unit scales,
measurement errors, BM and three OU attraction strengths. These compare fixed
covariance parameters with profiled means and likelihoods. Match
`root.station=FALSE`, `get.root.theta=FALSE`, `scaleHeight=FALSE` and
**`shift.point=1`**, which assigns the full incoming branch to its child regime.
OU matches within 1e-9; BM within 1e-5 because OUwie implements BM using
alpha=1e-10 and direct exponential differences. This is not optimized-fit,
ancestral-posterior, accuracy or runtime superiority evidence. OUwie.fixed's
invert path rejects the tested explicitly fixed-root theta configuration with
non-conformable arguments; independent dense calculations cover that case.

The new `regime` study suite generates affine Gaussian transitions independently
and records all starts. Its four scenarios are BM rate differences, OU optima,
OU with known measurement errors, and weak OU attraction with a rare regime.
It cycles four tree shapes and three branch-unit scales. It compares fitted
conditional ancestral intervals with oracle intervals at generating parameters.
Root RMSE is separate: a conditionally fixed root's zero variance cannot be
interpreted as an interval for uncertainty in the estimated root. Nodes within
a dataset are dependent, so pooled coverage is descriptive. The completed quick/confirmation studies, dedicated documentation and
integration are recorded below.

A notebook timing check exposed wasted optimization on structurally singular
zero-diffusion faces. The fitter now rejects these faces after one covariance
check, retaining the failed candidate and diagnostic. This cannot remove a
valid face under the supported sharing patterns: changing other positive BM
rates cannot change a PSD covariance sum's support; supported OU diffusion is
shared. The 87 focused Gaussian, regime, existing-fit and simulator checks
pass. The early confirmation run was stopped before modifying source; quick
and confirmation studies are restarted against this guarded revision.

#### Completed regime confirmation and stable simulator reuse

Confirmation finished and was scored **before** the simulator correction, at
commit `4a8303f` and numerical-source hash
`c43efdcb16d01aa35eb874ddc1571b799036848513c14686d115751b8abd6262`.
All 256 datasets produced converged selected fits and no task errors. For BM,
OU, OU with known error, and weak OU with a rare regime, respectively, boundary
fractions were 0%, 29.7%, 26.6%, and 43.8%. Nonroot conditional 95% coverage was
92.8%, 90.7%, 94.6%, and 94.7%; oracle coverage at generating parameters was
96.0%, 93.5%, 94.1%, and 94.3%. Each scenario pools 2,976 related ancestral
nodes, not independent replicates. Star datasets still contribute to parameter
and convergence summaries. Root RMSE is reported separately.

The compact [confirmation results](results-regime-confirmation.json) preserve
all scenarios, including extreme optimum estimates under weak attraction.
BM diffusion medians were 0.150 and 1.147 against 0.15 and 1.2. OU attraction
and diffusion have broad tails and boundary fits; rare-regime optima can exceed
1e15 in magnitude. Small alpha with large optimum can preserve directional
drift through their product. Do not interpret numerical convergence or a
full-rank mean design as precise parameter recovery.

Checking simulation from these extreme fits reproduced cancellation in the
existing scalar OU mean formula, including loss of a nonzero parent at exact
alpha=0 with a very large optimum. Three high-precision Decimal regressions
failed before the correction. The stable affine expression uses expm1 for
the optimum weight and now passes them, preserving RNG draw order. The 90
focused Gaussian, regime, simulator and existing-fit checks pass. This simulator
change does not affect the independent `regime_task` generator or any inference
code; the completed confirmation retains its original source provenance.

Full integration before that correction passed **2,017 tests, six skipped**.
The isolated snapshot with the final simulator correction reported **2,018
passed, seven skipped, and the existing intermittent network-parser failure**
(`test_single_admixture_edge`, gamma 0.49 versus 0.51). The seventh skip was
caused solely by the snapshot having no Git index; all six tests in its module
pass in the actual checkout. Executable production Python was compared with
the tested snapshot and matches. No new full-suite failure was introduced.

The final quick replay at commit `d004dc8` has 32 converged fits and zero task
errors. Its selected likelihoods and convergence flags are exactly unchanged
from the pre-simulator-correction quick run. Numerical source hash:
`586aee486c7721a8528d9417f62fcafa95d1e75bccc4ea508b122495588e7bd8`.
The confirmation remains linked to its actual earlier source; no saved fit
was relabeled with a newer provenance or silently refitted during scoring.

The dedicated `pcm-fit-continuous-regime` notebook executes all 15 code cells
and contains five inspected tree/trait/interval figures. It teaches a main BM
rate comparison, a separate OU-optimum demonstration and a known-error example,
with observed trees drawn before fitting. Interpretation uses the actual
seeded outcomes. References, options/units, root and regime conventions, and
measured recovery limitations are explained. The continuous simulator and ASR
overview link to the new page. Final Markdown publication, local-link/output
checks and the isolated Zensical build pass. The protected working notebooks
remain untouched. The supplied-regime family is complete for its documented
BM and shared-diffusion/shared-attraction OU structures; correlated discrete
characters are next in the roadmap.

### Correlated binary characters: implementation and exact gates

The third family now implements `fit_discrete_correlated_ctmc`,
`infer_ancestral_states_discrete_correlated_ctmc`, and
`simulate_discrete_correlated_trait`. The independent model has four
forward/reverse rates; the dependent model has eight rates conditional on the
other character. Only one character changes in an instantaneous event. Joint
states remain tuples in the Cartesian product of ordered named columns.
Partial missingness leaves compatible joint states; internal components are
fixed observed evidence. Reconstruction returns per-character marginals and
a separate labeled joint-posterior table, at the fitted parameters.

Twenty-four stored phytools 2.4.4 fixtures reevaluate `fitPagel` fitted Q
likelihoods and compare separately computed `ancr.fitMk` joint-state node
probabilities, matching three tree shapes, two branch scales, both candidate
models and uniform/nonuniform fixed root priors. They agree within 1e-8. This
is fixed-Q/ancestral agreement, not equality of optimized solutions or a claim
of greater statistical accuracy than R. The generation script and versions
are stored with the fixtures.

The 141 prestudy checks cover paired enumeration/factorization, labels,
missingness, all-zero-tree identifiability, generator contracts, matched R
references, existing hidden/ordinary CTMCs, stochastic mapping, and study
checkpoint/failure logic. A reproduced Pandas missing-value promotion defect
is corrected for both paired and hidden observations: exact integer-valued
floats are normalized as observations; explicit state names remain strict,
and Booleans/fractional categories are still rejected.

Repeated likelihood evaluation uses per-child scaling and batched transition
matrix validation. If a positive state entry underflows, it recomputes in the
existing log domain; tests include weak soft evidence, tiny transitions,
tiny root priors and a state required by later observations. Structural zeros
remain exact. [Local timing](results-compound-pruning-benchmark.json) compares
these two internal likelihood paths at identical Q. It is neither a timing
test gate nor an R runtime comparison.

The `correlated` recovery suite generates independent Gillespie histories for
four scenarios: independent/dependent rates with balanced or rare prevalence.
Every eleventh tip lacks its second component. Both models use the same fixed
joint root prior and rate bounds. Three-start fits retry with ten starts for
convergence or nesting problems; the same policy applies to observed and
bootstrap datasets. Every attempt remains inspectable.

Confirmation will use 256 64-tip datasets. A **bootstrap pilot** on the first
16 datasets per scenario uses 49 null draws each (p-value increments of 0.02),
with exactly preserved missingness. This is a deliberately limited calibration
diagnostic, not evidence of precise nominal Type-I error or power. Its null
generator uses independent analytic binary transitions, avoiding infeasible
Gillespie loops at saturated fitted rates without clipping those rates.
Each bootstrap fit pair is checkpointed with the null-Q/prior/missingness
fingerprint. Failed draws stay in the denominator through best/worst p-value
bounds; those bounds are not confidence intervals. Selected outer-task failures
also remain in the calibration denominator with unresolved [0, 1] bounds. Quick mode uses eight
24-tip datasets per scenario, with nine-draw pipeline checks on the first two;
it cannot produce a p-value below 0.05 and is not a calibration estimate.

The dedicated page, completed studies and full integration remain pending
for this family. Earlier hidden/regime studies keep their historical source
provenance. Current integration and hidden quick regression results for the
shared-CTMC changes are recorded below.

The correlated quick pipeline at `7e79b68` completed **32 observed datasets,
all converged, zero task errors**, and 72 bootstrap fit pairs. Three bootstrap
pairs failed the conservative nesting check after retries (dependent likelihood
below independent by about 1e-7 to 5e-7); their draws remain unresolved in p-value
bounds, not silently discarded. The nine-draw resolution precludes rejection
at 0.05, so its zero rejection count is not a calibration result.
[Saved quick scores](results-correlated-quick.json) retain these denominators.

Full integration at this source reports **2,056 passed, six skipped, and the
previously documented intermittent network-parser failure** in
`test_single_admixture_edge` (gamma 0.49 versus 0.51). There are no new failures.
The current [hidden quick regression](results-hidden-correlated-core-quick.json)
has 32 converged fits and zero task errors. Against the earlier stored hidden
quick run, the maximum absolute likelihood difference is 0.000596 and the
maximum scenario-level ancestral Brier difference is 0.000024. Two boundary
flags change on nearly flat likelihood regions; the runs are not described
as identical. Historical results retain their historical source hashes.
Both new quick studies use numerical source hash
`66af9d7e7312bcc65d7b06da1c66b5beb3b15a042538dabbf18e922bc6f9f2bb`.

The 256-dataset correlated confirmation and its 64-dataset, 49-draw bootstrap
pilot completed locally with eight task workers and single-threaded BLAS.
Each bootstrap pair is checkpointed. The [completed confirmation evidence](#correlated-confirmation-completed)
retains all failed comparisons and explains the calibration limits.

An additional precision audit reproduced four failures with positive subnormal
partial probabilities: they had not become zero, but had already lost enough
relative precision to shift a log likelihood by about 1e-5 or more. The scaled
engine now falls back before supported weights/messages/products/root masses
enter the subnormal range. Zero support remains exact. Five additional cases
cover this range, and assertions use zero relative tolerance for the targeted
analytic log likelihoods. All **146 focused CTMC/study checks** pass after the
correction.

The confirmation was moved to the detached worktree
`/tmp/toytree-correlated-7e79b68`, whose complete numerical/dependency provenance
was verified identical to the original run. It resumed against the same cache,
retaining completed bootstrap pairs. That confirmation retains fit commit
`7e79b68`, source hash `66af9d7e...`, and was scored from that worktree.
Final-source quick checks and integration validate the subnormal correction
separately. The earlier quick results above precede this correction.

At precision-fix commit `46093bf`, final integration reports **2,061 passed,
six skipped, and only the same intermittent network-parser failure**. The
[final correlated quick study](results-correlated-final-quick.json) and
[final hidden quick regression](results-hidden-correlated-final-quick.json)
complete 64 datasets with all observed-data fits converged and zero task
errors. Every scored statistical summary is exactly unchanged from the
pre-subnormal-fix quick studies (runtime and provenance are excluded from that
comparison). Final numerical source hash:
`f7c8331af9a44f4c46e9322dbb83662a6d4b9a5dfe3c40ac1ee0ef03bca27c5e`.

The dedicated correlated notebook/page and cross-links pass an isolated
Zensical build. Chromium inspection at a 1,280-pixel viewport confirms all
**11 tables** and the new validation figure remain inside the article and
clear of the sidebar. The article spans x=288.5–976.5; the figure spans
x=292.5–972.5. The existing scroll containers remain available for wide
DataFrame outputs.

The final-source notebook executes **18 code cells** and contains **six
inspected figures**: paired observed tiles, generating/fitted rate contrasts,
marginal ancestral pies, joint ancestral pies, an independent simulation,
and the confirmation-study oracle comparison. Its completed validation section
reports the recovery and bootstrap limits, references, actual seeded
interpretations, and smaller missingness/irreversibility examples. Notebook
output checks, publishing and the isolated documentation build pass.

To resume or score the frozen confirmation, use its checkout and the original
cache (do not switch numerical source mid-study):

```bash
cd /tmp/toytree-correlated-7e79b68
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /home/deren/miniconda3/envs/toytree-dev/bin/python \
  -m validation.pcm_inference.run_validation \
  --suite correlated --mode confirmation --stage fit --ncores 8 \
  --cache /home/deren/Documents/tools/toytree/validation/pcm_inference/cache-v1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /home/deren/miniconda3/envs/toytree-dev/bin/python \
  -m validation.pcm_inference.run_validation \
  --suite correlated --mode confirmation --stage score \
  --cache /home/deren/Documents/tools/toytree/validation/pcm_inference/cache-v1 \
  --output /home/deren/Documents/tools/toytree/validation/pcm_inference/results-correlated-confirmation.json
```

A separate [postprocessing audit](analysis/audit_correlated.py) now checks the
complete saved design against raw optimizer and bootstrap records. It verifies
winning starts, likelihood-ratio and AIC calculations, generating-null
fingerprints, all planned bootstrap indices, failed-draw bounds, and the set
of ancestral nodes. It independently recomputes joint Brier scores and reports
results by tree shape, including both node-weighted scores and equally weighted
dataset contrasts. Failed comparisons stay in selection/calibration denominators;
all available reconstructions remain in ancestral scoring, with that scope stated.

Four additional focused tests verify false convergence labels, explicit null
matrices and probability bounds, weighting differences, and runtime exclusions.
The audit passes all 32 final-source quick datasets and **72 saved bootstrap
comparisons**; [its compact report](results-correlated-quick-audit.json) is a
pipeline check, not a calibration claim. It records its own source SHA256 and
does not modify fit provenance or trigger refitting. The main fit-source hash
remains `f7c8331a...` after adding this postprocessing module.

Timing needs particular care after a checkpoint restart: a resumed task timer
omits bootstrap work completed before that restart. The audit therefore reports
complete nonbootstrap fit-plus-reconstruction task timings and makes no claim
about total bootstrap CPU effort from those partial timers.

To independently audit the saved confirmation scores, run from the main checkout:

```bash
/home/deren/miniconda3/envs/toytree-dev/bin/python \
  -m validation.pcm_inference.analysis.audit_correlated \
  --scores validation/pcm_inference/results-correlated-confirmation.json \
  --cache validation/pcm_inference/cache-v1 \
  --output validation/pcm_inference/results-correlated-confirmation-audit.json
```

The full integration suite at commit `a4c6e07` passed on 2026-09-13: **2,069
passed, six skipped, no failures**, in 339.44 seconds. The six skips cover the
disabled alien-tree tests and opt-in performance/live-OpenTree checks. This
includes the seven postprocessing audit/oracle tests; the confirmation study
was still running when this check finished.

A [known-generating-rate oracle diagnostic](analysis/oracle_correlated.py)
separately evaluates what ancestral probabilities would be available if the
simulation's Q and root prior were known. It regenerates each deterministic
realization and checks its ancestral truth, both fitted likelihoods, and both
sets of saved ancestral probabilities before scoring the oracle. This is
postprocessing only: it never repeats optimization or changes cached fits.
Its fixed-Q evaluator has separate exhaustive-enumeration, zero-branch, and
analytic binary-probability tests.

The [quick oracle report](results-correlated-quick-oracle.json) covers all 32
saved quick datasets. The independently evaluated fitted log likelihoods agree
within `1.5e-14`, and the saved ancestral probabilities agree exactly. Oracle,
independent-fit, and dependent-fit Brier scores are reported with both node and
dataset weighting. The oracle uses simulation truth unavailable in empirical
work; it is neither another selectable model nor an R performance comparison.
Its contrasts reflect parameter-estimation and model-misspecification costs,
not a causal decomposition, and finite simulation averages need not rank the
oracle first. All available ancestral outputs, including nonconverged fits,
remain in these summaries. The postprocessor and regeneration functions have
separate source fingerprints; the fit-source hash remains unchanged.

To reproduce the oracle diagnostic from saved confirmation scores without
refitting:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /home/deren/miniconda3/envs/toytree-dev/bin/python \
  -m validation.pcm_inference.analysis.oracle_correlated \
  --scores validation/pcm_inference/results-correlated-confirmation.json \
  --cache validation/pcm_inference/cache-v1 \
  --output validation/pcm_inference/results-correlated-confirmation-oracle.json
```


### Correlated confirmation completed

The frozen confirmation study and its separate score stage completed all
**256 datasets (64 tips each) and 3,136 bootstrap comparisons**, with no task
errors. There were 255 converged observed comparisons and one unresolved pair.
The complete [scores](results-correlated-confirmation.json),
[checkpoint audit](results-correlated-confirmation-audit.json), and
[known-rate oracle report](results-correlated-confirmation-oracle.json) retain
fit commit `7e79b68` and source hash `66af9d7e...`. The audit passes every
planned task/draw identity, generating-null fingerprint, selected start,
likelihood-ratio/AIC calculation, posterior vector and failed-draw bound.

| Generating process | Converged pairs | A boundary in either fit | Dependent AIC wins |
| --- | ---: | ---: | ---: |
| Independent | 64/64 | 16/64 | 3/64 |
| Dependent | 63/64 | 28/64 | 42/63 |
| Independent, rare | 64/64 | 33/64 | 3/64 |
| Dependent, rare | 64/64 | 33/64 | 36/64 |

The bootstrap pilot retains 16 selected datasets per condition, including
incomplete p-values. Seventy of 3,136 draws remain unresolved after retries.
Rejection-count ranges below use the lower/upper failed-draw assignments;
they are not confidence intervals or a claim of calibrated Type-I error.

| Generating process | Complete p-values | Unresolved draws | Rejections out of 16 |
| --- | ---: | ---: | ---: |
| Independent | 12/16 | 21/784 | 0–1 |
| Dependent | 11/16 | 9/784 | 11–14 |
| Independent, rare | 5/16 | 33/784 | 2–3 |
| Dependent, rare | 12/16 | 7/784 | 10 |

The independent rare-state condition has two to three false rejections among
16 selected datasets. Together with the 0.02 p-value resolution, this limits
any Type-I error or power claim. Complete-case intervals in the raw score
report describe the resolved subset only. The public page uses the all-selected
bounds and does not advertise a generally calibrated bootstrap-testing API.

Joint ancestral Brier scores (independent fit / dependent fit / known-rate
oracle) are 0.316809 / 0.416555 / 0.158764 under independent evolution;
0.237502 / 0.251798 / 0.082019 under dependent evolution;
0.200541 / 0.223391 / 0.074525 under independent rare-state evolution; and
0.213488 / 0.207191 / 0.086995 under dependent rare-state evolution.
Each condition contributes 3,040 internal nodes; equally weighted dataset
scores and tree-shape/depth summaries remain available in the reports.
The dependent fit improves Brier score only in the dependent rare-state
condition, while joint log loss and misclassification can favor different
candidates. Known parameters improve these simulation averages markedly;
this oracle is unavailable in empirical work and does not identify a unique
cause of estimation error. All reconstructions, including the failed fit,
remain in the recovery summaries.

Rate recovery is often poor: the dependent rare-state `q20` has reference-unit
truth 0.8, median 15.39 and RMSE about 30,784. Extreme and boundary estimates
are retained. These results distinguish exact likelihood/posterior agreement
from successful parameter recovery and rule out a universal ancestral-accuracy
claim. No R accuracy or speed advantage is established.

The oracle independently regenerates all 256 realizations and reproduces
saved fitted likelihoods within 8e-14 and ancestral probabilities exactly.
Its runtime/source provenance is separate from the original fit provenance.
The later subnormal-precision fix remains supported by its exact numerical
tests and unchanged final-source quick summaries. The current full integration
run at `a4c6e07` has 2,069 passing tests, six documented skips and no failures.
Timing summaries use complete nonbootstrap tasks only, because restarted
bootstrap task timers omit earlier checkpointed work.


### Multivariate Gaussian models: implementation and exact gates

The fourth character family is in progress (2026-09-14). Public
`fit_multivariate_continuous_ml` and
`infer_ancestral_states_multivariate_continuous_ml` now support BM, scalar OU,
and diagonal OU with complete labeled tips, optional known within-tip error
covariance, and fixed or fitted roots. Results retain labeled diffusion R,
selection A, evolutionary correlations, root/optimum vectors, all-start
convergence/boundary diagnostics and fingerprint-checked reuse. Reconstruction
returns marginal variances and each node's full conditional trait covariance,
without allocating an all-ancestral-pair covariance.

The staged independent Gaussian/API/related-simulator gates pass 154 tests.
They cover exact matrix-normal ML, generic dense joint optimization, independent
edge-integrated OU covariance, full Gaussian conditioning, univariate reductions,
trait/time scaling, missing/ambiguous inputs, zero edges, weak attraction,
measurement error, exact PSD boundaries, and a diagnosed unbounded-likelihood
case for mixed exact/noisy observations. Four reproduced multivariate simulator
mean-cancellation failures are fixed, including zero and tiny attraction and a
nonsymmetric neutral selection matrix. General matrix OU, regime and EB
simulation scope is preserved. The numerical OU optimizer uses a reversible
variance-like coordinate change to reduce diffusion/attraction coupling; this
changes neither the objective nor reported diffusion units.

Stored mvMORPH 1.2.1 references add 72 passing comparisons and 240 ancestral
rows, generated by `generate_r_multivariate_references.R`. Likelihoods, profiled
means where matched, and conditional ancestral means/marginal variances agree
within 1e-9 across BM/scalar OU/diagonal OU, three tree shapes, two branch units,
known diagonal error and explicit root conventions. In the numeric-root OU
fixtures both root and optimum are fixed: these are fixed-parameter checks,
not parity of optimum estimation. No joint ancestral covariance or optimized
covariance-estimator parity with mvMORPH is claimed. Independent dense tests
cover joint covariance and correlated within-tip error, which these R fixtures
do not test. Ordered numeric diagonal attraction is passed explicitly in R:
mvMORPH's matrix-to-start conversion can reorder trait-specific eigenvalues.

The `multivariate` study suite adds independent edge-innovation generation,
known-parameter oracle reconstruction, and refit-free marginal/joint coverage
scoring. Eight runner/scoring tests pass. Its seven scenarios are BM, BM with
error, scalar OU, scalar OU with error, diagonal OU, weak scalar OU and a
higher-dimensional BM case. Confirmation crosses all four tree shapes with
2/3 traits and diffusion correlations 0/0.7; the higher-dimensional case uses
16 traits on 64 tips. Branch units cycle through 1, 0.01 and 100. Each fitted
model uses 10 starts and a 1000-iteration limit, including explicit boundary
searches. Failed tasks and available nonconverged fits remain visible. Root
conditional covariance is zero, so root summaries do not represent uncertainty
in estimated root parameters. No R statistical superiority is claimed. The confirmation study must finish
before starting threshold models.


### Multivariate documentation and preliminary recovery checkpoint

The implementation checkpoint is `21ec5c3`. Full integration at that checkpoint
passed **2,228 tests**, with six documented skips and no failures. The dedicated
[multivariate fitting page](../../docs/pages/pcm-fit-multivariate-continuous.md)
is an executed notebook covering a plotted bivariate BM example, diffusion and
correlation interpretation, full conditional ancestral ellipses, known correlated
observation error, fixed roots, and scalar/diagonal OU model comparison. The OU
example retains a near AIC tie and an overestimated attraction rate. Existing
multivariate simulation wording and examples are retained and linked to fitting;
the ancestral overview links to the new family. These three notebooks execute
without errors, and the Zensical documentation build passes.

`results-multivariate-quick.json` contains 56 fits (eight per scenario, 24 tips),
all converged without task errors. This is a preliminary check, not a precise
calibration estimate. The independent saved-fit audit reproduces all likelihoods
within 1e-13, all ancestral means within 9e-15 and full node covariance blocks
within 3e-15 across 980 ancestral nodes. Its source digest is recorded separately
in `results-multivariate-quick-audit.json`; audit work does not invalidate fits.
Twelve audit tests cover independent references and altered-checkpoint rejection.
The eight study tests also pass alone; a test-only lazy-registration correction
makes the conditioning-failure preservation test independent of import order.

The preliminary empirical results are materially less reassuring than the exact
numerical comparisons. Joint 95% non-root coverage ranges from 0.62 to 0.92
across scenarios, compared with 0.92 to 0.98 for the known-parameter oracle.
Six-trait BM has joint coverage 0.66 despite marginal coverage 0.91. OU boundary
frequency reaches 0.88, and diffusion error can be large. These conditional
intervals omit estimated-parameter uncertainty; weak attraction and equal-depth
star trees also limit separate identification of attraction and diffusion.
Figures and prose retain these limitations, with no universal improvement claim.

The confirmation run uses a frozen detached checkout of `21ec5c3`, numerical
source hash `ae9fb63a58465f5f04ff31fcde53d0b496104352c667e74b3e88efcbc942f953`,
and the documented Python/library provenance in the quick report. It contains
448 independent datasets, 64 per scenario, with 64 tips and 16 traits in the
higher-dimensional scenario. Scoring will run from that same frozen checkout;
notebook, publication and audit changes can proceed without relabeling fits.
The post-documentation integration run at `4326f64`, including the new audit
tests and isolated-import correction, passed **2,240 tests**, with six documented
skips and no failures. This checkpoint does not declare the multivariate
milestone complete.


### Hidden-rate optimizer comparison added during completion audit

The roadmap's optimized-objective comparison is now recorded separately from
its 36 fixed-Q/posterior fixtures. `generate_r_hidden_optimized_references.R`
fits six binary ER/two-hidden-regime, four-tip cases in corHMM 2.8; its stored
rates, objectives, bounds, seeds and versions are in
`fixtures/r_hidden_optimized_cases.csv` and `r_hidden_optimized_versions.csv`.
`analysis/compare_hidden_optimizers.py` fits the same inputs with ToyTree and
writes `results-hidden-r-optimized.json`, retaining both Q matrices, all ToyTree
starts, input/source digests and explicit comparison limitations. Run it with
`--output validation/pcm_inference/results-hidden-r-optimized.json`.

Best objectives agree within 2e-14 across matching root priors, tree shapes,
three free-rate constraints and bounds 1e-5..10. Both implementations' solutions
also match independent exhaustive enumeration within 1e-9. Six focused tests
verify the stored optimized R objectives against enumeration and the public
fixed-Q evaluator; all pass. Combined with the existing hidden-model regressions,
64 focused tests pass. The canonical notebook executes and the documentation
build passes. All six ToyTree fits converge and flag boundaries.
corHMM 2.8 discards per-restart nloptr status during best-restart selection, so
its convergence is recorded as unknown rather than inferred from a finite fit.

All observed-change rates reach the upper bound and become identical between
regimes. The hidden rate is consequently unidentified: in the asymmetric case
with uniform root prior, R returns about 0.00037 and ToyTree about 3.84 at the
same objective. This is a small numerical optimizer diagnostic, not proof of
unique/global solutions or a recovery/runtime advantage. Algorithms, starting
distributions and stopping rules differ. The dedicated hidden-rate page explains
this example alongside the exact comparisons and larger recovery study.


### Multivariate confirmation and completed milestone

The fourth family is complete for the documented BM, scalar-OU and diagonal-OU
structures. `results-multivariate-confirmation.json` scores **448 datasets**
(64 per scenario, 64 tips), all converged with **zero task errors**. Fits and
scores use frozen `21ec5c3`, source hash
`ae9fb63a58465f5f04ff31fcde53d0b496104352c667e74b3e88efcbc942f953`.
Later edits add documentation, audits and separate hidden-model R evidence;
they do not change this family's numerical implementation. The independent
`results-multivariate-confirmation-audit.json` verifies all 448 fitted datasets
and **21,280 ancestral node outputs**: maximum absolute differences are
1.14e-12 in log likelihood, 2.23e-14 in ancestral means and 3.70e-15 in full
within-node covariance. No fits are rerun by scoring or auditing.

Non-root coverage uses 2,976 nodes from 48 datasets per scenario. The other
16 datasets are stars with no non-root ancestors; they remain in parameter,
convergence and root summaries. Nodes within a dataset are dependent. Root
conditional point covariance is not uncertainty in an estimated root value.
Equal-dataset summaries and shape/dimension/correlation breakdowns remain in
the report. The 56-dataset quick results are retained separately, not pooled.

| Scenario | Boundary % | Mean relative R error | Marginal 95% coverage | Joint 95% coverage | Oracle joint coverage | Mean task seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BM | 0.00 | 0.163 | 0.944 | 0.918 | 0.944 | 0.23 |
| BM_error | 0.00 | 0.217 | 0.947 | 0.921 | 0.951 | 31.26 |
| OU_scalar | 26.56 | 3.843 | 0.945 | 0.930 | 0.953 | 1.05 |
| OU_error | 31.25 | 4.611 | 0.941 | 0.852 | 0.958 | 139.52 |
| OU_diagonal | 37.50 | 3.423 | 0.934 | 0.909 | 0.949 | 295.81 |
| OU_weak | 51.56 | 8.796 | 0.940 | 0.927 | 0.950 | 2.42 |
| BM_highdim | 0.00 | 0.338 | 0.939 | 0.676 | 0.953 | 0.21 |

The sixteen-trait BM case shows persistent joint undercoverage (0.676), despite
marginal coverage 0.939 and oracle joint coverage 0.953. It occurs across all
three informative tree shapes and both generating correlations. Known-error OU
has joint coverage 0.940 with two traits and 0.763 with three; 186 non-root
covariance blocks are numerically rank deficient under the scoring tolerance.
These plug-in intervals omit parameter uncertainty and may collapse along
estimated zero/near-zero process-variance directions. Convergence alone does
not establish calibrated ancestral uncertainty.

OU diffusion and attraction remain weakly identified on stars. For weak OU,
mean relative diffusion error is 8.796 but median error is 0.270; the star group
has mean error 34.451, versus 0.231–0.271 on the other shapes. These extreme
fits and boundary estimates remain in the denominators. The methods are not
claimed to resolve rate components unsupported by the tree, nor to improve
universally on univariate models or an R implementation.

Task timing includes independent generation, fitting, reconstruction and the
known-parameter oracle under concurrent local load. Diagonal OU averages about
4.9 minutes per task; known-error scalar OU about 2.3 minutes. This is not an
isolated fitter or cross-language speed benchmark. Ten starts and the original
1000-iteration limit were retained throughout.

The dedicated notebook now presents the confirmation table/coverage figure,
known-error rank limitations, parameter-recovery caveats and runtime scope,
alongside its main BM and smaller fixed-root/error/OU examples. The previous
full integration gate passed 2,240 tests with six skips and no failures; the
subsequent six hidden-optimizer reference tests also pass (64 tests together
with existing hidden regressions). No production changes followed that full
integration gate. Threshold implementation follows this completed study.


### Ordered threshold BM implementation checkpoint

The fifth family now exposes `simulate_discrete_threshold_trait`,
`fit_discrete_threshold_mcmc` and `infer_ancestral_states_discrete_threshold`.
It fits one ordered character with BM liabilities, diffusion fixed to one,
first cut zero, optional fixed cuts/root, and proper independent Normal priors
on the root and free log gaps. The versioned `threshold-bm-v1` defaults are
root mean 0/SD 2 and log-gap mean 0/SD 1. Exactly zero-length edges share one
liability; missing categories impose no interval constraint. Known internal
categories remain interval observations.

The sampler uses exact truncated-normal conditional draws, two graph colors,
whole-tree/root and subtree translations, and free log-gap Gibbs updates.
Tail proposals are anchored at the physical interval boundary; narrow central
intervals use uniform rejection. Rejection counters describe the conditional
sampler, not an MCMC acceptance rate. Finite boundary roundoff corrections are
counted; unrepresentable updates fail explicitly and retain partial chain
traces. There is no post-warmup adaptation or hidden tree jitter.

`PCMDiscreteThresholdMCMCFitResult` is a posterior object, with no observed
log likelihood or AIC. Completion is separate from the operational mixing gate:
all nonfixed unique liabilities, cuts and log gaps need rank-normalized
split/folded R-hat <= 1.01 and bulk/tail ESS >= 400. Fixed quantities have zero
MCSE and undefined R-hat/ESS; an unmoving sampled quantity cannot pass this
way. Incomplete runs retain traces and failure records but no pooled posterior
summary. ASR refuses incomplete runs and warns for complete poorly mixed ones.
Ancestral probabilities average paired liability/cut draws. Their indicator
MCSE accounts for autocorrelation; an unvisited unconstrained category does
not acquire artificial zero Monte Carlo uncertainty.

At this checkpoint **193 focused tests pass**, including 39 existing BM
simulator regressions. Another **27 tests pass** for independent integrals and
R Gaussian rectangles (19 overlap with that focused set). These include:

- Exact Gaussian local conditional precision and latent joint-density checks;
  ordered support, duplicate identities, zero branches, unit transformations,
  RNG streams, partial-chain failures and public fit reuse.
- Truncated-normal quantiles, far-tail excess moments, extremely narrow
  intervals, fixed-root and all-missing prior checks.
- **13 stored R `posterior` diagnostic cases**, checking R-hat, bulk/tail ESS,
  mean ESS and mean MCSE, including autocorrelation, unequal scales, ties,
  trends and constants. The fixtures record posterior 1.7.0 and R versions.
  Matching finite-sample conventions does not imply successful phylogenetic
  mixing. Exact-constant detection in ToyTree is independent of physical units.
- Three nontrivial known-cut star posteriors and a free-gap posterior checked
  against independent scalar integration. Root means/variances, probabilities
  and gap moments agree within six measured Monte Carlo SEs, with adequate
  effective samples explicitly checked.
- **Six matched known-cut tree cases** against R `mvtnorm::pmvnorm` with Miwa
  integration: binary/ordered, asymmetric/multifurcating/non-ultrametric,
  internal/missing observations, fixed/proper root and zero branches. Stored
  1024-step references are compared with 512 steps (2e-7 posterior tolerance)
  and an independent Python star integral. Miwa's +/-1000 standardized bound
  approximation for infinite limits is explicitly recorded. MCMC comparisons
  allow six measured MCSEs plus the numerical integration tolerance.

Generators are `generate_r_threshold_diagnostics.R` and
`generate_r_threshold_references.R`; compact fixtures begin with
`fixtures/r_threshold_`. These are matched mathematical/diagnostic comparisons,
**not an ancThresh estimator comparison**: no matching ancThresh setup has been
established for the stated continuous root and log-gap priors. No superiority,
coverage, universal mixing, or runtime claim is supported by these gates.

At this implementation checkpoint, integration, recovery studies and the dedicated
page remained to finish the family. The completed gates and studies are recorded
below; scoring reused saved fits and preserved all mixing failures.


### Threshold integration and study protocol

The first threshold integration run at `f2b2e00` finished with **2,407 passed,
one failed, six skipped** (249.4 seconds). The sole failure is the existing
network-parser gamma assertion. Five fresh-process checks at frozen pre-threshold
`21ec5c3` gave four passes/one failure; five at the current checkpoint also gave
four passes/one failure. The relevant parser, test and core-tree source hashes
are identical. Equal-length hybrid labels retain unordered node-set order,
which can reverse the selected source/destination gamma. This unrelated network
issue is retained in `results-threshold-integration.json`; no new PCM failure
was observed. Nine additional study-generator/cache/scoring checks pass after
that full run. No production changes follow `f2b2e00` at this checkpoint.

The threshold suite uses six prespecified scenarios: binary and ordered
prior-generative SBC, fixed-parameter rare and effectively absent upper states,
a paired prior-sensitivity fit on the same data, and SBC with missing/internal
observations and exactly zero branches. Each cycles the existing four tree
shapes and three branch units. Liability/root/cut priors transform with branch
units, preserving the categorical experiment at diffusion one. Traits are
generated independently by edge innovations and explicit interval comparisons.
Observed category counts are retained; datasets are never redrawn to obtain a
preferred set of categories.

Quick mode uses eight datasets/scenario, 24 tips, four chains of 4,000 sweeps,
1,000 burnin and thinning two. Confirmation uses 64 datasets/scenario, 64 tips,
four chains of 10,000 sweeps, 2,000 burnin and thinning four. Thinning controls
archive size; it does not replace mixing checks. Compressed posterior draws,
truth, observations, node-group maps and saved iterations are untracked beside
each JSON task, with SHA256 checksums. Compact scores reuse JSON summaries;
they do not rerun chains. Expected confirmation archives occupy a few GB.

SBC ranks use **one randomly chosen retained draw per independent chain**,
giving coarse ranks 0..4; successive MCMC draws are not counted as independent
replicates. Root, free log gap and one prespecified non-root liability are
scored separately. Stars have no non-root liability rank. Uniform ranks only
apply to the prior-generative scenarios and adequately sampled posteriors;
rare/absent fixed-parameter recovery is not SBC. Reports retain complete
poorly mixed fits and show both all-complete and mixing-passed summaries,
including rank-bin uncertainty, liability/parameter interval coverage,
category accuracy/Brier scores and paired prior changes. Ancestral summaries
weight datasets equally; their nodes are dependent.

Freeze a coherent local commit before starting the substantial run. Run its
fit and score stages in that same frozen checkout, with the same seed/cache
and mode; documentation edits in the main checkout do not affect it. Use
`run_validation.py --suite threshold --mode quick --stage fit --ncores 4`
followed by the corresponding `--stage score --output results-threshold-quick.json`.
Repeat with `--mode confirmation` only after examining the quick run. The
existing remote execution protocol still applies if a remote run is requested;
these studies are local and do not imply permission to push or launch remotely.


### Threshold quick study and saved-draw audit

The frozen `d4e69f6` quick run completed **48 datasets, with zero chain/task
errors**. All 56 actual fits completed (the eight prior-sensitivity datasets
have two fits each), while **38/48 dataset tasks** passed the full mixing
criteria. The paired scenario requires both fits to pass. Source hash:
`3241ee75fe2509e6f0adf683f1110a253c2cce59f7c4ef7da01730179c95d1b0`.
`results-threshold-quick.json` was produced by the separate score stage in the
same frozen checkout; no chains were rerun for scoring.

| Scenario | Completed datasets | Mixing passed | Root 95% coverage | Gap 95% coverage | Non-root liability 95% coverage | Mean task seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Binary SBC | 8 | 8 | 1.000 | — | 0.939 | 19.8 |
| Ordered SBC | 8 | 5 | 1.000 | 0.875 | 0.985 | 28.1 |
| Rare upper state | 8 | 7 | 0.875 | 1.000 | 0.924 | 27.5 |
| Effectively absent upper state | 8 | 7 | 0.875 | 1.000 | 0.924 | 23.4 |
| Paired prior sensitivity | 8 | 3 | 1.000 | 0.875 | 0.955 | 59.0 |
| Missing/internal/zero SBC | 8 | 8 | 1.000 | 1.000 | 0.939 | 22.1 |

Coverage here uses all completed fits, including poorly mixed cases; the report
also retains a separate mixing-passed subset. Non-root values average each of
six informative datasets equally; the two stars have only a root ancestor.
Root/gap denominators retain all eight datasets. Intervals are equal-tail
posterior credible intervals, not Wald intervals. Eight replicates provide
only a weak assessment of nominal coverage.

The upper category was absent from all eight realizations in both the rare
and effectively absent fixed-parameter scenarios. Those cases are retained as
generated. Wide gap intervals can cover a distant generating boundary without
locating it precisely. The prior-generative ordered cases also often omit a
category; proper priors keep these analyses defined, but do not manufacture
information. The worst pilot R-hat is about 1.037 and the smallest bulk ESS
about 119; most failed mixing checks concern ordered or paired-prior cases.
Their estimates are not relabeled as reliable because every sweep finished.

SBC uses four independent-chain candidate draws and coarse rank bins, with
explicit per-bin uncertainty. The ordered root counts are `[1, 1, 1, 4, 1]`
and log-gap counts `[1, 2, 2, 2, 1]` across eight datasets. These small pilot
histograms cannot establish general calibration. Prior-sensitivity shifts and
category total-variation distances remain paired in the report, including
poorly mixed pairs. Task timings include generation, fitting, posterior
summarization and compressed archive writing under concurrent local load;
they are not isolated sampler or R-comparison benchmarks.

`analysis/audit_threshold.py` independently checks archive SHA256s, exact zero
contractions and observation intervals, then recomputes category probabilities,
liability intervals/means, parameter summaries and coarse SBC ranks from saved
chain draws. The quick audit covers **56 posterior fits, 980 ancestral node
summaries and 13,848,000 scalar liability draws**. Maximum mean difference is
1.78e-15; probabilities and interval endpoints agree exactly. No incomplete fit
or archive error occurred. Four tests also check the auditor against changed
archive checksums, incompatible observations and incorrect posterior summaries.
This verifies calculations on the stored posterior draws, not their mixing.

The **384-dataset confirmation run followed this pilot** against the same frozen
commit, using six local workers and the prespecified longer-chain/64-tip
configuration. Its completed results and archive audit are recorded below.


### Dedicated threshold documentation checkpoint

The dedicated `docs/src/pcm-fit-discrete-threshold.ipynb` executes **18 code
cells** and renders eight inspected figures. It shows tip categories and
simulated liabilities before fitting, a complete posterior/ASR demonstration,
chain traces and sampling checks, liability credible intervals, fixed cuts,
binary aggregation, paired prior sensitivity, posterior predictive counts,
and the provisional quick-study calibration evidence. The references section
is cited throughout. It explains that log gap and cut are coordinates of the
same free parameter and that the model has no CTMC rate matrix or ordinary AIC.

`docs/pages/pcm-fit-discrete-threshold.md` is published from the executed source.
Navigation, the ASR overview and the simulation outline now link to it. The
Zensical build passes from an isolated copy using relative docs paths; this
Zensical version panics on an absolute docs_dir/site_dir configuration. Browser
checks at 1440,1280,1024,768 and390px find all eight tables contained within the
article and horizontally scrollable when needed, all eight SVG figures present,
and no page overflow. The final liability plot uses readable horizontal node
labels. Both protected user working notebooks remain untouched.

This checkpoint used explicitly provisional pilot evidence. The final page
replaces it with the completed confirmation study and its limitations below.


### Threshold final-scope integration gate

The full suite at `24aa39f`, including the additional nine study and four
archive-audit tests, passes **2,421 tests with six skips and zero failures**
(734.39 seconds under concurrent confirmation-study load). The two warnings
are existing parsimony-import deprecations. The earlier intermittent network
failure and its baseline reproduction remain documented in
`results-threshold-integration.json`; this later run does not erase that issue.
No production changes followed the threshold implementation at `f2b2e00`.

A final contract check also confirms the public fitter/reconstructor and paired
simulator for all five families, dedicated published pages, references and
validation sections, and complete executed notebooks: hidden13, regime15,
correlated18, multivariate20 and threshold18 code cells, with no notebook errors
or explicit IPython display calls. The threshold confirmation results and final
interpretation follow below.


### Threshold confirmation and final empirical interpretation

The confirmation study completed **384 datasets and 448 posterior fits**, with
zero task errors and no incomplete chains. All fits used frozen commit
`d4e69f615205a2a289b30e63c9509ac842e5ecad` and numerical-source hash
`3241ee75fe2509e6f0adf683f1110a253c2cce59f7c4ef7da01730179c95d1b0`.
The separate score stage reused those records; no dataset was redrawn or fit
replaced to obtain a preferred result. The compact
[confirmation report](results-threshold-confirmation.json) retains all outcomes.

**300/384 datasets passed the mixing rule**; the paired-prior scenario requires
both fits to pass. Individually, 347/448 fits passed. Of the 84 failing datasets,
58 were asymmetric trees, 14 balanced, 11 non-ultrametric and one a star.
The largest failure, `threshold/ordered_sbc/28`, had R-hat 1.2603 and bulk ESS
12.02, with no low-category tip observations. Numerical completion cannot
justify interpreting such a fit as an adequately sampled posterior.

| Scenario | Datasets | Mixing passed | Root 95% coverage | Gap 95% coverage | Nonroot liability 95% coverage | Mean task seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Binary SBC | 64 | 55 | 0.9531 | — | 0.9425 | 67.1 |
| Ordered SBC | 64 | 47 | 0.9063 | 1.0000 | 0.9449 | 102.6 |
| Rare upper category | 64 | 54 | 0.9531 | 0.9219 | 0.9533 | 99.6 |
| Absent upper category | 64 | 55 | 1.0000 | 1.0000 | 0.9630 | 92.3 |
| Paired prior sensitivity | 64 | 41 | 0.9219 | 0.9219 | 0.9422 | 199.6 |
| Missing/internal/zero-edge SBC | 64 | 48 | 0.9688 | 0.9688 | 0.9637 | 91.8 |

Coverage includes all complete fits. The paired scenario uses the default-prior
fit for coverage. Nonroot coverage averages first within trees and then across
48 informative datasets/scenario; stars remain in root/parameter summaries.
Timing includes generation, fitting, summaries and archive writing under
concurrent local load. It is not an R speed comparison.

Prior-generative root coverage is 61/64 for binary, 58/64 for ordered and 62/64
for missing-data SBC. The ordered value has a binomial 95% interval of
0.8070–0.9648; selecting its 47 mixing-passed datasets gives 41/47 coverage
(0.8723), demonstrating that a passing subset is a different sample. Coarse
ordered SBC root ranks are `[14, 9, 11, 16, 14]` and log-gap ranks
`[11, 10, 12, 17, 14]`; the report also retains binary, missing-data and internal
liability ranks. One retained draw per independent chain gives only five rank
bins. These finite-study diagnostics establish no universal calibration claim.

The upper category was absent in all 64 absent-state datasets and 31/64 rare-state
datasets. In the absent case, all gap intervals covered the generating value
eight, but the median posterior-mean estimate was 4.80, bias −3.25 and RMSE
3.30 in standardized branch units. Wide intervals and good coverage do not
imply precise gap recovery. The paired-prior mean ancestral total variation
distance was 0.0132 (maximum dataset average 0.1024), and 0.0128 among passing
pairs. One passing pair shifted the posterior mean gap by −1.37 liability units.
These distances include Monte Carlo error; small average shifts do not establish
that priors are irrelevant.

The [independent archive audit](results-threshold-confirmation-audit.json)
verified **448 fits, 21,280 ancestral summaries and 398,592,000 scalar liability
draws**: no checksum/support errors, no incomplete fit, exact agreement for
probabilities and interval endpoints, and maximum mean difference 2.67e-15.
This checks stored-draw calculations, not mixing. Reproduce the score stage in
the frozen checkout with `--suite threshold --mode confirmation --stage score`,
then run `python -m validation.pcm_inference.analysis.audit_threshold --report
<report.json> --cache <frozen-cache-v1> --output <audit.json>`.

The dedicated threshold page now presents the confirmation table and coarse
SBC figure, severe mixing failures, denominator conventions, weak identification
and paired prior sensitivity. Matched R comparisons remain limited to the
recorded diagnostic and Gaussian-rectangle quantities; no matching ancThresh
estimator comparison or accuracy/runtime advantage is claimed. The refreshed
notebook executed all 18 code cells with no errors; its eight figures were
inspected. The Zensical build passes, and browser checks at 1440, 1280, 1024,
768 and 390 pixels confirm eight contained tables with horizontal scrolling
where needed, eight SVG figures and no page overflow.


### Completed character-model roadmap

All five families now have their planned v1 fitting/reconstruction APIs, paired
generators, independent numerical references, matched external comparisons
within the explicitly recorded limits, reproducible quick/confirmation studies,
and a dedicated executed notebook and published page:

| Family | Dedicated notebook | Confirmation evidence |
| --- | --- | --- |
| Hidden-rate CTMC | [pcm-fit-discrete-hidden](../../docs/src/pcm-fit-discrete-hidden.ipynb) | [256 datasets](results-hidden-confirmation.json), matched fixed-Q corHMM references and [separate optimized-objective checks](results-hidden-r-optimized.json) |
| Supplied-regime BM/OU | [pcm-fit-continuous-regime](../../docs/src/pcm-fit-continuous-regime.ipynb) | [256 datasets](results-regime-confirmation.json), independent Gaussian and matched OUwie quantities |
| Correlated binary CTMC | [pcm-fit-discrete-correlated](../../docs/src/pcm-fit-discrete-correlated.ipynb) | [256 datasets and bootstrap diagnostics](results-correlated-confirmation.json), enumeration, matched phytools and [saved-fit audit](results-correlated-confirmation-audit.json) |
| Multivariate BM/scalar-OU/diagonal-OU | [pcm-fit-multivariate-continuous](../../docs/src/pcm-fit-multivariate-continuous.ipynb) | [448 datasets](results-multivariate-confirmation.json), matched mvMORPH and [independent Gaussian audit](results-multivariate-confirmation-audit.json) |
| Ordered threshold BM | [pcm-fit-discrete-threshold](../../docs/src/pcm-fit-discrete-threshold.ipynb) | [384 datasets/448 posterior fits](results-threshold-confirmation.json), numerical integrals, R diagnostic/rectangle references and [draw audit](results-threshold-confirmation-audit.json) |

All five pages plot simulated traits before fitting, include contrasting
examples, cite method references and explain model options, units, assumptions,
uncertainty and validation limitations. Each appears in documentation navigation.
The final integration gate remains **2,421 passed, six skipped, zero failures**;
subsequent changes are study evidence and documentation. Both protected working
notebooks remain outside these changes.

Completion means the stated methods and evidence are available, not that every
model is well identified or every uncertainty estimate is calibrated. In
particular, correlated-model bootstrap calibration remains limited, high-dimensional
multivariate conditional intervals under-cover in the recorded experiments,
and threshold MCMC can mix poorly. No universal accuracy or runtime advantage
over an R implementation is claimed. Broader model structures and uncertainty
extensions explicitly deferred by the roadmap remain separate work.

## Ancestral reconstruction documentation integration (2026-09-14)

The [ancestral reconstruction overview](../../docs/src/pcm-ancestral-state-reconstruction.ipynb)
now links to eight executed tutorials: ordinary discrete CTMC, continuous
BM/OU/EB, PGLS responses, supplied continuous regimes, multivariate continuous
traits, hidden states, correlated binary characters, and threshold categories
and liabilities. Each has its own generated Markdown page, observed-trait
figures before inference, interpreted uncertainty, method-specific validation,
and references. The eight tutorials contain 38 rendered figures. Fitting pages
retain brief reconstruction handoffs; stochastic mapping remains a separate
branch-history tutorial.

Verification for this documentation change:

- All eight reconstruction notebooks and eight affected fitting notebooks
  executed successfully. The two overview notebooks contain Markdown only;
  the hidden-state simulation notebook retained executed outputs with an updated
  reconstruction link. All 19 canonical sources were published to Markdown.
- The threshold reconstruction demonstration completed all four chains and
  passed its sampling checks. The PGLS missing-predictor example emitted its
  expected warning and returned the documented fallback flags.
- The Zensical build passed. Browser review covered the module overview,
  reconstruction overview, and all eight tutorials at widths 1365, 700, and
  390 pixels. There was no document-width overflow, uncontained table overflow,
  or clipped SVG text. Additional inspection covered joint ellipses, liability
  intervals, and the PGLS measurement-error drawing.
- `python -m pytest tests/pcm -q`: **1,064 passed**.
- `python -m pytest tests --ignore=tests/pcm -q`: **1,725 passed, six skipped,
  one existing failure**, with two deprecation warnings. Together the commands
  cover the full suite: **2,789 passed, six skipped, one existing failure**.
- The failure is `TestMajorTreeParser.test_single_admixture_edge`, which returns
  gamma 0.49 where the test expects 0.51. It also reproduces in an archive of
  unchanged HEAD `2f47c62`, with matching outcomes for `PYTHONHASHSEED` 0–3.
  This documentation change modifies no production code or tests and introduces
  no new full-suite failures. The unrelated network parser is unchanged.

This milestone reuses the established analytic, R-reference, and empirical
validation evidence. It does not introduce new estimators or a new calibration
study, and does not turn conditional ancestral uncertainty into parameter-
integrated uncertainty.


## Threshold fitting: supported implementation and evidence

The [current threshold validation summary](README-threshold.md) describes the
supported Gibbs/blocked fitter, probability estimators, release checks and
practical sampling limits. The [research index](research/threshold/README.md)
separates archived experiments from reusable optional-backend development.

The chronological records below have moved to the
[development archive](ARCHIVE-threshold-development.md). Existing results,
fixtures, source provenance and score-only replay remain available. These
anchors preserve links from earlier documentation versions.

<a id="threshold-execution-storage-and-diagnostic-infrastructure"></a>
- [Threshold execution, storage, and diagnostic infrastructure](ARCHIVE-threshold-development.md#threshold-execution-storage-and-diagnostic-infrastructure)

<a id="threshold-ordered-metadata-and-optional-joint-moves"></a>
- [Threshold ordered metadata and optional joint moves](ARCHIVE-threshold-development.md#threshold-ordered-metadata-and-optional-joint-moves)

<a id="move-ablation-and-expanded-threshold-confirmation"></a>
- [Move ablation and expanded threshold confirmation](ARCHIVE-threshold-development.md#move-ablation-and-expanded-threshold-confirmation)

<a id="subtree-schedules-and-bounded-threshold-runs"></a>
- [Subtree schedules and bounded threshold runs](ARCHIVE-threshold-development.md#subtree-schedules-and-bounded-threshold-runs)

<a id="conditional-ancestral-probabilities-and-terminal-marginalized-prototype"></a>
- [Conditional ancestral probabilities and terminal-marginalized prototype](ARCHIVE-threshold-development.md#conditional-ancestral-probabilities-and-terminal-marginalized-prototype)

<a id="repeated-estimator-check"></a>
- [Repeated estimator check](ARCHIVE-threshold-development.md#repeated-estimator-check)

<a id="collapsed-prototype-target-and-decision"></a>
- [Collapsed prototype: target and decision](ARCHIVE-threshold-development.md#collapsed-prototype-target-and-decision)

<a id="reproduction-and-stored-evidence"></a>
- [Reproduction and stored evidence](ARCHIVE-threshold-development.md#reproduction-and-stored-evidence)

<a id="fixed-threshold-liability-pruning"></a>
- [Fixed-threshold liability pruning](ARCHIVE-threshold-development.md#fixed-threshold-liability-pruning)

<a id="adaptive-fixed-threshold-liability-integration"></a>
- [Adaptive fixed-threshold liability integration](ARCHIVE-threshold-development.md#adaptive-fixed-threshold-liability-integration)

<a id="accuracy-across-changing-threshold-cutpoints"></a>
- [Accuracy across changing threshold cutpoints](ARCHIVE-threshold-development.md#accuracy-across-changing-threshold-cutpoints)

<a id="posterior-sampling-with-integrated-liabilities"></a>
- [Posterior sampling with integrated liabilities](ARCHIVE-threshold-development.md#posterior-sampling-with-integrated-liabilities)

<a id="refinement-of-unlikely-threshold-proposals"></a>
- [Refinement of unlikely threshold proposals](ARCHIVE-threshold-development.md#refinement-of-unlikely-threshold-proposals)

<a id="observation-bounds-for-threshold-proposals"></a>
- [Observation bounds for threshold proposals](ARCHIVE-threshold-development.md#observation-bounds-for-threshold-proposals)

<a id="optional-pyro-nuts-prototype-and-reusable-bayesian-runner"></a>
- [Optional Pyro NUTS prototype and reusable Bayesian runner](ARCHIVE-threshold-development.md#optional-pyro-nuts-prototype-and-reusable-bayesian-runner)

### OU liabilities for ordered threshold characters

The existing threshold methods now also support a single-optimum OU liability
and supplied incoming-edge regimes with separate optima and shared attraction.
BM remains the default. The [OU implementation and validation record](README-threshold-ou.md)
links the independent Gaussian/posterior checks, matched R integration fixtures,
full simulation-path study, empirical recovery and calibration studies, and the
separate executed OU and regime tutorials. It also explains the root conventions,
identified liability scale, exact checkpoint replay, and practical mixing limits.


## OU attraction/liability interweaving and probability means

The [alpha-update milestone record](README-threshold-ou-alpha.md) derives the joint
alpha/liability move in `sampler="blocked"` and the distinction between
probability-mean precision and estimator quantile diagnostics. It documents
independent density/Jacobian and posterior-integral gates, rare-event safeguards,
paired development and independent-data comparisons, and repeated probability
MCSE calibration. The scientific OU model and the default Gibbs sampler retain
their existing conventions.


### Conditional root probabilities and fresh OU confirmation

The [current threshold milestone](README-threshold-root.md) extends conditional
category averaging to a free OU optimum tied to the root and to fixed roots with
estimated cuts. Independent full-density and quadrature checks cover regimes,
zero edges, strong attraction, and multiple gaps. All 56 repeated calibration fits
passed, and all 352 probability comparisons agreed with independent targets.
Conditional averaging reduced root-probability RMSE by 35–75% in the seven cases.
Two independently seeded longer fits resolved the declared difficult development
case without adding a sampling move. The same record documents the frozen fresh-
data confirmation panel, bounded extensions, and posterior predictive examples
for category counts and clustering. Detailed results retain unsuccessful checks.
