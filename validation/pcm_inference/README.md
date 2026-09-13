# PCM inference hardening and validation

This developer roadmap tracks work on `fix/pcm-inference-hardening`, branched
from local `main`. Baseline: 217 PCM tests pass. Existing working notebooks
`docs/pcm-fit-discrete.ipynb` and `docs/make-ultrametric-old.ipynb` are protected.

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
