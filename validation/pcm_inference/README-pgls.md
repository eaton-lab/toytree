# PGLS inference audit (2026-10-07)

## Model and inference contract

The Gaussian model is y ~ N(X beta, sigma2 V_lambda + diag(SE^2)). The input
working tree is normalized to root height one before formula filtering; zero
paths use the documented positive epsilon approximation. Negative branches are
rejected. Predictors and the supplied tree are fixed. Missing SEs currently mean
zero observation error; this is documented rather than silently reinterpreted.

The frequentist objective remains maximum likelihood. `sigma2_ml` is the process
variance used by that objective. Without observation error, legacy `sigma2`
continues to use RSS/(n-p) for coefficient covariance. With observation error,
`sigma2` and `sigma2_ml` coincide. This is not a REML implementation. Adding REML
would require a separate objective and clearly labeled results, including
matched likelihood constants; it is deferred rather than silently changing ML.

Fixed lambda and no observation error now use finite-sample t coefficient tests
and intervals. Other intervals remain conditional normal approximations. Results
expose retained/dropped species, original root height, observation variances,
residual degrees of freedom, boundary/flat-profile diagnostics, failed local
searches, and the coefficient-information condition number. A pseudoinverse
fallback in coefficient estimation was removed: singular information is a failed
fit, not a partially identified estimate labeled successful. Failed local searches
retain the best available candidate with `converged=False`; bootstrap intervals
are withheld if a replicate has this status.

`fit.bootstrap()` simulates from the fitted ML covariance and refits all free
covariance parameters. Percentile intervals are withheld on any failed replicate;
all replicate records remain accessible. These are plug-in intervals, not exact
frequentist intervals. No claim of repaired calibration is made.

## Computational checks

Existing pruning/ANOVA tests check Gaussian equations, row/branch-unit invariance,
non-ultrametric trees, polytomies, zero branches, measurement error, formula
filtering, and singular covariance endpoints. The existing multimodal fixture
continues to guard lambda search. New tests independently whiten with Cholesky
and solve by QR, compare exact t inference and variance conventions, verify
metadata, bootstrap replay, and failure retention.

The earlier `r_anova_*` fixtures supply matched fixed-covariance R comparisons.
They are reused, not described as a new R run or as optimizer/interval parity
for estimated lambda. See [the general validation record](README.md#matched-r-calculations).

## Repeated-sampling study

`pgls_study.py` constructs covariance independently by summing shared branch
incidences. It does not call the production PGLS simulator. Each scenario uses
500 replicates and random unit-branch Yule trees, fixed generating lambda 0.6,
variance 0.5 and intercept 0.3. Each replicate is fitted with fixed and estimated
lambda. Seeds and every outcome are retained in `results-pgls-study.json`.
All 5,000 fits completed. Coverage below is intercept / slope, for nominal 95%
intervals. Numbers are scenario-specific; no pooling over designs is used.

| n | Predictor | Slope | Response SE | Fixed lambda | Estimated lambda |
|---|---|---|---|---|---|
| 32 | Independent | 0.8 | None | .942 / .960 | .836 / .872 |
| 32 | Phylogenetic | 0.8 | None | .952 / .962 | .806 / .878 |
| 64 | Phylogenetic | 0.8 | None | .942 / .962 | .852 / .920 |
| 32 | Phylogenetic | 0 | None | .936 / .962 | .796 / .874 |
| 32 | Phylogenetic | 0.8 | .02–.30 | .918 / .928 | .784 / .900 |

Coverage Monte Carlo SEs, bias, normal-reference coverage and boundary frequency
are in the report. The null-slope scenario measures false positives via interval
exclusion: estimated-lambda conditional intervals exclude zero in 12.6% of
replicates, while fixed-lambda t intervals do so in 3.8%. This is a warning about
conditional inference, not a failure of numerical optimization.

The fixed-lambda no-error t results are broadly compatible with nominal coverage
at this resolution. Correcting normal to t intervals does not address uncertainty
in estimated lambda. Fixed-lambda observation-error fits estimate process variance
and also use conditional normal intervals; they are not in the exact-t case.

`pgls_bootstrap_study.py` is an exploratory study of 50 additional 32-tip,
phylogenetically structured datasets, with 199 refits each (9,950 refits).
All completed. Percentile interval coverage was .80 for the intercept and .92
for the slope. Monte Carlo uncertainty is large (about .057 and .038 SE), and
the study does not establish nominal coverage. Larger confirmation studies and
alternative interval constructions remain necessary before stronger claims.

## Bayesian implementation

`pgls_bayesian()` uses the existing optional model-independent Pyro NUTS runner,
CPU float64, and a dense Cholesky likelihood with Gaussian residuals integrated
out. Coefficients have independent Normal priors, sigma a HalfNormal prior, and
scaled lambda a Beta prior. Log-sigma and logit-lambda Jacobians are included.
Default lambda bounds are explicitly (0, 1), potentially narrower than the
frequentist tree-dependent bounds. Bounds and prior units are recorded.

New independent SciPy density/finite-difference gradient tests include nonzero
measurement errors. A fixed-sigma/fixed-lambda conjugate Gaussian posterior
checks sampled means within Monte Carlo tolerances and coefficient covariance.
Generic runner tests cover reproducibility, optional imports, retained failures,
and independent chains. Complete execution and diagnostic convergence are
separate. Dense cost is O(n^3) per potential evaluation; no pruning-speed claim
or GPU implementation is implied. A differentiable pruning backend is deferred
until a dedicated density/gradient comparison is available.

The tutorial's 64-tip example uses four chains, 600 warmup and 1,200 retained
iterations per chain. `results-pgls-bayesian-example.json` records priors,
software versions, seeds, chain statistics and parameter diagnostics. Every
parameter passes the runner's R-hat/ESS gates; no divergent transitions occurred.

`pgls_quadrature.py` independently integrates the Normal-prior coefficients
analytically and uses Gauss-Legendre quadrature for lambda and sigma. The sigma
integration stops at 6 (less than 2e-9 HalfNormal(1) prior mass beyond the limit).
60- and 100-node resolutions differ in parameter means by at most .000416.
At 100 nodes, posterior means are (.3543, .7123, .4825, .6750) for intercept,
slope, sigma and lambda. The NUTS means (.3505, .7132, .4801, .6702) agree within
about 1.2 MCSE, plus integration resolution. This is an independent joint
posterior reference, not only agreement with an optimizer.

Changing only lambda's prior to Beta(2,2) gives integrated posterior means
(.3554, .7115, .4588, .6401). This establishes modest slope sensitivity to this
specific change on this dataset; it does not establish universal robustness.

`pgls_bayesian_study.py` is a small prior-predictive SBC screen (12 datasets).
All 12 runs completed without divergent transitions, but none passed every
R-hat/ESS gate at the short budget of 300 retained draws per chain. These
runs are therefore diagnostic-limited and cannot support a calibration claim.
The record retains all chain diagnostics and ranks for coefficients, sigma and lambda.
Ranks computed from autocorrelated draws and this small number of replications
are exploratory; they do not establish calibrated posteriors across the model.
A larger SBC study with effective independent draws and predeclared rank gates
is required for a confirmatory claim. Bayesian credible intervals should not
be described as a demonstrated cure for frequentist undercoverage.

## Teaching dataset

The final `pgls_example.py` design is a 64-tip conditioned birth-death tree,
standardized log-mass predictor and conditional log-rate response, with seeds
7107/7108/7109, slope .8, variance .5 and residual lambda .9. The initial unit-tree
example with lambda .6 gave weak identification (ML lambda zero). Its Bayesian
summary is preserved as `results-pgls-weak-example.json`; it was not discarded
from validation. The teaching design changed the covariance structure while
retaining seeds, rather than selecting a significance result. Neither teaching
example is counted in the independent recovery study.

## Reproduce

From the repository root, in the ordinary development environment:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/pcm/test_pgls.py tests/pcm/test_pgls_pruning.py tests/pcm/test_pgls_anova.py tests/pcm/test_pgls_uncertainty.py -q
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_study --replicates 500 --workers 4
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_bootstrap_study
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_quadrature
```

In an isolated environment with `pip install '.[bayesian]'`:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/pcm/test_pgls_bayesian.py tests/pcm/test_bayesian_nuts.py -q
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_bayesian_study
```

Execute `docs/src/pgls.ipynb` and `docs/src/pgls-bayesian.ipynb` to reproduce the
teaching results. Retain full chains and diagnostics for any scientific analysis.
The archived JSON files contain summaries and provenance, not full posterior
archives. Thread count was one for the recorded Pyro validation workload.

## Final checks

The focused frequentist suite passed 90 tests. The optional Pyro adapter,
generic NUTS runner and new uncertainty tests passed 29 tests in the isolated
Pyro environment. Both tutorial notebooks executed without cell errors, and
the documentation build passed. Desktop and narrow-page inspection found no
clipped figure labels; 128 local article links/anchors resolved.

The broader `tests/pcm` run ended with exit status 143 before completing,
after passing the 85% progress marker and without a reported failure. This is
an incomplete run, not a full-suite pass. The focused frequentist tests were
rerun after the final local-search failure-reporting change.
