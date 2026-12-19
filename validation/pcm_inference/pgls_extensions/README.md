# Multivariate PGLS implementation and validation

The first implementation milestone adds `pgls_multivariate()` and `simulate_pgls_multivariate()`, a joint null-bootstrap test, and the first flower-pigment Cookbook. Hierarchical predictor-error inference, threshold regression, and structural-equation inference remain subsequent milestones in the [implementation plan](../pgls-extensions-implementation-plan.md).

## Supported model

For complete continuous tip data, fit Y = X B + E by maximum likelihood. Every response shares a full-rank RHS-only Patsy design. In tip-major order, covariance is C_lambda kron Sigma plus independently labeled within-tip observation-error blocks. K is the BM covariance divided by the original maximum root-to-tip depth; C_lambda preserves K's diagonal while multiplying its off-diagonal entries by lambda. The original tree is not modified. Lambda support is explicitly within [0, 1].

The response covariance `sigma` always uses the ML convention. Without observation error, the reported coefficient covariance uses the residual-df correction from existing scalar PGLS. Marginal intervals are exact t intervals when lambda is fixed and the Gaussian assumptions hold. With estimated lambda they use a conditional normal approximation. Known response-error fitting also reports conditional normal intervals. None of these options model uncertainty in the predictors.

No-error fitting profiles coefficients and Sigma analytically and searches lambda across a grid, local brackets, and endpoints. Known-error fitting profiles coefficients by whitened QR, then uses analytic covariance derivatives, deterministic starts, lambda endpoints, diagonal-zero covariance faces, and an explicit zero-process candidate. This is not an exhaustive search of all PSD faces. Nonconvergence and near-singular total covariance are reported; the likelihood never receives hidden diagonal jitter.

`test_terms()` removes named design columns from every response, simulates from the restricted ML model, and refits null and alternative for each replicate. It reports the likelihood-ratio statistic, a plus-one bootstrap p-value, Monte Carlo SE, and complete replicate records. Any failed inner fit withholds the p-value. Tests across a catalog of TFs need an additional multiple-testing procedure; this first validation does not establish genome-wide FDR control.

## Independent numerical checks

`tests/pcm/test_pgls_multivariate.py` verifies likelihood constants, coefficient estimates and covariance against independently constructed branch-incidence kernels and Gaussian calculations. It checks covariance ordering, fixed-kernel and estimated-lambda scalar reductions, correlated observation errors, response and tip labels, branch units, polytomies, zero edges, invalid observations, singular fits, flat star-tree lambda profiles, and failed optimizer/bootstrap records.

Analytic covariance gradients in the profiled known-error likelihood agree with independent finite differences in a two-response fixture. A base-R reference was run using `reference.R`: it whitens with a Cholesky factor, fits a multivariate regression by QR, and independently calculates the full ML likelihood. The matched 18-tip, two-response, fixed-lambda coefficients, residual covariance and log likelihood agree within 1e-10 tolerances. This verifies a fixed-kernel calculation, not R optimizer or interval parity.

Simulation tests verify coefficient/response alignment, deterministic zero variance, seed replay, advancing Generator behavior, and joint empirical moments. The shared flower example checks independent assay specimen identifiers, three plants per tissue, six disjoint branch shifts, and all four named generating mechanisms. Import-isolation tests verify that these APIs do not load Pyro or torch.

## Repeated-sampling design

`manifest.json` was fixed before the first study run. `study.py` independently generates Gaussian data by summing shared branch incidences; it does not call the production simulator or covariance builder. Each outer replicate generates a 40-tip tree and a phylogenetically correlated predictor independent of response disturbances. Generating lambda is 0.7 and Sigma is [[0.7, -0.2], [-0.2, 0.4]]. Alternative slopes are 0.8 and -0.6; null slopes are both zero.

The initial fixed-lambda studies used 1,000 datasets. Their binomial precision did not resolve all preregistered equivalence ranges, so both were expanded to 5,000 using the same seed sequence. Expanded files include the original 1,000 datasets; they are not independent replications of them. All initial results remain available. The fixed-null bootstrap uses 499 inner replicates per dataset, with both models refitted on every replicate.

| Scenario | Outer datasets | Slope A coverage | Slope B coverage | Joint false-positive rate | Failed outer fits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed lambda, nonzero effects | 5,000 | 94.98% | 94.48% | Not tested | 0 |
| Fixed lambda, zero effects | 5,000 | 94.86% | 94.80% | 4.92% | 0 |
| Estimated lambda, nonzero effects | 1,000 | 92.70% | 92.30% | Not tested | 0 |
| Estimated lambda, zero effects, pilot | 100 | 90.00% | 91.00% | 9.00% | 0 |
| Known response error, fixed lambda, pilot | 100 | 95.00% | 96.00% | Not tested | 0 |

The fixed-null false-positive rate has an exact 95% binomial interval of 4.34-5.56%, wholly inside the predeclared 3.5-6.5% acceptance range. All 5,000 joint tests completed, with no failed inner fits. This satisfies the declared fixed-kernel calibration gate in this scenario. In the nonzero-effect study, 95% binomial intervals for slope coverage are 94.34-95.57% and 93.81-95.10%, both within the declared 93-97% range.

Estimating lambda produces undercoverage: the effect-study coverage intervals are 90.91-94.23% and 90.47-93.88%. Lambda reached an endpoint in 22.1% of these fits. Conditional intervals are therefore retained with an explicit limitation, not described as fully calibrated.

The estimated-lambda null pilot used 199 inner replicates and produced nine rejections in 100 datasets. Its false-positive interval is 4.20-16.40%; it cannot establish calibrated testing. The known-error pilot also has wide coverage intervals. These exploratory cases do not pass a confirmation gate merely because their point estimates look favorable or optimizers complete.

Records contain truth scenario, seeds, settings, coefficients, covariance, intervals' coverage, bias, diagnostics, failures, timing, environment, and working-tree status. Runtimes include concurrent study load and are not isolated performance benchmarks. `source-state.json` identifies the implementation files used for this milestone. Additional tree shapes, response dimensions, misspecification, candidate selection, and real-tree scenarios remain to be evaluated before broad calibration claims.

## Cookbook and sampling interpretation

The canonical tutorial is `docs/src/cookbook-pgls-multivariate-pigments.ipynb`. It first analyzes generating population means to isolate multivariate fixed-predictor regression, compares coefficient intervals with truth, tests a TF jointly, and fits pigment outcomes. Separate examples estimate lambda and add known response uncertainty. The executed notebook reports these distinct uncertainty contracts.

`toytree.pcm.examples.flower_pigments.simulate_flower_pigments()` also supplies independent RNA, LC-MS, and image observations for subsequent Cookbooks. It supports reciprocal, shared, threshold, and null mechanisms with fixed seeds. The flower generator uses the production simulator and is not the independent validation generator. It produces synthetic normalized log expression and illustrative color-like coordinates, not raw RNA counts or physically simulated images.

## Reproduce

From the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/pcm/test_pgls_multivariate.py -q
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_extensions.study fixed_null --replicates 5000 --workers 4 --output validation/pcm_inference/pgls_extensions/results-fixed_null-expanded.json
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_extensions.study fixed_effect --replicates 5000 --workers 4 --output validation/pcm_inference/pgls_extensions/results-fixed_effect-expanded.json
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_extensions.study estimated_effect --workers 4
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_extensions.study estimated_null --workers 4
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.pgls_extensions.study known_error --workers 4
OPENBLAS_NUM_THREADS=1 python docs/nb_to_md.py cookbook-pgls-multivariate-pigments
python -m zensical build -f mkdocs.yml
```

Base R is optional for the test suite; the matched reference test skips explicitly when `Rscript` is unavailable. Notebook execution needs local Jupyter kernel sockets. The optional Bayesian stack is not required by this milestone.

## Remaining development

The first release has complete-case fixed predictors and shared response designs. General linear coefficient restrictions, held-out conditional species prediction, and validation across a larger design remain extensions within multivariate regression. The next major milestone is the hierarchical observation model for independent assay replicates and uncertain population expression means. Hard predictor thresholds and the restricted SEM follow the dependencies in the implementation plan. Their future APIs are not advertised as currently callable.
