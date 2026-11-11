# Hierarchical PGLS: implementation and validation

This milestone implements `pgls_hierarchical()` for low-dimensional, continuous population predictors and multivariate responses. It adds independent assay replicate likelihoods, a known-error summary route, masked observations, affine uncertain predictors, optional fixed nuisance covariates, and conditional population/new-specimen prediction. Threshold regression and structural-equation model fitting remain separate future extensions.

## Observation contract

`observations` maps assay names to wide DataFrames with `species`, `sample`, and declared trait columns. A row represents one specimen, or one supplied mean in the known-error route. `assay_spec` declares the traits belonging to each assay; every modeled trait belongs to exactly one assay. Within-assay sample IDs must be unique. Identical sample strings in different assays do not create biological pairing. Paired measurements must be explicitly placed together in one assay row. NaNs are masked, while infinities and unknown species are errors. All tree tips remain in the Gaussian population model, including wholly unobserved tips.

The replicate route estimates an assay-wide biological SD per trait and species deviations: `sd_ij = global_sd_j * exp(h * eta_ij)`, with independent standard-normal eta. The fixed log-SD dispersion `h` defaults to 0.35; h=0 gives complete pooling. This is a deliberate first-release restriction: the pooling dispersion is a sensitivity setting, not another learned variance hyperparameter. Assay covariance is diagonal by default, or uses one shared LKJ correlation matrix across species. Biological and instrument variation are inseparable at this specimen level.

The summary route accepts an explicitly labeled positive-definite error matrix for every supplied sample ID. These matrices describe the errors of the actual supplied rows (usually population mean estimates); they are treated as known. It does not also estimate within-population variation. Singular/zero known-error matrices are rejected, with small positive error used explicitly for fixed-predictor limit checks. New-plant prediction is unavailable from mean errors alone.

## Population model and priors

Let Z be n by p population predictor means and Y be n by q responses. Let F be the fixed nuisance design, including an intercept. The model is `Y = F A + Z B + U`. Z has an unknown constant mean mu and covariance `C_z kron Sigma_z`. U is independent of Z, with covariance `C_lambda kron Sigma_u`. Each kernel uses the BM tip covariance divided by the original maximum root-to-tip depth. The predictor lambda is fixed, default 1; response lambda can be fixed or estimated within explicit bounds in [0,1]. Fixed nuisance covariates enter the response mean only; the population predictor process retains a constant mean. There is no extra between-species nugget. Both chosen kernels must be positive definite; branch floors and diagonal jitter are not added.

With G=[I,B], the joint covariance of W=[Z,Y] in tip-major order is `C_z kron (G.T Sigma_z G) + C_lambda kron blockdiag(0,Sigma_u)`. Its mean is `[mu, F A + mu B]`. Selecting observed entries and adding assay error blocks gives an analytically marginalized likelihood. Entirely missing tip states are recovered using cross-tip Gaussian covariance, not by substituting fixed X B predictions.

For identical within-assay observation masks at a species, replicates are compressed to means, counts r, and scatter matrices S. The mean covariance is R/r. The retained scatter contribution to log density is `-0.5 * ((r-1)*(d*log(2*pi)+logdet(R)) + trace(inv(R)S) + d*log(r))`. This retains the raw specimen density, including normalizing constants; estimating biological variance from means alone would omit essential information. With explicit standardization, this is the density in standardized measurement units; the parameter-independent change-of-units constant is omitted from the sampling target. No marginal-likelihood/model-evidence comparison is exposed.

All priors are proper. In the declared standardized units, coefficients and predictor means have zero-mean Normal SD 1.5; predictor/residual SDs have HalfNormal scale 1; assay-wide biological SDs have HalfNormal scale 0.5. Correlation factors use LKJ concentration 2. The response lambda prior is uniform on its supplied interval. The adapter explicitly includes log-SD, correlation-Cholesky, and logit Jacobians. Covariance draws are derived quantities, so a second covariance-coordinate Jacobian is not added.

The optional `standardization` mapping supplies a fixed center and positive scale for every latent trait. Identity is used when omitted; there is no automatic data-dependent scaling. Fixed nuisance columns are not scaled. Public coefficients, covariances and population outputs are converted back to original units; stored priors and fixed parameters remain in standardized model units. Module loading/normalization uncertainty is outside this model.

## Computation and diagnostics

The shared optional Pyro NUTS runner samples coefficients, covariance scales/correlations, response lambda and biological SD deviations. Ordinary Toytree imports do not import torch or Pyro. The model uses CPU float64 and dense algebra, capped at 800 compressed scalar observations. This cap is a guardrail, not a performance claim.

Result arrays preserve chain and draw axes. Incomplete chains retain prefixes and withhold inferential summaries. `complete` and `converged` are distinct: the latter requires the runner's divergence/R-hat/ESS gates plus diagnostics on derived free coefficients and covariances. `population_summary()` conditionally samples each latent state once per posterior draw, preserves chains, and exposes separate `latent_diagnostics`. Joint sign events also return diagnostics; constant event traces have undefined tail diagnostics, not infinite certainty.

`population_draws()` conditions on all fitted assays at all tips. A wholly unobserved tip uses training-to-test covariance; held-out interpretation requires withholding its observations and preprocessing. `plant_predictive()` adds fresh within-population variation for one named assay. Separate assays never acquire a shared individual random effect. No automatic cross-validation, candidate screening, or genome-wide FDR procedure is claimed.

## Numerical evidence

The unit tests independently construct branch-incidence kernels and trait-major structural maps. They compare raw-specimen Gaussian densities to the compressed marginalized likelihood with correlated observation errors and missing masks. Every unconstrained coordinate is checked by finite differences. Two-dimensional LKJ priors have a closed-form beta-density check; the three-dimensional correlation-factor transform has an independent finite-difference determinant check.

Known-variance summary reduction agrees with replicate conditioning. Conditional Matheron draws reproduce Gaussian posterior moments without factoring a potentially singular conditional covariance difference. Small predictor-error likelihood contrasts approach a matched fixed-X model. Additional checks cover original-unit coefficient/covariance transformations, label and sample permutations, withheld tips, replication information, normalized branch units, input errors, optional imports, and failed-chain retention.

A separate scalar reference analytically integrates the intercept and uses SciPy quadrature for the slope, conditional on known process and observation covariances. Its posterior means are compared with NUTS using the reported MCSE. The reference does not call the production hierarchical likelihood or simulator.

## Simulation study design and status

`manifest.json` records seeds and scenarios fixed before the study. `study.py` generates trees and covariance by branch incidences, then draws latent states and observations using NumPy. The teaching flower generator is not used as a calibration oracle. Raw fit records preserve settings, parameters, diagnostics, failures, and timing.

The core known-covariance SBC study uses 200 prior-predictive datasets, with two free regression coefficients. Posterior rank checks use 20 spaced draws, with spacing based on effective draws, and a DKW rank-ECDF envelope adjusted across the two coefficient coordinates. This is a practical autocorrelation-aware diagnostic; finite-chain thinning does not make exact independence a theorem. Failed/inadequate runs remain in the denominator and are recorded. A rank check alone does not replace convergence diagnostics.

The 24-dataset unknown-variance replicate SBC pilot and 24-dataset fixed-truth partial-pooling recovery pilot are exploratory. They do not establish a calibration gate for the full replicate model. Broader confirmation should include variable replication, masking mechanisms, correlated assay errors, multiple uncertain predictors, covariance/pooling prior sensitivity, and intentional color-shift sampling. Independent fixed-truth coverage and prior-predictive SBC answer different questions.

Completed numerical results and execution outcomes are recorded in `results-*.json`. The runner writes an atomic checkpoint after every fit and skips saved dataset indices, without replacing unsuccessful fits. `run-history.json` records execution interruptions, including runs whose results were not saved. The Cookbook is an explicitly qualified example, not a claim of universal small-sample calibration.

### Completed checks

- **73 distinct tests passed:** 26 hierarchical tests, 24 multivariate PGLS tests, and 23 Bayesian PGLS/shared-NUTS regression tests. New modules, tests and study runner pass Ruff. Commands and final source hashes are in `checks.json`.
- **Independent quadrature:** the four-chain, known-covariance reference fit completed and passed all diagnostics. Posterior mean differences from quadrature were −0.00997 for the intercept and −0.00943 for the slope, about 1.06 and 0.87 estimated Monte Carlo standard errors.
- **Known-covariance SBC, 200 datasets:** all 200 completed and yielded spaced rank draws. Rank-ECDF distances were 0.0356 and 0.0335, below the prespecified simultaneous bound 0.1047. The restricted rank check passed. Only **114/200** runs passed every strict convergence gate with two chains of 500 retained draws. None had divergent transitions; the largest coefficient R-hat was 1.0224. The rank result is not evidence that all individual fits are reliable at that budget.
- **Prior-averaged interval coverage in that SBC study:** 95% for intercepts and 92% for slopes. Exact binomial 95% intervals were 91.0–97.6% and 87.3–95.4%, respectively. These results are restricted to the two-coefficient known-covariance model and are not fixed-truth coverage guarantees for replicate models.

- **Fixed-truth replicate-variance recovery, 24 datasets:** all 24 completed with no divergences. Coverage was 22/24 (91.7%) for the intercept and 21/24 (87.5%) for the slope; exact 95% binomial intervals were 73.0–99.0% and 67.6–97.3%. None passed every strict gate with two chains of 500 retained draws across all parameters; the largest derived-parameter R-hat was 1.0234. These short-chain pilot results do not establish nominal interval coverage. Fixed-truth ranks are not SBC and no uniform-rank calibration gate is applied to this study.
- **40-species teaching fits:** both the published two-chain common-variance fit (1,000 retained draws per chain) and a four-chain species-specific variance fit passed all sampler and derived-parameter gates. The common-variance fit had maximum derived R-hat 1.0036, minimum bulk ESS 1,635 and minimum tail ESS 906; conditional population diagnostics also passed. The species-specific fit had maximum derived R-hat 1.0074, minimum bulk ESS 5,190 and minimum tail ESS 2,195. Slopes were similar: approximately +0.742 and −0.699 for common variances, versus +0.742 and −0.700 for partial pooling. These are demonstrations under a shifted predictor distribution, not calibration datasets.

The recorded common-variance sampling took about 10.7 minutes and the four-chain species-specific fit about 57 minutes, during concurrent CPU work. These are execution records, not controlled performance benchmarks. Both used CPU float64, Pyro 1.9.2 and PyTorch 2.14.1+cpu. The full fit is summarized in `results-flower-partial-pooling.json`; the common-variance fit and figures are retained in the canonical executed notebook.

 The prior-predictive unknown-variance replicate SBC pilot was interrupted before its old runner saved results; it remains an outstanding validation item. The first public API is experimental, especially for correlated assay errors, several uncertain predictors, missingness, and species-specific variance heterogeneity.

## Reproduce

Use an environment with the existing optional Bayesian dependencies (`pyro-ppl`, CPU PyTorch), Toytree and the documentation toolchain. Set numerical library threads to one when running multiple independent processes.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest tests/pcm/test_pgls_hierarchical.py -q
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.pgls_hierarchical.study quadrature --workers 1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.pgls_hierarchical.study known --workers 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.pgls_hierarchical.study replicate --workers 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.pgls_hierarchical.study fixed --workers 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python docs/nb_to_md.py cookbook-pgls-replicate-uncertainty
python -m zensical build -f mkdocs.yml
```

The notebook's Python kernel must contain the optional packages. Fit caches are temporary, not documentation inputs. Priors, response/predictor covariance support and sampling assumptions must match before comparisons to other software are interpreted.

## Sources

- Ives, Midford and Garland (2007), [Within-species variation and measurement error](https://doi.org/10.1080/10635150701313830).
- [PyTorch distribution and transform documentation](https://docs.pytorch.org/docs/stable/distributions.html), for LKJCholesky and CorrCholeskyTransform conventions.
- [Pyro NUTS](https://docs.pyro.ai/en/stable/_modules/pyro/infer/mcmc/nuts.html), reused through Toytree's existing optional execution layer.
