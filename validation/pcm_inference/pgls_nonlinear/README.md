# Nonlinear phylogenetic regression: implementation and validation

**Status: experimental. Numerical agreement, MCMC convergence, SBC, frequentist calibration, and biological discrimination are separate gates. None is a substitute for another.** The confirmation and full SBC campaigns have not been completed. The recorded pilot does not support a claim of uniformly nominal 5% behavior.

## Implemented interfaces

- `pgls_threshold(..., cutoffs="response_specific")`: enumerate every admissible cutoff pair for two responses, preserving ties and the declared minimum occupancy. The shared/default implementation and its `compare_linear()` behavior are preserved.
- `pgls_sigmoid(..., cutoff_bounds=..., width_bounds=..., cutoffs=...)`: bounded deterministic multistart ML, with separate widths even for shared locations. Width is the 10–90% predictor interval. Continuous optimization is not exhaustive. Failed L-BFGS-B starts receive a deterministic bounded Powell retry; all attempts remain recorded, and a retry is accepted only when it converges without degrading the objective. Unrecovered starts still withhold comparison inference. Bootstrap results expose an exact binomial `mc_interval` for the conditional tail probability, including finite uncertainty at endpoints where the plug-in MCSE is zero.
- `compare_pgls_shapes(null, alternative, ...)`: a fitted-null parametric bootstrap repeating both complete fits/searches. Negative nonnested statistics are retained. Incomplete observed fits reject comparison; any failed bootstrap search withholds its p-value. `adjust_pgls_comparisons()` applies Holm to a complete prespecified family.
- `pgls_nonlinear_hierarchical(...)`: explicit population states, one focal nonlinear predictor, optional affine uncertain nuisances, independent assays, correlated same-specimen errors, partial pooling, or supplied labeled mean-error blocks. Shared versus separate locations initially supports two responses for the latter. Results preserve chain axes, original measurement units, priors, bounds, diagnostics, failure history and random-stream checkpoints.
- `cross_validate_pgls_nonlinear(...)`: actual clade refits with every held-out response masked before fitting and preprocessing. Held-out predictors remain observed. Scores integrate joint phylogenetic, response and specimen dependence. Marginal display intervals are supplied separately from joint scores.

The nonlinear sampler reuses the existing prior/observation validation adapter and its optional Bayesian environment, but does not use the affine Gaussian-marginal likelihood or NUTS for nonlinear latent means. Gaussian responses/coefficients, exact truncated-normal step means, interval-mass cutoff updates, local/global elliptical slice moves, and scalar slice updates define its transition kernel. Predictor block updates combine Gaussian observation factors with their process prior before applying the response likelihood. Local assay-variance updates complement the global moves. Tuning is fixed. There is no covariance jitter and no latent five-species truncation.

Predictive scores analytically integrate the Gaussian test-clade response process within each posterior draw, conditional on training population responses, predictor means, and parameters. The joint assay integral preserves phylogenetic and specimen dependence. Remaining posterior averaging still requires convergence, Monte Carlo error, and integration-weight diagnostics.

## Reproducible design

[`manifest.json`](manifest.json) declares scenarios, all five example seeds, pilot and confirmation sizes, SBC families, diagnostic gates, a retained-draw extension schedule, and sensitivity axes. Study files record attempts before fitting and replace them atomically on completion. Each attempt includes source hashes, scenario/settings identifiers, seeds, runtime and failures. The independent generator builds its tree covariance from branch incidences and generates population and specimen states without the production simulation functions.

[`study.py`](study.py) supports checkpointed fixed-predictor and SBC batches. [`teaching.py`](teaching.py) executes the five flower examples with four chains, 1,000 warmup and 2,000 retained sweeps. [`examples.py`](examples.py) explicitly converts separate observed RNA/chemistry tables to model inputs; generating population truth never supplies a fitted latent mean. Checkpoints carry sampler-source hashes and refuse continuation after code changes. Exact replay is within a fixed numerical/software environment; development-version checkpoints require their matching source version.

The flower generator includes deliberately shifted predictor means. It illustrates the biological question but does not match the Gaussian predictor prior exactly. SBC uses the independent prior generator. Those are different validation purposes.

[`recovery.py`](recovery.py) and [`recovery_manifest.json`](recovery_manifest.json) provide independent fixed-truth generation and checkpointed recovery across a predeclared one-factor sensitivity grid. Outputs include interval coverage, bias, cutoff differences, allocation Brier scores, naive observed-mean cutoff equivalence intervals, and optional full clade refits. Width-prior medians 0.5, 1, and 2 are declared before fitting. Outcome-enriched sampling remains a separate outstanding sensitivity study.

[`parallel_checkpoint.py`](parallel_checkpoint.py) can finish an **inactive trusted** checkpoint by running disjoint saved chains concurrently. Stop its previous writer first. Streams are retained without reseeding; an independent test requires bitwise equality to serial continuation. `resume=True` in the public fit validates data and model settings before reusing a checkpoint. NumPy values are compared independently of pickle memoization.

## Numerical evidence

`tests/pcm/test_pgls_nonlinear.py` independently checks:

- response-specific GLS against a dense Kronecker-covariance solve, and profiled ML against direct coefficient optimization;
- every cutoff pair against independent enumeration, including reduction to the existing shared-cutoff likelihood;
- complete bootstrap replay with both models refitted, and immunity to changes in public display estimates;
- sigmoid 10–90% width, the step limit away from cutoffs, and normalized branch units;
- raw same-specimen Gaussian densities against compressed likelihoods;
- cutoff interval-pair probabilities with prior interval masses against dense Gaussian calculations, including empty regimes;
- focal step-allocation interval weights against numerical quadrature and stable Gaussian tail masses;
- linear latent-state population moments against the existing analytic Gaussian posterior;
- the NumPy prior transforms against the existing tensor adapter;
- exact saved-stream and concurrent-chain continuation, original units, optional-import isolation, label permutations, and both conditional and analytically integrated joint predictive densities;
- actual clade-refit leakage tests: modifying all withheld outcomes leaves that fold's posterior draws, input fingerprint, and training scaling unchanged.

**105 targeted tests passed** in the optional environment, including the unchanged threshold, multivariate, and hierarchical regression tests. The final run is recorded in `release-checks.json`. Stateful nuisance-formula preprocessing is fitted on training species only and has an explicit leakage check. Forced optimizer failure verifies that deterministic retries retain the original failure. The joint-minus-conditional linear log density is independently checked against the existing analytically marginalized likelihood. Tests establish the properties they exercise; they do not establish SBC, finite-sample calibration, or power.

## Recorded statistical evidence

### Strong-linear fixed-predictor pilot

[`results-pilot/report.json`](results-pilot/report.json): **100/100 attempted datasets completed**, each with **199 complete-search bootstrap replicates**. There were **0/100 rejections** at alpha 0.05; the exact two-sided 95% binomial interval is **[0, 0.03622]**. This is evidence of conservatism in this strong-linear setting, not a nominal-calibration pass. The predeclared acceptable rejection range is [0.025, 0.075], and the confirmation gate requires its binomial interval to lie within that range after at least 1,000 datasets with 999 bootstrap replicates each.

The pilot used 40 species, known lambda 0.7, two correlated responses, and a fixed predictor generated independently of the regression residual. It does not validate estimated-lambda comparisons or uncertain predictors. Some source hashes differ across development batches; every attempt retains its actual hashes. No confirmation claim can be based on silently pooling different implementations.

### Smoke checks and retained failures

`results-fixed-smoke/` preserves an initial sigmoid failure: narrow starting transitions at the bounds could produce a constant, rank-deficient design. Starting locations were changed to interior predictor quantiles, without changing bounds or selecting new datasets. `results-fixed-smoke-v2/` reruns the same dataset seeds and records additional shape/location comparisons. These small batches test execution and failure reporting only.

`results-smoke/` preserves an initial study-driver calling error. `results-smoke-v2/` records the corrected prior-predictive execution checks across model families. Short smoke chains are deliberately insufficient for the convergence gate and do not count as SBC evidence.

`teaching/` records the initial full-length demonstration attempts, including unconverged cases. Their diagnostics motivated smaller conditional blocks. `teaching-v2/` preserves stopped attempts and their stop reasons. `teaching-v3/` records the updated local/global sampler using the same biological seeds. Source hashes identify these development versions; they must not be pooled as one calibrated implementation. Their intervals and figures are descriptive diagnostics when convergence gates fail. The declared longer-chain schedule must be followed before making inferential claims; a narrow posterior or attractive plot does not override a failed gate.

### Fixed-predictor Cookbook comparisons

`tutorial-comparisons-recovery/` records the four 199-bootstrap comparisons on the same prespecified flower dataset under the final optimizer policy. Three sigmoid bootstrap starts remain unrecovered in the linear-versus-sigmoid comparison, so that p-value and the entire family's Holm adjustment are withheld. Original optimizer failures, retry records, and unsuccessful search profiles are retained. Completed raw pairwise p-values are 0.005 (linear versus step), 1.0 (shared versus separate step), and 0.21 (sigmoid versus step). The sigmoid-versus-step result does not demonstrate identical shapes or discontinuity. Narrow fitted widths move with the wider declared bounds.

The independent comparison assignments were executed concurrently, with their original seeds, to avoid changing the statistical algorithm. An initial metadata-export error used `profiles` instead of the result's `partitions` attribute after saving each actual result. Metadata was repaired from those saved result objects without repeating or changing fits. Both reporting failures and the exact execution/repair drivers are retained in the records and `source-snapshots/`.

### Full teaching fits and failed recovery

`teaching-v3/` contains completed four-chain fits (1,000 warmup + 2,000 retained per chain) for all five prespecified seeds. Shared step, separate step, gradual sigmoid and linear fits pass the strict convergence gate; the initial steep sigmoid does not. The Cookbook main fit independently reproduces all 8,000 shared-step draws bitwise (`cookbook-result.json`, `cookbook-diagnostics.csv`).

Passing diagnostics did **not** guarantee recovery. The separate-step 95% cutoff-difference interval is approximately [1.207, 2.073], excluding its true difference of 1.1. The gradual sigmoid interval is approximately [-2.217, -0.645], excluding its true shared difference of zero. These failed recoveries remain part of the example, with no seed replacement. They require independent recovery and predictor-process sensitivity studies; no explanation has yet been established. The observed flower simulations have shifted predictors and thus differ from the fitted Gaussian predictor process.

`width-prior-sensitivity/manifest.json` declares narrow/default/wide lognormal width-prior medians 0.5/1/2 with log-SD 1 on the same steep dataset. Its initial failed convergence gate triggers the declared +4,000-retained default-prior extension; narrower and wider priors each start with four chains and 1,000 + 2,000 sweeps. Individual chain checkpoints preserve progress and failures. The default-prior extension to 6,000 sweeps passes convergence. Both narrower/wider initial fits missed the cutoff ESS gate; their initial records are retained before the same +4,000 continuation. All three final fits pass at 6,000 retained sweeps. Carotenoid width means change from 0.644 to 0.895 to 1.167 across prior medians 0.5/1/2. Default-prior 95% width intervals exclude both true steep widths (0.08/0.12); this is a failed recovery despite convergence and remains part of the experimental result. External session interruption was handled through exact saved-stream continuation, with interruption records retained. A validation-driver target-key error initially performed no additional sampling; it was detected by inspecting actual checkpoint draw counts, preserved in `*-extension-driver-error.json`, and corrected before publication. The corrected driver asserts four chains with exactly 6,000 retained draws before reporting completion. This was a batch-orchestration error; the public continuation API and its exact-replay tests are unchanged.

`checkpoint-source-audit.json` records separately named checkpoint copies used after changes to fixed-predictor optimizer code and resume-configuration validation. The audit checks exact identity of all sampler/model/data sources and the AST of each changed file's sampling dependencies. Original checkpoints remain unchanged. `source-snapshots/` retains the relevant source versions and audit code. Public continuation still rejects source mismatches; this development-only audit does not bypass that check for arbitrary models.

`results-smoke-final/` records ten prior-predictive execution checks. All complete, but their deliberately short chains fail eligibility for SBC. Zero eligible datasets means no SBC calibration claim.

`results-recovery-smoke/` is an execution check of the independent recovery driver. It records coverage calculations and allocation scores from deliberately short chains, explicitly marked unconverged. These are not interval-coverage evidence.

The optional environment used for these checks has Python 3.12.4, NumPy 1.26.4, SciPy 1.14.0, Torch 2.14.1+cpu, and Pyro 1.9.2. Numerical library threads are limited to one per worker.

## Outstanding release gates

| Gate | Current evidence | Required before claiming completion |
|---|---|---|
| Numerical agreement | Independent small-system tests | Broader missingness, boundary and process-misspecification coverage |
| Frequentist calibration | One 100 × 199 pilot; new-comparison smoke runs | Full pilots and ≥1,000 × 999 confirmation for each declared core null; assess conservatism as well as excessive rejection |
| Bayesian computation | Conditional-density, Gaussian-reduction and restart checks; short prior-predictive executions | ≥200 SBC datasets per core family, autocorrelation-aware ranks and simultaneous diagnostics, all attempted-fit denominators |
| Recovery and discrimination | Five fixed-seed flower demonstrations | Independent fixed-truth coverage, allocation accuracy, cutoff differences, widths and predictive performance across sensitivity axes |
| Prediction | Real refits, masking/conditional-score checks; short Cookbook execution | Adequately mixed clade fits, stable joint predictive integration, prior/pooling/process sensitivity |

The grid of sensitivity axes is predeclared but has not been exhaustively run. Outcome-enriched sampling is a separate sensitivity study. Step-versus-sigmoid ambiguity at the sampling resolution is a legitimate unresolved result. Neither failure to reject shared locations nor a broad posterior interval establishes equality.

## Running checkpointed batches

Use the optional Bayesian environment for the hierarchical checks. Limit numerical library threads when running concurrent processes. These commands are intentionally explicit about study stage:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest \
    tests/pcm/test_pgls_nonlinear.py tests/pcm/test_pgls_threshold.py \
    tests/pcm/test_pgls_multivariate.py tests/pcm/test_pgls_hierarchical.py -q

python -m validation.pcm_inference.pgls_nonlinear.study fixed \
    --scenario shared_vs_separate_step --stage pilot --start 0 --count 100 \
    --output validation/pcm_inference/pgls_nonlinear/results-location-pilot

python -m validation.pcm_inference.pgls_nonlinear.study fixed \
    --scenario linear_vs_shared_step --stage confirmation --start 0 --count 1000 \
    --output validation/pcm_inference/pgls_nonlinear/results-confirmation

python -m validation.pcm_inference.pgls_nonlinear.study sbc \
    --family step_shared --stage pilot --start 0 --count 200 \
    --output validation/pcm_inference/pgls_nonlinear/results-sbc

python -m validation.pcm_inference.pgls_nonlinear.teaching --workers 4
python -m validation.pcm_inference.pgls_nonlinear.recovery \
    --shape sigmoid --scenario baseline --width-median 0.5 --count 100 \
    --output validation/pcm_inference/pgls_nonlinear/recovery-narrow-prior
python -m validation.pcm_inference.pgls_nonlinear.parallel_checkpoint \
    /path/to/inactive-trusted-checkpoint.pkl --workers 4
python docs/nb_to_md.py cookbook-pgls-threshold-switches cookbook-pgls-nonlinear-uncertainty
python -m zensical build -f mkdocs.yml
```

Never overwrite completed results after changing source or settings; use a new results directory. Full completed chains and random-stream states are also retained locally in the ignored `checkpoints/` directory, indexed with file hashes in `checkpoint-index.json`; the numeric plotting exports remain small versioned artifacts. Keep these large posterior checkpoints outside tracked documentation. Use `resume_pgls_nonlinear()` only on trusted local checkpoint files.

## References

- [Murray, Adams & MacKay (2010), Elliptical slice sampling](https://proceedings.mlr.press/v9/murray10a.html).
- [Neal (2003), Slice sampling](https://doi.org/10.1214/aos/1056562461).
- [Vehtari et al. (2021), Rank-normalization, folding, and localization](https://doi.org/10.1214/20-BA1221).
- [Fong et al. (2017), chngpt](https://doi.org/10.1186/s12859-017-1863-x).
- [Osorio-Canadas et al. (2016), phylogenetic piecewise regression](https://doi.org/10.1111/ele.12687).
- [Boettiger, Coop & Ralph (2012), comparative-model discrimination](https://pmc.ncbi.nlm.nih.gov/articles/PMC3448289/).
