# OU threshold fitting and validation

`simulate_discrete_threshold_trait`, `fit_discrete_threshold_mcmc`, and
`infer_ancestral_states_discrete_threshold` now accept OU liabilities. A supplied
incoming-edge regime map adds separate optima with one shared attraction strength.
BM remains the default and retains its seeded sampling and storage contracts.
The [approved implementation record](threshold-ou-implementation-plan.md) gives the
scientific and API decisions. The [BM validation record](README-threshold.md)
remains separate from the new OU evidence.

## Scientific and numerical contract

- Simulation has a fixed generating root, arbitrary increasing cuts, and
  nonnegative diffusion. Positive-alpha OU uses its exact affine Gaussian edge
  law. Alpha zero is the exact BM limit; zero diffusion follows deterministic
  attraction. Regimes change the incoming edge's optimum without resetting liability.
- Fitting fixes diffusion variance to one and the first cut to zero. Positive
  alpha and optima can be fixed or estimated. The default OU root equals its
  global/root-regime optimum; that root remains uncertain when the optimum is
  estimated. A numeric root or independent proper Normal root prior is optional.
- Estimated alpha has a Normal prior on log(alpha), with default mean `-log(T)`
  and SD 1. `T` is maximum root-to-tip duration. Optimum priors default to independent
  Normal(0, 2²). The result records resolved priors under `threshold-ou-v1`, root
  convention, ordered regime labels, and the resolved child-edge regime map.
- The OU `gibbs` option is Metropolis-within-Gibbs. Alpha proposal adaptation stops
  after burnin. OU does not reuse the BM `blocked` translation moves. Production
  sweeps use local edge contributions, without dense all-node covariance inversions.
- Liabilities, cuts, alpha and optima remain paired by chain and draw. Reconstruction
  averages over that joint posterior. Conditional and indicator probability
  estimators describe the same posterior target, with their own MCSE diagnostics.
- OU stores use version 2 with a third process-parameter array. BM stores remain
  version 1. Checkpoints retain OU process values, proposal tuning, counters and RNG
  state; incompatible scientific configurations are rejected.

## Exact and independent reference gates

| Evidence | Target and outcome |
| --- | --- |
| Dense Gaussian references | Independently propagated means/covariance, precision conditionals, joint densities, and optimum conditionals agree at small-tree numerical tolerances. Includes fixed, prior, and optimum-tied roots. |
| Independent posterior integrals | Six targets cover estimated alpha, optimum, their joint posterior, root and gap, a root-category constraint, and two regime optima. First, second and cross moments agree within six estimated Monte Carlo standard errors plus `2e-7` integration allowance. |
| Integration resolution | Repeating all six targets at tolerances `2e-8` and `2e-10` changes normalized moments by at most `5.6e-16` in this run. Estimated quadrature errors and Cauchy–Schwarz bounds on omitted posterior moments are saved; their combined allowance is below `2e-7` for every fine reference. |
| Internal-branch Gaussian conditioning | Two targets integrate Normal optimum/root priors analytically before conditioning on a known tip category. Liability/parameter moments and root category probabilities pass the same Monte Carlo comparison. |
| R `mvtnorm` | Four independently assembled fixed-parameter OU laws cover homogeneous/regime processes and fixed/prior roots. Miwa integration at 512 and 1024 steps checks reference stability; sampled category probabilities and posterior liability quantiles agree within declared error allowances. |
| Full public simulation path | 160,000 generated datasets pass all 505 prespecified mean, variance, covariance-projection, marginal-category and joint-category checks. Includes weak/strong attraction, the BM limit, zero edges, zero diffusion, branch-unit changes and regime changes. |
| Repeated probability MCSE | Twenty-four independently seeded chain sets compare a missing tip against integrated targets with estimated alpha/optimum or two regime optima. All 144 conditional/indicator probability comparisons pass the prespecified six-MCSE allowance. Empirical errors and reported MCSEs are retained. |
| Execution | Serial/parallel equality; in-memory/saved equality; exact interrupted replay during warmup and sampling; process checksum detection; bounded extensions; no-refit reuse and configuration conflict checks. |

References and executable checks:

- [OU model and simulation tests](../../tests/pcm/test_threshold_ou_model.py)
- [OU execution tests](../../tests/pcm/test_threshold_ou_execution.py)
- [Independent integral implementation](threshold_ou_reference.py),
  [saved resolution comparisons](results-threshold-ou-integrals.json), and
  [posterior comparison tests](../../tests/pcm/test_threshold_ou_posterior.py)
- [R fixture generator](generate_r_threshold_ou_references.R),
  [recorded package versions](fixtures/r_threshold_ou_versions.csv), and
  [R comparison tests](../../tests/pcm/test_threshold_ou_r_references.py)
- [Repeated probability audit](threshold_ou_probability_audit.py) and
  [all 24 repeated-run results](results-threshold-ou-probabilities.json)
- [Full simulation study](../pcm_simulation/run_threshold_ou_analytic.py) and
  [its complete result](../pcm_simulation/results-threshold-ou-analytic.json)

The R comparison is a matched Gaussian integration reference, not a claim that
this Bayesian fitter is faster or more accurate than `phytools::ancThresh`.
Its root and prior conventions have not been equated to this posterior target.

## Empirical study design

The [study driver](threshold_ou_study.py) separates fitting and scoring, uses
independent generation/fitting/scoring streams, and caches each fit task with
numerical-source and configuration provenance. Generation propagates independent
Gaussian innovations without calling the public simulator or OU model helpers.
Scoring uses saved parameter draws and diagnostic records, without refitting.
Large latent arrays are not redundantly retained for this parameter-calibration
study; the public fitter's persistence is tested separately.

The pilot comprises 16 datasets per extension, four chains of 3,000 sweeps with
750 burnin. It exposed an invalid missing-data design in one regime case: the
only observation affected by that regime had been removed. The fitter correctly
rejected an uninformative free optimum. The confirmation design retains one
observation per represented regime using node identities only, never selecting
on the realized categories. The [pilot report](results-threshold-ou-quick.json)
retains that rejection and every failed mixing check.

Before inspecting confirmation outcomes, the budget was fixed at four chains,
20,000 sweeps, 5,000 burnin, and thin=1. Each extension has 128 datasets:
64 prior-generative calibration, 32 fixed-truth recovery, and 32 difficult or
misspecified cases. The first 32 datasets per extension also receive a sensitivity
fit with wider log-alpha and narrower optimum priors. Eight short scaling runs
cross 256/1,024 tips, balanced/star trees, and the two extensions. The full initial
manifest therefore contains 328 tasks.

These panels cross root conventions, two to four categories, four tree shapes,
missing/internal observations, rescaled units, weak/strong attraction, small/large
optimum differences, absent categories, and repeated versus single-clade regimes.
Stress cases are not counted as simulation-based calibration. Calibration ranks
use one randomly selected retained draw from each of four independent chains;
all fits, including failed mixing checks, remain in the report. Only the original
prior-generative fits are labeled calibration-eligible; sensitivity fits use a
different prior and extensions select earlier mixing failures. Equal-tail interval
coverage is descriptive. Bias/RMSE and interval widths are pooled after removing
the deliberately varied branch units: `alpha*T`, liabilities divided by `sqrt(T)`,
and log gaps shifted by `-log(T)/2`. Numerically unmoving estimated parameters
remain in these summaries; only declared fixed parameters are excluded.

A prespecified bounded follow-up selects the first four nonconverged initial
datasets per extension in task order and extends the deterministic chains to
80,000 sweeps. This limited panel measures whether longer runs resolve those
checks; it does not replace the initial convergence rate or selectively remove
unfavorable outcomes. Initial and extended results remain separate.

## Completed confirmation results

All **328 initial tasks and eight longer runs completed without numerical
failures**. The [initial report](results-threshold-ou-confirmation.json),
[separate extension report](results-threshold-ou-extended.json), and
[archive audit](results-threshold-ou-audit.json) retain every outcome. The audit
verified all eight longer runs against their original 15,000 retained draws per
chain: every saved parameter prefix matches exactly. The report hashes each
input JSON/NPZ archive and records the scoring source separately from fitting.

| Panel | Single optimum: passed coordinate checks | Supplied regimes: passed coordinate checks |
| --- | ---: | ---: |
| Prior-generative calibration, 20,000 sweeps | 32/64 | 31/64 |
| Fixed-truth recovery, 20,000 sweeps | 24/32 | 21/32 |
| Difficult/misspecified cases, 20,000 sweeps | 21/32 | 19/32 |
| Main cohorts combined | **77/128** | **71/128** |
| Alternative priors, 20,000 sweeps | 17/32 | 14/32 |
| Selected earlier failures, 80,000 sweeps | 2/4 | 1/4 |
| Short scaling runs, 1,000 sweeps | 0/4 | 0/4 |

Thus the initial report contains 179 passing fits out of 328, including sensitivity
and cost-only tasks. Extending selected failures resolved three coordinate checks
and left five unresolved. Cases still failing include one observed category,
absent categories, and slow movement of root liabilities or optima. For example,
`regime-001` has a binary character but only its upper category is observed; its
root/optimum R-hat is 1.037 and bulk ESS is 123 even after 80,000 sweeps.
These results support the numerical implementation while showing that the current
OU Gibbs algorithm does not mix adequately on every dataset. These results motivated the subsequent
[OU joint-update milestone](README-threshold-ou-joint.md), available through
`sampler="blocked"`. The results on this page describe the original Gibbs kernel;
the separate comparison retains these historical results.

### Calibration and uncertainty

The table below uses every completed **original prior-generative** fit, including
mixing failures. Counts vary because binary traits have no estimated gaps, and
fixed roots are excluded. Full bias, RMSE, interval width, rank counts, and exact
binomial 95% intervals for coverage are in the audit; these errors use the
normalized time/liability units defined above.

| Quantity | Single optimum: nominal 90% coverage | Supplied regimes: nominal 90% coverage |
| --- | ---: | ---: |
| Attraction alpha | 60/64 (93.8%) | 62/64 (96.9%) |
| Global optimum / optimum A | 63/64 (98.4%) | 57/64 (89.1%) |
| Optimum B | — | 60/64 (93.8%) |
| Estimated root liability | 42/43 (97.7%) | 37/43 (86.0%) |
| First estimated log gap | 37/42 (88.1%) | 39/42 (92.9%) |
| Second estimated log gap | 16/20 (80.0%) | 18/20 (90.0%) |

Coverage and coarse ranks are uneven, so this panel is not a blanket calibration
certificate. In particular, the single-optimum interval coverage is conservative
in this run, while regime-root rank counts are `[12, 1, 12, 10, 8]` (descriptive,
unadjusted chi-square p=0.046). The quantities are correlated, the panels are
small, and many fits fail mixing checks. Those limitations are retained in the
interpretation rather than removed through a converged-only subset.

Ancestral probability precision needs its own checks. Only 22/128 single-optimum
and 17/128 regime fits passed every nonfixed probability diagnostic at the initial
budget. The largest defined probability MCSEs in those main cohorts were 0.106
and 0.073, respectively; undefined errors remain undefined for numerically
unvisited probabilities. Even the three extensions that passed coordinate checks
did not pass every probability check. The independent repeated probability audit
above establishes agreement with integrated targets on its specified cases;
users still need the per-node/category diagnostics on their own data.

The alternative-prior panel changes both log-alpha SD and optimum SD. Its median
absolute alpha-mean changes were 0.69 and 0.90 initial posterior SDs for single
and regime fits. Median optimum-mean changes were 0.47 SD for the global optimum,
and 0.70/0.39 SD for regimes A/B. These are useful indications of prior dependence;
failed mixing also contributes uncertainty to individual finite-run comparisons.

### Runtime and larger trees

Median main-cohort task times ranged from 330–408 seconds for the single-optimum
panels and 370–436 seconds for the regime panels. These include simulation,
fitting, diagnostics, reconstruction, and archive writing under concurrent local
load. They are not isolated sampler timings or an R performance comparison.

All eight short scaling fits completed. At 1,024 tips, single-optimum balanced/star
tasks took 45.5/32.8 seconds and regime tasks took 80.6/35.9 seconds. Recorded
worker high-water memory was 206–272 MiB across the scaling panel; it includes
allocations from preceding tasks in those workers, not isolated per-fit peaks.
None of the 1,000-sweep scaling fits passed convergence checks. These runs verify
execution and resource use at that size, not sufficient posterior exploration.

### Integration and documentation

The final full suite passed **3,328 tests**, with 13 configured skips and no
failures. A timing-sensitive historical audit test exhausted its ten-second
allowance during the first run. Its correctness test now allows shared CPU load
without changing numerical tolerances or production limits; the focused rerun
and final full suite both pass. The [integration record](results-threshold-ou-integration.json)
retains both runs and the separate 81-test focused check.

All five affected threshold notebooks executed successfully, totaling 76 code
cells. Their code matches the executed copies; later edits change explanation
and links only. The Zensical build passes. Browser checks at 1,365, 700, and 390
pixels found no table overflow or math errors on those five pages, and 1,041
local article links and anchors passed the link audit.

## Reproduce and inspect results

The current local run uses 8 task workers and one numerical thread per worker.
The [environment record](results-threshold-ou-environment.json) records library
versions and supplementary source hashes. Two bounded-follow-up workers start
once the short probability audit completes; these run only the prespecified
first failures whose selection is already determined by a completed task prefix.
The study runs in the development environment and does not require PyTorch or Pyro.
An isolated source copy is retained at `/tmp/toytree-ou-confirmation-source-v1`;
the original numerical-source hashes are also saved in each manifest/report.
The initial run imported that source before documentation editing; bounded
follow-ups use the isolated copy explicitly. Subsequent typed-label validation
and exact-probability diagnostic refinements do not affect these datasets, which
use valid string labels and estimate every optimum. The environment record
identifies those changes; the sampling equations and budgets stayed unchanged.

The local historical cache is `/tmp/toytree-ou-confirmation-v1`. The commands
below use a **fresh cache** to reproduce the fits. To inspect the existing cache,
run only the score/audit stages and point `--cache` at that directory. Its manifest
already contains extensions, so it should not be replaced by a new initial manifest.

The compact [source recovery patch](fixtures/threshold_ou_confirmation_source.patch)
and [hash record](fixtures/threshold_ou_confirmation_source.json) preserve the
three files that changed after fitting started. In an isolated copy of this
milestone's source, applying that patch with `patch -p1` restores the exact original
numerical-source hash. Recovery has been verified in a separate temporary copy.
This makes the run recoverable even after the local `/tmp` snapshot is removed.
For a study of a newer implementation, use its current source and a new cache.

```bash
# Reproduce with the numerical source and environment recorded by this study.
# These paths identify the local frozen run; a fresh run can use a new cache.
cd /tmp/toytree-ou-confirmation-source-v1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m \
  validation.pcm_inference.threshold_ou_study \
  --model all --mode confirmation --stage fit --workers 8 \
  --cache /tmp/toytree-ou-reproduce-v1 \
  --output /tmp/threshold-ou-initial.json

# Reuse the same source for the prespecified 80,000-sweep follow-up.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m \
  validation.pcm_inference.threshold_ou_study \
  --model all --mode confirmation --stage extend --workers 2 \
  --cache /tmp/toytree-ou-reproduce-v1 \
  --output /tmp/threshold-ou-including-extensions.json

# Score with the final reporting code: this never reruns MCMC.
cd /home/deren/Documents/tools/toytree
python -m validation.pcm_inference.threshold_ou_study \
  --stage score --subset initial --cache /tmp/toytree-ou-reproduce-v1 \
  --output validation/pcm_inference/results-threshold-ou-confirmation.json
python -m validation.pcm_inference.threshold_ou_study \
  --stage score --subset extended --cache /tmp/toytree-ou-reproduce-v1 \
  --output validation/pcm_inference/results-threshold-ou-extended.json
python -m validation.pcm_inference.audit_threshold_ou \
  --cache /tmp/toytree-ou-reproduce-v1 \
  --output validation/pcm_inference/results-threshold-ou-audit.json
```

Use the recorded numerical source for a cached study or its extensions. A new
numerical source or scientific configuration requires a separate cache directory.
Markdown/notebook edits do not enter the source hash. The cache directories above
are outside the repository; only compact reports, references and executable study
code belong in the changeset.

No remote execution or push is required for this run. For a later remote run,
first commit the reviewed implementation on `fix/pcm-inference-hardening`, record
its exact commit, and create an isolated checkout of that commit on the remote
machine. Use the same Python/NumPy/SciPy versions recorded with the local run,
copy the frozen manifest, specify the worker/thread budget, and launch the fit
stage there. Return-sync the cache and run the score stage locally with `--cache` pointing
to the copied directory; scoring resolves task files within that directory. Do not switch the current dirty working tree or push the
user's draft notebooks automatically. Prepare the concrete commit/push and rsync
commands for the chosen remote before starting that work.

## Tutorials

- [Single-optimum OU](../../docs/src/pcm-fit-discrete-threshold-ou.ipynb): process,
  root convention, fitting, half-life, fixed-alpha analysis, prior sensitivity and ancestors.
- [Supplied OU regimes](../../docs/src/pcm-fit-discrete-threshold-regime.ipynb):
  incoming-edge maps, separate optima, paired contrasts and replication.
- [Simulation](../../docs/src/pcm-simulate-discrete-threshold.ipynb) and
  [shared reconstruction concepts](../../docs/src/pcm-asr-discrete-threshold.ipynb).
