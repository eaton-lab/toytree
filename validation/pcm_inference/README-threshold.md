# Threshold fitting: supported implementation and validation

The supported fitter is `fit_discrete_threshold_mcmc`, paired with
`simulate_discrete_threshold_trait` and `infer_ancestral_states_discrete_threshold`.
The BM default fits one binary or ordered character on a supplied tree. The
[single-optimum and supplied-regime OU extension](README-threshold-ou.md) uses the
same public methods; its additional root and process conventions have a separate
validation record. Diffusion is fixed to one and the first cut to zero; the root and
remaining cuts can be estimated under recorded proper priors or fixed explicitly.

**The public posterior calculation has extensive independent validation. Sampling
must still be assessed for the particular dataset.** Completion, coordinate
mixing, ancestral-probability precision and biological model adequacy answer
different questions. Current evidence does not establish reliably convergent
large-tree inference at a universal number of sweeps.

Use the [fitting notebook](../../docs/src/pcm-fit-discrete-threshold.ipynb) for a
visual introduction, interpretation, prior sensitivity and posterior predictive
simulation. The [reconstruction notebook](../../docs/src/pcm-asr-discrete-threshold.ipynb)
explains ancestral category probabilities and liability uncertainty.

## OU extensions

Use `model="OU"` for single-optimum liabilities and add `regime` for supplied
incoming-edge environments with separate optima. See the [OU implementation
record](threshold-ou-implementation-plan.md) and [OU validation](README-threshold-ou.md).
The evidence and sampler comparisons below concern the BM implementation; the
OU sampler does not reuse BM blocked translations.

## Supported choices

| Component | Decision and purpose |
| --- | --- |
| `sampler="gibbs"` | Default. Local conditional updates, root/subtree translations and conditional gap updates. |
| `sampler="blocked"` | Optional validated scale and translation preset. Helps some coupled ordered-trait posteriors; not uniformly faster. |
| `probability_method="conditional"` | Default reconstruction/probability monitor. Average conditional category probabilities over paired posterior draws. |
| `probability_method="indicator"` | Retained category-count estimator for reproduction and comparison. |
| Parallel chains, checkpoints and bounded extensions | Retained. Preserve chain identity and seeded draws within the recorded numerical environment. |
| Additional subtree schedules, move ablations and terminal-collapsed sampling | Archived outside the installed package. No public sampler option. |
| Liability pruning and pruning-based MCMC | Research/reference engines outside the installed package. No public fitting option. |
| Optional Pyro runner / threshold adapter | Reusable runner stays private; the BM-only adapter is archived outside the package. No required dependency or public backend option. |

The [research index](research/threshold/README.md) records locations and decisions.
The [chronological archive](ARCHIVE-threshold-development.md) retains the earlier
milestone reports without treating prototypes as supported methods.

## Independent correctness and uncertainty checks

- Gaussian densities and conditional distributions check liability updates
  independently of the simulator/fitter implementation. Zero edges contract
  exactly; missing data, internal observations, ordered metadata and branch-unit
  transformations have dedicated tests.
- Scalar and multivariate quadrature check posterior means, second moments,
  cross moments and category probabilities, including several estimated gaps
  and fixed/free roots. Monte Carlo comparisons account for autocorrelation.
- Stored R `posterior` fixtures check 13 diagnostic cases. Six R `mvtnorm`
  Gaussian-rectangle cases check known-cut ancestral probabilities under matched
  assumptions. Generators and dependency versions accompany the fixtures.
- Conditional probabilities are checked against independently constructed
  Gaussian precision matrices and interval integrals, including narrow intervals
  and extreme tails. A [24-fit repeat study](results-threshold-probability-estimators.json)
  reduced root-category RMSE from 0.00688/0.00689/0.00224 for indicators to
  0.00383/0.00358/0.00034 for conditional averaging. Empirical variation agrees
  with the reported Monte Carlo errors in that study.
- Frozen draws, serial/parallel agreement, checkpoint continuation, interrupted
  workers, checksums and conflicting-writer tests verify execution separately
  from posterior calibration. Draw archive audits independently recompute
  observation support, parameter summaries and ancestral probabilities.

The R fixtures establish agreement for the matched mathematical quantities.
They do not establish speed or accuracy superiority over `phytools::ancThresh`,
whose priors and root conventions have not been matched for an estimator-wide
comparison here.

## Empirical evidence and practical limits

| Study | Evidence | Interpretation |
| --- | --- | --- |
| [Original confirmation](results-threshold-confirmation.json) | 384 datasets / 448 fits; 300 datasets passed the prescribed mixing checks at 10,000 sweeps. | Difficult datasets remain in calibration and sensitivity results. |
| [Held-out sampler comparison](results-threshold-moves-confirmation.json) | 512 completed fits on 256 datasets. Gibbs/blocked passed 163/181 datasets at 4,000 sweeps. | Blocked helps some fits; its median minimum-coordinate ESS/second ratio was 0.965 relative to Gibbs. |
| Same study, 16 tips | Gibbs 120/128; blocked 125/128 passed. | Good performance in this cohort does not determine a universal budget. |
| Same study, 64 tips | Gibbs 43/128; blocked 56/128 passed. | The shorter budget was often insufficient. |
| [Longer runs](results-threshold-moves-long.json) | All six new 40,000-sweep fits passed, revisiting three difficult cases with both samplers. | More sampling can help; these are independently seeded repeats, not guarantees for all datasets. |
| [Scaling](results-threshold-moves-scaling.json) | All 16 runs through 1,024 tips completed; none passed mixing at 1,000 sweeps. | Computational feasibility is established at these sizes; adequate large-tree sampling remains a separate requirement. |

The held-out prior-generated cohorts had 95% interval coverage counts of 63/64
for free roots, 90/96, 62/64 and 28/32 for successive log gaps, and 91/96 for a
prespecified internal liability, for both samplers. Denominators depend on the
model; all complete fits, including mixing failures, are retained. Finite-study
uncertainty is substantial for the smaller cohorts.

Absent-category stress cases expose prior sensitivity. Under the deliberately
concentrated log-gap prior in the held-out study, none of the 48 first-gap
intervals covered the extreme generating gap. This is a fixed-truth stress
test, distinct from prior-generative calibration. More sweeps can improve
exploration but cannot create information missing from the observations.

## Reading a result

1. `complete` checks that all requested sweeps finished. Incomplete runs retain
   failure records and partial traces without pooled posterior summaries.
2. `converged` additionally requires every nonfixed liability/cut/log gap to
   pass rank-normalized split/folded R-hat <= 1.01 and bulk/tail ESS >= 400.
3. With `max_probability_mcse`, the last `run_history.probability_passed` checks
   the ancestral probability estimator's own R-hat, ESS and MCSE. Numerically
   constant estimators do not count as known probabilities unless their
   constancy follows analytically from the model.
4. For a bounded run, `stopping_reason="diagnostics_passed"` means all requested
   checks passed. `max_steps_reached` may coexist with `converged=True` when
   the probability checks remain unresolved. Warnings and `sampler_message`
   preserve that distinction.

These operational diagnostics do not prove convergence or model adequacy. The
teaching notebook also demonstrates prior sensitivity and predictive simulation.

## Release cleanup and reproduction

The cleanup preserves the two public transition kernels, seeded draws and
checkpoint versions. Existing experimental checkpoints retain their separate
provenance and cannot silently resume through the supported dispatcher. Five
prototype modules moved to `research/threshold/`; research execution uses a
snapshot of the former dispatcher and sampler, not hooks in the public path.
Independent references, archived results and the optional model-neutral Pyro
runner remain available.

The exact frozen-draw tests use the numerical environment recorded in
[`threshold_gibbs_v1.json`](fixtures/threshold_gibbs_v1.json): Python 3.12.4,
NumPy 1.26.4, and SciPy 1.14.0. Activate `toytree-dev` for local replay, or
prepare a Python 3.12.4 environment with the numerical dependencies pinned in
[`requirements-replay.txt`](requirements-replay.txt). Use that interpreter's
`python -m pytest` so the shell's base environment cannot silently take over.
These pins are for reference replay, not restrictions on ToyTree users.

Frozen draws are checked with exact equality, including the retained cutpoints;
fixtures are not regenerated to accommodate a different dependency environment.
Newer numerical libraries can differ by a few floating-point ulps even with the
same RNG streams. The frozen-draw tests skip explicitly outside their recorded
Python/NumPy/SciPy environment; they run with exact equality in the dedicated
CI replay job. `TOYTREE_REQUIRE_FROZEN_REPLAY=1` makes an environment mismatch
fail that job rather than silently skip. Its
[dependency file](requirements-replay-ci.txt) uses historical Toyplot solely to
load the current source with NumPy 1.26; it is not a supported 4.0 installation
environment. Modern installation checks retain the package's declared requirements.
Same-environment
serial/parallel/checkpoint/resume tests remain exact in every environment.
This distinction does not relax metadata write/parse guarantees: serialization
must preserve the values actually produced, regardless of numerical versions.

Run the cleanup/continuation checks and independent public targets from the
repository root in the reference environment:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q \
  tests/pcm/test_threshold_release.py tests/pcm/test_threshold_execution.py \
  tests/pcm/test_threshold_budget.py tests/pcm/test_threshold_conditional_probabilities.py

python -m pytest -q tests/pcm/test_threshold_r_references.py -k 'not collapsed'
python -m pytest -q tests/pcm/test_threshold_multigap_reference.py -k 'gibbs or both'
python -m pytest -q
```

The [release record](results-threshold-release.json) records the first cleanup
verification. The [research cleanup record](results-threshold-research-cleanup.json)
covers the later Pyro adapter relocation and opt-in historical test selection.
Run `python -m pytest -m ""` to include archived experiment tests; the default
release suite keeps supported sampler and independent-reference checks.
The [research index](research/threshold/README.md) explains how to reproduce
archived experiments. Saved fit reports are not overwritten or relabeled as
new fits by this cleanup; scoring continues to use the original manifests.

### Completed release verification

The full suite completed with **3,243 passed, 13 skipped and one previously
reproduced network-parser failure**, with no new failures. All threshold tests
passed. The separate optional-backend environment passed **79 checks**; the
focused cleanup/checkpoint panel passed **50 checks**. The network failure is
`TestMajorTreeParser.test_single_admixture_edge` (gamma 0.49 versus 0.51); its
implementation and test remain unchanged.

All three canonical threshold notebooks executed without cell errors: 27 fitting,
13 reconstruction and seven simulation cells. The revised fitting notebook and
Markdown page retain the user's opening example and drawing style. Desktop,
tablet and phone checks found all six figures, no clipped figure labels or page
width overflow, and contained scrolling tables. The documentation build passed.

A built wheel excludes the five archived engines and runs both public samplers
with research/Pyro/Torch imports prohibited. Saved Pyro reference scoring remains
byte-identical. Rescoring the collapsed experiment preserves scientific values;
new estimator timings, their derived efficiency ratios and scorer provenance
are recorded separately without overwriting the historical report.
