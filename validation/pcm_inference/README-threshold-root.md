# Threshold root probabilities and OU confirmation

This milestone preserves the likelihood, priors, public API, and MCMC kernels.
It improves conditional estimates of ancestral category probabilities, then tests
posterior precision, sampling calibration, and model adequacy separately.

## Frozen sequence

1. Independent conditional-density tests precede implementation. Integrate a free
   OU optimum jointly with its tied root, including every affected edge. For a
   fixed root with estimated cuts, integrate the first positive log gap given all
   other gaps and observed liabilities. Retain indicator estimates for comparison.
2. Check repeated-fit root estimates against independent small-tree integrals.
   Retain rare categories, observed roots, zero edges, multiple regimes and gaps.
3. Revisit development `single-005` at 80,000 sweeps, 20,000 burn-in, four chains,
   with the original and one independent fitting seed. No new sampling move will
   be introduced unless these results establish a need and a separate validation.
4. Confirm blocked-v2 on 48 fresh datasets: original design indices 12–35 for
   each of single-optimum and regime OU, generation/fitting seed family 871403.
   Four chains, 20,000 sweeps, 5,000 burn-in; retain every failure. Permit one
   extension to 80,000 sweeps (same 5,000 burn-in) for the first four cases failing
   coordinate or probability diagnostics in lexicographic task order. This limit
   is fixed before examining results; all remaining failures stay visible.
   Report prior-generative ranks, interval coverage, ancestral calibration,
   convergence, boundaries/rare categories, and runtime. Empirical recovery is
   evidence, not an exact correctness gate or a guarantee for all datasets.
5. Add posterior predictive examples for category frequencies and phylogenetic
   clustering, using matched draws of root, parameters and cuts. These checks
   diagnose model adequacy; they cannot certify MCMC convergence.

Fits and scoring are separate. Individual cache files record source/configuration
provenance and draw checksums. Documentation changes do not invalidate fits.
Bulky caches remain outside the repository; compact reports are retained here.
No remote run or push is part of this milestone.

## Conditional estimators

For a tied OU root, write each affected edge as
`L_child = intercept + coefficient * theta_root + error`, holding the other
liabilities, optima, alpha and cuts at their paired posterior values. A root
edge contributes attenuation `a` to the coefficient; an edge in the root regime
contributes `1-a`, including edges elsewhere in the tree. Combine these Gaussian
terms with the optimum's Normal prior and integrate the resulting Normal law over
category intervals. Observed contracted root groups still have exact one-hot
probabilities. Zero edges remain exact identity constraints.

For a fixed root and free cuts, hold all gaps except the first positive gap
fixed. Every positive cut is `gap_0 + offset_j`. Observed liabilities restrict
`gap_0` to the intersection of their category intervals. Its logarithm therefore
has the specified Normal prior truncated to that intersection. Integrating this
one-dimensional law over the root's category events is exact *conditional on the
other draws*. It does not treat estimated gaps as independent posterior variables
and does not replace a multi-gap posterior with a single-gap model.

Neither estimator changes a sampling move, prior, likelihood or fixed-budget
random stream. With precision-based stopping, a better estimator may change the
checkpoint at which the requested precision is reached. Indicator mode remains
available. Mathematical constancy is distinguished from floating-point saturation
or a category never visited by sampled indicators; no diagnostic is relaxed.

`tests/pcm/test_threshold_root_probabilities.py` evaluates full independent OU
joint densities (including regimes, zero edges, near-BM and strong attraction),
piecewise quadrature of gap priors, observed-root constraints, and exact
fixed-budget draw identity. The previous estimator fails the ten original
conditional-integration regression cases; it is retained only in the temporary
pre-change snapshot, not as a second production implementation.

## Reproduction

Use the same branch and a clean, recorded source snapshot on any second machine.
Do not switch or overwrite a worktree containing manual notebook edits. No remote
execution is required here. Before a remote extension, review and commit the
relevant code, push `fix/pcm-inference-hardening`, check out that exact commit on
the worker, and record the Python/NumPy/SciPy environment. Copy the immutable
manifest and task caches back before scoring; do not merge bulky caches into git.
Return to the original local branch before reviewing synced compact reports.

Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` and use a checkout with its root on
`PYTHONPATH`. Examples below use `python` from the `toytree-dev` environment:

```bash
python -m validation.pcm_inference.threshold_root_study --stage fit --panel calibration --cache /tmp/toytree-root-calibration-v1 --jobs 2
python -m validation.pcm_inference.threshold_root_study --stage reference --panel calibration --cache /tmp/toytree-root-calibration-v1 --jobs 2
python -m validation.pcm_inference.threshold_root_study --stage score --cache /tmp/toytree-root-calibration-v1 --output validation/pcm_inference/results-threshold-root-calibration.json
python -m validation.pcm_inference.threshold_root_study --stage fit --panel confirmation --cache /tmp/toytree-root-confirm-v1 --jobs 4
python -m validation.pcm_inference.threshold_root_study --stage score --cache /tmp/toytree-root-confirm-v1 --output validation/pcm_inference/results-threshold-root-confirmation.json
python -m validation.pcm_inference.threshold_root_study --stage extend --cache /tmp/toytree-root-confirm-v1 --jobs 4
python -m validation.pcm_inference.threshold_root_study --stage fit --panel hard --cache /tmp/toytree-root-hard-v1 --jobs 2
python -m validation.pcm_inference.threshold_root_study --stage score --cache /tmp/toytree-root-hard-v1 --output validation/pcm_inference/results-threshold-root-hard.json
```

Quick mode uses smaller budgets for development and is not reported as confirmation.
The optional `previous` panel revisits the six previously flagged root datasets
with their original generation/fitting seeds. Extension records are separate from
initial fits; their saved draw prefixes must match the original archive exactly.
To score that separate manifest without refitting:

```python
import json
from pathlib import Path
from validation.pcm_inference.threshold_root_study import score
cache = Path('/tmp/toytree-root-confirm-v1')
score(json.loads((cache / 'extended-manifest.json').read_text()), cache,
      Path('validation/pcm_inference/results-threshold-root-extensions.json'))
```

## Posterior predictive checks

The tutorials retain paired parameters and generate fresh branch innovations.
They compare category frequencies and the fraction of nearest-tip pairs with
different states. Pair selection depends on patristic distances and a fixed
observed-tip subset, never on the simulated categories. Reciprocal pairs count
once; distance ties use tree order. These are interpretable discrepancies, not
omnibus goodness-of-fit tests or ordinary frequentist p-values.

`threshold_predictive.py` provides the validation implementation for BM, OU and
supplied regimes. Independent Gaussian mixture checks test parameter/cut pairing,
conditional means and variances, category probabilities, and independent new
terminal innovations. A separate check distinguishes clustered and interspersed
states with identical counts and verifies the treatment of missing tips.

## Completed root calibration

All **56 four-chain fits** completed and passed coordinate and conditional
probability diagnostics. All **352 conditional/indicator comparisons** passed the
independent-reference gate `abs(error) <= 6 * MCSE + 2e-7`. This includes 48
analytically fixed zero-probability comparisons, which are excluded from the
following precision counts. Of the 152 nonconstant comparisons per estimator,
152 conditional and 147 indicator estimates were within two reported MCSEs of
their target (plus the reference tolerance).

Eight independent fits per case gave the following category-vector RMSEs:

| Case | Conditional | Indicator | Conditional / indicator |
| --- | ---: | ---: | ---: |
| Tied OU root | 0.001012 | 0.003388 | 0.299 |
| Estimated alpha and tied root | 0.000807 | 0.003277 | 0.246 |
| Supplied regimes | 0.000971 | 0.002836 | 0.342 |
| Tied root and estimated cut | 0.001774 | 0.004280 | 0.414 |
| Fixed BM root, estimated cut | 0.001595 | 0.004441 | 0.359 |
| Fixed OU root, estimated cut | 0.002676 | 0.004386 | 0.610 |
| Fixed OU root, two estimated gaps | 0.002159 | 0.003317 | 0.651 |

Conditional averaging reduced RMSE by 35–75% in these seven cases. Empirical
between-fit SD divided by RMS reported MCSE ranged from 0.631 to 1.181 for
conditional estimates and 0.745 to 1.398 for indicators. These are finite,
eight-repetition precision diagnostics, not a universal coverage guarantee.
Categories in one fit are dependent; the 352 comparisons are not 352 independent
experiments. See [complete calibration](results-threshold-root-calibration.json)
and [refined reference integrals](results-threshold-root-references.json).

Both 1,024-tip smoke runs (balanced and star trees) completed with finite,
normalized ancestral probabilities. Fit plus reconstruction used 21.07 and 4.05
CPU seconds respectively, with peak process RSS about 133 MiB. These deliberately
short two-chain, 100-sweep runs did not pass mixing checks. The
[scaling record](results-threshold-root-scaling.json) retains settings, seeds,
root conventions, timings, and warnings; it establishes execution feasibility,
not large-dataset posterior calibration.

## Difficult development case

Development `single-005` was retained unchanged and run twice at 80,000 sweeps
with 20,000 burn-in and four chains per fit. One run reused its original fitting
seed; the other used an independent seed. **Both runs passed all coordinate and
ancestral-probability diagnostics**, with minimum bulk ESS 1,234 and 1,221 and
minimum tail ESS 2,175 and 1,579. No probability rows remained flagged.

Root posterior means were 0.06775 and 0.06321 (MCSE 0.01306 and 0.01429);
optimum means were 0.06333 and 0.06587 (MCSE 0.00814 and 0.00775). Alpha means
were 22.362 and 22.111 (MCSE 0.440 and 0.451), in this dataset's branch-time
units. Their agreement supports adequate sampling in these longer runs, not
precise biological identification of every parameter. The
[complete difficult-case report](results-threshold-root-hard.json) retains both
outcomes. The 20,000-sweep failure remains in the earlier development record.
No additional sampling move was introduced: longer chains resolved this declared
case under the already validated blocked-v2 kernel.

## Fresh OU confirmation

All **48 fits completed without numerical errors**. The frozen 20,000-sweep,
5,000-burnin budget gave the following outcomes, with four chains per dataset:

| Model | Completed | Coordinate checks passed | All probability checks passed |
| --- | ---: | ---: | ---: |
| Single optimum | 24/24 | 20/24 | 15/24 |
| Supplied regimes | 24/24 | 23/24 | 20/24 |
| Total | 48/48 | 43/48 | 35/48 |

Every initial outcome remains in the [confirmation report](results-threshold-root-confirmation.json).
The four extensions selected by the frozen lexicographic rule were `regime-016`,
`regime-017`, `regime-021`, and `regime-035`. All four 80,000-sweep fits passed
coordinate checks. `regime-021` also passed all ancestral-probability checks;
the other three retained respectively one, three, and three root-category flags.
Their original retained-draw prefixes match **exactly**, including liabilities,
root, cuts, alpha and optima. See the [extension report](results-threshold-root-extensions.json).
Replacing only those four initial outcomes gives 44/48 coordinate passes and
36/48 all-probability passes; this is a bounded follow-up, not a new independent
confirmation sample.

The remaining extended root warnings concern tiny probabilities and numerical
saturation (including a probability near 8.5e-7). A zero-valued conditional estimate
is not automatically an analytically impossible category. These flags remain;
we did not clip probabilities, relax diagnostics, choose new seeds, or expand the
extension budget until the panel passed. The studies establish correct calculations
and useful precision improvements, not convergence for every dataset at a fixed
budget. Initial parameter-check failures remain visible for single-013, -021,
-023 and -034, and regime-021 before its extension.

The 48 datasets were generated independently from their fitting priors. Nominal
90% parameter intervals had the following coverage, including nonconverged fits:

| Quantity | Single optimum | Supplied regimes |
| --- | ---: | ---: |
| Alpha | 22/24 | 19/24 |
| Global optimum / optimum A | 22/24 | 23/24 |
| Optimum B | — | 22/24 |
| Unfixed root liability | 12/15 | 14/15 |
| First log gap | 16/16 | 14/16 |
| Second log gap | 8/8 | 6/8 |

The JSON retains all bias, RMSE and five-bin prior-generative rank counts. Ranks
use one independently selected retained draw per chain. With only 24 datasets
per model (and fewer free roots or gaps), these empirical fractions are uncertain;
in particular, the 19/24 alpha result is retained rather than described as exact
nominal coverage. Branch-time rescaling is removed when aggregating bias and RMSE.

Across datasets, mean internal-liability 90% coverage was 0.857 for single OU
and 0.908 for regimes; mean category Brier scores were 0.265 and 0.268. Each tree
contributes one value because its ancestral nodes are dependent. Scores include
all internal nodes, including any observed or fixed ones; no node-level independence
or universal accuracy is claimed. Complete per-dataset scores are retained.
Fit CPU time totaled 31,806 seconds for the initial panel, with median wall times
625 seconds (single) and 848 seconds (regime) under concurrent local workloads.
The reports retain individual timings; these are not standardized benchmarks.

## Paired audit and scoring integrity

Six earlier independent-panel datasets had 19 flagged root-category rows in total.
With conditional root averaging, all six passed coordinate and probability checks,
and all 19 root flags cleared. The fitted root, cut, alpha and optimum arrays are
**identical to the earlier archives**. This isolates an improvement in probability
estimation from a change to the sampler. The [paired audit](results-threshold-root-draw-audit.json)
and [six-case report](results-threshold-root-previous.json) retain each outcome.

Two small corrections were completed after the studies' fitting source was frozen:

- For a positive fixed root, four or more categories, and no observations above
  the fixed zero cut, the probability of the first positive category is analytic
  after integrating the first gap. Marking it as fixed removes an unnecessary
  Monte Carlo warning. This does not change probabilities or sampled values.
- The validation scorer must associate process columns with the ordered optimum
  labels in the saved fit summary. A clade's regime can appear before the root's
  regime; assuming A,B order interchanged some reported coverage and rank targets.
  Regression tests check reordered columns and reject inconsistent summaries.
  The public fitter and its labeled results were correct; this was a study-scoring
  error. The final reports use the corrected label association.

All **116 saved fits** were reanalyzed without refitting. Archive checksums,
regenerated datasets and node groups were verified, and recomputed probabilities
were required to agree within 2e-15. The fixed-probability correction changed no
statuses in these particular study datasets; its separate BM/OU regression cases
exercise the affected corner. Every report records the original fitting source
and the final postprocessing source separately.

The [frozen-source reverse patch](fixtures/threshold_root_frozen_source.patch)
restores the exact numerical fit/scorer snapshot in a separate checkout. Apply
it before reproducing the original fit commands above; reverse it before the
final reanalysis. Do not apply it to a working tree with ongoing edits. Original
caches are immutable; the reanalysis uses a separate directory:

```bash
python -m validation.pcm_inference.threshold_root_reanalysis --cache /tmp/toytree-root-confirm-v1 --destination /tmp/toytree-root-confirmation-final --jobs 4 --output validation/pcm_inference/results-threshold-root-confirmation.json
python -m validation.pcm_inference.threshold_root_reanalysis --cache /tmp/toytree-root-confirm-v1 --destination /tmp/toytree-root-extensions-final --manifest extended-manifest.json --jobs 4 --output validation/pcm_inference/results-threshold-root-extensions.json
```

Use the same procedure for calibration, hard and previous panels. Analysis
archives are symlinks to the original checksum-verified NPZ files; retain the
source caches or dereference those links when transferring an analysis. The
score stage does not rerun a fitter or change the prespecified extension selection.

## Integration and documentation

The final focused bundle passed **110 tests**, including root density/interval
references, unchanged fixed-budget draws, OU execution, probability diagnostics,
bounded stopping, predictive simulation, and archive reanalysis. The study tests
then passed both archive-integrity and the newly added regime-order regression.
That is **111 distinct focused tests**, not an extra full-suite run.

The full repository suite ran in two disjoint partitions: **3,433 passed,
13 skipped, and one existing network-parser failure**. The latter is
`TestMajorTreeParser.test_single_admixture_edge`: its selected gamma changes
between 0.51 and 0.49 with Python hash order. It failed under hash seeds
0,1,2,3,4,7 and passed under 5,6; network source/tests are unchanged and do not
import the threshold probability implementation. It remains outside this task.
The small final diagnostic/scoring corrections were covered by the focused tests.

The BM fitting notebook executed all 28 code cells; the OU and regime notebooks
executed the main fitting/reconstruction examples and new predictive example
(13 and 10 cells). Unchanged smaller examples and the ASR notebook retain verified
outputs. Existing manually curated figures and code are preserved, apart from
saving the already simulated BM replicates for a new clustering comparison.
The BM example deliberately retains an unusual observed clustering statistic;
its caption explains the result rather than selecting a favorable realization.

The four pages were republished, built with Zensical in an isolated output
directory, and checked in a browser at desktop, tablet and phone widths. The
[integration record](results-threshold-root-integration.json) records tests,
notebook execution, rendered checks, links and source provenance.

## Follow-up warning audit (2026-10-06)

Run `python -m validation.pcm_inference.threshold_warning_audit` to regenerate the
[compact classification](results-threshold-warning-audit.json) from the original
confirmation and extension summaries. Input SHA256s identify the exact evidence;
this command neither fits models nor changes the original reports.

The initial coordinate failures are `single-013`, `single-021`, `single-023`,
`single-034` and `regime-021`. Eight other datasets pass coordinate checks but
fail at least one probability check. After the four previously selected
extensions, `regime-016`, `regime-017` and `regime-035` retain respectively one,
three and three root-category flags. Five are `unvisited_or_unmoving`; the two
others are `check_mixing`, including the mean near 8.5e-7 and its complement.
The compact reports do not retain per-chain sequences, so acceptable pooled
R-hat and ESS do not exclude an individual constant chain.

A zero conditional probability has several possible explanations. With a fixed
positive root, the estimator integrates the first positive gap while holding
other gaps and liabilities at a draw. Observation constraints can make a category's
feasible interval empty at that draw: its zero is exact, even with unlimited
numerical precision. The interval can become nonempty elsewhere in the posterior,
so repeated conditional zeros are not automatically an analytically fixed
posterior probability. Underflow and rounding are separate possibilities.

`tests/pcm/test_threshold_rare_root_probabilities.py` checks both BM and OU fixed
roots against independently rescaled density quadrature. Cases include probability
near 2.9e-7, a truncated prior whose numerator and denominator masses individually
underflow but whose ratio is representable, narrow intervals and extreme Normal
tails. A separate support case verifies exact conditional zeros remain nonfixed.
These checks and the existing root/diagnostic tests pass (45 tests). They reveal
no numerical defect and justify no relaxation of convergence rules.

Original `/tmp` draw caches were unavailable during this follow-up. This is
therefore a summary audit plus independent numerical tests, not draw-level
reproduction of the three extended fits. To determine their particular cause,
restore checksum-verified original arrays or run a separately identified
reproduction; do not overwrite the published outcomes. Preserve failures and
inspect per-chain support/variation before choosing longer sampling or a new
estimator.

## References

- Robert & Roberts (2021), [Rao–Blackwellization in the MCMC era](https://arxiv.org/abs/2101.01011).
- Talts et al. (2018/2020), [Validating Bayesian inference with simulation-based calibration](https://arxiv.org/abs/1804.06788).
- Stan User's Guide, [simulation-based calibration](https://mc-stan.org/docs/stan-users-guide/simulation-based-calibration.html)
  and [posterior predictive checks](https://mc-stan.org/docs/stan-users-guide/posterior-predictive-checks.html).
