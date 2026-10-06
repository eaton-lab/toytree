# Likelihood accuracy as threshold cutpoints change

> Research archive: these engines now live outside the installed package in
> [`research/threshold`](research/threshold/README.md). This report retains the
> original outcomes and provenance. See the [current supported fitter](README-threshold.md).


The private Brownian threshold integration engine now passes **363/363
changing-cutpoint likelihood comparisons** and **352/352 adjacent proposal-ratio
comparisons** against independent scalar Gaussian integration. The study found
and fixed a cancellation defect for very narrow observed categories. The
[executed research notebook](threshold-pruning.ipynb) now draws a separate
example tree and compares the numerical likelihood curve with its independent
reference before explaining how likelihood ratios enter parameter proposals.

This milestone tests a prerequisite for integrating liabilities inside a future
threshold sampler. It does not implement that sampler, estimate cutpoints, or
change the public threshold MCMC interface. All likelihoods condition on the
supplied cutpoints, diffusion one, branch durations, and fixed or proper Normal
root treatment.

## The numerical defect and correction

An observed category contributes a Gaussian interval probability given its
parent's liability. Computing both standardized endpoints independently can
destroy significant digits in the interval's width. For example, subtracting
a parent value of order one from cutpoints zero and 10⁻¹⁴ produces two nearly
equal numbers. A stable log-CDF subtraction cannot restore width information
that was already lost during this centering step.

Four new regression cases reproduced the problem before the fix: two narrow
gaps on a star and on a non-star tree. Automatic refinement exhausted its
order budget. A separate scalar target identified likelihood errors around
10⁻⁵ at gap 10⁻¹² and 6 × 10⁻⁴ at gap 10⁻¹⁴ in the initial star probe.

The private pruning calculation now keeps finite interval width in the original
liability units. For an explicitly narrow standardized interval it integrates
the Gaussian density around the centered midpoint with a four-point rule.
Ordinary and infinite intervals retain the existing log-CDF calculation. The
transition-mass diagnostic uses the same protected centering. This corrects
the numerical probability without clipping mass, altering cutpoints, or
changing positive branch lengths.

The four regression cases now converge and agree with the independent target.
Existing likelihood, ancestral-density, state-order, zero-edge, unit-scaling,
tail, and work-budget checks also pass.

## Independent reference and prespecified design

The [reference implementation](threshold_cutpoint_reference.py) imports no
production tree model, simulator, pruning messages, or Gaussian-interval helper.
It integrates analytic tip probabilities over a Gaussian ancestor using
mode-scaled adaptive scalar integration. For narrow finite probabilities it
uses an independent centered density Taylor expansion through fourth order,
restricted to a range where higher-order terms are negligible. Tests check
its density limit and ordinary Gaussian tail probabilities.

In a non-star case, observations lie in one clade and the outside branch is
missing. Integrating the Brownian path to that clade's ancestor adds its length
to the ancestor's prior variance. This Gaussian identity yields an independent
scalar target for a production calculation that traverses an internal edge in
both directions. These are deliberately tractable reference trees, not an
arbitrary large-tree benchmark.

Seven designed datasets include stars and non-star clades, fixed and integrated
roots, three and four ordered categories, rare observations, an absent middle
category, and a zero-length observed edge. Four further cases use independent
random streams fixed by seed `[20261002, case_index]`, positive heterogeneous
branches, and unit factors 0.01, 1, and 100. Every input remains in the report;
there is no selection or regeneration based on numerical outcome.

Each dataset is evaluated at 33 gap values:

- 21 logarithmically spaced gaps from 10⁻¹⁴ to 16.
- Triplets around gaps 0.2, 0.8, 2, and 8, separated by 10⁻⁵ in log gap.

The first cut stays zero. In three-state examples the second cut moves. In
four-state examples the first positive cut stays at 0.8 and the final gap moves
above it. Branch, root, and liability units are transformed together. Targets
use the actual represented floating-point cuts, including rounding when a
small gap is added to a larger cut. This study does not validate derivatives
or make unrepresentable gaps available to inference.

## What the comparisons establish

Every point must pass the adaptive resolution/domain/tail checks as well as
an independent absolute log-likelihood error gate of 10⁻⁶. Reference integration
must report relative error at most 10⁻⁸. Saved diagnostics are rechecked during
scoring; a stored success flag alone is insufficient.

For adjacent points, the difference in log likelihood is compared against the
independent difference, with tolerance 2 × 10⁻⁶. Forward and reverse Metropolis
acceptance probabilities are also compared, assuming symmetric proposals in
log gap and a Normal(−0.5, 0.8²) prior on that same dimensionless log gap. This
tests the numerical ingredients of a possible sampler; it runs no chain and
does not establish posterior calibration. The prior contribution is identical
in both comparisons, so it cannot repair a failed likelihood gate.

| Check | Passed / attempted | Largest absolute discrepancy |
| --- | --- | --- |
| Log likelihood | 363 / 363 | 2.84 × 10⁻¹⁰ |
| Adjacent log-likelihood ratio | 352 / 352 | 2.07 × 10⁻¹⁰ |
| Forward/reverse acceptance probability | 352 / 352 | 1.81 × 10⁻¹⁰ |

Seventy-eight adjacent pairs have different final grid configurations. None
of the 363 evaluations exhausts its budget or goes missing. The sum of task
times is 18.42 seconds in this local run with two workers and single-threaded
numerical libraries. This is descriptive runtime, not a comparison against
an equivalent R estimator. See the [complete compact report](results-threshold-cutpoints-confirmation.json)
for individual points and proposal pairs.

The initial sweep exposed a separate cancellation issue in the reference:
standardizing both endpoints of a tiny observed root interval lost its width.
That error caused four apparent likelihood discrepancies despite small
integration error estimates. The reference now maps the original interval to
[0, 1] before centering, and a dedicated Gaussian density-limit test checks it.
The [initial diagnostic record](results-threshold-cutpoints-initial.json) retains
those discrepancies and their explanation. Original task records remain cached.

## Reproducibility and validation scope

The [study runner](threshold_cutpoint_study.py) freezes the case/gap design before
evaluation, caches individual tasks, and records executable-source provenance
and environment. Documentation edits do not invalidate fits. The score stage
reads saved numerical and reference results without invoking either evaluator.
Missing, mismatched, or failed tasks cannot silently disappear. Bulky manifests
and task records are ignored under `cache-v1-threshold-cutpoints`.

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Evaluate the prespecified panel and score all saved points and ratios.
python -m validation.pcm_inference.threshold_cutpoint_study \
  --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-threshold-cutpoints/confirmation.json \
  --output validation/pcm_inference/results-threshold-cutpoints-confirmation.json

# Score again without recomputing any numerical result.
python -m validation.pcm_inference.threshold_cutpoint_study \
  --stage score \
  --manifest validation/pcm_inference/cache-v1-threshold-cutpoints/confirmation.json \
  --output validation/pcm_inference/results-threshold-cutpoints-confirmation.json

python -m pytest tests/pcm/test_threshold_cutpoint_study.py \
  tests/pcm/test_threshold_adaptive.py tests/pcm/test_threshold_adaptive_study.py \
  tests/pcm/test_threshold_pruning.py tests/pcm/test_threshold_pruning_study.py -q

python -m nbconvert --to notebook --execute --inplace \
  validation/pcm_inference/threshold-pruning.ipynb
```

`--mode quick` uses seven gap values per dataset and smaller work limits.
Confirmation allows 30 seconds, 32,768 points per internal group, and a 512 MiB
array-work reservation per point. These are cooperative/estimated work limits,
with the limitations explained in the [adaptive integration report](README-threshold-adaptive.md).

All **95 focused tests**, **six stored R references**, and **12 frozen difficult
cases** pass on the corrected numerical source. The notebook executes all 11
code cells with four reviewed figures, four tables, and no output errors or
desktop page overflow. Ruff and the isolated documentation build pass. The
full suite was not repeated for this private pruning change. Detailed results
are recorded in the [integration record](results-threshold-cutpoints-integration.json).
The earlier full-suite run's pre-existing hash-sensitive network parser failure
remains outside this threshold milestone; its clean-HEAD reproduction is
preserved in the [previous integration record](results-threshold-adaptive-integration.json).

## Next development decision

**Follow-up:** this proposed prototype is now implemented and assessed in the
[posterior sampling milestone](README-threshold-pruning-posterior.md). The text
below records the decision at the close of the cutpoint-accuracy study.

The next bounded step is a private prototype that samples a small number of
threshold gaps while marginalizing liabilities, first on reference-sized trees.
Validate the entire posterior against independently integrated gap targets,
including prior contributions, posterior category averaging, and failures of
the inner numerical calculation. Unresolved inner evaluations must never be
treated as valid likelihoods. Compare its cost with the existing sampler before
considering a public option. The 1,024-tip asymmetric-tree resource limitation
from the earlier scaling study is still unresolved.

## References

Hiscott, G., Fox, C., Parry, M., and Bryant, D. (2016). *Efficient recycled
algorithms for quantitative trait models on phylogenies*. Genome Biology and
Evolution. [doi:10.1093/gbe/evw064](https://doi.org/10.1093/gbe/evw064).
The paper motivates numerical tree pruning; its Simpson-rule convergence
result is not claimed for this implementation.

Matched R fixtures and the original fixed-cut target are described in the
[fixed-grid report](README-threshold-pruning.md).
