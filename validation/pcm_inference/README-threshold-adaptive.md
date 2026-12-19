# Adaptive fixed-threshold liability integration

> Research archive: these engines now live outside the installed package in
> [`research/threshold`](research/threshold/README.md). This report retains the
> original outcomes and provenance. See the [current supported fitter](README-threshold.md).


The later [domain-refinement report](README-threshold-tail-refinement.md) describes
a bounded fallback for unlikely proposals that exhaust quadrature order, and
repeats this study on the revised source. Measurements below preserve the
original adaptive milestone.

**Follow-up:** [changing-cutpoint validation](README-threshold-cutpoints.md)
now checks likelihood and proposal-ratio accuracy and corrects cancellation
for tiny observed categories. The results below preserve this earlier milestone.

The private [adaptive engine](research/threshold/_threshold_adaptive.py)
now chooses integration resolution and domain width within explicit work limits.
It passes **49 of 50** prespecified reference, development, scaling, and held-out
cases. The remaining case reaches its time budget and stays visibly unresolved.
The executed [research notebook](threshold-pruning.ipynb) introduces the model,
draws the observed tree, explains manual and automatic refinement, plots
ancestral densities, and demonstrates budget exhaustion.

This milestone retains the fixed-cut statistical target described in the
[original report](README-threshold-pruning.md). Brownian diffusion is one;
cutpoints, branch durations, and root settings are supplied. Missing categories
are marginalized, declared state order is retained, internal observations are
respected, and only exactly zero edges share liabilities. Reconstruction is
conditional on these inputs. This remains a private research interface and
does not change the public threshold MCMC fitter or estimate thresholds.

## What changed

The original engine placed a Gauss–Legendre rule in each cut-delimited interval.
A narrow transition inside a broad interval could need many points. The new
rule subdivides those intervals into panels whose widths follow local Gaussian
precision from incident edges and the root prior. Missing terminal observations
contribute no precision. Each panel receives the requested quadrature order,
with successive orders compared before accepting a domain.

Gaussian transition evaluations use a band around the source liability. The
upward and downward passes use the same symmetric Brownian density, with
log-space integration and bounded temporary blocks. They do not normalize
transition rows or replace short positive branches with zero. Terminal
interval probabilities remain analytic. No all-node covariance or collection
of dense edge transition matrices is constructed.

Finite coordinate domains and Gaussian bands introduce separate omissions.
With half-width `z`, `m` truncated internal coordinates, and `e` integrated
internal edges, their combined prior union bound is `2 (m + e) Φ(-z)`.
The corresponding absolute evidence-loss bound holds before quadrature error.
Dividing by numerical evidence gives the reported relative-tail proxy. It is
not a certified total-error bound, and a mass bound alone does not bound
errors in unbounded liability moments.

The wrapper resolves one domain, enlarges it, resolves the new domain, and
compares the results. Domain enlargement uses the log likelihood and an
inverse log-CDF, so underflowing observation probabilities still inform the
required range. A domain or band that initially removes all support triggers
expansion; those failed attempts remain in the evaluation table.

Success requires all of these gates:

| Quantity | Criterion |
| --- | --- |
| Log likelihood | Successive absolute change ≤ 10⁻⁶ |
| Every ancestral category probability | Successive absolute change ≤ 10⁻⁶ |
| Every liability mean and SD | Change / prior marginal SD ≤ 10⁻⁵ |
| Transition mass against exact Normal interval mass | Absolute error ≤ 10⁻⁶ |
| Marginal log normalization | Residual ≤ 10⁻¹⁰ |
| Combined evidence-scaled tail proxy | ≤ 10⁻⁶ |

The resolution gates must pass independently in two domains, and the domain
comparison must pass the likelihood, probability, and moment tolerances.
“Converged” describes these numerical checks, not MCMC convergence or a proof
of accuracy at every finer grid. Independent references provide additional
evidence beyond self-consistency.

## Work limits and diagnostics

`adaptive_prune_threshold(model, ...)` returns the last completed result (or
`None`), all attempted evaluations, `stable`, `status`, `reason`, elapsed time,
and the final domain comparison. Status is `converged`, `budget_exhausted`, or
`numerical_failure`. A retained result after exhaustion has `stable=False`.
Its diagnostics report grid sizes, evaluated versus dense kernel pairs,
tail contributions, transition checks, and estimated array work.

The defaults allow 120 seconds, a 1,024 MiB array-work reservation, 32,768
points per internal group, 16 evaluations, order up to 32 per panel, and domain
half-width up to 64 SDs. Point and array reservations are checked before grid
allocation. The array estimate includes retained results, messages, prefix
arrays, and temporary blocks; it excludes Python, model, and library overhead.
It is not an operating-system RSS cap. Time is checked cooperatively between
nodes and kernel blocks, and after an evaluation; individual operations can
overrun. These limitations are explicit in the private function's docstring.

The confirmation study used **300 seconds, 2,048 MiB, and 65,536 points** per
case, with the other limits unchanged. Raising budgets can increase cost
substantially. The method does not silently lower precision to finish a task.

## Independent accuracy and scaling results

The [confirmation report](results-threshold-adaptive-confirmation.json) retains
all cases, including failures, their numerical discrepancies, and resource
measurements. No case was regenerated or selected for a favorable outcome.

| Suite | Passed / attempted | Sum of task seconds | Largest process peak RSS (MiB) |
| --- | --- | --- | --- |
| Stored R references | 6 / 6 | 0.21 | 151.2 |
| Frozen difficult/control cases | 12 / 12 | 9.49 | 151.2 |
| Scaling, 64–1,024 tips | 19 / 20 | 901.21 | 996.2 |
| Fresh held-out cases, 32–512 tips | 12 / 12 | 105.67 | 226.5 |

The R comparisons use the same six independent `mvtnorm` Gaussian-rectangle
fixtures as the original engine, with matching cutpoints and root treatment.
The maximum absolute evidence discrepancy is **6.4 × 10⁻¹²** and the maximum
ancestral category discrepancy is **9.0 × 10⁻¹¹**. These pass the fixture
tolerances of 2 × 10⁻⁹ and 2 × 10⁻⁷, respectively. Agreement with R numerical
integration does not establish superiority over an R inference package.

An additional [independent audit](results-threshold-adaptive-audit.json) passes
**13/13 star-tree targets**, comparing log likelihood, liability mean and SD,
and root category probabilities. Its [reference implementation](threshold_adaptive_audit.py)
uses mode-scaled scalar integration over the full allowed root range, including
infinite tails. It shares no production pruning messages, model constructor,
simulator, or Normal-interval helper. Mode scaling makes tiny observation
probabilities tractable without mistaking an absolute integration tolerance
for relative accuracy. The largest log-likelihood discrepancy is 1.5 × 10⁻¹⁰,
scaled moment discrepancy 3.4 × 10⁻¹⁰, and category discrepancy 7.9 × 10⁻¹¹.

Focused tests additionally compare full ancestral density grids with independent
dense Gaussian conditioning, and banded calculations with explicit dense
Normal matrices and complete dense pruning on identical composite grids.
They cover positive short branches, rare observations requiring expansion,
missing/internal categories, zero edges, branch-unit changes, underflow, and
each budget. Saved-result scoring is tested to reject damaged diagnostics,
missing tasks, or mismatched identities and to avoid refitting.

| Tips | Balanced seconds | Asymmetric seconds | Fixed-root star seconds | Non-ultrametric seconds |
| --- | --- | --- | --- | --- |
| 64 | 0.79 | 2.47 | 0.03 | 0.90 |
| 128 | 1.86 | 4.94 | 0.04 | 2.19 |
| 256 | 5.72 | 16.30 | 0.07 | 7.50 |
| 512 | 82.43 | 177.64 | 0.38 | 131.22 |
| 1,024 | 149.20 | 300.06 (exhausted) | 0.22 | 17.24 |

All scaling cases through 512 tips pass. The 1,024-tip asymmetric tree reaches
its time limit during the second-domain refinement. Its last completed result
has a finite log likelihood and a small tail proxy, but lacks the required
second-domain resolution evidence, so it remains unresolved. It uses about
996 MiB peak RSS. This is a resource limitation, not evidence of an impossible
observation or an accurate final posterior.

The earlier fixed-grid scaling study passed 10/20 cases; adaptive refinement
passes 19/20 on those same inputs. The budgets, domains, and grids differ, so
the historical timings are not a controlled speed comparison. Fixed-root
stars need only analytic terminal probabilities and do not represent the cost
of general tree integration. Cost need not increase monotonically with tree
size: observations, edge lengths, and required domain widths also matter.

The held-out panel combines balanced, asymmetric, star, and non-ultrametric
trees; two to five states; fixed and integrated roots; missing/zero-edge,
rare-state, and absent-state cases; and branch-unit factors 0.01, 1, and 100.
Independent deterministic Gaussian innovations generate observations. This is
a numerical stress panel conditional on generating cutpoints, not a recovery,
coverage, or simulation-based calibration study of threshold estimation.

Timings include model preparation and reconstruction, excluding worker startup.
Two fresh worker processes run concurrently with single-threaded numerical
libraries. Task seconds are summed, not wall-clock completion time. Linux peak
RSS during evaluation includes imports and the model; it is distinct from the
array-work reservation. Measurements were made alongside other local tests
and are descriptive, not a controlled package benchmark.

## Integration checks

All **88 focused tests** pass on the final source. The research notebook
executes all nine code cells and has two visually reviewed figures, four tables,
no output errors, and no desktop page overflow. The isolated documentation build
and Ruff checks pass. Source provenance matches the saved study results.

The full suite finishes with **3,155 passed, six skipped, two expected warnings,
and one pre-existing network parser failure**. The failing test expects gamma
0.51 but can receive 0.49 when equally long hybrid labels retain an unordered
node-query order. A clean archive of HEAD reproduces the pytest failure.
Clean HEAD and the working tree also give identical outcomes across ten explicit
hash seeds (seven select 0.49, three select 0.51). No network code or test was
changed for this milestone. The [integration record](results-threshold-adaptive-integration.json)
retains that evidence rather than reporting a completely green full suite.
The full run uses final numerical source; the later focused-test and audit
additions are covered by the final 88-test run.

## Reproduce and inspect

The [runner](threshold_adaptive_study.py) caches individual tasks and records
input identities, controls, executable-source provenance, and environment.
Python docstrings, Markdown, and notebook edits do not invalidate cached fits.
Bulky caches are ignored under `cache-v1-threshold-adaptive`. The tracked reports
retain compact diagnostics. The independent audit records its own source hash.

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Evaluate every prespecified case, then score the saved results.
python -m validation.pcm_inference.threshold_adaptive_study \
  --suite all --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-threshold-adaptive/confirmation.json \
  --output validation/pcm_inference/results-threshold-adaptive-confirmation.json

# Re-score without constructing models or recomputing fits.
python -m validation.pcm_inference.threshold_adaptive_study \
  --stage score \
  --manifest validation/pcm_inference/cache-v1-threshold-adaptive/confirmation.json \
  --output validation/pcm_inference/results-threshold-adaptive-confirmation.json

# Independent scalar targets for every star in the saved manifest.
python -m validation.pcm_inference.threshold_adaptive_audit \
  --manifest validation/pcm_inference/cache-v1-threshold-adaptive/confirmation.json \
  --output validation/pcm_inference/results-threshold-adaptive-audit.json

python -m pytest tests/pcm/test_threshold_adaptive.py \
  tests/pcm/test_threshold_adaptive_study.py \
  tests/pcm/test_threshold_pruning.py tests/pcm/test_threshold_pruning_study.py -q

python -m nbconvert --to notebook --execute --inplace \
  validation/pcm_inference/threshold-pruning.ipynb
```

`--mode quick` supplies smaller work limits; suite selection allows individual
panels. Scoring independently checks saved numerical and reference gates,
including when an old success flag is present. Missing and exhausted tasks
stay in the denominator. All runs in this milestone were local.

## Next development decision

Before placing this calculation inside an estimated-threshold sampler, test
likelihood accuracy across changing cutpoints, including narrow category gaps
and rare observations. Adaptive grid changes must not introduce consequential
artifacts into posterior comparisons. The large asymmetric case also identifies
a remaining cost problem with broad prior domains and conservative tail bounds.
These questions should be resolved in a separate milestone before introducing
an outer gap sampler or a public pruning-based fitter.

## References

Hiscott, G., Fox, C., Parry, M., and Bryant, D. (2016). *Efficient recycled
algorithms for quantitative trait models on phylogenies*. Genome Biology and
Evolution. [doi:10.1093/gbe/evw064](https://doi.org/10.1093/gbe/evw064).
The paper motivates numerical tree pruning; its Simpson-rule convergence
result is not asserted for this composite Gauss–Legendre implementation.

The stored R fixtures and their generation procedure are documented in the
[original numerical report](README-threshold-pruning.md#independent-correctness-evidence).
