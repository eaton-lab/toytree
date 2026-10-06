# Refining domains when threshold proposals exhaust quadrature order

> Research archive: these engines now live outside the installed package in
> [`research/threshold`](research/threshold/README.md). This report retains the
> original outcomes and provenance. See the [current supported fitter](README-threshold.md).


This report preserves the domain-refinement milestone and its benchmark stops.
The subsequent [observation-bound milestone](README-threshold-observation-bounds.md)
adds inexpensive proposal screening and richer saved failure records. The
posterior research notebook now uses that latest study.

The private adaptive threshold integrator now tries a wider liability domain and
Gaussian transition band when its current domain reaches the quadrature-order
limit and its omitted-tail diagnostic still fails. The two proposals that stopped
the original balanced-tree sampler now resolve within their original per-integral
work limits. The sampler still stops on unresolved numerical calculations; this
change does not turn failures into rejected biological proposals.

The implementation remains private. The updated
[posterior research notebook](threshold-pruning-posterior.ipynb) illustrates the
observed tree, threshold fitting, ancestral averaging, and the numerical fallback.
The public fitter, Brownian model, root prior, and identifiability conventions
are unchanged.

## Why the old refinement could stall

The integration uses two finite approximations. Each node has a liability
**domain** measured in standard deviations of its prior marginal. Each edge has
a **transition band** measured in standard deviations of its Brownian increment.
The latter avoids explicitly calculating transitions whose unconditional Gaussian
probability is tiny. Both widths are controlled by `tail_sd`.

An unlikely observation configuration can depend on increments that are rare
under the unconditional model. A small omitted probability can then be large
relative to the probability of the observations. In the recorded failure, a
narrow band cuts through relevant parts of the integrand. Increasing the number
of points within that band does not reliably recover what the band excludes.

Previously, the controller required the current domain to resolve before it
could expand. If successive quadrature orders still disagreed at `max_order`,
it stopped even when the tail diagnostic showed that the domain/band also needed
expansion. The frozen proposals have log gaps 1.9745344512 and 1.7707474907 on the
same 16-tip balanced tree. Their original results and source provenance remain
in the [historical audit](results-pruning-posterior-stop-audit.json).

## The bounded fallback

Ordinary fits retain their existing refinement path: increase order until the
domain resolves, expand the domain, and independently resolve it again. At an
otherwise fatal order limit, a failing tail diagnostic now permits another
domain expansion. The current log evidence provides a suggested width through
an inverse Gaussian log-CDF, which remains usable when ordinary probabilities
underflow.

That likelihood is only a numerical width hint. It cannot establish accuracy
or become a resolved comparison domain. The fallback limits each increase to
doubling the width, or adding two standard deviations for a very small initial
domain, and respects `max_tail_sd`. It resets the order comparison on the new
domain. All attempts count against the existing evaluation, time, memory, and
grid-point budgets.

A successful result still requires:

- Agreement of successive orders within each of two independently resolved domains.
- Agreement of likelihood, ancestral category probabilities, and scaled liability
  moments between those domains.
- The existing tail, transition-mass, normalization, and evidence checks.

The attempt table now records `refinement`, `tail_ok`, and `domain_resolved`.
`expand_tail_after_order_limit` identifies a rescued order limit. A finite
likelihood alone never makes a result successful. Failure and prefix-retention
semantics of the private sampler remain intact.

## Why expansion waits for the order limit

An initial experiment expanded immediately whenever the preliminary tail proxy
failed. It resolved the stopped proposals and passed small correctness checks,
but it discarded narrow domains that would have resolved cheaply. That required
two expensive wide-domain calculations on ordinary large trees. A 512-tip
asymmetric case then exhausted the 300-second budget that it had previously met.

That policy was rejected. Its partial results remain in
[the initial experimental report](results-threshold-tail-refinement-initial.json),
with unrun or interrupted tasks left missing. Its source snapshot and manifests
remain in the ignored caches. The final `threshold-adaptive-composite-v3` policy
preserves the ordinary path and reserves domain rescue for a stalled order limit.
A dedicated 60-tip star regression checks this distinction against an independent
analytic likelihood.

## Validation results

The numerical regression suite passes **124 focused tests**, including nine
checks specific to this fallback. The confirmation studies use the original
prespecified data and seeds:

| Check | Outcome |
| --- | --- |
| Historically stopped proposals | Both resolve under the original 10-second per-integral limit; all eight refinement configurations pass the wider-domain comparison. |
| Fixed-threshold panel | 49/50 accepted: 6/6 stored R references, 12/12 frozen cases, 12/12 held-out cases, and 19/20 scaling cases. |
| Independent star audit | 13/13 likelihood, ancestral-moment, and category targets pass; maximum discrepancy below 3.4 × 10⁻¹⁰. |
| Moving cutpoints | 363/363 likelihoods and 352/352 adjacent likelihood ratios pass, including 78 pairs with changed final grids. |
| One- and two-gap posterior targets | 20/20 fits and 320/320 functional comparisons pass. |
| Tighter integration tolerances | All five paired comparisons pass; largest estimate change below 2 × 10⁻¹⁰. |

The final fixed-threshold likelihoods, acceptance decisions, refinement counts,
and final grids are identical to the preceding adaptive report. Its single unresolved case remains the 1,024-tip asymmetric tree, which
exhausts its 300-second budget. This refinement does not claim to solve that
scaling limit. The moving-cutpoint maximum log-likelihood error is 2.84 × 10⁻¹⁰;
the maximum adjacent log-ratio error is 2.07 × 10⁻¹⁰.

See the compact [fixed-threshold](results-threshold-tail-refinement-fixed.json),
[independent star](results-threshold-tail-refinement-star-audit.json),
[changing-cutpoint](results-threshold-tail-refinement-cutpoints.json),
[one-gap](results-threshold-tail-refinement-one.json), and
[two-gap](results-threshold-tail-refinement-multi.json) reports.

### Sampling cost under unchanged budgets

The repeated benchmark keeps four chains, 1,500 iterations including 300 warmup
iterations, the original datasets/seeds, and a 180-second cooperative limit per
pruning chain. Required integrals retain their 10-second limit and 256 MiB
array-work reservation. The [benchmark report](results-threshold-tail-refinement-benchmark.json)
retains every fit, including incomplete ones.

| Tree | Pruning | Gibbs | Blocked |
| --- | --- | --- | --- |
| Balanced | Incomplete, converged=False; 491.7 s | Complete, converged=True; 6.6 s | Complete, converged=True; 7.9 s |
| Asymmetric | Complete, converged=True; 536.0 s | Complete, converged=True; 4.9 s | Complete, converged=False; 12.4 s |

The balanced pruning chains progress beyond their original order-limit stops,
but none completes all 1,500 iterations. Their completed prefixes contain 501,
146, 238, and 483 iterations. Chain 1 reaches `max_tail_sd`; chain 2 reaches the
per-integral time limit; chains 0 and 3 reach their per-chain time allowance
(chain 0 stops inside an integral whose allowance is limited by remaining chain
time). The saved draws remain incomplete and combined summaries are withheld.
No failure is counted as a rejected proposal or an accuracy pass.

The asymmetric pruning fit completes in 536 seconds and passes the common
gap/cut diagnostics. All five completed benchmark fits pass those common
parameter checks. The blocked asymmetric fit retains its stricter native
failure flag because five sampled liabilities have R-hat above 1.01.
The refinement repairs the recorded order failures; it does not establish that
all later proposals resolve within the existing domain and runtime budgets.

Across the five independent reference cases, median minimum log-gap ESS per
second is 9.9 for pruning, 384.5 for Gibbs, and 320.0 for blocked sampling.
Pruning improves ancestral-probability precision per unit time over Gibbs in
1 of 16 nonconstant category comparisons. These are local wall-clock task
measurements with concurrent workers and single-threaded numerical libraries;
they establish no general speed advantage. The comparison uses inverse
`MCSE² × seconds`, with constant probabilities excluded from that ratio.

The asymmetric benchmark has every tip in the lowest category, so its positive
gaps are unidentified and retain their prior distribution. It is retained as
generated. Native convergence flags also have different scope: the existing
samplers check sampled liabilities, whereas pruning stores conditional moments
and has no joint liability draws to diagnose. Common gap/cut diagnostics are
reported separately. These limitations preclude treating either example as a
representative recovery or superiority claim.


The regression tests reproduce both historical failures before the fix. They
also check branch/liability unit scaling, independent rare-star likelihoods and
ancestral moments, explicit resource stops, and the requirement for two resolved
domains. The saved-proposal audit can evaluate the frozen proposals on current
source without replaying a chain or overwriting the historical record. Its
wider-domain comparison checks all ancestral categories and moments; that is a
numerical cross-check, separate from the independent statistical targets.

## Reproduction

All statistical fit tasks retain source, configuration, data, and seed provenance.
Documentation edits do not invalidate fits. The existing runners separate
evaluation from scoring; `--stage score` reads saved fits and reference targets.
The final reports have separate filenames from both the original prototype and
the rejected immediate-expansion experiment.

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Reevaluate the two stored failures on the current numerical source.
python -m validation.pcm_inference.audit_threshold_pruning_posterior \
  --saved-proposals validation/pcm_inference/results-pruning-posterior-stop-audit.json \
  --output validation/pcm_inference/results-threshold-tail-refinement-proposals.json

# Six R references, twelve frozen cases, twenty scaling cases, and twelve
# independently generated held-out fixed-threshold cases.
python -m validation.pcm_inference.threshold_adaptive_study \
  --suite all --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-threshold-adaptive/tail-refinement.json \
  --output validation/pcm_inference/results-threshold-tail-refinement-fixed.json

# Independently audit the star-tree likelihoods and ancestral reconstructions.
python -m validation.pcm_inference.threshold_adaptive_audit \
  --manifest validation/pcm_inference/cache-v1-threshold-adaptive/tail-refinement.json \
  --output validation/pcm_inference/results-threshold-tail-refinement-star-audit.json

# Repeat the posterior panels on the revised integrator. Run one, then multi,
# then benchmark, using corresponding output/manifest basenames.
python -m validation.pcm_inference.threshold_pruning_posterior_study \
  --suite one --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-pruning-posterior/tail-one.json \
  --output validation/pcm_inference/results-threshold-tail-refinement-one.json

# Check changing-cutpoint likelihoods and adjacent proposal ratios.
python -m validation.pcm_inference.threshold_cutpoint_study \
  --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-threshold-cutpoints/tail-refinement.json \
  --output validation/pcm_inference/results-threshold-tail-refinement-cutpoints.json

python -m pytest tests/pcm/test_threshold_tail_refinement.py \
  tests/pcm/test_threshold_adaptive.py tests/pcm/test_threshold_adaptive_study.py \
  tests/pcm/test_threshold_pruning.py tests/pcm/test_threshold_pruning_study.py \
  tests/pcm/test_threshold_cutpoint_study.py tests/pcm/test_threshold_pruning_sampler.py \
  tests/pcm/test_threshold_pruning_posterior_study.py -q
```

The fit/score separation reproduces all five final study reports byte-for-byte
from saved caches. Both research notebooks execute successfully, and Ruff and
the isolated Zensical build pass. The [integration record](results-threshold-tail-refinement-integration.json)
records tests, source provenance, notebook/browser review, and benchmark stops.
The full repository suite was not repeated for this private numerical change;
its preceding run and unrelated network-parser failure remain in the
[earlier integration record](results-threshold-adaptive-integration.json).

No remote execution was needed. Existing branch, commit, and return-sync
instructions in the module validation roadmap still apply before a substantial
remote run. The [original prototype report](README-threshold-pruning-posterior.md)
records the posterior target, root treatment, independent references, and
limitations of ancestral summaries based on conditional moments.

## References

The [fixed-threshold integration report](README-threshold-pruning.md) explains
the numerical tree-pruning origin and its independent reference calculations.
The [posterior report](README-threshold-pruning-posterior.md#references) cites the
Metropolis method and chain diagnostics. The domain-rescue policy here is an
implementation refinement, validated by the comparisons above.
