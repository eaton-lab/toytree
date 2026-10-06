# Private optional Pyro NUTS prototype

This milestone introduces a reusable optional Bayesian execution layer and a
threshold-model adapter. It remains private: the public threshold fitter still
uses its existing sampler options, and ordinary ToyTree installations require
neither Pyro nor PyTorch. The
[executed development notebook](pyro-nuts-prototype.ipynb) demonstrates threshold
inference, ancestral probabilities, and a separate Gaussian regression through
the same runner.

## Responsibilities and reuse

`toytree/pcm/src/_bayesian_nuts.py` contains three private interfaces:

```python
NUTSTarget(potential_fn, initialize, shapes, metadata={})

sample_nuts(
    target, *, num_chains=4, num_samples=1000, warmup_steps=500,
    seed=None, target_accept_prob=0.9, max_tree_depth=8,
    full_mass=False, max_seconds=None, max_draw_memory_mb=256.0,
)

NUTSResult  # named draws, execution records, diagnostics and provenance
```

A model adapter supplies a differentiable scalar **negative log density in
unconstrained coordinates**, including all Jacobians, and an initializer using
an independent NumPy Generator. Named parameter blocks can be scalar or arrays.
The runner does not assume a tree, a likelihood family, or a threshold model.
It handles independent chains, RNG isolation, warmup, retained draws, time/draw
memory limits, and diagnostics. Scientific summaries remain the adapter's
responsibility. The Gaussian regression demonstration checks this separation
against an analytic posterior with correlated observation errors.

The existing rank-normalized diagnostics have moved, unchanged, into
`toytree/pcm/src/_mcmc_diagnostics.py`. The old threshold module re-exports the
same functions. The existing scalar, batched, and R-fixture tests check that
this extraction does not alter their conventions.

The optional backend uses Pyro's NUTS kernel directly to retain partial draws
and stop at a cooperative deadline. It preserves the caller's global CPU torch
RNG and uses separate NumPy initializers. Parallel fit tasks use isolated
processes. Concurrent threads sharing torch's global CPU RNG are unsupported.
A small instrumentation hook records the greatest explored NUTS tree depth;
its use of Pyro's private `_build_tree` method is covered by execution tests,
and the tested dependency versions are recorded with every fit.

## The threshold adapter

The archived [`research/threshold/_threshold_pyro.py`](research/threshold/_threshold_pyro.py) supplies
`ThresholdNUTSAdapter(model)` and `sample_threshold_nuts(model, **controls)`.
The model is the existing validated BM `ThresholdTreeModel`; OU inputs are
explicitly rejected before optional imports. Alignment, declared
category order, missing observations, proper priors, fixed diffusion one and
first threshold zero retain their established meaning.

Terminal liabilities are integrated analytically conditional on their parents.
An observed category contributes a Normal interval probability; a missing
terminal contributes one. Remaining internal liabilities and threshold gaps
are sampled jointly. The Gaussian tree density uses positive edges directly,
with linear storage and arithmetic per density evaluation; NUTS trajectory cost
also depends on the number of gradient evaluations. No dense tip covariance or
adaptive whole-tree quadrature is required by this adapter.

Observed internal liabilities are mapped into their allowed intervals with
softplus or logistic transformations and exact Jacobians. If an observed fixed
root constrains moving cutpoints, stick breaking constrains gaps below that
root and a positive excess constrains the crossing gap. The Normal priors are
on **log gaps**, so the gap-transform Jacobian is computed in those coordinates.
Zero branches are contracted exactly. Groups containing original internal nodes
remain sampled for reconstruction even when contraction leaves them terminal.

Normal interval probabilities use reflected log CDF subtraction. Very narrow
intervals use an eight-point fixed Gaussian quadrature of the density over the
original interval width; independent integration and gradient checks cover the
switch, tiny widths and extreme tails. This finite-precision implementation is
not a symbolic or certified integration engine.

Ancestral probabilities average sampled category indicators. Liability summaries
and these probabilities include threshold uncertainty. They differ from the
conditional-probability estimator available to Gibbs, so the study reports the
actual Monte Carlo errors of each estimator. Fixed quantities are identified
separately from chains that fail to move.

## Execution, validation and evidence

A completed run is distinct from a converged run. The prototype requires
rank-normalized R-hat <= 1.01, bulk/tail ESS >= 400, and zero recorded NUTS
divergences. The threshold adapter additionally checks derived cutpoints and
internal liabilities. These checks do not establish biological model adequacy.
An incomplete chain retains finite prefixes and NaN suffixes; combined summaries
are withheld, and its seed, stage, coordinates, time and error remain available.

Tests include independent dense Gaussian densities, finite-difference Jacobians,
automatic-gradient comparisons, analytically truncated log-gap posteriors,
liability-unit changes, and an analytic Gaussian regression posterior. Contracts
include binary/fixed thresholds, missing/internal observations, zero branches,
fixed-root constraints, reordered labels, optional-import isolation, deterministic
replay, scalar parameter blocks, failure retention and score-only caching.

The [reference report](results-pyro-nuts-reference.json) reuses all five frozen
one-gap/two-gap cases from the preceding pruning study. Each estimator receives
four chains, 600 warmup iterations and 2,400 retained draws per chain. Independent
integration supplies posterior moments, ancestral probabilities, marginal CDFs
at reference quantiles, cross moments and a joint median CDF. Each function uses
its own Monte Carlo standard error; the discrepancy gate is 6 MCSE + 2e-7.

The [benchmark report](results-pyro-nuts-benchmark.json) retains both original
16-tip trees, with four chains, 300 warmup and 1,200 retained iterations. NUTS
has a 180-second cooperative limit per chain. All failures remain in the planned
denominator. The asymmetric data have only lowest-category tips: their positive
gaps remain prior-distributed, so this case does not demonstrate gap recovery.
Native convergence flags differ in scope because Gibbs also samples terminal
liabilities. Common gap diagnostics are recomputed from saved draws. This cost/mixing panel
has no independently integrated full-posterior target; its zero reference-check
counts mean that such comparisons were not run, rather than failed comparisons.

## Measured outcomes and decision

All **15 reference fits** completed and passed their native/common convergence
checks: five each for NUTS, Gibbs and blocked sampling. All **240 posterior
function checks passed**, including **80/80 for NUTS**. The largest NUTS reference
discrepancy was 3.32 Monte Carlo standard errors. No NUTS reference fit had a
divergence or explored the configured depth limit of eight.

Median log-gap effective samples per second across reference cases were **41.5
for NUTS, 354.9 for Gibbs and 376.7 for blocked sampling**. These local CPU
measurements include setup and warmup; they establish no speed advantage for
this initial NUTS parameterization.

| 16-tip tree | Sampler | Complete | Converged | Seconds | Log-gap ESS / second |
| --- | --- | --- | --- | --- | --- |
| Balanced | NUTS | Yes | Yes | 228.7 | 16.45 |
| Balanced | Gibbs | Yes | Yes | 13.9 | 56.26 |
| Balanced | Blocked | Yes | Yes | 10.0 | 134.16 |
| Asymmetric | NUTS | Yes | No | 455.7 | 3.65 |
| Asymmetric | Gibbs | Yes | Yes | 5.5 | 842.07 |
| Asymmetric | Blocked | Yes | No | 12.7 | 381.53 |

All eight NUTS benchmark chains completed under the original 180-second
per-chain allowance. They had **zero divergences**, but the asymmetric fit
flagged all fifteen sampled internal liabilities with R-hat between about
1.011 and 1.014. Its gap diagnostics passed, illustrating why checking only
evolutionary parameters can miss ancestral mixing problems. Seventeen of its
4,800 retained transitions explored depth eight. This evidence is preserved;
we did not replace the dataset, relax the mixing gate, or rerun it until passing.
The asymmetric blocked fit also failed its native liability diagnostics.

Peak process RSS was approximately **323–325 MiB for NUTS** and **148 MiB for
the existing samplers**, including package imports. These small examples do not
measure asymptotic memory scaling. The shared density avoids a dense tip
covariance, but torch overhead and adapter draw arrays still consume memory.

**Keep the runner and adapter private, and retain Gibbs as the default.** The
reusable infrastructure and independent posterior checks are successful. This
initial centered, marginal-scale liability parameterization does not justify
public promotion on efficiency or mixing grounds. A subsequent experiment can
compare tree-increment/noncentered coordinates, vectorized tensor operations
and mass-matrix choices against these preserved results. A new inference family
can reuse the runner without inheriting the threshold model's coordinates.

The final focused panel passes **79/79 tests**. The full repository run in the
original environment passes **3,233 tests**, skips 13 (including optional-backend
checks run separately), and reproduces only the existing network-parser failure
in `test_single_admixture_edge`. There are **no new full-suite failures**. The
notebook has 14 executed code cells, six figures and five tables, with no output
errors. The isolated documentation build and lint checks pass.

The [integration record](results-pyro-nuts-integration.json) records tests,
notebook execution and visual review, source identities, and the documentation
build. Reference and benchmark reports both reproduce byte-for-byte in the
original environment **without Pyro or PyTorch installed**, using saved fits
and independent references only. The fitting environment used Pyro **1.9.1**
and CPU PyTorch **2.14.1+cpu**, installed in an isolated temporary environment.

## Reproduction

Use an isolated environment based on the existing ToyTree development environment.
A CPU PyTorch installation avoids installing a CUDA runtime for this experiment:

```bash
python -m venv --system-site-packages /tmp/toytree-pyro-prototype-env
/tmp/toytree-pyro-prototype-env/bin/python -m pip install \
  torch --index-url https://download.pytorch.org/whl/cpu
/tmp/toytree-pyro-prototype-env/bin/python -m pip install pyro-ppl
source /tmp/toytree-pyro-prototype-env/bin/activate

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

python -m validation.pcm_inference.pyro_nuts_study \
  --suite reference --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-pyro-nuts/reference.json \
  --output validation/pcm_inference/results-pyro-nuts-reference.json

# Repeat with --suite benchmark and benchmark output/manifest names.
# Recompute all summary diagnostics using saved fits, without Pyro or refitting:
python -m validation.pcm_inference.pyro_nuts_study --stage score \
  --manifest validation/pcm_inference/cache-v1-pyro-nuts/reference.json \
  --output validation/pcm_inference/results-pyro-nuts-reference.json

python -m pytest -m "" tests/pcm/test_bayesian_nuts.py \
  tests/pcm/test_threshold_pyro.py tests/pcm/test_pyro_nuts_study.py \
  tests/pcm/test_threshold_diagnostics.py \
  tests/pcm/test_threshold_batch_diagnostics.py -q
```

`--mode quick` uses shorter chains for development and is not substituted for
confirmation results. Numerical source/configuration/dependency identities key
individual caches. Prose and notebook changes do not invalidate them. Score-only
reuses saved arrays and references; bulky fit caches remain untracked. Compact
reports and the executed notebook are retained. No remote execution is required
or performed by this milestone.

## Boundaries of this prototype

The implementation supports CPU float64 and sequential chains within each fit.
It does not yet offer checkpoint/resume, GPU execution, compiled targets,
a public `backend` argument or a public Bayesian regression method. The
`max_draw_memory_mb` limit covers retained unconstrained arrays; autodiff,
runtime overhead, mass matrices and adapter output arrays are additional.
Process peak RSS is measured separately and includes dependency imports.

A future adapter can reuse the runner, but its density, parameter transformations,
priors and scientific uncertainty still require independent validation. This
study assesses finite posterior targets and small CPU benchmarks, without a new
claim of population-level calibration or R sampler speed superiority.

## References

- Hoffman, M. D. and Gelman, A. (2014). [The No-U-Turn Sampler](https://www.jmlr.org/papers/v15/hoffman14a.html). *JMLR*, 15, 1593–1623.
- [Pyro MCMC documentation](https://docs.pyro.ai/en/stable/mcmc.html). NUTS controls, potential functions and native diagnostics.
- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759.
- Vehtari, A. et al. (2021). [Rank-normalization, folding, and localization](https://doi.org/10.1214/20-BA1221). *Bayesian Analysis*, 16, 667–718.
