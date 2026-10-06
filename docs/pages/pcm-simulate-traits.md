<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate traits for comparative inference

Trait simulation in phylogenetic comparative methods (PCM) is an explicit *data-generating model* for evolutionary hypotheses, building on the comparative framework of [Felsenstein (1985) and Pagel (1999)](#references). It is used to specify how change accumulates on a tree, generate observations with known parameters, and ask what those observations look like or how well an analysis recovers their origin. This simulation-to-inference loop is useful for method validation, power analysis, and conceptual understanding.

The method pages linked below each pair a data generation method with its associated model inference method. The simulation pages include examples, visualizations, and descriptions of parameter effects.

## Choose the data-generating model

A continuous trait, such as log body size, can take any real value. A discrete trait, such as habitat class, occupies one of a finite set of states. A regression simulator generates a response **conditional on supplied predictors**: continuous measurements with PGLS, or binary observations, counts, positive measurements, and proportions with PGLM.

| Simulator | What you specify | What you can analyze next |
| --- | --- | --- |
| [`simulate_continuous_trait`](pcm-simulate-continuous.md) | BM diffusion, OU attraction, or an EB rate trend | [Continuous fitting](pcm-fit-continuous.md), [signal](phylogenetic_signal.md), [PIC](pcm-pic.md), [ancestral states](pcm-ancestral-state-reconstruction.md) |
| [`simulate_discrete_trait`](pcm-simulate-discrete.md) | ER, SYM, or ARD transition rates and a root prior | [CTMC fitting](pcm-fit-discrete.md), [ancestral states](pcm-ancestral-state-reconstruction.md), [stochastic mapping](pcm-stochastic-mapping.md) |
| [`simulate_discrete_hidden_trait`](pcm-simulate-discrete-hidden.md) | Observed-character rates within hidden regimes and rates of regime switching | [Hidden-rate fitting and reconstruction](pcm-fit-discrete-hidden.md) |
| [`simulate_discrete_correlated_trait`](pcm-simulate-discrete-correlated.md) | Paired binary characters with independent or conditional transition rates | [Correlated-character fitting and reconstruction](pcm-fit-discrete-correlated.md) |
| [`simulate_discrete_threshold_trait`](pcm-simulate-discrete-threshold.md) | BM or OU liability, ordered cuts, root liability and optional optima regimes | [Threshold posterior fitting and reconstruction](pcm-fit-discrete-threshold.md) |
| [`simulate_multivariate_continuous_trait`](pcm-simulate-multivariate.md) | Diffusion covariance among traits, optionally with OU or EB parameters | [Joint BM/OU fitting and reconstruction](pcm-fit-multivariate-continuous.md), [covariance concepts](pcm-covariance.md), and carefully specified [PGLS](pgls.md) questions |
| [`simulate_pgls_trait`](pcm-simulate-pgls.md) | A formula, coefficients, and Gaussian residual covariance | [PGLS fitting](pgls.md) |
| [`simulate_pglm_trait`](pcm-simulate-pglm.md) | A formula, coefficients, latent covariance, and a response family/link | [PGLM fitting and its current limitations](pcm-pglm.md) |

## Shared conventions

Branches must be finite and nonnegative. Their units determine the units of evolutionary rates; a zero branch represents no elapsed change. The regression simulators use a working tree normalized to root height one, so their residual variance parameters use that normalized scale. Each method page explains its own parameters and root assumptions.

Single continuous and homogeneous discrete simulations return node-indexed Series. Multivariate simulation returns a node-indexed DataFrame, and hidden-rate simulation returns observed and hidden columns so its latent truth can be kept separate from fitter input. Threshold simulation likewise returns category and continuous-liability columns; paired-character simulation returns both observed components. `tips_only=True` restricts these results to tips, leaving internal values missing when only tips are stored.

## Reproducibility and replicates

Each call produces one realization. `seed` accepts an integer, a NumPy `SeedSequence`, a `Generator`, or `None`. Repeating an integer seed restarts the stream; reusing a Generator consumes its stream and produces successive realizations. For independent replicates, use child streams from `np.random.SeedSequence(...).spawn(...)`. The method pages explain the effects of their parameters; the linked analysis pages demonstrate how simulated observations can be fitted.

A single dataset helps explain a model, but repeated simulations are needed to assess bias, interval coverage, or power. [Stochastic mapping](pcm-stochastic-mapping.md) answers a different question: it samples branch histories conditional on observed states and fitted rates.

## Validation and comparisons

Simulation methods in `pcm` are validated analytically, as described in the [simulation validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation), which contains independent analytic and distributional checks and a stored replicated study.


Inference methods in `pcm` are validated both analytically and by comparison to analogous methods implemented in ``R``, as described in the [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference). Each method page summarizes the evidence and limitations relevant to its examples.


## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative models and independent contrasts.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.
