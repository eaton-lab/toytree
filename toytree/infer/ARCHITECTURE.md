# Inference architecture

`toytree.infer` is the public interface. Its explicit exports are the API;
`src` packages are private implementation details and may move without aliases.
Public workflows compose the same components that are available individually.

## Ownership and dependencies

| Package | Owns |
| --- | --- |
| `models` | Nucleotide substitution models and site-rate mixtures |
| `distance` | Sequence distances, NJ/BIONJ/UPGMA, distance fitting and diagnostics |
| `likelihood` | Scoring, branch/model fitting, profiles, comparisons and numerical kernels |
| `search` | Stable-ID topology state, proposals, search strategies, accelerators and continuation |
| `workflows` | Inference, bootstrap orchestration, model specification and JSON export |
| `trees` | Consensus, FBP/TBE support, MRP encoding and binary Sankoff search |
| `_shared` | Prepared observations, edge groups, verification and scoped backend configuration |
| `experimental` | Alien-tree research retained for separate review |

Models and shared observation/configuration utilities support the numerical
components. Search composes likelihood fitting; workflows compose search,
distance and tree summaries. Pairwise ML distances use likelihood kernels, and
likelihood fitting can use distance-derived initial lengths. Keep these imports
at the specific module level rather than importing the public facade inside
implementation modules. Package initializers do not eagerly import accelerators.
Compiled helpers live beside their owning subsystem.

`src/dlc_reconcile.py` remains in place because rooting uses it. Trait-parsimony
scoring belongs to `pcm`; MRP's binary Sankoff machinery belongs to the `trees`
subsystem.
Neither is a general sequence-parsimony inference workflow.

## Model and cache ownership

High-level model resolution returns a private named `ResolvedModel`: owned
starting model, mixture, selected parameter groups, shape-fitting flag and
reportable settings. High-level inference estimates supported parameters unless
fixed explicitly. Low-level fitters retain explicit `fit_parameters` and
`fit_alpha` controls. Returned report dictionaries remain the external contract.
Never mutate a caller's model or reuse an all-site fitted model as a replicate's
fixed starting point.

`PreparedAlignment` reuses encoded observations and caches policy-specific masks
and compressed patterns. These caches are mutable per-instance bookkeeping;
resampling creates new observation/pattern caches and shares reusable templates.
Reordered cached pruning arrays are read-only. Likelihood work buffers,
transitions, branch lengths, topology state and optimizer state belong to a fit
or search. Do not share those mutable buffers between concurrent jobs.

## Execution, support and future extensions

Bootstrap aggregators own seeded column draws, draw order, warnings and failure
records. Module-level single-replicate functions execute supplied draws without
owning the random generator. This separation provides a future worker boundary;
there is no worker pool or public parallelization option yet. A parallel caller
must preserve draw order and per-replicate model initialization, and provide
worker-local caches/configuration.

Distance and likelihood acceptance policies remain separate: a distance failure
is different from a numerically valid but incomplete likelihood search. Shared
helpers validate counts, construct consensus and annotate splits. Consensus
selection always uses exact split frequencies; TBE changes the support measure.
Combined support computes both measures in one traversal, registers `fbp` and
`tbe` as edge features, and keeps FBP in `support` through rerooting.

`SearchConfig` scopes backend choices with a context variable and restores the
previous configuration on exit. Optional Numba kernels are loaded lazily;
NumPy/reference implementations and checked fallbacks remain acceptance paths.
Fast search retains numerical verification and reports completion separately
from global optimality. Stable topology IDs and resumable state belong to search,
not bootstrap aggregation. Future strategies should reuse these boundaries
without weakening verification or changing numerical accumulation order.

## Validation and private import migration

The API inventory is `validation/inference_release/public_api.json`. Tests cover
public imports and individual components. External reference fixtures, reference
algorithms, derivative checks and optimizer checks remain acceptance evidence.
Historical benchmark sources are frozen; the validation-only import adapter in
`validation/inference_cleanup/import_snapshot.py` translates their old private
imports at load time without modifying archived algorithms or adding production
aliases. See that directory's migration map and cleanup record before committing.
