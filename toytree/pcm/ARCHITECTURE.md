# PCM development architecture

Use `toytree.pcm` and `tree.pcm` in applications. `pcm/_registry.py` is the
single public export inventory. It contains names and module paths only, so
ordinary imports do not import optional Bayesian dependencies. Implementation
packages beneath `pcm/src` are private; their paths may change.

| Package | Ownership |
| --- | --- |
| `continuous` | Scalar, regime and multivariate Gaussian fitting, conditioning, independent contrasts |
| `discrete` | Ordinary, hidden and correlated CTMC models, state labels, pruning and reconstruction |
| `threshold` | BM/OU liability models, transitions, probabilities, chain execution and durable storage |
| `regression` | PGLS/PGLM, dense reference, multivariate, hierarchical, Bayesian and nonlinear regression |
| `simulation` | Trait and sequence simulators, regression simulation orchestration |
| `signal` | Blomberg K and Pagel lambda |
| `diversification` | Equal splits, tip diversification and relative evolutionary divergence |
| `parsimony` | Trait scoring, CI/RI and reusable Sankoff calculations |
| `_shared` | Identity alignment, scalar/tree validation, random streams, covariance utilities, diagnostics, model comparison and optional NUTS execution |
| `experimental` | Unvalidated community and birth–death research, excluded from the public registry |

## Dependencies and numerical responsibilities

CTMC model construction and stationary probabilities belong to `discrete`; both
fitters and simulators consume them. Shared validation and random-stream helpers
do not depend on simulators or model
fitters. Models consume those helpers while retaining their own observation
contracts: missing CTMC states are marginalized, complete Gaussian traits must
be finite, and regression designs apply Patsy's row selection after identity
alignment. These differences are deliberate. Root conditioning, branch-time
normalization and parameter units remain explicit in each model.

Regression simulation may use continuous simulation and lambda transformations.
Sequence simulation uses the inference model library. Inference MRP uses PCM's
private Sankoff scorer; trait parsimony remains in PCM. No generic inference
framework or new worker API is introduced here.

Dense covariance and pruning implementations are independent numerical paths.
Keep both, including `pgls_matrix`, and test their agreement. Do not hide singular
covariances with extra jitter or change optimizer tolerances as part of cleanup.
The existing PGLS `epsilon` approximation is an explicit model-specific control.

## Data and execution ownership

Prepared alignments, designs, tree geometry and observation factors describe
inputs for a fit. Caller-owned tables and model inputs must not become mutable
sampler state. Result display tables are also distinct from the retained data
used by continuation, conditioning and bootstrap calculations. Sampler buffers,
chain counters and random generator states belong to each execution.

Keep RNG consumption and chain identity independent of scheduling. The threshold
runner owns module-level workers, bounded storage, cancellation, writer locks,
atomic manifests and checkpoints. Numerical kernels own transitions, not process
creation. These boundaries support further parallel work without introducing
public parallel controls for other families yet.

## Optional backends and extension points

The shared NUTS runner imports Pyro/PyTorch only when requested by a Bayesian
method. Preserve CPU dtype, RNG restoration, failure records and convergence
diagnostics. Model adapters own coordinates, transforms and densities; the runner
owns execution. A new model needs independent density/derivative/reference tests,
not just a successful call through the adapter.

Add future trait models to their owning package and public names to the central
registry. Extend the existing Sankoff machinery for discrete parsimony where its
contracts apply. Keep experimental algorithms outside public exports until their
scientific assumptions and acceptance evidence are documented.

## Persistence and migration

Threshold checkpoints are versioned numeric arrays and manifests, not pickled
module paths. Their version and provenance checks are retained. Nonlinear
regression checkpoints are trusted local pickles. The supported loader remaps
only the captured former `AssayData` class path and accepts a tested source
fingerprint transition only in the matching environment. Unknown fingerprints
remain errors. Existing checkpoint manifests are not silently rewritten, and
arbitrary pickles of internal result classes are not a compatibility contract.

See `validation/pcm_cleanup/README.md` for relocation, intentional scientific
corrections, continuation evidence and the proposed commit boundaries.
