# Threshold research archive

These engines are retained for reproducibility and independent numerical work.
They are outside the installed `toytree` package and are not public fitting
options. Start with the [supported implementation](../../README-threshold.md)
for ordinary use.

## What moved, and why

| Module or experiment | Status and evidence |
| --- | --- |
| `_threshold_collapsed.py` | Retired terminal-collapsed slice sampler. Correctness checks passed; coordinate efficiency was 0.1592 times Gibbs and mixing passed on 3/12 versus 5/12 comparison datasets. [Report](../../results-threshold-collapsed-development.json). |
| Extra subtree schedules in `_threshold_sampler.py` / `_threshold_execution.py` | Retired private schedules. Confirmation coordinate efficiency ratio 0.9169; no persuasive general improvement. [Report](../../results-threshold-subtrees-confirmation.json). |
| Individual scale/shift ablations in the same files | Historical controls used to select the supported two-move blocked preset. The public sampler always uses that preset. [Selection](../../threshold-move-selection.json). |
| `_threshold_pruning.py` and `_threshold_adaptive.py` | Retained deterministic reference/research integration. The adaptive 50-case confirmation passed 49 cases; a 1,024-tip asymmetric resource limit remains unresolved. [Report](../../README-threshold-adaptive.md). |
| `_threshold_pruning_sampler.py` and `_threshold_pruning_bounds.py` | Retired as production candidates. Correctness and proposal-screening gains did not make complete fitting competitive within benchmark budgets. [Report](../../README-threshold-observation-bounds.md). |

The reusable optional Pyro runner remains at
`toytree/pcm/src/_bayesian_nuts.py`. Its BM-only threshold adapter now lives here
at [`_threshold_pyro.py`](_threshold_pyro.py), outside the installed package.
It rejects OU models before loading either optional dependency; an OU adapter
requires its own density and posterior validation.
[`pyro-adapter-snapshot.json`](pyro-adapter-snapshot.json) records the relocation
and its one input-validation change.
It is not imported by public threshold fitting and adds no required dependency.
Its [first comparison](../../README-pyro-nuts.md) did not justify promoting the
threshold backend. Keeping reusable infrastructure does not commit us to its
current threshold parameterization.

## Archive boundaries

`_threshold_sampler.py` and `_threshold_execution.py` snapshot the pre-cleanup
research kernels and checkpoint dispatcher. `fit.py` copies the former private
fit entry point; it uses shared public result/summary helpers, without registering
or replacing any `tree.pcm` method. The model and generic diagnostics remain
shared. Thus this is a reproducible research implementation with explicit source
provenance, not a standalone frozen Python environment.

[snapshot.json](snapshot.json) records checksums before relocation. Import paths
were updated; transition calculations, RNG order and historical algorithm versions
were retained. Tests compare supported draws and checkpoint continuation across
the old and new dispatchers. Research schedule replay and target tests remain in
`tests/pcm`, with the `threshold_research` marker. They are opt-in; the ordinary
release suite retains public sampler targets, shared reference calculations,
checkpoint compatibility, and import-isolation checks.

The public dispatcher rejects retired private controls and incompatible research
checkpoint provenance before writing a new generation. The archived dispatcher
can continue those experimental checkpoints under the originally recorded
numerical environment. Neither dispatcher rewrites old manifests to pretend an
experiment used the current implementation.

## Reproducing or extending an experiment

Run from a source checkout with the normal test dependencies. Existing top-level
study commands are retained; their numerical imports now point to this directory:

```bash
# Run the retained research regression tests explicitly.
python -m pytest -q -m threshold_research tests/pcm/test_threshold_move_schedules.py \
  tests/pcm/test_threshold_subtree_updates.py tests/pcm/test_threshold_collapsed.py

# Score original saved fits without refitting; use the original cache location.
python -m validation.pcm_inference.threshold_collapsed_study --stage score \
  --output /tmp/threshold-collapsed-rescore.json
python -m validation.pcm_inference.threshold_pruning_posterior_study --help
```

Run `python -m pytest -m ""` to include both release and research tests, or
`python -m pytest -m threshold_research` for the archived experiments alone.
Explicit test paths still require the marker override. See the
[test guide](../../../../tests/README.md). Deterministic reference engines remain
available; their retirement as fitters does not retire their numerical evidence.

For a new numerical experiment, use a separate cache and output path rather than
overwriting published results. New task identities include executable research
sources as well as production code; comments, docstrings and documentation do
not invalidate fits. Score-only replay retains historical fit provenance and
records the current scorer separately. Bulky draws remain in ignored caches.

The [development history](../../ARCHIVE-threshold-development.md) and
[earlier notebook notes](../../ARCHIVE-threshold-notebook-notes.md) preserve
method decisions and unsuccessful outcomes. All independent fixtures and compact
reports remain in `validation/pcm_inference/`.
