# Inference cleanup and commit preparation

This record covers the October 13, 2026 cleanup relative to the uncommitted
workspace snapshot, not relative to Git HEAD. No files were staged or committed.
The workspace already contained 689 changed/untracked entries, including work
outside inference. Do not stage the whole workspace to commit this cleanup.

## Recovery and review manifests

The recoverable snapshot is
`/tmp/toytree-infer-cleanup/pre-cleanup.tar.gz` (7,203 git-visible files,
including untracked sources). The same directory retains the original status,
tracked and index patches, full numerical summaries and test logs. Its archive
hash is in [results.json](results.json). Keep this archive until the commits are
reviewed; it is local temporary storage, not a substitute for a durable backup.

[file-manifest.json](file-manifest.json) lists only files changed by this cleanup
relative to that snapshot. [module-map.json](module-map.json) maps each relocated
private module. The map is also used by the validation-only snapshot loader.
Historical logs and 127 frozen validation source files retain their original
bytes. Active callers were updated; no forwarding modules were added.

## Removal inventory

| Former `toytree/infer/src` module | Disposition |
| --- | --- |
| `maximum_likelihood.py` | Removed unused symbolic likelihood prototype; retained the working likelihood implementation and numerical references |
| `otol_backup.py` | Removed OpenTree backup; current OpenTree implementation remains in `toytree.otol` |
| `maxcut.py`, `qrt_steel_1999.py` | Removed old MaxCut/quartet experiments |
| `mul_trees.py` | Removed obsolete reconciliation prototype; active `dlc_reconcile.py` stays in place for rooting |
| `clade_probabilities.py` | Removed standalone clade-probability experiment |
| `parse_tree_from_table.py` | Removed unused table parser |
| `distance.py` | Removed superseded distance wrappers; tests now check supported JC69/K80 calculations directly |
| `supertrees.py` | Removed superseded shim; consensus and MRP implementations remain |
| `parsimony.py` | Removed the approved deprecated inference CI/RI wrapper; substantive tests now exercise PCM |

Imports and symbols were checked in source, tests, notebooks and active validation
runners. The unpublished `consensus2.ipynb` MaxCut experiment is now a retirement
note pointing to consensus/MRP. Its original content remains in the snapshot.
The alien-tree implementation and unpublished notebook are retained for separate
review, with only the notebook's private import updated. Its skipped placeholder
test is **not** evidence of validated inference.

## Migration and implementation notes

`toytree.infer` remains the public entry point. All 25 retained public function
and constructor signatures match the snapshot. The sole removed public entry
point is `infer.consistency_and_retention_indices`; use the PCM function or
bound `tree.pcm` method. Private flat imports must migrate using the module map.
Subsystem ownership and extension boundaries are described in
[ARCHITECTURE.md](../../toytree/infer/ARCHITECTURE.md).

Model resolution now has named fields and reuses resolved settings for metadata.
Shared bootstrap helpers cover count validation, RNG construction, consensus
and support. Replicate execution is module-level; aggregators retain draw order,
warnings and distinct distance/likelihood acceptance policies. No worker pool
or public parallelization controls were introduced. Combined FBP/TBE shares
split extraction and target copying; `fbp` and `tbe` are registered edge features
and `support` remains FBP through rooting/unrooting.

NumPy reference paths, optional compiled fallbacks, stable topology IDs,
prepared-observation caches, scoped configuration, continuation state, MRP binary
Sankoff search and PCM trait scorers remain. Numerical kernels, accumulation
order, optimizer behavior, tolerances and verification requirements were not
changed. Public inference/bootstrap docstrings now document parameters and
returns consistently, including model estimation, support, failures, completion
and JSON export.

An AST comparison confirms that 61 of the 66 relocated modules differ only in
imports or docstrings. Logic changes are confined to the three workflow modules,
model resolution and split support.

Required changes outside inference include the sequence simulator's private
model imports, PCM parsimony tests, active validation/test imports, the API
inventory and the obsolete PCM tutorial deprecation note. Drawing code and
unrelated PCM/tutorial work are outside this manifest.

## Differential and installation checks

Representative public distance, likelihood, seeded bootstrap, MRP and consensus
results match the saved checkout exactly, including serialized trees, model
estimates, distances, MRP scores and support summaries. The initial pair and
all six repeat runs produced the same scientific-result hash. The benchmark
uses 30 taxa × 1,000 sites for distance and 30-draw bootstrap, eight taxa × 300
sites for K80 likelihood, and small deterministic MRP/consensus cases.

A separate complete JSON comparison includes ML distances with preliminary
model fitting and final likelihood refinement, likelihood topology inference,
and three seeded bootstrap replicates for each. All values, diagnostics,
settings, model fits and replicate records match. The only four differences
are the intended additions of `fbp` and `tbe` to the primary and consensus trees'
edge-feature registrations. See
[full-report-differences.json](full-report-differences.json). Reproduce with
`differential.py OUTPUT.json` in each checkout (using the current script for both).

A local wheel was built and installed into an isolated target. Public imports
and inference were checked from outside the repository, both with Numba enabled
and with its import blocked. Fast search selected acceleration when available
and reported its checked standard fallback otherwise. The wheel contains the
new packages and no removed flat modules. Imports do not eagerly load Numba.

Frozen kernels can depend on other frozen kernels. `import_snapshot.py` adapts
their imports at execution time, preserving archived bytes. Generated Numba
caches for validation experiments were cleared because they serialized the old
private module paths; they are rebuilt by the tests. Such caches should not be
carried across this private package migration.

## Warmed timing investigation

Times below are medians of nine measurements per checkout, in alternating
processes with one warmup per process and BLAS/OMP threads set to one.

| Workload | Before (s) | After (s) | Change |
| --- | ---: | ---: | ---: |
| Distance inference | 0.012567 | 0.012423 | −1.1% |
| K80 likelihood inference | 0.217313 | 0.218588 | +0.6% |
| Distance bootstrap, combined support | 0.216884 | 0.210302 | −3.0% |
| MRP | 0.019639 | 0.019347 | −1.5% |
| Consensus | 0.000399 | 0.000416 | +4.2% |

The initial three-sample likelihood comparison was +11.1%, which triggered
alternating runs against the saved checkout. The larger comparison above did
not reproduce that increase. These are local regression checks, not general
performance claims. Raw times are retained in [results.json](results.json).

To reproduce a warmed sample from either checkout:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. \
  python validation/inference_cleanup/benchmark.py /tmp/inference-results.json
```

For an installed wheel, run `check_installation.py INSTALL_TARGET` from outside
the repository with `PYTHONPATH=INSTALL_TARGET`; add `--without-acceleration`
to block Numba. Build with `python -m pip wheel . --no-deps --no-build-isolation`.

## Regression results and remaining issues

The final run passed **4,253 tests**, with one unsupported research module skipped
and one independently reproduced unrelated failure deselected. The run includes
all inference tests, core/alignment, distance, modification/rooting, PCM
parsimony and tree/simulation regressions. It covers seeded replicate equality,
failed/incomplete searches, model ownership, JSON export and FBP/TBE preservation
through rooting/unrooting. Existing numerical, derivative, optimizer and external
reference-fixture checks remain in the suite. No new external R benchmark was
needed for this relocation and orchestration cleanup.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest \
  tests/infer tests/core tests/distance tests/mod \
  tests/pcm/test_parsimony_indices.py tests/pcm/test_parsimony_utilities.py \
  tests/rtree/test_simulation_api.py tests/rtree/test_simulation_distributions.py \
  -q -k 'not test_public_docs_have_scoped_statuses_without_selector_claims'
```

- `tests/infer/test_alien_tree.py` remains explicitly skipped pending redesign.
  The retained alien-tree research is not included in supported release claims.
- `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`
  expects the phrase `Compatibility only` in the make-ultrametric documentation.
  It fails identically in the untouched pre-cleanup checkout; both source/page
  and test are byte-identical here. This unrelated documentation/test mismatch
  remains a blocker to claiming a completely green broader suite, but is not
  an inference cleanup regression. Resolve it separately if the commit gate
  requires that entire suite to pass without exclusions.
- Ruff import/undefined-name checks pass for inference and cleanup tooling.
  The corrected PCM deprecation note was published from saved notebook outputs;
  the documentation build passes. Unpublished research drafts remain unpublished.
  `git diff --check` reports only pre-existing whitespace in unrelated drawing
  and PGLS pages, which are outside the cleanup manifest and staging scope.
- No inference-specific correctness or measured performance blocker remains.
  The Git index still matches the saved index patch.

Refresh the cleanup-only manifest and signature/frozen-source audit with:

```sh
python validation/inference_cleanup/audit_snapshot.py \
  /tmp/toytree-infer-cleanup/pre-cleanup.tar.gz \
  --manifest validation/inference_cleanup/file-manifest.json \
  --index-patch /tmp/toytree-infer-cleanup/index.patch
```

## Suggested commit sequence

1. **Obsolete-code removal:** the ten modules above, removed export, supported
   distance calculation tests, moved PCM tests and required API/deprecation
   corrections. Include only those portions of already modified files.
2. **Package relocation:** module moves and package initializers, all active
   private callers (including the simulator), and validation import adapters.
   Keep callers and destinations together so the commit imports successfully.
3. **Shared-helper cleanup and fixes:** named model resolution, bootstrap
   execution/aggregation separation, shared consensus, combined FBP/TBE handling
   and rooting regression. Keep numerical kernels as relocation-only changes.
4. **Documentation and validation:** architecture guide, remaining docstring
   improvements, this record, manifests and measured results.

This sequence describes review units. Because earlier inference work is still
uncommitted, commits need to include its required sources and tests as well;
the cleanup manifest alone is not a complete release staging list. Review the
original status and each diff before preparing the index. Preserve all unrelated
working changes. Tutorial development remains paused.
