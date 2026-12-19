# Drawing and annotation cleanup validation

This record covers the drawing/annotation cleanup on 2026-10-14. It compares
against the dirty workspace at the start of this cleanup, not against Git HEAD.
The prior inference cleanup and unrelated work were preserved. Nothing was
staged or committed.

## Recovery and review scope

The recoverable snapshot is `/tmp/toytree-drawing-cleanup/pre-cleanup.tar.gz`
(7,209 files, 69,855,072 bytes), including tracked modifications and untracked
work. Its neighboring `manifest.json`, `status.txt`, `tracked.patch`, and
`index.patch` preserve the starting inventory and Git state. Temporary files
are local recovery material; preserve that directory elsewhere if needed after
this machine's temporary storage is cleared.

[`file_manifest.json`](file_manifest.json) lists cleanup changes relative to
that snapshot. [`moves.json`](moves.json) maps relocated module files. Definitions
split from the old annotation modules are detailed below. Existing drawing work
predating this cleanup still needs inclusion when the larger feature set is
staged; the cleanup manifest does not replace a review against HEAD.

## Removals and migration

Removed:

- `toytree/style/__init__.py`: the approved deprecated compatibility namespace.
  Styles live in `toytree.core`; color/range mapping lives in `toytree.data`
  and the corresponding tree methods. Canonical color/range tutorial notes
  now identify the namespace as removed.
- `annotate/src/add_admixture_edge.py`: unfinished, unexported stub with an
  undefined return annotation.
- `drawing/src/render/add_admixture_edge_xml.py`: unregistered, broken XML
  fragment. Working `draw(admixture_edges=...)` and `annotate.add_edges` remain.
- `tests/drawing/test_container.py`: commented-out placeholder; two empty
  drawing tests were also removed. Existing root-stem tests cover that behavior.
- Production `__main__` demonstrations and obsolete commented implementation
  fragments. Research demonstrations remain with the experimental modules.

Caller searches covered source, tests, validation Python files, and code cells
in canonical notebooks. Old notebook output strings and historical notebooks
were left alone. Active private imports in core MultiTree, circular layout,
export, and tests were updated without forwarding aliases.

Implementation modules now live in drawing `draw`, `axes`, `marks`, `geometry`,
`validation`, `render`, and `experimental` packages. Shared annotation helpers
live in `annotate/src/_shared`. Demography and image placement are retained under
their respective experimental packages, without becoming public exports.

Additional definition moves:

- `mark_annotation.py` keeps marker, rectangle, and line primitives;
  `marks/mark_tip_tracks.py` owns tiles, bars, paths, and tip labels.
- `render_annotation.py` keeps primitive renderers;
  `render_tip_tracks.py` registers track renderers;
  `geometry/tip_paths.py` constructs their projected paths.
- `geometry/tip_slots.py` supplies midpoint/occupied bounds to marks, paths,
  and companion scales, replacing duplicate implementations.
- Axes fit invalidation is in `axes/lifecycle.py`; private companion fitting,
  host hooks, and synchronization are in `axes/scale_bar.py`. The public
  scale-bar entrypoints remain in annotation.
- `_shared/tips.py` owns shared placement and scenegraph ordering;
  `_shared/style.py` owns the common tip-opacity resolver.

## Intentional hardening changes

Source ownership and node counts now use explicit `ToytreeError` checks,
including under `python -O`. Known wrong-tree marks cannot use the legacy
same-node-count fallback. Multiple unmatched marks remain ambiguous. A single
mark lacking source metadata retains the count-based fallback. Wrong-source
edge overlays now use the same `ToytreeError` as other annotations.

Malformed multidimensional track masks and invalid opacity values fail before
marks are attached. Track opacity must be finite and in [0, 1]; CSS stroke
widths must be nonnegative. Existing mask conventions and valid defaults are
unchanged. Track coordinates, input values, and opacity arrays are copied where
needed to avoid caller mutation changing the drawing. Adding tiles after an
initial render invalidates the host fit. Unknown hover features raise an
explicit error instead of relying on assertions.

## Verification

- Baseline focused suite: 1,153 passed before changes.
- Drawing, style, color, core, I/O, lazy imports, and rooting hardening:
  **1,724 passed** in 43.39 s (`regression.log`).
- Additional rooting and distance regression tests: **105 passed** in 1.76 s
  (`root-distance.log`). These are separate from the previous run.
- Clean wheel installed outside the checkout: **1,212 passed** in 38.29 s
  against Toyplot's `v2.1.0` source tag, commit
  `707316fd11ca78b9a18afde8126b2db3483fe445` (`installed-min.log`). The version
  string in that tag is `2.1.0-dev`; this check used the tagged source, not a
  downloaded PyPI wheel. Normal development uses Toyplot `2.1.1-dev`.
- Installed-wheel render probe also passed with the development Toyplot.
  Import paths were checked from `/tmp` to confirm the installed ToyTree and
  selected Toyplot were being exercised.
- All **16 normalized SVGs** match the baseline byte for byte: four linear
  orientations, circular/fan and unrooted layouts at two canvas widths, plus
  grid and cloud drawings. Node/edge tables, projected coordinates, repeated
  render output, and captured public signatures also match exactly.
- SVG export and CairoSVG PNG/PDF conversion passed; the I/O suites also cover
  native/fallback export behavior. The rendered annotation sample was inspected.
- Focused F/I lint checks pass. Research modules remain research code and were
  not promoted to validated public functionality. Full repository lint cleanup
  was outside this pass (e.g. embedded JavaScript line lengths remain).
- Two changed mapping notebooks were republished using their unchanged saved
  outputs; the full documentation site built successfully in 7.28 s.
- Snapshot comparison confirmed inference source/tests/records unchanged and
  the Git index byte-for-byte unchanged.

The first wheel built in the working directory included old modules from a
pre-existing `build/lib`. A clean source build excluded the deleted namespace,
old private module locations, and admixture stubs. Use a clean build for release.
The initial temporary docs configuration with absolute output paths also
failed inside Zensical; a relative-path temporary build succeeded. Neither
issue required changing project build configuration or public behavior.

## Timings

[`probe.py`](probe.py) builds and renders deterministic trees after two warmups,
then records seven measurements per workload. Times include drawing, annotation,
SVG rendering, and normalization. These small workloads are regression checks,
not general performance claims. Raw samples and API checks are in
[`results.json`](results.json) and [`public_api.json`](public_api.json).

| Workload | Before median (ms) | Installed after (ms) | Change |
| --- | ---: | ---: | ---: |
| 12 tips, point/edge annotations | 86.35 | 86.96 | +0.7% |
| 100 tips, point/edge annotations | 340.61 | 324.48 | −4.7% |
| 100 tips, tiles/bars/paths as well | 472.47 | 473.52 | +0.2% |

No measured increase exceeded the 10% investigation threshold. Baseline and
post-cleanup SVGs, PNG/PDF samples, and raw probe outputs remain beside the
snapshot in `/tmp/toytree-drawing-cleanup`.

Reproduce from the repository root with the project Python environment:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. python \
    validation/drawing_cleanup/probe.py /tmp/drawing-probe
python -m pytest tests/drawing tests/style tests/color tests/core tests/io \
    tests/cli/test_cli_lazy_imports.py tests/mod/test_rooting_hardening.py -q
python -m pytest tests/mod/test_root_unroot.py \
    tests/mod/test_root_by_minimal_ancestor_deviation.py \
    tests/mod/test_root_on_minimal_dlc.py tests/distance -q
```

## Suggested commit sequence and remaining limits

1. Remove the deprecated namespace and dead stubs/placeholders, with replacement
   mapping tests and the two necessary tutorial corrections.
2. Relocate private packages and update all callers together, including core,
   layout, I/O, and tests. Keep renderer registration in this commit.
3. Split shared geometry/lifecycle helpers and add the ownership, input
   validation, copying, and cache fixes with their regression tests.
4. Add the architecture guide, API inventory, and validation evidence.

The suggested boundaries are logical; the working files include intertwined
moves and fixes, so review staged hunks or reconstruct each step from the saved
snapshot. Do not stage the whole workspace: inference, PCM, and other
pre-existing work are separate changes.

No blocker was found in the drawing/annotation checks. Same-sized topology edits
still require redrawing; identity checks cannot detect those edits. Experimental
image placement and demography have not received acceptance validation. The
previously recorded unrelated public-documentation status failure from inference
cleanup remains outside this scope. No worker pool, inference algorithm, layout
algorithm, or public parallelization API was introduced.
