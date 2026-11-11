# Drawing and annotation architecture

`ToyTree.draw`, `MultiTree.draw`, `MultiTree.draw_cloud_tree`, and
`tree.annotate` are the supported entrypoints. `toytree.drawing` also exports
Canvas, Cartesian, Mark, ToyTreeMark, TreeDomainMark, and draw_toytree.
Private implementation paths are not compatibility APIs.

## Ownership and dependencies

| Location | Responsibility |
| --- | --- |
| `core/style_base.py` | TreeStyle and its substyles; independent of render registration |
| `data` | Numeric and color feature mappings |
| `layout` | Linear, circular, and unrooted node coordinates |
| `drawing/src/draw` | Resolve drawing arguments and compose single, grid, or cloud drawings |
| `drawing/src/validation` | Expand data/style specifications and validate their shapes |
| `drawing/src/geometry` | Edge paths, root stems, tip orientation, slot bounds, projected track paths |
| `drawing/src/marks` | Mark data, domains, pixel extents, and retained annotation metadata |
| `drawing/src/axes` | Canvas/grid construction, companion scales, fit caches, and synchronization |
| `drawing/src/render` | Toyplot dispatch registration and SVG/HTML emission |
| `annotate/src` | Public feature-specific annotation entrypoints |
| `annotate/src/_shared` | Tree ownership, mask/style validation, keys, and track placement |
| `drawing/src/experimental`, `annotate/src/experimental` | Demography and image-placement research, loaded only explicitly |

Drawing validates a working copy of the style, computes a layout, then creates
marks. Annotation entrypoints resolve the host tree, validate inputs, and build
marks before attaching them to the scenegraph. Renderers consume those marks;
shared geometry keeps mark domains and projected paths consistent. The shared
scale-bar composition entrypoint is used by both grid drawing and annotations.
Scale fitting and synchronization themselves live under drawing axes.

`toytree.annotate` remains lazy. Its export table imports a feature module on
first access and registers the corresponding tree method. Drawing explicitly
imports renderer modules to register Toyplot multipledispatch handlers. Import
order matters: do not replace that registration with unused-import removal.
Experimental image dependencies must not enter the public lazy import path.

## Data and cache lifetime

A tree mark records its source tree. Annotation selection uses the latest mark
with that identity, then checks the node count. A known different source is
rejected even when node counts match. A single older mark without source
metadata can fall back to the count check; multiple unmatched marks are
ambiguous. Redraw after topology edits: identity and counts do not establish
that a same-sized edited topology still matches old coordinates.

Tip tracks retain their own coordinate, value, mask, and opacity arrays. Styles
are copied before normalization. Feature-mapped annotations retain the mapping
used at creation; legends and color scales copy that metadata, so later feature
edits do not silently change the key.

`axes/lifecycle.py` owns fit invalidation and the Toyplot private cache calls.
A geometry token invalidates projected tip-slot caches when marks change.
Companion axes maintain their own fit state and synchronize with host geometry;
`axes/scale_bar.py` installs host hooks once and avoids repeated finalization
when the geometry token is unchanged. Adding a tile after rendering also
invalidates the cached host fit. Scenegraph ordering keeps render and both map
relationships consistent when a track is placed below its tree.

## Extension points and validation

Add new annotation entrypoints to the lazy export table. Validate source
ownership, dimensions, and numeric controls before mutating axes. Keep pure
coordinate/path operations in geometry, mark domains/extents in marks, and SVG
emission in render. Register every new mark renderer explicitly. Keep layout
changes separate from annotation placement and use copies of caller arrays.

The supported masks retain their existing conventions: node and tip-marker
annotation Boolean masks follow their documented hide semantics; tip tracks
use show masks. Do not unify these conventions by changing defaults.

Validation covers public signatures, normalized SVGs, projected coordinates,
repeated rendering, scale synchronization, caller ownership, atomic errors,
SVG/PNG/PDF export, lazy imports, and installed-wheel behavior. See
[`validation/drawing_cleanup`](../../validation/drawing_cleanup/README.md) for
this cleanup's baseline, migration inventory, and measured timings.
