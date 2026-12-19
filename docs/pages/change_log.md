---
section: Getting Started
---

<div class="nb-md-page-hook" aria-hidden="true"></div>

The changelog records user-facing changes. See the Git history and development
validation records for implementation details and numerical reference evidence.

## 4.0.0a2

- Edge gradients preserve the alpha values of both endpoint colors when
  combined with group or per-edge opacity. Color scale fills now respect
  `fill-opacity` independently of the border.
- Use `toytree.io.check_export_dependencies()` to check CairoSVG, native
  Cairo, PNG and PDF conversion, and whether the selected font can render
  the characters in a tip label.
- On Linux, toytree prepares a writable conda font cache before the first
  Cairo export or check to help prevent labels appearing as boxes.
- If native Cairo cannot load, `toytree.save()` with `backend="auto"` now
  warns and falls back to ReportLab. Set `backend="cairosvg"` to require
  CairoSVG. HTML and SVG export remain independent of Cairo.
- Python distributions now declare `BSD-3-Clause` to match the existing
  license text. This corrects the GPL declaration in the 4.0.0a1 metadata.

## 4.0.0a1

### Tree ownership, modification, and distances

- Tree and node copies preserve shared feature references and ownership without
  recursive traversal. Refresh validation checks structural invariants before
  changing cached indices and coordinates.
- Composite edits validate before mutation. Successful structural edits may
  replace Node objects; select nodes again afterward. MultiTree in-place edits
  prepare every distinct member before committing changes.
- Rooting validates scores and preserves edge-owned annotations. Tree-distance
  methods validate labels and endpoints, aggregate lengths by unrooted split,
  and handle unresolved or empty comparisons explicitly.
- Node-distance DataFrames support `labels="idx"`. Weighted distances reject
  invalid connecting lengths; topology-only calculations ignore lengths.
- `extract_subtree` and `prune` omit the incoming root stem by default; use
  `include_stem=True` to retain it. SPR includes terminal-subtree moves and returns
  unrooted trees. The Gamma edge multiplier is now dimensionless with mean one;
  affected seeded results change.
- Random-tree generators validate inputs and retain reproducible random streams.
  Branch-rate simulation supports discrete rate categories and records their
  assignments.

### Metadata, pandas, and file input/output

- Feature metadata declares node or edge ownership, value representation, and
  scientific interpretation. `edge_features` remains a synchronized ownership
  view. Validated interpretation fields are distinct from free-form `notes`.
- `ToyTree.load_data` supports pandas and tabular input with conservative dtype
  inference, explicit overrides, and validation before updates. Numeric-looking
  identifiers remain strings under conservative text inference. Categorical
  order and probability-vector state order are preserved.
- Tree parsers and writers share typed metadata schemas and text interchange.
  Native Python transport remains available with compatibility checks.
- Immutable `Alignment` objects provide compact DNA storage, explicit row/site
  selection, and independent array/table conversions. Alignment I/O supports
  FASTA, explicit PHYLIP dialects, and gzip paths.

### Phylogenetic comparative methods

- PCM implementation packages are organized by model family with shared
  validation, covariance, random-stream, and diagnostic helpers. Public exports
  are registered centrally; optional Bayesian dependencies load when requested.
- Continuous, discrete, threshold, diversification, and trait-parsimony workflows
  include scientific corrections, ownership checks, and independent regression
  evidence. Checkpoint loaders retain explicitly tested compatibility paths.
- Regression workflows include multivariate, hierarchical, Bayesian, nonlinear,
  and measurement-uncertainty models, with corresponding simulation and
  reference studies. Pyro/PyTorch remain optional dependencies.
- Trait consistency and retention indices belong to PCM; the former inference
  compatibility export has been removed.

### Phylogenetic inference

- `infer_distance_tree` and `infer_likelihood_tree` provide the main alignment-to-
  tree workflows. Low-level distance estimation, joining, fitting, scoring,
  diagnostics, and topology-search methods remain available separately.
- High-level ML stages accept model names such as `"K80"` and `"GTR+G"`, or model
  objects supplying starting values. Supported substitution parameters and gamma
  shape are estimated by default; `fixed_parameters` holds selected groups fixed.
  Low-level scoring and fitting retain explicit parameter controls.
- ML distance inference fits one shared model on a preliminary tree before
  estimating pairwise distances. Final likelihood refinement retains the selected
  distance topology. Full results distinguish these model fits.
- Bootstrap workflows retain ordered replicate records, failures, and completion
  diagnostics. `support_method="fbp"`, `"tbe"`, or `"fbp,tbe"` selects support;
  combined output stores both named edge features and uses FBP for `support`.
  Excluded replicates and support denominators are reported explicitly.
- `json_file` exports the full inference report, including trees, diagnostics,
  fitted models, and replicate trees when present. Ordinary tree-return behavior
  is unchanged when `full=False`.
- Consensus, feature mapping, MRP encoding, and MRP parsimony search validate
  split semantics and metadata. Internal package paths have moved; use the
  public `toytree.infer` interface. Research code remains outside supported
  exports.
- Sequence simulation accepts a `NucleotideModel` with explicit parameters
  (JC69 is the default) and returns an `Alignment` by default. Use
  `return_type="dict"` for a name-to-sequence mapping.
- The optional RAxML-NG adapter accepts alignments or files and retains fitted
  model text, likelihood, bootstrap trees, support trees, commands, and logs.
  The executable must be installed separately.

### Drawing, annotation, and networks

- Drawing and annotation code is organized into dedicated internal packages.
  The deprecated `toytree.style` namespace has been removed; public drawing and
  annotation methods remain the supported interface.
- Color and numeric-range mappings validate input types, categorical order,
  missing values, finite domains, and array alignment. Constant quantitative
  values map to the midpoint. Reusable palettes and maps are not mutated.
- Positive root stems appear by default in rooted layouts; `root_stem=False`
  hides them. Edge labels, markers, overlays, and pies can target a visible stem.
  Node and edge labels have independent controls.
- Figure specifications support validated, replayable annotation layers,
  including pies, intervals, and tip paths. MultiTree drawing uses the reorganized
  rendering implementation.
- Network parsing validates hybrid graphs, inheritance weights, parent choices,
  and event handling before producing the drawable tree and admixture edges.

### Command line and documentation

- CLI commands provide shared selectors, discovery, and consistent validation
  for tree edits, rooting, simulation, distances, and data operations.
- CLI pipelines use metadata-preserving text. Binary CLI transport has been
  removed; use explicit plain Newick/NHX export at compatibility boundaries.
- Data commands load, edit, inspect, and exchange typed features. Ancestral-state
  commands preserve posterior interpretation and ordered state labels.
- Terminal previews preserve pipeline output. Figure rendering and file export
  validate inputs before atomic publication, including same-path destinations.
- Canonical tutorials, API guidance, pandas documentation, and executable CLI
  guides are paired with published pages and downloadable examples. Experimental
  inference-performance work remains in development records.

## 2023/6/5 (v.3.0.0)
- new unittest framework for testing methods on GitHub CI.
- new subpackage structure to organize growing code base.
- new functools wrap to keep API and module-level methods synced.
- `cli` New CLI for fast tree drawings in browser `toytree --ts p --width X --height Y`
- `color` New ToyColor module for easier color type validation and conversion.
- `io` Improved inference of internal label type in `toytree.tree`
- `io` Support defaults to np.nan if not present in parsed tree.
- `io` Completely new newick parser function. More flexible parsing.
- `io` Nexus parser can handle more types of nexus formatting.
- `io` Show informative message on NHX parsing errors/formatting. 
- `io` Write Node and Edge features separately to NHX format.
- `distance` separated tree and node distance methods in submodules.
- `distance` new faster node distance functions for path, up or down.
- `distance` much faster algorithm for computing node distances.
- `distance` bipartition based tree distance functions developed and tested.
- `distance` quartet based tree distance functions developed and tested.
- `mod` new rooting functions including minimal ancestor deviation (MAD).
- `mod` added unittests for root and mod methods across wide variety of cases.
- `core` set default Node.dist to 0, including for root on random trees.
- `core` implemented new generic Node query method. Replace regex arg w/ "~name".
- `core` simplified Node object, exposed iter functions, made edit funcs private.
- `core` ToyTree now has `.edge_features` set to store default and additional features
that should be treated as edge data. Edge data in NHX is stored as such.
- `enum` created enum subpackage to group partition iterators and counters.
- `data` replaced `get_node_values` with `get_node_data`.
- `data` missing values in Node data default to np.nan on `get_node_data()`
- `data` new expand_node_mapping for faster expansion of Node queries w/ regex.
- `drawing` renamed ToytreeMark to ToyTreeMark
- `drawing` Use text extents when auto-building canvas size.
- `drawing` Store tip coords in layout/ToyTreeMark for extents, tip angles, etc.
- `drawing` used aspect='fit-range' on circular layouts.
- `drawing` bugfix for circular trees 'p' edge type SVG paths.
- `drawing` bugfix to allow ts='p' with new validators when no Ne feature.
- `drawing` unrooted layout EA or ED algorithms with improved tip angles.
- `style` New TreeStyle serialization and validation is faster and easier to debug.
- `style` general color_mapping approach developed as (feature, ...).
- `style` general value_mapping approach developed as (feature, ...). Replace `normalize_values`.
- `style` create a 'b' builtin style for showing support values easily.
- `style` use same validation method for tip and node data w/ `size` arg.
- `annotate` New annotation subpackage created for extensible add-on plots.
- `annotate` Basic Node/Edge annotation drawing methods developed.
- `annotate` Pie charts and general rectangle/bar methods developed.
- `annotate` Custom Marks to allow for shift in px units, not just data units.
- `annotate` moved `add_scale_bar` and `axes_styling` methods to annotate.
- `pcm` continuous and discrete brownian sim funcs w/ similar syntax.
- `network` network parsing module.

------------------------------------------------------------

