# toytree 4.0.0a1 — draft release notes

**Unreleased draft.** These notes describe the planned first alpha of toytree
4.0. The source version is still `4.0.0.dev1`; no alpha package, tag, or public
4.0 documentation deployment has been published. The candidate checks below
must be completed before these notes become a release announcement.

4.0 expands toytree's phylogenetic inference, comparative methods, feature data,
and drawing workflows. It also makes substantial changes to the 3.0.11 API.
The alpha is intended for testing workflows and migration; interfaces and results
may change before the final release. Read the
[migration guide](../docs/pages/migration-4.0.md) before updating an existing
analysis environment.

## Installation

Python **3.10 or newer** is required. After publication, the alpha will be
available with an explicit version request:

```bash
python -m pip install 'toytree==4.0.0a1'
```

Until then, use the supplied 4.0 source checkout and the
[installation guide](../docs/pages/installation.md). Keep an existing 3.x
environment available when comparing results. Conda-forge availability will be
announced separately from a PyPI release.

## Main additions

### Phylogenetic inference

- Infer distance or likelihood trees directly from an `Alignment`. Models,
  distances, joining methods, likelihood fitting, and topology search also have
  separate public interfaces for composing analyses.
- High-level ML workflows accept model names such as `"K80"` and `"GTR+G"` and
  estimate supported model parameters by default. Model objects provide starting
  values; `fixed_parameters` holds selected parameter groups fixed. Low-level
  scoring and fitting retain explicit parameter controls.
- Likelihood-based distance estimation fits a shared model before computing
  pairwise distances. Optional likelihood refinement fits lengths and model
  parameters on the final distance topology.
- Request bootstrap support through the main inference methods or standalone
  bootstrap methods. FBP, TBE, or both are available; combined output stores both
  features and uses FBP as `support`. Reports retain replicate trees, excluded
  replicates, completion status, and the support denominator.
- Export full inference results with `json_file`, including the tree,
  diagnostics, fitted models, and replicate trees when present.
- Use `consensus_tree` and `consensus_features` for consensus and split-based
  summaries. MRP encoding and its parsimony search remain separate methods.
- An optional RAxML-NG adapter retains parsed results, commands, and logs.
  RAxML-NG must be installed separately.

### Feature data and comparative methods

- Feature metadata records node or edge ownership, value representation, and
  validated interpretation. `edge_features` remains a synchronized ownership
  view; descriptive `notes` do not change calculations.
- `ToyTree.load_data` supports pandas and tabular input, conservative dtype
  inference, explicit overrides, and validation before updates. Text interchange
  can retain metadata and ordered state labels.
- Continuous, discrete, threshold, and diversification workflows have revised
  validation and scientific corrections. Regression methods include multivariate,
  hierarchical, Bayesian, nonlinear, and measurement-uncertainty models, with
  associated simulation workflows. PyTorch and Pyro remain optional.
- Copying and structural edits have stronger ownership and validation contracts.
  Rooting preserves edge-owned annotations, including FBP and TBE support.

### Drawing, CLI, and documentation

- Drawing and annotation interfaces have been reorganized, with explicit styles,
  node and edge labels, root-stem controls, and validated color/range mappings.
- `toytree.save()` supports HTML/SVG and PDF/PNG export. The `export` extra adds
  CairoSVG for preferred PDF/PNG conversion.
- CLI workflows cover tree operations, feature data, ancestral states, figures,
  and metadata-preserving text pipelines.
- The documentation includes a generated API reference with a Drawing section,
  plus agent-readable text, JSON, and a symbol inventory. A versioned local build
  preserves the published 3.x documentation alongside the new 4.0 pages.

## Migration and changed results

This is a major-version transition. In particular:

- `toytree.style` and persistent `tree.style` are removed. Pass drawing options
  explicitly; style classes are available from `toytree.core` and mapping helpers
  from `toytree.color`. Several annotation methods have new names.
- Random-tree generators and trait simulators have replacement interfaces and
  changed defaults. Seeds do not promise identical draws across 3.0.11 and 4.0.
- Tree-distance normalization, consensus-feature conditioning, root-stem
  handling, and writer formatting have changed defaults. Set these options
  explicitly when preserving an analysis's intended semantics.
- Structural edits may replace Node objects. Select nodes again after editing.
  Use public imports; private implementation paths have moved.
- Sequence simulation returns an `Alignment` by default. Request
  `return_type="dict"` when a name-to-sequence mapping is needed.
- Pickles of private classes and optimizer state are not general cross-version
  interchange formats. Checkpoint continuation is limited to documented
  source/environment combinations.

The [migration guide](../docs/pages/migration-4.0.md) gives replacements and
behavioral details; the [changelog](../docs/pages/change_log.md) covers the wider
change set. Scientific corrections can change numerical output. The Blomberg K
interpretation correction, however, is documentation-only: the reversed prose
has been corrected, including in the published 3.x hotfix, without reversing
computed K values.

## Scope and known limitations

High-level likelihood inference uses a heuristic search. Completion of its
requested checks does not establish a global optimum. These notes make no
inference performance-comparison claims.

The high-level `infer_parsimony_tree` workflow is planned and is not included.
General parallel controls for the main inference workflows are also future work.
Alien-tree and archived research implementations are outside the supported API.
External executables and optional backends have separate installation and
validation requirements.

The current local evidence includes the full default-suite run (9,891 passed),
focused acceleration and historical-replay checks, wheel/sdist installation
checks, and the subsequent documentation/deployment tests. Those records do not
establish that the final alpha candidate has passed the hosted platform and
optional-backend matrix. See the [release validation record](../validation/release_4_0/README.md)
for scope, skips, and remaining gates.

The public website currently serves 3.x. Until a public 4.0 docs location is
approved, use a local build or the candidate's downloadable docs preview.

## Feedback from alpha testers

Please report problems in [GitHub Issues](https://github.com/eaton-lab/toytree/issues)
with the toytree version or source commit, Python version, operating system,
and a minimal reproducible example. For numerical or inference reports, include
the seed, model and fitting settings, warnings, and the expected result or
independent reference. Comparisons of a small 3.x workflow with its migrated 4.0
version are particularly useful.

## Maintainer checklist before publication

- Select the candidate commit and set the package version to `4.0.0a1`.
- Complete and record the candidate's platform, optional-backend, distribution,
  and documentation checks; review skips and known issues.
- Verify the exact wheel/sdist identities and their installation checks.
- Select the alpha documentation delivery location and update these links and
  installation-status statements to the approved release revision.
- Finalize these notes, removing the draft-only status and this checklist only
  after publication is approved. Follow the separate gates in
  [RELEASING.md](RELEASING.md); this draft grants no publication authorization.
