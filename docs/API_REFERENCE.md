# Building the API reference

Run from a source checkout with the documentation dependencies installed:

```sh
python -m pip install -e '.[docs]'
python docs/build_docs.py
```

This builds the existing tutorials and the API reference together. It does not
execute notebooks. The deployment workflow runs the same builder. To inspect
the extracted API without rendering the website, use `--generate-only`. For an
isolated preview, use `--site-dir /path/to/new-preview-directory`.

## Sources and public scope

`api_sections.json` selects public packages, labels, related tutorials, and
navigation groups. Drawing collects styles, layouts, annotations, colors, and
the exported drawing objects beneath one navigation entry. Its overview links
`tree.draw()` and `trees.draw()` to their existing class-method documentation;
each method still has one canonical entry. The overview is also available as
expanded Markdown and linked from `llms.txt`.

Function names come from the package's own export declarations and lazy
registries, including PCM's `_registry.py`; this file is not a duplicate function
catalog. Griffe reads source statically with runtime inspection disabled.
Building the reference does not import ToyTree, optional scientific backends,
or external executables.

`api_reference.py` produces one shared inventory. Each object is documented once,
with equivalent public import paths and tree-bound calling forms alongside it.
The registration decorators identify methods such as `tree.mod.root(...)` and
`tree.root(...)`; their signatures omit the already-bound tree argument.
Public class members are included. Private and experimental modules are not
independently traversed as documentation sections. An implementation in a
private source directory can still own a public exported function.

The HTML reference renders those selected objects' docstrings with mkdocstrings.
The plain Markdown and JSON use the same objects and source docstrings. Improve
the original docstrings to improve all representations. Missing descriptions
remain visible as documentation gaps; the generator does not invent parameter
meanings or scientific validation claims.

## Generated files

The intermediate build lives in `build/api-reference/`. A marker protects an
existing directory of the same name from accidental replacement. Zensical
builds inside that directory before the completed website is copied to `site/`
or the explicitly selected preview directory. Both standard output directories
are already ignored by Git and explicitly excluded from source distributions.
The Python wheel contains the package, not the website. Documentation tools are
optional dependencies, not runtime dependencies.

The website includes:

- `reference/`: HTML reference pages, grouped by subsystem, with a Drawing overview.
- `reference/toytree-<subsystem>.txt`: fully expanded Markdown, served as plain
  text without HTML navigation. The core page is `reference/toytree.txt`.
- `reference/index.txt`: an index of the Markdown references.
- `reference/api.json`: the shared structured inventory.
- `llms.txt`: a concise guide linking agents to API text, structured data, and
  tutorials under the site's `/toytree/` base path.
- `objects.inv`: a Sphinx-format cross-reference inventory of public names and
  aliases, written with mkdocstrings' serializer. This is a symbol/link inventory,
  not a substitute for full API descriptions.

Generated references, JSON, and text files are not committed. Keep the generator,
section selection, configuration, docstrings, and tests in Git. Existing manual
notebook/page pairs retain their current workflow through `nb_to_md.py`.

## Inventory and version identity

The JSON schema has `schema_version: 1`, package version, source commit, and
source modification status. `exports` lists public package exports. `objects`
holds canonical records with signatures, parameters, return annotations,
docstrings, source locations, page URLs, and equivalent calling forms. `aliases`
maps those alternative names to canonical records. Instance names such as
`tree`, `trees`, `node`, and `alignment` represent example variables, not Python
import paths. Parameter defaults and annotations are source expressions encoded
as strings; a missing default is JSON `null`, distinct from the string `"None"`.

Signatures and public names should be matched to the installed version. A
development build is identified by its commit as well as its version string.
If package sources are modified locally, the inventory marks them dirty and
omits exact-commit source links. If Git metadata is unavailable, the commit and
dirty status are `null`. Builds do not invent a release revision.

## Checks

```sh
python -m pytest tests/docs/test_api_reference.py -q
python docs/build_docs.py --site-dir /path/to/new-preview-directory
```

The focused tests check registry coverage, inference controls, tree-bound
signatures, public filtering, resolved agent text, links to tutorial inputs, and
build-directory ownership. The builder verifies every public HTML anchor before
exporting the public cross-reference inventory and copying the completed site.
Review Griffe diagnostics when changing docstrings;
ordinary prose in a NumPy `Parameters` section needs a `Notes` heading. The
reference should build without misparsed parameter warnings.

After changes to packaging or output locations, build a wheel and source
distribution from a clean source copy and inspect both archives. Generated
`site/` and `build/` content must be absent, even when present in that copy.

## Versioned deployments

Build with `--site-url https://eaton-lab.org/toytree/4.0/` when preparing the
versioned site. This sets the prefix before API text and JSON links are generated.
The archive and current site are assembled afterward; see
[VERSIONED_DOCS.md](VERSIONED_DOCS.md). Generated sites remain outside Python
package artifacts.
