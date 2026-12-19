toytree
==========

Phylogenetic trees, visualization, and comparative analyses in Python
----------------------------------------
Welcome to toytree, a Python library for tree object data parsing, visualization,
manipulation, and numerical and evolutionary analyses. If you are new to toytree, head to 
the [User Guide](https://eaton-lab.org/toytree/quick_guide/) to see examples and learn
about its features.

The goal of toytree is to provide a light-weight Python equivalent to widely used tree analysis
and plotting libraries in R, and in doing so, to promote further development of phylogenetic and
evolutionary methods in Python.

toytree generates rich interactive figures (SVG+HTML+JS) that render in jupyter-notebooks
or webpages, and can be exported as high quality SVG, PDF, or PNG figures for publications.
Its base dependencies are from the Python scientific stack. Optional extras add
numerical acceleration, Bayesian fitting, and PDF/PNG conversion.

In addition to visualization, toytree includes several modules supporting a suite
of methods to: generate trees (`rtree`); modify trees (`mod`); enumerate
over trees or treespace (`enum`); perform phylogenetic comparative methods (`pcm`);
infer phylogenetic trees (`infer`); and more. A `ToyTree` represents one tree;
`MultiTree` holds a collection of trees.


Development status
------------------

This checkout contains **toytree 4.0.0a2**, the second alpha of 4.0. It fixes
gradient opacity, adds PNG and PDF export diagnostics, and corrects the
package license metadata.
The alpha is intended for testing and downstream integration. Interfaces may
change before the final release. See the
[alpha release notes](.github/RELEASE_NOTES_4.0.0a2.md) and
[migration guide from 3.0.11](docs/pages/migration-4.0.md).

Installing toytree
-----------------

**4.0 requires Python 3.10 or newer.** From the root of a supplied 4.0 source
checkout, install into your chosen environment:

```bash
python -m pip install -e .
```

To install the published stable package instead, use pip or conda-forge:

```bash
python -m pip install toytree
```

```bash
conda install -c conda-forge toytree
```

Once 4.0.0a2 is published on PyPI, select it explicitly with pip.

```bash
python -m pip install 'toytree==4.0.0a2'
```

Conda-forge packages each alpha separately. The following command installs
**4.0.0a1** with CairoSVG and native Cairo. The new export diagnostics require
4.0.0a2 or later.

```bash
conda install -c conda-forge/label/toytree_dev -c conda-forge toytree=4.0.0a1
```

Use a separate environment to evaluate 4.0 alongside an existing 3.x analysis.

Optional extras include `acceleration` (Numba), `bayesian` (PyTorch/Pyro),
`export` (CairoSVG), and `docs` (the documentation toolchain). For example,
`python -m pip install -e '.[export]'` installs CairoSVG for a source
checkout. With pip, install native Cairo separately for full PNG and PDF
support. The base package exports HTML and SVG without either dependency.
In 4.0.0a2, use `toytree.io.check_export_dependencies()` to check PNG and
PDF conversion and font coverage.
The `external` extra installs ipcoal; RAxML-NG is a separate
executable. See the [installation guide](docs/pages/installation.md) for all
extras, system dependencies, and environment checks.

```bash
python -c "import toytree; print(toytree.__version__); print(toytree.__file__)"
toytree --help
```

Documentation
-------------
The [public documentation](https://eaton-lab.org/toytree/) currently describes
3.x. The updated tutorials and API reference can be built from this checkout:

```bash
python -m pip install -e '.[docs]'
python docs/build_docs.py
python -m http.server 8000 --bind 127.0.0.1 --directory site
```

Open `http://localhost:8000/` to review them locally. The build includes both
human-readable API pages and agent-readable text/JSON. See the
[docs workflow](docs/README.md) and [versioned preview guide](docs/VERSIONED_DOCS.md)
for preserving the 3.x archive alongside 4.0. No public 4.0 docs deployment is
implied by this local build.

For shell workflows, start with the [CLI guide](docs/command-line.md),
[figure pipelines](docs/cli-figures.md), and [automation and AI guidance](docs/cli-for-agents.md).


Example code blocks
-------------------

```python
import toytree

# parse newick data from a string, file, or public URL
tre = toytree.tree("https://eaton-lab.org/data/Cyathophora.tre")

# root a tree by selecting an outgroup by name, or regular expression
rtre = tre.root('~prz')

# generate a simple tree drawing
rtre.draw(width=400, tip_labels_align=True);

# or, chain a few functions together to root, modify, and draw a tree
tre.root('~prz').mod.drop_tips("~tham").mod.ladderize().draw();

# or, apply more styling options to tree drawings
rtre.draw(
    tip_labels_colors='pink',
    node_labels='support',
    node_sizes=15,
    node_colors="cyan",
    edge_style={
        "stroke": "darkgrey", 
        "stroke-width": 3,
    },
)
```

External ML inference
---------------------

With [RAxML-NG](https://github.com/amkozlov/raxml-ng) installed separately and
available on your PATH, infer a DNA tree directly from an `Alignment` object or
an alignment file:

```python
alignment = toytree.io.read_alignment("alignment.fasta")
result = toytree.external.raxml_ng_infer(
    alignment,
    model="GTR+G",
    seed=123,
    threads=1,
    nreplicates=100,
    support_metric="fbp,tbe",
    workdir="raxml-results",
)
result["tree"].draw(node_labels="support")
```

The returned dictionary includes the ML tree, bootstrap trees, separate FBP and
TBE support trees, fitted model text, likelihood, version, command, and logs.
Support is stored as a proportion from 0 to 1; when both metrics are requested,
`result["tree"]` carries FBP. Set `nreplicates=0` (the default) for search only.
`workdir` must be new or empty and preserves raw output files. Omit it to use
and clean up temporary files while retaining parsed results and logs in memory.
PHYLIP file inputs require an explicit `alignment_format` dialect.

Sequence simulation
-------------------

Sequence simulation returns an `Alignment` by default. Use
`tree.pcm.simulate_sequence_alignment(..., return_type="dict")` to retain the
legacy name-to-sequence dictionary, or call `.to_dict()` on the result.
With `full=True`, the report remains a dictionary and its `alignment` field
uses the selected representation.

Example visualizations
----------------------

![Example tree visualizations](./manuscripts/toytree-1.0/ToyTree-figure.svg)


License
-------

toytree is distributed under the [BSD 3-Clause License](./LICENSE.txt).

Reference
----------
 Eaton DAR. Toytree: A minimalist tree visualization and manipulation library for Python. Methods Ecol Evol. 2020; 11: 187–191. https://doi.org/10.1111/2041-210X.13313
