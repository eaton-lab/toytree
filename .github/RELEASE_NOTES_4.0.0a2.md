# toytree 4.0.0a2

The second 4.0 alpha preserves transparency in gradients and makes it easier
to diagnose missing labels in PNG and PDF figures. It also corrects the
license metadata in Python distributions.
The scientific methods and inference defaults are unchanged from
[4.0.0a1](RELEASE_NOTES_4.0.0a1.md).

## Check a label before exporting

If letters appear as boxes, try a label from your tree in the same Python
environment you use to draw it.

```python
import toytree

report = toytree.io.check_export_dependencies(text="Taxon_1")
print(report)
```

The report includes the CairoSVG and native Cairo versions, missing characters
in the selected font, and separate PNG and PDF conversion results. If `ok` is
false, check `errors` for suggested remedies. Use `font_family` to test a font
other than Helvetica. The check renders a sample in memory and leaves your
figure unchanged.

On Linux, a shared Fontconfig cache can cause ordinary letters to appear as
boxes. Before the first Cairo export or diagnostic, toytree now asks the
conda environment to populate its own writable font cache. This step skips
custom Fontconfig configurations and leaves the user's cache in place.

## Export behavior

- Edge gradients now interpolate the alpha values of the parent and child
  colors. Group or per-edge opacity multiplies that alpha once. Color
  scales honor `fill-opacity` independently of the border. These fixes apply
  to HTML, SVG, and CairoSVG exports to PNG and PDF.
- HTML and SVG work with the base pip installation.
- For PNG and PDF, `toytree.save()` with `backend="auto"` warns and falls
  back to ReportLab if CairoSVG or native Cairo cannot load. ReportLab may
  render complex features such as pie wedges differently.
- Choose `backend="cairosvg"` to require CairoSVG. Missing dependencies raise
  an import error with installation instructions. Once conversion starts,
  rendering and file errors propagate to the caller.

## Optional Bayesian backend

The `bayesian` extra requests `torch>=2,<2.16` because Pyro 1.9.2 calls
`torch.jit.script` during import. PyTorch 2.16 no longer provides it.
The base and `export` installations remain independent of PyTorch and Pyro.

## Package license

The 4.0.0a1 Python package metadata incorrectly identified the license as
GPL-3.0-only. The wheel and source distribution now declare `BSD-3-Clause`
and include the repository's unchanged [license text](../LICENSE.txt).

## Installation

Python 3.10 or newer is required. To test the candidate before publication,
follow the [source installation instructions](../docs/pages/installation.md).
Once 4.0.0a2 is on PyPI, choose one of the following commands.

```bash
# Base installation, including HTML and SVG
python -m pip install 'toytree==4.0.0a2'

# Include CairoSVG for PNG and PDF
python -m pip install 'toytree[export]==4.0.0a2'
```

With pip, install native Cairo separately for CairoSVG. Conda-forge builds
are released separately. When upgrading from 3.x, review the
[migration guide](../docs/pages/migration-4.0.md) before moving an analysis.
