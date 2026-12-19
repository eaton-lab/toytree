---
section: Getting Started
---

# Installation

These instructions describe toytree **4.0.0a2**, which requires **Python 3.10 or
newer**. This alpha is intended for testing and downstream integration. Use the
documentation matching your installed version; see the
[migration guide](migration-4.0.md) when moving from 3.0.11.

## Install a stable release

In your chosen Python environment, install the stable package with pip:

```bash
python -m pip install toytree
```

Or use conda-forge:

```bash
conda install -c conda-forge toytree
```

These commands select a stable release. To select the 4.0 alpha, pin its
version as shown below.

## Work with the 4.0 source

Use a 4.0 source checkout matching the version you intend to test. A checkout
of another version or branch may expose a different API.

Create an environment with Python 3.10 or newer. For example, with conda:

```bash
conda create -n toytree-4 python=3.12 pip
conda activate toytree-4
```

From the root of the supplied checkout, install it in editable mode:

```bash
python -m pip install -e .
```

Editable mode uses that checkout when you import toytree, so subsequent source
changes are visible without reinstalling. Let pip resolve the checkout's
dependencies; the dependencies of an older conda release may differ.

## Install the alpha

To test 4.0.0a2 before publication, use the [source checkout](#work-with-the-40-source).
Once the alpha is available on PyPI, select it explicitly with pip.

```bash
python -m pip install 'toytree==4.0.0a2'
```

Conda-forge builds are released separately. This command installs the
**previous alpha, 4.0.0a1**, from the development label. It includes CairoSVG
and native Cairo for PNG and PDF export. The new export checks require 4.0.0a2.

```bash
conda install -c conda-forge/label/toytree_dev -c conda-forge toytree=4.0.0a1
```

Pinning the alpha version makes the intended installation explicit. Pip accepts
an explicitly requested prerelease; see its
[prerelease installation rules](https://pip.pypa.io/en/stable/cli/pip_install/#pre-release-versions).
Keep an existing 3.x analysis environment separate when evaluating 4.0.

## Dependencies and optional features

The base installation includes NumPy, SciPy, pandas, Toyplot (`>=2.1.0`),
Loguru, Requests, statsmodels, and wcwidth (`>=0.2.13`). With pip you can
request these extras:

| Extra | Use | Added dependencies |
| --- | --- | --- |
| `acceleration` | Optional numerical acceleration | Numba |
| `bayesian` | Bayesian fitting with the optional backend | PyTorch and Pyro |
| `export` | Preferred PDF/PNG conversion through `toytree.save()` | CairoSVG |
| `docs` | Build tutorials and the API reference | Jupyter, nbconvert, Zensical, mkdocstrings, and Markdown tools |
| `test` | Run the test suite | pytest, coverage tools, packaging, and PyYAML |
| `dev` | Linting and test development | Ruff and test tools |
| `external` | Workflows using ipcoal | ipcoal |

For example, to add PDF/PNG export to the **source checkout**, run:

```bash
python -m pip install -e '.[export]'
```

Once 4.0.0a2 is available on PyPI, use the following command for the same extra.

```bash
python -m pip install 'toytree[export]==4.0.0a2'
```

Extras can be combined, such as `'.[acceleration,bayesian]'` for an editable
source install. Optional backends have their own Python and platform
requirements; let the installer resolve compatible versions.

The base pip installation writes HTML and SVG directly. Neither format
requires CairoSVG or native Cairo. The viewer chooses from its installed fonts.
For full PNG and PDF support, the pip `export` extra installs CairoSVG.
Install the native Cairo library separately using the
[CairoSVG installation instructions](https://cairosvg.org/documentation/#installation)
for your platform. See [Saving figures](rendering.md) for backend selection and
format details.

RAxML-NG is a separately installed executable used by the external inference
adapter. The `external` extra installs ipcoal; it does not install RAxML-NG.
See the [adapter reference](reference/toytree-external.md#toytree.external.raxml_ng_infer)
for executable selection and usage.

## Check the active environment

Run these commands with the same interpreter used by your script or notebook:

```bash
python -c "import sys, toytree; print(sys.executable); print(toytree.__version__); print(toytree.__file__)"
python -m pip check
toytree --help
```

The reported path identifies the installed package or editable checkout.
In Jupyter, select the kernel for that environment and restart it after changing
dependencies.

### Check PNG and PDF export

Starting in 4.0.0a2, you can check whether Cairo can render the characters
in a tip label. Run the check in the same environment you use for drawing.

```python
import toytree
```

```python
report = toytree.io.check_export_dependencies(text="Taxon_1")
```

```python
print(report)
```

If `ok` is false, read `errors`. A font can produce boxes for unsupported
letters even when both files open. Check `missing_glyphs` and try a font
that covers those characters. The check uses Helvetica by default, as in
tree drawings. Supply `font_family` to test another font.

On Linux, another environment's Fontconfig cache can cause even ordinary
letters to appear as boxes. Starting in 4.0.0a2, toytree uses the conda
environment's own font lookup before the first Cairo export when the
environment cache is writable. If boxes persist, or if you use 4.0.0a1,
activate the affected conda environment and run:

```bash
XDG_CACHE_HOME="$CONDA_PREFIX/.cache" "$CONDA_PREFIX/bin/fc-cache" -f
```

Restart Python or the notebook kernel and export the figure again.

## Build the documentation locally

From the root of the source checkout:

```bash
python -m pip install -e '.[docs]'
python docs/build_docs.py
python -m http.server 8000 --bind 127.0.0.1 --directory site
```

Open `http://localhost:8000/`. The builder combines the tutorials, public API
reference, and agent-readable exports. It reuses saved tutorial outputs rather
than executing notebooks. These commands build and serve a local preview;
they do not deploy the website.
