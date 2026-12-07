---
section: Getting Started
---

# Installation

These instructions describe toytree 4.0, which requires **Python 3.10 or newer**.
4.0 is in development; the first alpha, `4.0.0a1`, is being prepared and has not
been published. The source version is currently `4.0.0.dev1`. Use the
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

These commands select a published release. They do not install the unpublished
4.0 development code. Conda-forge availability is separate from PyPI releases;
do not assume that an alpha published on PyPI is also available through conda.

## Work with the 4.0 source

Use a source checkout supplied for the 4.0 review. The development changes have
not yet been pushed; cloning the public default branch is not currently a way
to obtain this candidate.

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

## Install the alpha after publication

The following command is for use **after `4.0.0a1` is published**:

```bash
python -m pip install 'toytree==4.0.0a1'
```

Pinning the alpha version makes the intended installation explicit. Pip accepts
an explicitly requested prerelease; see its
[prerelease installation rules](https://pip.pypa.io/en/stable/cli/pip_install/#pre-release-versions).
Keep an existing 3.x analysis environment separate when evaluating 4.0.

## Dependencies and optional features

The base installation includes NumPy, SciPy, pandas, Toyplot (`>=2.1.0`),
Loguru, Requests, statsmodels, and wcwidth (`>=0.2.13`). Optional dependencies
are installed only when requested:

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

After the alpha is published, the equivalent package install will be:

```bash
python -m pip install 'toytree[export]==4.0.0a1'
```

Extras can be combined, such as `'.[acceleration,bayesian]'` for an editable
source install. Optional backends have their own Python and platform
requirements; let the installer resolve compatible versions.

HTML and SVG export do not require CairoSVG. PDF/PNG conversion also needs the
system Cairo library; consult the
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
