# Docs workflow

Install the local docs toolchain from the repository root:

```bash
python -m pip install -e '.[docs]'
```

Docs source layout:

- `docs/src/`: canonical notebook sources
- `docs/pages/`: published Markdown pages and published static assets
- `docs/pages/css/`: site styling
- `docs/pages/javascripts/`: site JavaScript
- `docs/pages/assets/`: static assets
- `docs/api_sections.json`: public API sections and tutorial links
- `build/api-reference/`: generated API reference and staged website inputs (ignored)

Build the tutorials and API reference together, then preview the staged site:

```bash
python docs/build_docs.py
python -m zensical serve -f build/api-reference/mkdocs.yml
```

The preview uses staged copies. After editing sources or docstrings, stop the
preview, rebuild, and restart it. For live editing of manual pages, use
`python -m zensical serve -f mkdocs.yml`. See [API reference generation](API_REFERENCE.md)
for the public API inventory, expanded Markdown, JSON, and `llms.txt` outputs.
Generated API files stay out of Git and package downloads.

Execute notebooks and publish Markdown pages:

```bash
python docs/nb_to_md.py quick_guide parse_trees
python docs/nb_to_md.py --all
python docs/nb_to_md.py --no-execute quick_guide
```

Each notebook in `docs/src/<name>.ipynb` is paired with the generated page
`docs/pages/<name>.md`. The pairing is automated by `docs/nb_to_md.py`; use a
list of notebook stems for selected pages or `--all` for every source notebook.
Both the notebook and generated Markdown page are committed.

The publisher executes a temporary copy and saves its outputs back to the
canonical notebook after Markdown conversion succeeds. Use `--no-execute` for
prose-only edits to preserve those outputs. If notebooks were executed separately,
publish their saved outputs without repeating the network requests:

```bash
python -m nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.timeout=180 \
    docs/src/otol.ipynb docs/src/otol-names.ipynb docs/src/otol-api.ipynb \
    docs/src/otol-trees.ipynb docs/src/otol-timetree.ipynb
python docs/nb_to_md.py --no-execute \
    otol otol-names otol-api otol-trees otol-timetree
```

Only publish after execution succeeds. Review output tables, figures, and any
warnings in both the notebooks and the built site. OTOL examples require network
access to OpenTree and TimeTree; their live results can change as those services
are updated. Explicitly labeled synthetic troubleshooting examples are the
exception, not replacements for executing the live examples.

The reusable CI/release workflow builds tutorials from committed Markdown and generates
the API reference from public exports and source docstrings. It does not
execute notebooks or regenerate paired pages: notebook execution can be slow,
may require optional scientific dependencies, and should be reviewed as a
normal source diff before publication. Tag pushes validate candidates without
publishing. Prerelease docs remain downloadable build artifacts; only an explicitly
approved final release can deploy to the stable site. See
[release preparation](../.github/RELEASING.md) for the publication gates.

For inference notebook drawings, follow the manually curated examples in
`docs/src/drawing-basics.ipynb`, `anno-add-tip-text.ipynb`,
`anno-add-tip-tiles.ipynb`, `anno-add-tip-bars.ipynb`, and
`anno-add-tip-paths.ipynb`. Capture the objects returned by `tree.draw()` when
adding annotations, and let Toyplot’s default HTML autorendering display newly
created canvases at the end of the cell. Use semicolons to suppress returned
Marks where helpful. Explicit IPython display imports/calls or a final `canvas`
expression are unnecessary. Prefer labeled trait tiles and quantitative bars
with their own data scale when they make the observations easier to interpret.
Keep the curated source notebooks intact when using them as style references.

To execute notebooks that export PNG or PDF (including `rendering.ipynb`),
install `.[docs,export]` into the environment used by the notebook kernel.
Check `sys.executable` and `import cairosvg` there when an unexpected ReportLab
fallback occurs. Running `nbconvert` from a different environment does not
guarantee that the notebook’s selected kernel uses the same interpreter.

## CLI workflow guides

The six CLI guides and the cookbook routing page are canonical Markdown files
in `docs/` (`command-line.md` and `cli-*.md`). Edit these sources, then synchronize
their published copies and shared downloads:

```bash
python docs/cli_docs.py
python docs/cli_docs.py --check
```

When changing executable examples or inputs, run them in fresh temporary
working directories and regenerate the annotated trees, two SVG previews, and
selected table output from those commands:

```bash
python docs/cli_docs.py --examples --refresh-assets
python -m pytest tests/cli/test_cli_documentation.py
python docs/build_docs.py
python docs/cli_docs.py --check --links site
```

`docs/cli-assets/` contains the canonical input files and generated downloads;
the publisher copies them to `docs/pages/cli-assets/`. SVG identifiers are
normalized deterministically while retaining distinct references. The test
suite reads executable blocks directly from the guides, compares data and
metadata, checks result bundles and replayed graphics, and retains legacy
section anchors. Build the site after publishing and review these pages at
wide and narrow widths. Link-only notebook edits use `--no-execute` as above.

CLI help workflow destinations are defined in `toytree/cli/_help_links.py`.
When moving a guide section, update those destinations as well as Markdown
links. The link check above validates URLs from rendered CLI help against the
built pages, including nested commands and compatibility routes.
