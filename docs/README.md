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

Build and serve the docs locally:

```bash
python -m zensical build -f mkdocs.yml
python -m zensical serve -f mkdocs.yml
```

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

For finalized notebooks, save executed outputs in the canonical source as well.
The normal publisher executes a temporary copy and does not update source output
cells. For example, refresh all OTOL source notebooks, then publish their saved
outputs without repeating the network requests:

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

The GitHub Pages action builds Zensical from committed Markdown. It does not
execute notebooks or regenerate paired pages: notebook execution can be slow,
may require optional scientific dependencies, and should be reviewed as a
normal source diff before publication.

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
