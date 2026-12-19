# Feature color-mapping hardening

This record covers the module and bound-tree feature/value color helpers, shared
drawing validation, annotation mapping snapshots, legends, continuous scales,
and declarative figure replay. Public signatures and CLI commands are unchanged.

## Contracts and intentional changes

- Real numeric observations and strings are distinct. Numeric-looking strings
  remain categorical; mixed string/numeric observations, Boolean and complex
  values, infinity, nested containers, mappings, and unordered collections fail.
  Nullable numeric Series remain quantitative. Absent attributes, None, NaN, and
  pandas missing sentinels are missing observations.
- Tree features are read without pandas inference. Native category identities
  survive mapping; labels become text only in the displayed key. Scientific
  metadata and pandas categorical order include unused states. Without states,
  strings sort lexically and numeric categories numerically. Pandas real-valued
  category identities are supported without broadening scientific state metadata.
  Probability vectors need scalar extraction/summary or pie markers.
- Series labels must be actual unique nonnegative integers. Values and index
  capacity are validated before dense allocation; gaps use the missing policy.
  This is still a dense node-indexed result, so sparse high indices require memory.
- Explicit bounds take precedence over copied-map endpoints, then observed bounds.
  Explicit/configured domains must increase. Automatic constants use the midpoint;
  fixed domains clip at their endpoints. Missing replacements never expand domains.
  Empty inputs validate arguments and return the standard empty structured RGBA
  array. All-missing inputs do not invent a domain.
- Palettes must contain enough colors for all categories. No extra transparent
  slot is appended. Missing categorical replacements are in-range integer indices;
  continuous replacements are numeric coordinates. Default missing colors are
  transparent. Reusable maps, palettes, source values, and metadata are unchanged.
- Reversal operates on colors across named maps, continuous map objects, palettes,
  and categorical maps. Custom stops and valid centers are preserved. Annotation
  snapshots retain full domains, state order, assigned colors, and missingness,
  independently of display masks or later tree edits.
- Drawing bare feature names respect categorical declarations, even when states
  are CSS color names. Undeclared literal colors retain their existing behavior.
  Mapping tuples reject malformed and excess arguments. Figure discovery remains
  independent of plotting imports; replay shares the same mapping validation.

## Numerical evidence

The initial focused baseline passed 61 tests. Reproductions identified silent
numeric-string/category coercion, fractional Series indices, nullable numeric
fallback, lost large-integer distinctions, overflowing finite spans, appended
transparent palette entries, mutated map domains, and ignored reversal routes.

The new tests use independent `fractions.Fraction` normalization before evaluating
the same color curve on unit coordinates. They cover adjacent floats, subnormals,
extreme finite magnitudes, integers beyond float precision and range, and mixed
numeric representations. Assertions compare RGBA channels and reject numerical
warnings. Range-mapping tests remain unchanged and passing.

Continuous mapping reuses stable range normalization and exact fallback. Scales
sample exact intermediate measurement positions before evaluating the curve,
preventing stepped gradients when intermediate floats cannot be represented.
Tick locations are sampled without overflowing spans, duplicate locations are
removed, and distinct ticks do not receive identical rounded default labels.
Scale domains whose endpoints lose precision on conversion to plotting coordinates
are rejected with guidance to rescale the feature.

## Regression results

- **2,588 tests passed**, covering color, style, data, metadata, I/O, all drawing
  tests, figure/annotation/draw/render CLI tests, lazy imports, and MultiTree
  hardening. Eight existing threshold-chain mixing warnings were retained.
- A final **112-test** follow-up passed after adding state-only metadata and
  specification-creation rejection coverage. The two new test files contain
  **102 regression cases**; no existing scientific assertions were weakened.
- Ruff passed for the changed mapping, validation, key, schema, and test modules.

Reproduce with the development environment's Python:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest \
  tests/color tests/style tests/data tests/core/test_pandas_metadata.py \
  tests/io tests/drawing tests/cli/test_figure_pipeline.py \
  tests/cli/test_annotate_cli.py tests/cli/test_annotate_hardening.py \
  tests/cli/test_annotation_layers.py tests/cli/test_draw_hardening.py \
  tests/cli/test_draw_cli.py tests/cli/test_draw_cli_validation.py \
  tests/cli/test_render_cli.py tests/cli/test_cli_lazy_imports.py \
  tests/core/test_multitree_hardening.py -q

python -m pytest tests/color/test_color_mapping_hardening.py \
  tests/drawing/test_color_mapping_integration.py tests/style/test_validator.py -q
```

The combined command includes the last two cases when rerun, so its total becomes
2,590. The observed 2,588-test run preceded that final focused follow-up.

## Documentation evidence

The canonical color-mapping, color-scale, and legend notebooks passed fresh-kernel
execution. Their existing demonstrations and figure dimensions were retained;
small constant and nullable-data examples were added. The pages were regenerated
and the Zensical build succeeded. Public helper/drawing/key docstrings, figure
schema descriptions, and changelog document the intentional behavior changes.

```bash
python -m nbconvert --to notebook --execute --inplace \
  docs/src/color-mapping.ipynb docs/src/anno-add-color-scale.ipynb \
  docs/src/anno-add-legend.ipynb --ExecutePreprocessor.timeout=180
python docs/nb_to_md.py --no-execute color-mapping anno-add-color-scale anno-add-legend
python -m zensical build -f mkdocs.yml
```

Publication checks resolved **798** article links, page assets, and fragment targets
across the mapping, key, and drawing-options pages. The drawing-options notebook has
only prose changes and reuses its saved outputs. Browser DOM inspection confirmed
the tutorial and responsive SVG sizing at a narrow viewport. Browser screenshot
capture returned blank images in this session, so visual figure inspection used
the ten original generated tutorial SVGs rendered by CairoSVG; labels, keys,
missing cells, and curated dimensions were checked in those renders. No mobile
screenshot review is claimed.
