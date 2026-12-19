# Numeric range-mapping hardening

This record covers `get_range_mapped_values`, the module and bound-tree
`get_range_mapped_feature`, drawing/annotation numeric feature mappings, and
figure-specification validation. Color mapping and new scaling algorithms are
outside this pass.

## Contracts

- Actual real numeric observations are required. Booleans, strings, complex
  values and infinities are rejected before numeric conversion. Python/NumPy
  integers retain their distinctions before normalization. Missing attributes,
  None, NaN, and pandas missing sentinels share the output replacement policy.
- Output endpoints and replacements must be finite plotting coordinates.
  Constants map to the midpoint; reversed and equal endpoints are supported.
  Empty input is not missing input, including with `nan_value=None`.
- Categorical/probability metadata is respected on both named features and
  Series. Explicitly transformed plain numeric sequences are the opt-in route
  for intentionally visualizing a scalar derived from those features.
- Series labels are unique, nonnegative integer node indices. No label coercion
  is performed. All observations and index capacity are checked before dense
  allocation; gaps use the missing replacement. Sparse indices can still require
  large dense arrays, so callers should choose indices appropriate to their tree.
- Bare drawing feature names preserve raw values (missing values become zero).
  Tuples rescale measurements. Node-size tuples default to 5–20 and edge-width
  tuples to 2–5, regardless of the feature name. Masks do not redefine the domain.
- Mapping does not change source observations, metadata, state order, or trees.
  Outputs are float plotting coordinates, not an archival representation.

## Numerical evidence

The baseline passed 50 style tests, including eight mapper tests. Probes exposed
truncated fractional indices, discarded complex components, and an extreme-range
mapping that incorrectly sent zero in `[-1e308, 0, 1e308]` to the lower endpoint.

The expanded style suite passes **187 tests**, including **137 new cases**.
Independent Fraction-based reference calculations cover adjacent input floats,
subnormals, large positive and negative magnitudes, integers above 2**53 and above
float range, mixed numeric observations, and a seeded corpus of floating-point
bit patterns. Assertions check exact extrema, finite/bounded coordinates,
monotonicity, numerical warnings, and reference agreement. Float-coordinate
rounding is allowed; source data are not rounded or modified.

Interpolation is vectorized for ordinary values. Exceptional integer precision,
extended floating precision, collapsed ratios, and cancellation use exact scalar
interpolation before final float conversion. Same-sign output bounds use an
endpoint-difference formula: a weighted-sum formula produced 31 descending steps
when projecting 1,001 sorted values between adjacent representable outputs.
Regression tests now require monotonicity and agreement with exact rounding in
that case.

## Integration evidence

The final regression groups passed **2,436 tests**:

- **1,873** style, data, I/O, and drawing tests, with eight existing threshold-chain
  diagnostic warnings.
- **563** CLI drawing/rendering/annotation, lazy-import, and MultiTree hardening tests.

A final **364-test** style/figure/lazy-import follow-up also passed, including an
additional regression for oversized integer output endpoints in JSON mappings.
The schema now reports a validation error rather than leaking a float-conversion
OverflowError. Ruff and the scoped whitespace checks passed.

A broader exploratory run exposed eleven existing figure-validation failures:
shared validation helpers existed but were not called before input reads or
specification publication. Those helpers are now connected, preserving declarative
instructions while validating tree-dependent values without creating a canvas.
The targeted follow-up passed 338 tests without changing the existing assertions.
One combined rerun was externally terminated before completion; the two final
regression groups above were run to successful completion separately.

Reproduce:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/style tests/data tests/io tests/drawing -q
OPENBLAS_NUM_THREADS=1 python -m pytest \
  tests/cli/test_draw_cli.py tests/cli/test_draw_cli_validation.py \
  tests/cli/test_draw_hardening.py tests/cli/test_render_cli.py \
  tests/cli/test_figure_pipeline.py tests/cli/test_annotate_cli.py \
  tests/cli/test_annotate_hardening.py tests/cli/test_annotation_layers.py \
  tests/cli/test_cli_lazy_imports.py tests/core/test_multitree_hardening.py -q
```

The canonical range-mapping notebook was executed and regenerated. Drawing-options
changes are prose-only and retain previously executed outputs. The documentation
build succeeded. Browser inspection verified the updated content; the new annotation
figure was also rendered directly from the saved SVG and visually inspected.
Hidden-browser screenshots did not reliably paint the page, so they are not evidence
of a complete responsive visual review. No stylesheet changes were made. All 369 local article links, assets, and fragment
targets on the two affected tutorial pages resolved.
