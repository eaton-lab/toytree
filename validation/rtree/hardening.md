# Simulation hardening and portable records

The pre-change simulation and CLI baseline passed 125 tests. Additional probes
showed that finite parameters could produce infinite branch lengths, and that
simulated rate records lacked edge ownership. This change preserves the models,
sampling defaults, and ordinary random-draw order while adding checked output
arithmetic and explicit data contracts.

## Contracts and evidence

- All eight public generators validate returned branch lengths and path geometry.
  Positive derived quantities that vanish or overflow raise actionable errors;
  legitimate zero-duration branches remain valid. The conditioned age inverse
  uses `expm1`/`log1p` and extended intermediates to avoid cancellation at small
  scales. Coalescent scales avoid an overflowing intermediate when the final
  mean waiting time is representable.
- Rate simulation owns six feature names within a selected namespace. Occupied
  attributes (including explicit nulls) and metadata-only declarations reject
  before sampling unless replacement is explicit. Replacement removes stale
  model-specific fields; prefixed simulation retains unrelated values and notes.
- Rates, durations, expected lengths, and endpoint records have edge ownership.
  Discrete categories preserve integer state order and rates/weights in metadata.
  Birth–death status flags remain Boolean node attributes; origin age is node data.
- These are original simulation records. Rooting transports edge annotations
  under its existing rules; it does not implement additive duration splitting,
  rate averaging, or endpoint reversal. The recommended workflow roots first.
- Deterministic invalid inputs and collisions leave a supplied Generator intact.
  Numerical failures after sampling may consume draws; input trees are unchanged.
- CLI schemas/listings are independent of scientific imports. Model controls
  and destination shapes are checked before reading or simulating. Complete
  serialization precedes atomic publication, and successful process statistics
  follow publication.

Tests compare public Python and CLI calls, exact typed metadata round trips,
root stems, sparse/null attributes, edge repolarization, finite arithmetic,
namespace replacement, same-path output, and injected serialization/replacement
failures. Existing metadata pipeline fixtures now request a separate simulation
prefix and additionally assert that their original rates and notes survive.
No scientific or round-trip assertions were removed.

## Reproduction

Use the development environment with `OPENBLAS_NUM_THREADS=1`:

```bash
python -m pytest tests/rtree tests/cli tests/io tests/mod/test_root*.py \
  tests/drawing tests/core/test_feature_metadata.py \
  tests/core/test_metadata_ownership.py tests/core/test_type_metadata.py -q
python validation/rtree/run_validation.py --mode confirmation \
  --output validation/rtree/results-hardening.json
python docs/nb_to_md.py random-trees rtree-branch-rates
python docs/cli_docs.py --examples
python -m zensical build -f mkdocs.yml
python docs/cli_docs.py --check --links site
```

Existing HyPhy integration tests require the configured HyPhy executable.
Notebook execution requires local Jupyter sockets.

## Reference run qualification

The first confirmation run passed all six scientific reference checks, but
failed the coalescent timing gate while running concurrently with the integration
suite and notebook execution. Its original results are retained in
`results-hardening-concurrent.json`. The timing threshold and statistical
assertions were not changed; an isolated confirmation run is recorded separately.

## Final results

- Final simulation, CLI, help, discovery, lazy-import, and prefix suite: **458 passed**.
- Broad CLI, simulation, I/O, rooting, drawing, and core metadata run: **3,412 passed**,
  one optional performance test skipped, and six failures from old collision
  fixtures or documentation publication still in progress. All six passed after
  the explicit-prefix fixture updates and publication. The targeted metadata
  policy rerun passed **46 tests**; pipeline/documentation/list integration passed
  **19 tests**. The unchanged scientific and round-trip assertions remain in place.
- The final isolated confirmation record, `results-hardening.json`, passes all
  seven groups: six scientific reference checks and the existing timing gate.
  The earlier concurrent timing failure remains recorded separately.
- Both changed canonical notebooks executed successfully and their pages were
  regenerated. The branch-rate grid now attaches its color scale through the
  tree held by the drawn MultiTree, honoring annotation identity checks while
  retaining the original figure style.
- Every CLI guide and rtree help example executed. Documentation built successfully;
  all **400** checked guide links, assets, incoming links, and help links resolved.
- Focused Ruff and whitespace checks passed.
