# CLI transport preservation and performance

See [CLI export hardening](io-hardening.md) for the October 2026 atomic-output,
validation, and discovery changes. The historical performance studies below
retain their original scope and results.

> Historical comparison: binary CLI transport has since been removed. All CLI
> tree pipelines now use metadata-preserving Newick. Native Python transport
> helpers remain available for these serialization measurements.

The CLI stream is version-2 metadata-preserving Newick. Current preservation
and performance checks run with:

```bash
TOYTREE_RUN_PERF_TESTS=1 python -m pytest -q -s \
  tests/cli/test_metadata_transport_policy.py \
  tests/cli/test_text_transport_only.py tests/cli/test_metadata_transport_perf.py
```

The current benchmark tests 100- and 500-tip trees, checks each pipeline against
equivalent Python operations, and reports text timings without a speed threshold.
The latest run is retained in `text-only-results.json`. All 1,240 CLI, I/O,
metadata, and selected reconstruction tests passed (one optional CairoSVG test
was skipped); the documentation build and 458 local content links also passed.
The comparison below is retained as historical evidence for removing the binary
option. Its archived test source requires a checkout predating CLI removal; copy
it to a `.py` test file in that checkout before running the historical command.

## Historical reproduction

```bash
python -m pytest -q tests/cli/test_metadata_transport_policy.py \
  tests/io/test_metadata_roundtrip.py tests/io/test_metadata_schema.py

TOYTREE_RUN_PERF_TESTS=1 python -m pytest -q -s \
  validation/cli_transport/legacy_binary_pipeline_benchmark.py.txt
```

The benchmark uses 100-tip and 10,000-tip unit trees generated with seed 123.
Each size is tested without extra features and with edge rates, numeric-looking
string groups, and distinct three-state probability vectors on all nodes.
Scientific metadata includes edge ownership, notes, and state order.

Both paths read the same metadata-containing input and end with the same
metadata-containing text. Between those endpoints, the three commands root on
`r0`, reroot on `r1`, and unroot. Only the first two producers receive `-b` in the
binary case. The measurement includes process startup, operations, serialization,
and pipe transfer. A warm-up precedes three measured repetitions in alternating
order. Every final output is checked for exact equality with the text baseline.

`TOYTREE_PERF_SMALL_TIPS`, `TOYTREE_PERF_LARGE_TIPS`, and `TOYTREE_PERF_REPS`
override the case sizes and repetition count. Pytest writes a JSON report into
its temporary directory and prints that path. `results.json` retains the run
before metadata serialization was optimized. `optimized-results.json` records
the subsequent comparison using five repetitions per mode; dependency versions
and all individual timings are included in both records. Reproduce the latter
with `TOYTREE_PERF_REPS=5` added to the benchmark command.

These timings describe inexpensive tree operations, where transport is a large
fraction of runtime. They do not predict speedups for pipelines dominated by
inference, or guarantee identical timings on other computers. The benchmark
uses the same source tree and final text format for both transports. The
optimized writer validates source values and any changed encoded interpretation
directly for its default syntax; unusual syntax and explicit formatting retain
the parser audit. Public parsing continues to validate all inputs.

## Comparison after serialization optimizations

These measurements precede metadata compaction. See the
[compact metadata benchmark](../compact_metadata/README.md) for the subsequent
same-session comparison of serialization, parsing, and payload size at 10,000
and 50,000 tips. Its in-process timings have a different scope from the pipeline
measurements below.

The [early-omission writer benchmark](../compact_metadata/writer-optimization.md)
also measures 100- and 500-tip pipelines to assess typical workloads, rather
than choosing transport based primarily on large-tree speed ratios.

Five alternating repetitions per mode, with identical metadata-containing
input and final output, gave these median end-to-end times:

| Tree | Metadata Newick | Binary intermediates | Text / binary |
| --- | ---: | ---: | ---: |
| 100 tips, basic | 0.920 s | 0.887 s | 1.04 |
| 100 tips, annotated | 0.982 s | 0.963 s | 1.02 |
| 10,000 tips, basic | 4.388 s | 2.687 s | 1.63 |
| 10,000 tips, annotated | 8.187 s | 5.523 s | 1.48 |

All output comparisons passed. Binary's relative advantage at 10,000 tips
has narrowed from 2.11/2.27 times in the earlier basic/annotated cases to
1.63/1.48 times. It still saves about 39%/33% of elapsed time on these large
cases. The small-tree timing ranges overlap; their 2–4% median differences
are not a compelling reason to select binary. Some large-tree samples also
show host-load variation; all repetitions are retained in the JSON record.

The earlier recommendation to retain binary as an advanced CLI option is
superseded by the typical-workload measurements linked above. The annotated
source payload was 6,281,310 bytes as text and 2,468,681 bytes as binary;
these are uncompressed source sizes, not total pipeline traffic.

## Preservation contract

The CLI checks compare ordered structural positions, lengths, names, feature
presence, values, and scientific metadata with equivalent Python operations.
They cover text input/output, rejection of removed binary transport, sparse and root-only
features, strings that resemble numbers, nested containers, probability-vector
list/tuple identities, deliberate exports through `io`, and executable guide
examples including figure rendering.

Text normalizes NumPy values and missing sentinels to the supported transport
representations. Metadata describes serialized features; an unused source-feature
declaration on a consensus result is not itself serialized. Binary can retain
richer native representations. Older version-1 text probability rows retain
their legacy tuple normalization.
