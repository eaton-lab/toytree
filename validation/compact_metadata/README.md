# Compact metadata Newick versus binary transport

> Historical comparison: binary CLI transport has since been removed. All CLI
> tree pipelines now use metadata-preserving Newick. Native Python transport
> helpers remain available for these serialization measurements.

This benchmark isolates serialization, parsing, and uncompressed payload size.
It compares the already-optimized verbose metadata writer from immediately
before compaction, the current compact writer, and current binary transport.
It does not modify production code or add another supported output format.

For the subsequent writer optimization, including 100- and 500-tip trees and
real CLI pipelines, see [early annotation omission](writer-optimization.md).
The measurements below describe the writer before that optimization.

## Reproduce

```bash
PYTHONPATH=. python validation/compact_metadata/benchmark.py \
  --sizes 10000 50000 --reps 5 \
  --output validation/compact_metadata/results.json
```

The script creates private AST copies of the current writer/codec/parser,
reversing only the compact built-in omission, readable string encoding, and
implied empty internal-name handling. The original serialization optimizations
remain active in both Newick modes. Assertions guard the transformations;
source SHA-256 digests identify the production code measured. The recreated
verbose 1,000- and 10,000-tip basic/annotated numeric outputs were independently
checked against the SHA-256 digests recorded in
`../metadata_serialization/final.json`.

Each case uses the same seed-123 unit tree and all stored features:

- **Basic:** names, lengths, default missing support; no extra features.
- **Annotated numeric groups:** the earlier benchmark's per-edge rate,
  numeric-looking string group, and varying three-state probability vector on
  every node, including scientific state order and rate metadata.
- **Annotated text groups:** the same annotated tree, but groups are readable
  category names (`forest`, `grassland`, `wetland`, `desert`).

There is one warm-up per operation/format and five timed repetitions, rotating
and reversing format order. Timings use `perf_counter`; cyclic GC is collected
before each timed operation and remains enabled during it. Serialization
includes UTF-8 encoding for Newick, so all serializers return bytes. Parsing
includes UTF-8 decoding, the public `toytree.tree` entrypoint, construction,
and validation. Binary uses the public transport functions, including their
metadata validation. Tree creation, explicit pre-trial GC, equality checks,
disk I/O, process startup, and tree operations are excluded.

Every format's warm-up round trip must reproduce exactly the canonical compact
serialization, including topology, names, support, selected feature values,
and scientific metadata. Every timed serialization is checked for identical
bytes; timed parses are checked for node count and metadata. All samples and
payload hashes are retained in `results.json`.

These are in-process I/O measurements, not end-to-end CLI pipeline timings.
They should not be compared directly with the earlier three-command pipeline
speedups in `../cli_transport/README.md`. Small timing differences can reflect
host load; the raw sample ranges are included for interpretation.

## Results (2026-10-17)

Measured on 13th Gen Intel(R) Core(TM) i7-1365U, Python 3.11.9, ToyTree 3.1.0.dev1. Times below are medians of five repetitions; MB means 1,000,000 bytes.

### Effect of compaction

Positive write changes mean slower writing. Parsing and size columns show reductions relative to the previous verbose encoding.

| Tips | Profile | Write time change | Parse time reduction | Payload reduction |
| ---: | --- | ---: | ---: | ---: |
| 10,000 | Basic | +4.5% | 48.2% | 77.3% |
| 10,000 | Annotated, numeric category strings | +9.2% | 11.8% | 24.8% |
| 10,000 | Annotated, readable category strings | +2.5% | 18.4% | 33.4% |
| 50,000 | Basic | +7.4% | 49.6% | 77.7% |
| 50,000 | Annotated, numeric category strings | +2.9% | 13.3% | 25.0% |
| 50,000 | Annotated, readable category strings | +7.4% | 16.8% | 33.5% |

### Absolute measurements

| Tips | Profile | Transport | Write (s) | Parse (s) | Size (MB) |
| ---: | --- | --- | ---: | ---: | ---: |
| 10,000 | Basic | verbose | 0.196 | 0.523 | 2.120 |
| 10,000 | Basic | compact | 0.204 | 0.271 | 0.482 |
| 10,000 | Basic | binary | 0.016 | 0.030 | 1.468 |
| 10,000 | Annotated, numeric category strings | verbose | 0.848 | 1.256 | 6.281 |
| 10,000 | Annotated, numeric category strings | compact | 0.926 | 1.107 | 4.724 |
| 10,000 | Annotated, numeric category strings | binary | 0.395 | 0.455 | 2.469 |
| 10,000 | Annotated, readable category strings | verbose | 0.852 | 1.255 | 6.521 |
| 10,000 | Annotated, readable category strings | compact | 0.874 | 1.025 | 4.344 |
| 10,000 | Annotated, readable category strings | binary | 0.372 | 0.456 | 2.429 |
| 50,000 | Basic | verbose | 1.080 | 3.069 | 10.655 |
| 50,000 | Basic | compact | 1.159 | 1.548 | 2.377 |
| 50,000 | Basic | binary | 0.105 | 0.549 | 7.458 |
| 50,000 | Annotated, numeric category strings | verbose | 5.704 | 8.520 | 31.544 |
| 50,000 | Annotated, numeric category strings | compact | 5.868 | 7.389 | 23.667 |
| 50,000 | Annotated, numeric category strings | binary | 2.419 | 3.052 | 12.459 |
| 50,000 | Annotated, readable category strings | verbose | 4.193 | 6.846 | 32.744 |
| 50,000 | Annotated, readable category strings | compact | 4.502 | 5.698 | 21.767 |
| 50,000 | Annotated, readable category strings | binary | 1.862 | 2.445 | 12.259 |

### Interpretation

Compaction improves parsing and size substantially, especially when names and missing support accounted for most annotations. Readable category strings further reduce the annotated payload. Numeric-looking strings still need typed encoding.

It does not improve serialization speed in this run: the medians increased by 2.5–9.2%. Several timing ranges overlap, and the 50,000-tip annotated numeric case showed noticeable variation, so small differences should not be treated as precise estimates. Output sizes are exact. Compare formats within each case; cross-case timing differences can reflect host conditions.

The current writer calls `_serialize_feature_value` before deciding whether `_represented_builtin` permits omitting an annotation. It therefore still encodes values that will be discarded and performs the additional omission checks. This is a plausible explanation for the lack of a write-time gain, based on code inspection, rather than a profiler attribution. Moving safe omission decisions ahead of encoding is a candidate for a separate optimization, retaining validation and explicit-formatter behavior. No production serialization code was changed for this benchmark.

For annotated trees, binary is about 2.3–2.4 times faster than compact Newick for both writing and parsing at both sizes. At 50,000 tips, basic-tree binary writing is 11.0 times faster and parsing 2.8 times faster. Those are operation ratios, not whole-pipeline speedups.

Compact basic Newick is now smaller than binary: 2.38 MB versus 7.46 MB at 50,000 tips. For annotated trees, binary remains smaller: 12.26–12.46 MB versus 21.77–23.67 MB. These are uncompressed sizes.

Keep metadata-preserving Newick as the standard exchange format and binary as an advanced option for long pipelines on very large trees. Both retained the fixture data and scientific metadata exactly; every warm-up passed canonical round-trip equality, and all timed outputs passed their checks.

[Raw samples and environment](results.json) · [Benchmark script](benchmark.py)
