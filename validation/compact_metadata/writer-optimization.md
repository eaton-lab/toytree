# Skip redundant annotations before encoding

> Historical comparison: binary CLI transport has since been removed. All CLI
> tree pipelines now use metadata-preserving Newick. Native Python transport
> helpers remain available for these serialization measurements.

The metadata writer now recognizes native names and missing support before
calling the value codec. Finite internal support also bypasses the codec when
automatic label and feature formatting preserve the same float, including the
sign of zero. Exported-feature tracking and source metadata validation remain
active even when no comment is needed.

Explicit formatting, numeric omission, label suffixes, nonfinite support,
terminal support, alternate internal labels, and non-native value types retain
the appropriate existing checks. The output grammar and serialized bytes are
unchanged. Parsing is unchanged.

## Reproduce

Run the benchmarks sequentially to avoid competing workloads. The archived CLI
comparison requires a checkout predating binary CLI removal; copy its `.py.txt`
source to a `.py` test file there. The current text-only benchmark is
`tests/cli/test_metadata_transport_perf.py`.

```bash
PYTHONPATH=. python validation/compact_metadata/benchmark.py \
  --sizes 100 500 10000 50000 --reps 5 \
  --reference before-early-omission \
  --output validation/compact_metadata/writer-results.json

TOYTREE_RUN_PERF_TESTS=1 TOYTREE_PERF_SMALL_TIPS=100 \
TOYTREE_PERF_LARGE_TIPS=500 TOYTREE_PERF_REPS=5 \
  python -m pytest -q -s validation/cli_transport/legacy_binary_pipeline_benchmark.py.txt
```

The first benchmark uses the same fixtures and timing protocol as the
[compaction benchmark](README.md). The `before` reference is a private AST copy
of the current writer with only the early helper and early branch removed.
Before running, this reconstructed module was checked to be AST-identical to
the pre-optimization source saved before editing (apart from removing its API
registration decorator). No production files are swapped during measurements.

Every fixture must produce identical bytes with the old and new writers. All
three transports must restore the same canonical tree serialization, and all
timed outputs are checked. Times include encoding/decoding; explicit GC, fixture
construction, and equality checks are outside the measured intervals. Raw
samples, source hashes, sizes, and environment details are retained in
`writer-results.json`.

The second benchmark includes real CLI startup, rooting operations, and pipes.
Both modes read the same metadata Newick and finish with metadata Newick. Only
the two intermediate streams differ. It alternates five runs per mode after
warm-up and checks every final output for exact text/binary parity. Its copied
report is `writer-pipeline-results.json`.

## Correctness coverage

Regression tests prove that redundant builtins never reach the serializer,
while required names/support still do. They cover Newick and NEXUS, explicit
formatters and `None`, signed zero, finite support, infinities, terminal support,
custom label suffixes, single-node trees, builtin metadata retention, invalid
source metadata, unsupported scalar subclasses, and failure without destination
modification. Invalid UTF-8 names still fail before publication even when their
annotations would otherwise be skipped. Existing I/O tests also check an exact
float bit-pattern corpus,
typed containers, normalization, public parsing, MultiTree, and metadata schemas.

The CLI import test now requires the smaller import set: basic metadata output
no longer imports the unused value codec. A stale missing-table error test now
uses `load-data --table`, preserving its original error assertions.

Validation: **1,181 passed, 2 skipped** across the complete I/O and CLI suites,
core feature/ownership/pandas metadata tests, and PCM state-label/threshold
metadata tests. Skips were optional CairoSVG export (dependency unavailable)
and the opt-in performance test, which is run separately for the measurements
below. Ruff passed on all changed Python files. Existing scientific mixing
warnings remain enabled.

```bash
python -m pytest -q tests/io tests/cli \
  tests/core/test_feature_metadata.py tests/core/test_metadata_ownership.py \
  tests/core/test_pandas_metadata.py tests/pcm/test_state_label_metadata.py \
  tests/pcm/test_threshold_metadata.py
```

## Workload interpretation

The user estimates that fewer than 1% of ToyTree operations involve more than
500 tips. This is a workload assumption supplied by the user, not measured
telemetry. Therefore the 100- and 500-tip cases and actual pipeline elapsed
times carry more weight than the large-tree microbenchmark ratios.

The annotated fixtures store a rate, category, and probability vector on every
node; they represent heavier transport than basic trees, not an estimate of the
average user's annotation density. Inference-heavy commands will dilute
transport savings further. Long pipelines can accumulate small per-command
savings, but per-operation speed ratios are not whole-pipeline speedups.

## Measured writer results

Measured on 13th Gen Intel(R) Core(TM) i7-1365U, Python 3.11.9, ToyTree 3.1.0.dev1. These are medians of five interleaved repetitions, in milliseconds.

| Tips | Profile | Before (ms) | After (ms) | Writing time reduction | Binary (ms) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 100 | Basic | 2.62 | 0.87 | 67.0% | 0.23 |
| 100 | Annotated, numeric strings | 9.06 | 7.81 | 13.7% | 4.01 |
| 100 | Annotated, readable strings | 8.82 | 7.68 | 12.9% | 4.49 |
| 500 | Basic | 10.52 | 3.49 | 66.8% | 0.91 |
| 500 | Annotated, numeric strings | 39.89 | 35.00 | 12.3% | 17.31 |
| 500 | Annotated, readable strings | 40.33 | 34.43 | 14.6% | 18.03 |
| 10,000 | Basic | 195.65 | 59.94 | 69.4% | 17.04 |
| 10,000 | Annotated, numeric strings | 909.27 | 782.93 | 13.9% | 381.28 |
| 10,000 | Annotated, readable strings | 892.40 | 745.39 | 16.5% | 377.22 |
| 50,000 | Basic | 1024.31 | 320.04 | 68.8% | 98.64 |
| 50,000 | Annotated, numeric strings | 4510.59 | 3840.46 | 14.9% | 1877.62 |
| 50,000 | Annotated, readable strings | 4330.19 | 3639.75 | 15.9% | 1839.61 |

Basic-tree writing takes 67–69% less time; annotated-tree writing takes 12–16% less time (rounded). The speedup is present at typical tree sizes as well as at 10,000 and 50,000 tips. Per-case sample ranges are in the raw report; small percentage differences between cases should not be interpreted as precise scaling effects.

All 12 old/new writer pairs have identical payload hashes. The six large-tree payload hashes also match the preceding compaction benchmark exactly. Production source hashes were checked against the measured code after the run. Parsing and sizes have not changed; fluctuations between the two identical-Newick parsing timings are measurement variation.

### Current parsing and sizes

| Tips | Profile | Newick parse (ms) | Binary parse (ms) | Newick bytes | Binary bytes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 100 | Basic | 2.40 | 0.38 | 4,089 | 13,993 |
| 100 | Annotated, numeric strings | 10.55 | 4.27 | 46,465 | 24,161 |
| 100 | Annotated, readable strings | 10.32 | 4.60 | 42,685 | 23,777 |
| 500 | Basic | 10.91 | 1.48 | 23,635 | 72,195 |
| 500 | Annotated, numeric strings | 48.29 | 17.98 | 235,889 | 122,369 |
| 500 | Annotated, readable strings | 46.24 | 18.16 | 216,909 | 120,367 |
| 10,000 | Basic | 241.66 | 30.89 | 482,021 | 1,468,360 |
| 10,000 | Annotated, numeric strings | 1151.78 | 474.72 | 4,723,603 | 2,468,681 |
| 10,000 | Annotated, readable strings | 1056.14 | 451.46 | 4,343,623 | 2,428,679 |
| 50,000 | Basic | 1532.87 | 561.28 | 2,377,325 | 7,458,087 |
| 50,000 | Annotated, numeric strings | 5754.22 | 2359.76 | 23,666,610 | 12,458,948 |
| 50,000 | Annotated, readable strings | 5574.59 | 2419.72 | 21,766,630 | 12,258,931 |

## Typical-size CLI pipelines

Five interleaved repetitions per mode after warm-up; wall time includes three CLI processes, two rooting operations and unrooting. Every final output matched exactly.

| Tips | Data | Metadata Newick (s) | Binary intermediates (s) | Binary saving (ms) | Time reduction |
| ---: | --- | ---: | ---: | ---: | ---: |
| 100 | Basic | 0.884 | 0.861 | 24.0 | 2.7% |
| 100 | Annotated | 1.126 | 1.105 | 20.8 | 1.9% |
| 500 | Basic | 1.135 | 1.086 | 48.8 | 4.3% |
| 500 | Annotated | 1.335 | 1.271 | 64.6 | 4.8% |

Binary saved 21–65 milliseconds over the complete three-command pipeline, or about 2–5%. The 100-tip timing ranges overlap. The 500-tip ranges did not overlap in this run, but the absolute savings remain small. These are descriptive timings on one host, not significance tests or a measured distribution of user workloads.

Given the user-supplied estimate that more than 99% of operations involve at most 500 tips, typical performance provides little reason to choose binary. Metadata-preserving Newick remains the recommended default. These results subsequently informed the decision to remove binary CLI transport. The current CLI uses metadata-preserving Newick consistently, including for long pipelines.

The opt-in pipeline benchmark passed separately (1 test), in addition to the 1,181-test correctness run.

[Core raw timings](writer-results.json) · [Pipeline raw timings](writer-pipeline-results.json) · [Reproducible benchmark](benchmark.py)
