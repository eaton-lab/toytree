# Compact DNA Alignment validation

## Supported foundation

`toytree.Alignment` owns uppercase ASCII DNA in an immutable bytes-backed,
contiguous NumPy uint8 matrix: exactly one byte per stored character. Names and
FASTA descriptions are immutable tuples. Public array/DataFrame conversions and
row/site selections are independent data. The object retains partial IUPAC codes,
N, gap, question mark, and period separately; inference applies its own observation
policy through byte lookup tables. No inference imports are needed to construct,
preview, select, or read an alignment.

Input mappings, character arrays (including S1 byte arrays), and DataFrames use
the shared unique/nonempty taxon-label validator. One sequence is allowed for
storage and evaluation; each inference routine retains its own minimum taxon
requirement. Empty alignments and selections, unequal lengths, unsupported DNA
symbols, and duplicate/string-conversion-colliding names raise errors.

`read_alignment` supports UTF-8 paths, caller-owned text handles, and gzip paths.
FASTA identifiers use the first header token; descriptions remain separate.
PHYLIP formats are explicitly named:

- phylip-sequential
- phylip-interleaved
- phylip-relaxed-sequential
- phylip-relaxed-interleaved

Strict names occupy ten ASCII characters; relaxed identifiers are whitespace
delimited. Continuation segments are unlabeled. Repeated continuation labels,
header options, multiple datasets, and period shorthand are outside the supported
dialects. Only FASTA is autodetected. Writers validate representability before
opening the destination; they do not silently truncate names or convert periods.
FASTA retains descriptions; PHYLIP exports identifiers and sequences only.

The simulator's `return_type="alignment"` is opt-in. Its default dictionary and
its `full=True` ancestor table remain unchanged. Bootstrap resampling now selects
columns directly instead of rebuilding string dictionaries at every replicate.

## Tests and independent expectations

`tests/core/test_alignment.py` contains 60 cases covering:

- Input kinds, scalar-name collisions, preserved symbols, immutable ownership,
  independent conversions, reordered taxa, Boolean masks, slices, repeated sites,
  and rejection of unsigned indices that would overflow signed indexing.
- All five file formats through strings, text handles, paths, and gzip paths;
  separately hand-written fixtures exercise wrapped sequential and interleaved
  layouts, rather than relying only on writer/reader agreement.
- FASTA descriptions, CRLF, duplicate IDs, empty/unequal records, malformed PHYLIP
  dimensions, short blocks, trailing data, invalid symbols, and strict-name limits.
- Bounded text/HTML previews, escaped identifiers, and a check that rendering
  cannot call full-data conversion methods. HTML uses accessible table roles and
  one scroll container, without scripts, external assets, or full-data scans.
- All analytical distance models under both deletion and ambiguity policies,
  comparing full output tables to the pre-existing mapping inputs.
- Likelihood distances, whole-tree evaluation, sequence length fitting, simulator
  dictionary/object equivalence, and unchanged simulated ancestral tables.
- An independent reconstruction of the previous seeded dictionary bootstrap loop,
  comparing each resulting tree and support denominator, plus failed-replicate
  accounting for sparse data.

The complete inference, distance, core, rooting-hardening, and existing discrete
simulation regression run returned **985 passed, 1 skipped, 1 unrelated existing
failure**. The failure remains
`TestToyTreeNodeMethods::test_node_height`, which requests a child height above
its parent and fails the existing validator. Alien-tree tests remain explicitly
skipped pending redesign. New source/test files pass Ruff checks.

## Reproducible memory and runtime benchmark

Run with a single BLAS thread:

```bash
OPENBLAS_NUM_THREADS=1 python validation/alignment/benchmark.py
python -m pytest tests/core/test_alignment.py
```

The benchmark uses independent subprocesses for 10 × 1,000, 100 × 10,000, and
1,000 × 100,000 alignments. It constructs independent lowercase input strings,
parses a temporary FASTA file, copies selected rows and columns, creates inference
codes, and renders both previews. Temporary files are removed. No large datasets
are committed; `benchmark.json` stores the actual measurements.

For **100 million characters**, the stored sequence buffer is **100,000,000 bytes**:

| Operation | Seconds |
| --- | ---: |
| Construction | 0.310 |
| Streaming FASTA writing | 0.562 |
| FASTA parsing | 0.937 |
| Copy half the taxa | 0.026 |
| Copy alternate sites | 0.151 |
| Inference encoding | 0.215 |
| Text preview | 0.00015 |
| HTML preview | 0.00019 |

Peak process RSS across this full case was **499,621,888 bytes**, including the
Python runtime, imported libraries, input strings, stored alignment, and temporary
copies. It is not a measurement of the final object alone or per-operation
allocation. The preview contains 786 text characters or 19,982 HTML characters,
remaining bounded independently of the alignment size. Timings are one-run local
measurements, not general throughput guarantees.

Parsing is in-memory, and conversions/selections can substantially increase peak
memory. Byte-lookup inference creates a separate encoded matrix. This release
does not provide disk-backed storage or out-of-core distance/inference algorithms;
quadratic pairwise inference costs are unaffected by compact storage alone.

## Documentation verification

The canonical `infer-alignments` notebook was executed, saved, and published using
`docs/nb_to_md.py`. Zensical builds successfully. Desktop and narrow visual checks
covered the colored preview, code, and right-facing comparison figure. Nested
scrollbars found during review were removed. The tutorial links to the existing
methods without undertaking the deferred module-wide reorganization.

Format references: [FASTA](https://www.ncbi.nlm.nih.gov/genbank/fastaformat/) and
[PHYLIP](https://phylipweb.github.io/phylip/doc/sequence.html).
