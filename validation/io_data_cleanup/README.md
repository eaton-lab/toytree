# I/O and feature-data cleanup

Implemented 2026-10-14. Nothing staged or committed.

## Recovery and scope

The complete tracked and nonignored untracked workspace before this pass is
saved in `/tmp/toytree-io-data-cleanup/before.tar.gz` (67 MB). The original index
patch is alongside it. This includes the previously pending inference, drawing,
PCM, and network changes. `file_manifest.json` records only snapshot-relative
changes from this pass; do not stage whole directories indiscriminately.
Frozen benchmark sources and historical validation records are unchanged.

## Organization and removal inventory

- Moved six private tree-I/O implementations into `io/src/trees`; public imports
  remain available. `moves.json` lists the old/new paths and active callers.
- Moved native transport implementation out of CLI into `io/src/transport`.
  CLI delegates to these helpers and retains its existing importable names.
- Split data metadata into ownership, validation, and schema/migration modules.
  Plain tree parsing still avoids NumPy, pandas, and plotting dependencies.
- Shared protected-token scanning between tree and network parsers. Removed
  the duplicate network scanner, unused NEXUS regexes, unused imports, the
  `_dict_aggregator` ad-hoc prototype, the superseded `replace_whitespace`
  wrapper, and the obsolete data-setting demonstration. Active code, tests,
  and runnable validation/notebook sources had no callers of the removed helpers.
- Removed redundant edge-registry assignments where topology commits now copy
  the complete authoritative metadata registry.

Developer guides: [I/O](../../toytree/io/ARCHITECTURE.md) and
[data](../../toytree/data/ARCHITECTURE.md).

## Behavior and migration

Metadata is authoritative for custom edge ownership. `edge_features` remains a
live set-like compatibility view; its usual mutations update the same registry.
`dist`/`support` are mandatory; intrinsic node/topology properties cannot become
edge features. Interpretation replacement or clearing preserves association
unless explicitly changed. `edge=True` remains supported and conflicting input
fails before mutation.

The supported behavioral tags are `association`, `state_labels`, and
`type`. Descriptions, provenance, units, and other annotations belong under
`notes` and have no computational effect. Unknown top-level tags now reject with
an actionable error. Legacy persisted descriptive keys migrate into notes;
ordinary new setter calls must use the new spelling. PCM's descriptive MCSE
component labels were moved into notes accordingly. Changing units in notes
does not convert feature values.

Native V3 saves ownership and feature metadata. V1/V2 still load; custom edge
associations absent from those old payloads cannot be recovered. Legacy full-tree
pickle state carries its old edge set into the registry; conflicting ownership
or descriptive keys fail. Native pickle remains a trusted-input format.

`ToyTree.write` and `MultiTree.write` accept `include_metadata=False`; True writes
an opt-in encoded JSON schema comment. MultiTree also supports NEXUS output.
Readers restore feature interpretation and ownership, including probability tuple
ordering. Notes must be JSON-compatible in text; native transport can retain
Python objects. Only emitted features receive schemas, numeric formatter
precision still applies, and nondefault NHX formats need matching reader options.
Inferred trees' JSON records now also carry feature metadata.

Default output has no schema envelope. Two intentional parsing/writing fixes:
quoted Newick labels and NEXUS translations retain punctuation/whitespace, and
record splitting respects quotes and comments even on one line. A numeric
single-tip name remains a tip name, not root support. These may change outputs
that previously lost information. Schema-preserving NEXUS writes literal labels,
so categorical name metadata is checked against final labels. All schema output
is validated before opening an existing destination file.

The canonical `core-data` tutorial and its generated page were updated, executed,
built with Zensical, and checked in the local browser at desktop and 720-pixel
widths. The tag table, ownership
rules, and text round-trip example are visible. Related broken links were fixed.
Other tutorials were left unchanged.

## Validation

Logs and reproducible probes are retained here.

- Baseline relevant suite: **800 passed, 1 optional performance test skipped**.
- Broad suite: **2,706 passed, 1 skipped, 1 pre-existing documentation failure**.
  Includes I/O, data, core, CLI, network, mod, style, drawing, color, PCM metadata,
  consensus, FBP/TBE, inference JSON, and distance/likelihood workflows.
- Final focused acceptance after subsequent edge-case fixes and removals:
  **969 passed, 1 optional performance test skipped**. A final rooting/topology
  subset separately passed **151 tests**; the metadata/consumer subset passed
  **282 tests**. These overlap; they are not additive test totals.
- The failure is
  `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`:
  the existing ultrametric notebook lacks the literal text `Compatibility only`.
  It also fails against the saved pre-change source and documentation. This pass
  does not change either file. See `logs/preexisting-failure.log`.
- Differential checks at 4, 16, and 128 tips preserve ordinary output, values,
  rooting, and unrooting. Native output differs only as expected because V3
  preserves edge ownership that V2 dropped. See `differential.json`.
- New tests cover atomic invalid-schema rejection, live set mutations, pandas
  ownership/copy isolation, metadata clearing, native versions, fixed intrinsic
  associations, JSON schema errors, ambiguous quoted names, adjacent records,
  NEXUS translation, numeric-looking categorical strings, probability tuples,
  custom internal labels, MultiTree schemas, and failed-write file preservation.
- Existing transfer-support tests verify FBP/TBE remain attached to their splits
  through rooting and unrooting. Inference JSON tests check exported schemas.
- A fresh wheel was built without dependency downloads and installed separately.
  `installed_probe.py` passed using Python `-I` both normally and with the optional
  Numba accelerator blocked from import. No acceleration dependency is
  needed for these paths. All public I/O/data callables resolve; old private I/O
  paths are absent. `public_api.json` records the signatures.
- I/O/data/CLI transport lint passes. The Git index matches the original patch.

## Performance

`benchmark.py` measures warmed 128-tip cases: five warmups, seven batches of
40 calls, medians below. Single-process timings on this machine are not broad
performance claims; raw samples are in `performance.json`.

| Operation | Before (ms) | After (ms) | Change |
| --- | ---: | ---: | ---: |
| Plain parse | 1.768 | 2.051 | +16.0% |
| Annotated parse | 2.792 | 2.785 | -0.3% |
| Plain write | 0.372 | 0.397 | +6.7% |
| Annotated write | 0.559 | 0.582 | +4.1% |
| Native write | 0.164 | 0.174 | +5.8% |
| Native read | 0.374 | 0.378 | +1.3% |
| Data read | 1.998 | 1.862 | -6.8% |
| Data assignment | 0.815 | 0.823 | +0.9% |

Initial writer/native overhead above 10% was investigated and reduced by removing
per-node imports and avoiding node-value scans for schemas that declare no state
interpretation. Plain parsing retains additional quote checks and whitespace
protection; its measured increase is about 0.28 ms at 128 tips. A one-record fast
path avoids rescanning protected comments just to split records. No metadata
validation was relaxed. Opt-in schema output deliberately reparses before writing
to reject inconsistent data; its additional cost is not included above.

## Suggested commit sequence and remaining issues

1. Relocate private modules, update all active imports, and remove obsolete
   helpers and duplicate scanners.
2. Introduce authoritative metadata ownership and validation, update topology
   commit sites and the PCM notes producer, and include their tests together.
3. Add V3 transport, opt-in Newick/NEXUS schemas, inference JSON metadata, parser
   fixes, and tests.
4. Add developer guides, the directly affected data tutorial, and these records.

Include the listed core, CLI, mod, network, inference JSON, and PCM integration
hunks. Exclude unrelated pending implementation/tutorial changes in those files.
The manifest is an audit of this pass, not a ready-to-stage list relative to HEAD.

No new correctness blocker was found. The pre-existing documentation assertion
still needs separate reconciliation before claiming a completely green broad
suite. Review the strict metadata vocabulary change and measured plain-parser
cost before release. Nothing was staged or committed.
