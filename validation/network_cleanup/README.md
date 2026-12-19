# Network cleanup and hardening

Completed 2026-10-14. Nothing was staged or committed.

## Scope and recovery

The pre-change tracked and nonignored untracked workspace is saved at
`/tmp/toytree-network-cleanup/pre-cleanup.tar.gz`, alongside the original
index patch and status. The snapshot includes the earlier inference, drawing,
and PCM work. This pass changes network code/tests, adds this validation record
and the network architecture guide, and removes two stale network descriptions
from the `utils` module docstring. Public tutorials remain unchanged.

See `file_manifest.json` for snapshot-relative changes and file hashes.

## Implementation and removals

- The public names and argument order remain `parse_network(newick,
  keep_src_edges=True)` and `AdmixtureEvent`. The return annotation now correctly
  says `(ToyTree, list[AdmixtureEvent])`, matching the existing container shape.
- `_newick.py` handles local input, protected tokenization, hybrid edge fields,
  and input validation. Tree construction and ordinary metadata remain owned
  by the shared Newick parser.
- Pair validation and directed-cycle detection precede tree edits. Both
  incoming hybrid edges are checked, including the one later removed.
- Major-parent selection uses inheritance probabilities instead of label length
  or the serialized child-bearing occurrence. Events report the removed edge's
  gamma, with `major_gamma` and `minor_length` recorded separately.
- `keep_src_edges=False`, formerly ignored, removes marker tips. True preserves
  the visualization convention of an auxiliary H1/H2/etc. terminal marker.
- Child transfers finish before event endpoints are resolved, including for
  nested hybrids. Unary attachment nodes remain explicit to preserve edge
  lengths without duplicating a shared hybrid edge across children.
- Removed unused gamma helpers, fake TypeVar class annotations, demonstration
  code, wildcard exports, and stale commented code.
- Removed `src/network.py`: it contained empty Network methods and commented
  older parsers. A short `src/experimental/README.md` retains the design ideas
  without exposing functions that silently return None. Repository searches
  found no active callers of that private module. No forwarding aliases added.

## Scientific contract and migration

Extended Newick repeats a hybrid node to encode its incoming edges; which
occurrence carries children is a serialization choice. The major displayed
parent is the edge with higher inheritance probability. See the primary
[PhyloNetworks description](https://academic.oup.com/mbe/article/34/12/3292/4103410)
and its [syntax documentation](https://juliaphylo.github.io/PhyloNetworks.jl/stable/man/introduction/).
These references inform semantics; no external implementation comparison was run.

The old three-test network suite had two passes and one failure. Its compatibility
adapter called a retained drawing-marker endpoint a major descendant, and the
failing test expected gamma 0.51 for a connection that should be the removed
minor edge after selecting the 0.51 parent. The replacement test checks the
actual A/E clade, `major_gamma=0.51`, and removed-edge `gamma=0.49`. Separate
hand-summed distances and equivalent serializations verify the corrected
behavior independently of those metadata names.

Behavior changes to review before committing:

- Inputs with a higher weight on the reference occurrence now select that
  parent. This can change the returned topology and marker placement.
- Hybrid attachment nodes are retained; node counts/indices and serialized
  unary structure can differ. Biological path lengths are preserved on the
  selected graph. Events resolve through tip names and distances.
- Events have deterministic lexical hybrid-label order, rather than incidental
  traversal/pop order. `meta['gamma']` consistently belongs to the removed edge.
- The default still includes auxiliary tips. Use False for biological tips only.
  That mode rejects a donor with no remaining descendants; retain markers when
  its location cannot be represented on the biological backbone.
- One missing gamma is complemented. Both missing values mean an explicit 0.5
  default; ties retain the child-bearing occurrence. This is not estimation.
- Multiline files, quoted labels, scientific notation, and optional hybrid
  support fields are handled. Invalid/contradictory weights, duplicate taxa,
  marker collisions, repeated hybrid occurrences, and cycles raise errors.
- Multiple networks and trailing log text are rejected rather than silently
  truncating input. More than two parents and terminal hybrids without an
  internal definition are outside this parser's accepted subset.

The event class remains in its original module, preserving its import/pickle
identity and compatibility with drawing and experimental alien-tree callers.

## Validation

Final regression command:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/network tests/io tests/drawing tests/style tests/core/test_draw_typing.py tests/infer/test_alien_tree.py -q
```

**1,350 passed; 1 skipped**, including **72 network cases**. The skipped
alien-tree module is explicitly disabled pending redesign; it is not acceptance
evidence for that research implementation. The regression log is retained here.

Network coverage includes hand-summed biological path lengths; parent reversal;
equivalent graph encodings; child-order invariance; nested donor transfers;
missing/zero/tied probabilities; scientific notation and branch support;
quoted names and comment punctuation; multiline files; malformed weights and
graphs; deep unary chains; independent event ownership; both marker modes; and
SVG rendering in four linear orientations without mutation of event objects.

A clean wheel was built from a fresh temporary source tree with no dependency
downloads and installed into an isolated target. `installed_probe.py`, run with
Python `-I`, checked installed import locations, the removed module's absence,
public class identity, both parsing modes, and drawing. It passed. Source F/I
lint and whitespace checks passed. The Git index remains unchanged.

## Measured cost

`benchmark.py` compares the saved old parser with this implementation in the
same environment, after warming, using nine batches of ten parses. Each case
has a random tree of the indicated size plus a small one-hybrid clade.

| Base tips | Before (ms) | After (ms) | Increase |
| --- | ---: | ---: | ---: |
| 10 | 0.150 | 0.225 | 50% |
| 100 | 0.872 | 1.620 | 86% |
| 1,000 | 8.282 | 14.683 | 77% |

These exceed a 10% regression threshold and were investigated. Initial overhead
was 2.3–3.2 times baseline. Avoiding unnecessary ordinary-label rewriting and
using a fast tokenizer for text without quotes/comments reduced it to the
values above. The remaining work includes parsing/validating edge fields,
pairing probabilities, and checking the full directed graph before mutation.
Scientific checks were retained. This is a documented cost increase, not a
performance improvement claim or a broad scalability benchmark. There is no
identified correctness blocker; high-volume network parsing deserves further
profiling if it is a release performance requirement.

## Suggested commit sequence

1. Remove the empty private Network prototype and duplicate comments; preserve
   design notes and clean the public export declaration.
2. Add normalization and graph validation; correct parent selection, marker
   handling, event locations, and tests together.
3. Add architecture, migration, and validation records; correct the stale utils
   docstring. Include `_newick.py` and all new files in the reviewed manifest.

Keep unrelated pending inference, drawing, PCM, and tutorial changes out of
these commits. No staging or commit was performed by this pass.
