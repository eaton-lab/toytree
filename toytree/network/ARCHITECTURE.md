# Network parsing architecture

The public API is `toytree.network.parse_network` and `AdmixtureEvent`.
`toytree.AdmixtureEvent` remains the same class. A general mutable network
object is not implemented.

## Ownership

- `src/_newick.py` loads one local string/file and normalizes extended edge
  fields. Its scanner protects quoted names and balanced metadata blocks.
  Temporary tokens keep hybrid identity and probabilities out of user labels.
- `io.src.trees.newick` owns Newick topology construction and ordinary metadata.
  The network code reuses that parser instead of duplicating its tree builder.
- `src/parse_network.py` owns hybrid pairing, probability validation, graph
  validation, major-parent selection, and event placement. All mutation is on
  a newly parsed tree. It does not depend on drawing or inference.
- Drawing consumes `AdmixtureEvent`; experimental alien-tree inference also
  constructs these events. Their constructor and public export remain intact.
- `src/experimental/README.md` records future network-object requirements.
  Empty methods and superseded commented parsers are not executable APIs.

## Contracts

Each hybrid has exactly two parents and one serialized occurrence carrying
children. The full merged directed graph must be acyclic, including connections
that will be removed from the displayed tree. The higher-gamma parent remains;
ties use the child-bearing occurrence. One missing weight is complemented;
both missing weights default to 0.5. These defaults are not estimated weights.

The default retains a terminal marker for the removed incoming edge. That marker
is named H1, H2, etc., and is not a biological taxon. `keep_src_edges=False`
removes markers and returns events anchored at the donor parents. That mode
rejects donors with no remaining descendants because those locations cannot be
represented through a biological-tip MRCA. Use markers for such networks.

Unary attachment nodes remain explicit. This avoids adding a shared incoming
hybrid length independently to every child of a branching hybrid. Events use
tip-name tuples and offsets toward parents, determined only after all hybrid
child transfers. This is necessary for nested hybrids. Marker-name collisions
and duplicate biological tip names are rejected to keep these queries unique.
Events describe the returned topology; they are not automatically updated after
subsequent tree edits. Network serialization and network inference are separate
future work.

The accepted syntax is a documented subset of extended Newick, with hybrid
labels ending in `#Hidentifier` and `:length:support:gamma` fields. Quoted labels
are literal taxon/node names. Node/edge metadata uses the shared parser's
conventions; inheritance probabilities are read from colon fields. More than
two parents, terminal hybrids without a child-bearing occurrence, and trailing
networks or log text are rejected. The shared parser's root-stem convention
remains unchanged (root distance zero).

No global mutable caches, random draws, workers, or backend selection are needed.
Future graph representations should retain directed edge identity and validate
cycles before exposing mutation, without assuming ToyTree's single-parent
structure applies to hybrid nodes.

See [cleanup validation](../../validation/network_cleanup/README.md).
