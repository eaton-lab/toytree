# One-to-one edge mapping in likelihood fitting

The fitter repeatedly expands split parameters to tree edges and maps scores
back to parameters. For groups containing exactly one edge, indexed assignment
and selection avoid a Python loop and hundreds of tiny temporary arrays per
objective call. Shared splits retain the original allocation and dot products.
No search policy, tolerance, likelihood kernel or verification rule changes.

Seven differential tests cover both numerical backends, branch-group order,
binary roots, unary chains, stems and unchanged inputs. Full fits retain exact
verification reports, tree lengths and likelihoods.

`results/summary.json` contains six HKY datasets and one GTR control, with one
full warm-up and three alternating measured pairs per case in fresh processes.
All 42 outputs completed and have exactly identical trees, parameters and
scores between implementations. Five HKY cases improved 2.1–2.6%; the sixth
was 0.8% slower. The GTR control improved 1.4%. The small inconsistent case
requires confirmation before describing the benefit as uniform.

A separate five-pair confirmation of that 500-tip case improved its median
from 15.618 to 15.149 seconds (3.0%). All ten measured outputs again retained
exact trees, model parameters and scores, with independent NumPy rescoring.
See `confirmation/summary.json`; the original slightly negative result remains
in `results/summary.json`. These small gains vary between runs and do not
establish a uniform speedup or a new comparison with phangorn.

The broad regression suite passed 4,177 tests, with one existing alien-tree
skip, one public-doc status test deselected under the documentation hold, and
four expected warnings; see `regressions.log`. The seven new edge-mapping tests
cover both numerical backends and preserve the original shared-split behavior.

Only `toytree/infer/src/sequence_tree.py` changes in production in this follow-up.
The source snapshots and experiment archives bind each benchmark to its code.
Public docs are unchanged. Work is paused at the user's request after completing
this task; no further optimization experiment is running.
