# Transfer bootstrap support

The four sequence tree/bootstrap workflows accept `support_method="fbp"` (the
unchanged default), `"tbe"`, or `"fbp,tbe"`. The combined option stores named
`fbp` and `tbe` features and keeps FBP in `support`. Primary-tree and consensus support labels use the
selected measure; consensus topology selection always uses exact split frequencies.
Full reports record the measure, including in JSON exports. No bootstrap draws,
model fits, failure policies, or support denominators are changed by this option.

TBE follows Lemoine et al. (2018),
https://doi.org/10.1038/s41586-018-0043-0. For a target split with smaller side p,
it is 1 minus the mean minimum transfer distance divided by p-1. The minimum is
over every replicate edge and both orientations, including terminal edges.
Unresolved trees therefore have a defined score; duplicate basal/unary edges do
not receive extra weight. Tips and the root retain undefined support.

The implementation encodes splits as Python integer bit masks and evaluates
symmetric differences using population counts. Memory is proportional to stored
replicate splits; comparisons are quadratic in taxon count per replicate in the
worst case. This is an exact implementation, not a claim of optimized large-tree
performance.

## Checks

`tests/infer/test_transfer_support.py` covers hand-calculated scores 0, 0.5 and
1; an independent set-based oracle on random trees; root invariance; unary and
unresolved trees; empty and mismatched replicates; unchanged inputs, topology and
lengths; invalid options; both main workflows and standalone bootstrap routes;
unchanged seeded replicate trees and consensus topology; JSON export; partial
failures and incomplete-search inclusion/exclusion.

The executed tutorial uses one set of 100 draws for both measures. The split
{a,b,c} has FBP 0.76 and TBE 0.88. Two-tip splits have identical support under
both definitions. The displayed differences are properties of the support
measure, not additional resampling evidence.

Reproduce the focused checks with:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest tests/infer/test_transfer_support.py -q
```

Focused result: 19 passed. The inference suite before the combined-mode addition
passed 3,183 tests, with one documented skip. No external-package agreement is claimed in this pass;
the transfer scores are independently checked by explicit set enumeration.
