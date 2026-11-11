# Search cost: optional neighborhood auditing and fresh phangorn comparison

This study changes no production behavior. It separates the optional
`verify_neighbors` work from mandatory likelihood, derivative, optimality and
accepted-move checks, then repeats the phangorn comparison under matching model
assumptions and starting trees. Earlier audited timings remain valid measurements
of that stronger workload, but are not a pure kernel-speed comparison.

## Fresh measurements

Three warmed repetitions, single-threaded numerical libraries, on the same host:

| Dataset | Dimensions | ToyTree default audit setting | ToyTree audit enabled | phangorn |
| --- | --- | ---: | ---: | ---: |
| woodmouse | 15 taxa × 965 sites | 1.431 s | 1.475 s | 0.041 s |
| laurasiatherian | 20 taxa × 3,179 sites | 5.933 s | 9.849 s | 0.249 s |

ToyTree uses the optional compiled pruning, NNI and coordinate backends. The
public default `verify_neighbors=False` is compared with `True`; this does not
turn off any mandatory acceptance checks. The audit increases full fits from
6 to 30 for woodmouse and 11 to 79 for mammals. Woodmouse's audited run exhausts
its refit budget. Other runs stop at coordinate stall. No global optimum is claimed.

Even without the optional audit, ToyTree remains about 35× slower for woodmouse
and 24× slower for mammals in these small workloads. Audit cost explains part of
the mammal difference, but not most of the remaining gap. These are complete-search
ratios, not claims that every numerical primitive is slower by those factors.

Both tools fit HKY with estimated base frequencies, no rate mixture, and identical
starting topology and path lengths. phangorn uses `statefreq="estimated"`; its
`pml` initialization is outside the search timer. ToyTree's search timer includes
initial fitting and endpoint checking, with alignment reading and starting-tree
inference outside it. Search strategies, tolerances and validation work still
differ, so these measurements do not imply identical computational work.

## Numerical validation

All 18 endpoints (12 ToyTree, 6 R) were independently rescored using the frozen
NumPy pruning implementation, agreeing within 1e-7. All endpoints have the same
unrooted topology within each dataset. Final likelihoods were:

| Dataset | ToyTree, either audit setting | phangorn |
| --- | ---: | ---: |
| woodmouse | -1758.480510 | -1758.480544 |
| laurasiatherian | -26738.726494 | -26738.726624 |

Small optimization differences remain; the timings are not obtained by requiring
phangorn to match ToyTree's stricter numerical endpoint exactly. Input ownership
and structural checks also pass. Raw results and R versions are retained.

## Where to work next

The new default-audit mammal profile (`profile.txt`) spends 2.56 seconds in 272
local NNI fits and 2.08 seconds in three joint parameter fits. Of the local work,
5,480 objective calls account for 1.44 seconds; numerical verification is another
material cost. These are nested cumulative times, not additive disjoint fractions.
The profile is diagnostic and not a replacement for paired benchmark medians.

The next substantial candidate is a compiled local optimization loop that reduces
Python/SciPy callback overhead, retaining bounded optimization, independent
verification and fallback to the current solver. Kernel-only rewrites with no
complete-search benefit should remain rejected. Parameter fitting remains a
second important target. Disabling optional audits is not being offered as an
implementation speed improvement, and mandatory checks remain unchanged.

## Reproduction

Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Run
`python -m validation.search_audit_cost.benchmark`, then
`Rscript validation/search_audit_cost/reference.R`, then
`python -m validation.search_audit_cost.check`. Run `.profile_search` separately.
Do not overlap timing with CPU-heavy tests or another benchmark. R emitted a
nonfatal `timedatectl` warning in this environment; all outputs and checks completed.
