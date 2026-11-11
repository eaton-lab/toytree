# Empirical likelihood search: budgets, starts and external checks

This is a small validation study of the current homogeneous-HKY search, not a
claim of biological accuracy, model adequacy, global optimization or production
performance. No public defaults or algorithms were changed. See [PLAN.md](PLAN.md)
for the design fixed before fitting, and the saved individual runs for all stops.

## Data and reproducibility

`export.R` exports installed ape 5.8.1 and phangorn 2.12.1 datasets:

- **Woodmouse:** all 15 taxa and 965 sites; 105 N observations (0.73%).
  See [ape's dataset description](https://search.r-project.org/CRAN/refmans/ape/html/woodmouse.html)
  and Michaux et al. (2003).
- **Yeast:** all eight taxa, the first 2,000 of 127,026 alignment columns. This is
  a bounded computational subset of the Rokas et al. (2003) alignment, not the
  full 106-gene analysis. No ambiguous observations occur in this subset.
- **Laurasiatherian:** 20 taxa selected at evenly spaced positions in the original
  47-taxon order, all 3,179 columns. The source is the Allan Wilson Centre
  alignment distributed with phangorn; no ambiguous observations occur here.

`data_manifest.R` retains original dimensions, exact selections and taxon names.
`data_sources.txt` contains the installed dataset help with attribution.
`data_stats.json` records symbols and dimensions; `environment.json` records
versions, thread settings and data/source hashes. Subsets were not selected by
likelihood or recovery. These data cover different sizes and divergence patterns,
but only a small amount of natural missingness; severe missingness and much larger
empirical datasets remain outside this study.

From the repository root, with the development environment active:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript validation/empirical_search/export.R
python validation/empirical_search/data_summary.py
python validation/empirical_search/study.py
python validation/empirical_search/summarize.py
python validation/empirical_search/compare.py prepare
Rscript validation/empirical_search/reference.R
python validation/empirical_search/compare.py
python validation/empirical_search/audit.py
python -m pytest tests/infer/test_empirical_search_reference.py
```

The runner saves individual results and skips existing files. For a fresh run,
use a separate checkout/output copy rather than replacing this historical record.
Each worker has a five-minute limit. Timings are single measurements of search
only, excluding starting-tree construction; load varied during collection. They
are descriptive costs, not median benchmarks or a speed comparison. All workers
use one numerical-library thread. R is required only to regenerate references.

## What is being compared

The distance start uses the existing JC69/BIONJ/NNLS workflow. Two alternatives
make three NNI walk steps from that start, with seeds 71 and 73. A walk can undo a
step; actual starting topologies are stored. Every search estimates branch lengths,
kappa and base frequencies from the same initial HKY model. All use max_cycles=10,
max_rounds=30 and verify_neighbors=True. The three starts each receive the same
1,000-proposal/300-refit allowance. Woodmouse additionally has independent
100/30 and 300/100 runs from its distance start. These are budget allowances,
not equal realized costs, and the runs do not continue from one another.

Every returned endpoint is independently rescored by full-tree pruning. The
harness checks unchanged input alignments and starts, tip sets, nonnegative finite
lengths and parent/child links. `summary.json` compares likelihoods, topology,
parameters, consumed work and completion. A high likelihood never overrides a
failure or incomplete status. Empirical RF distances compare inferred trees;
there is no known generating topology here.

## External validation

`reference.R` first evaluates ToyTree's exact saved trees and parameters using
[phangorn pml](https://klausvigo.github.io/phangorn/reference/pml.html): A/C/G/T
frequencies, AC/AG/AT/CG/CT/GT exchangeabilities, expected-substitution branch
lengths, stationary root distribution, one rate category, rate=1, invariant
fraction=0. Ambiguities/unknowns are likelihood state sets. `compare.py` checks
absolute agreement to 1e-7 without relaxing tolerance.

It then runs phangorn `optim.pml(model='HKY', optNni=TRUE)` from the same distance
start, with epsilon=1e-8 and maxit=100. ToyTree independently rescores those saved
external trees and parameters. `fixed_reference.tsv`, `search_reference.tsv`,
`comparison.json` and `R_session.txt` preserve results and settings. Search
algorithms, numerical bounds (including phangorn's minimum edge), stopping rules
and work units differ, so external scores measure independently found endpoints,
not a controlled speed contest or proof of the global maximum. Frozen likelihood
regressions run without R.

## Historical restart failure (subsequently fixed)

`audit.py` restarts woodmouse's best endpoint and requests joint parameter fitting
on every NNI neighbor. This run fails **before the joint audit**, in the initial
fixed-model topology stage's branch fitter, with
`ABNORMAL_TERMINATION_IN_LNSRCH`. The last verified tree/model is retained and
rescored, but joint-neighborhood completion is false. `joint_audit.json` preserves
the input source, endpoint and failure. This is distinct from the corrected
[local finite-difference issue](../local_nni_verification).

A subsequent [compiled-likelihood study](../compiled_likelihood) added a checked
SLSQP retry for finite abnormal line-search stops. Its saved restart now completes
the joint-neighbor audit; the original failure record above remains unchanged.
Larger budgets cannot repair numerical failure. Do not relax verification,
automatically include failed bootstrap replicates, or advertise joint/global
completion based on the fixed-model checks below.

## Measured results

Eleven predeclared searches yielded nine coordinate-wise stalls, one refit-budget
endpoint and one five-minute timeout. All ten returned endpoints passed independent
rescoring, structural/input checks and the external fixed-tree comparison.
None claims joint-neighborhood or global completion. The additional joint-audit
restart described above is a separate numerical-failure case.

| Dataset | Start | Allowance | Log likelihood | Stop | Proposals / refits | Seconds |
|---|---|---|---:|---|---:|---:|
| laurasiatherian | 71 | large | -26715.089149 | coordinate_stall | 306 / 80 | 204.45 |
| laurasiatherian | 73 | large | — | timeout | — | 300.19 |
| laurasiatherian | distance | large | -26738.726494 | coordinate_stall | 238 / 78 | 84.29 |
| woodmouse | 71 | large | -1764.512988 | coordinate_stall | 72 / 54 | 29.51 |
| woodmouse | 73 | large | -1759.458850 | coordinate_stall | 96 / 55 | 21.02 |
| woodmouse | distance | large | -1758.480510 | coordinate_stall | 72 / 54 | 43.80 |
| woodmouse | distance | medium | -1758.480510 | coordinate_stall | 72 / 54 | 15.97 |
| woodmouse | distance | small | -1758.480510 | max_refits | 72 / 30 | 5.36 |
| yeast | 71 | large | -11391.658921 | coordinate_stall | 50 / 28 | 34.60 |
| yeast | 73 | large | -11391.658921 | coordinate_stall | 60 / 29 | 35.76 |
| yeast | distance | large | -11391.658921 | coordinate_stall | 30 / 26 | 28.02 |

Small, medium and large allowances are 100/30, 300/100 and 1000/300 proposals/refits.
The timeout produced no returned endpoint; it is not assigned a score or treated
as successful. Timings vary with machine load; notably identical completed
woodmouse work took about 16–44 seconds. This is not a scaling benchmark.

- Woodmouse's medium and large runs confirm the small run's score but complete
  more checks (54 rather than 30 refits). Its two alternate starts finish 0.978
  and 6.032 units lower; their normalized RF distances from the best are 0.167
  and 0.250. Kappa varies from about 21.486 to 21.862.
- All three yeast starts agree in topology and score to numerical precision;
  their fitted kappas agree at about 3.63852.
- The completed mammal perturbation improves on the distance start by 23.637
  units, with normalized RF=0.353 between their endpoints. Kappa changes from
  about 4.973 to 5.078. The other perturbation times out, so the comparison is
  incomplete. Full base-frequency vectors remain in the saved reports.

These results support inspecting multiple starts but do not justify a universal
restart count or a new default budget. More work from one start can certify the
requested local checks without escaping that start's local optimum.

### External search outcomes

Maximum absolute discrepancy when phangorn scores ToyTree's ten saved endpoints:
**2.91e-11** (acceptance tolerance 1e-7).

| Dataset | Best returned ToyTree score | phangorn search score | Difference | Normalized RF |
|---|---:|---:|---:|---:|
| laurasiatherian | -26715.089149 | -26784.326320 | 69.237171 | 0.353 |
| woodmouse | -1758.480510 | -1758.756644 | 0.276134 | 0.000 |
| yeast | -11391.658921 | -11394.034619 | 2.375697 | 0.000 |

ToyTree also independently matches each saved phangorn endpoint to 1e-7. The
woodmouse and yeast topology matches with differing scores show why parameter
optimization must be distinguished from topology recovery. These particular
search settings favor some ToyTree endpoints, but they do not establish universal
superiority: the starts, work realized, constraints and stopping criteria differ,
and none is a certified global optimum.

## Practical guidance and checks

Start with a pilot, inspect its stop reason and parameter/length diagnostics, and
raise proposal/refit allowances when they truncate useful work. Compare independent
starts under the same model assumptions and retain each verified tree with its
own fitted model. Report incomplete cases. Investigate numerical failures before
launching many bootstrap searches; retain original draws and report the accepted
denominator. The small study is insufficient to change defaults.

The workflow and bootstrap tutorials now contain this guidance. Their existing
executed code/figures were unchanged; prose/table changes were republished without
reexecution. The docs build succeeded. Browser connectivity was lost during
preview inspection, so desktop/narrow visual checks remain unverified. Generated
HTML/table/link checks are recorded separately. `regressions.txt` records the full
inference test run; normal tests use frozen fixtures and need no R installation.
