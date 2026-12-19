# Toytree native ML versus the RAxML-NG external caller

Measured on 2026-10-12 on an Intel Core i7-1365U, with one CPU affinity,
one RAxML worker/thread, and BLAS/OpenMP/Numba thread limits set to one.
Python 3.12.4, Numba 0.61.0, Toytree 3.1.0.dev1, RAxML-NG 1.2.2.
This is a development pilot, not evidence of general search superiority.

## Timings

Median seconds from three alternating-order runs per method and dataset.
Each alignment has 1,000 sites, no missing observations, and HKY-generated DNA.
Every method estimates frequencies, kappa, and branch lengths; no gamma mixture
or bootstrap is used. Timings include the public inference call and return parsing,
but exclude imports, generating input data, and independent rescoring.

| Taxa | Native standard | Native accelerated | RAxML single start | RAxML default 20 starts |
| --- | ---: | ---: | ---: | ---: |
| 10 | 0.815 | 0.084 | 0.065 | 0.915 |
| 30 | 3.121 | 0.198 | 0.517 | 12.183 |
| 100 | 33.926 | 1.908 | 3.618 | 94.411 |

The single-start RAxML call receives the same JC69/BIONJ/nonnegative-length
starting procedure used by native infer_sequence_tree_ml. Its total includes
constructing that starting tree as well as the external caller. Default RAxML
uses ten parsimony and ten random starts, with no charged distance initialization.
The native methods use one starting tree and their default bounded search budgets:
5 cycles, 10 rounds, 1,000 proposals/evaluations and 100 full refits. Search moves,
optimization tolerances, acceptance checks, and stopping rules differ. Default
multi-start RAxML therefore performs more work than the single-start workflows.

The accelerated method sets search_mode='fast'. Initial warm-up on the 10-taxon
alignment used an isolated empty Numba cache and took 25.503 seconds, compared
with 0.663 seconds for standard Toytree. These first calls are stored separately.
The first measured 100-taxon accelerated call took 5.365 seconds; the subsequent
two took 1.520 and 1.908 seconds, consistent with additional first-use compilation
or initialization at this size. The table conservatively includes all three.
This is not a completely cold-process benchmark: imports and simulation precede
warm-up, and measured calls share one Python process.

Writing inputs and reading outputs inside the external wrapper adds approximately
2–5 milliseconds beyond the measured subprocess time in single-start runs.
That difference excludes distance-tree preparation. Subprocess launch overhead
is included in the subprocess measurement, not separately isolated.

## Quality and interpretation

All 36 measured runs recovered the generating unrooted topology (normalized RF 0).
Between-method final log-likelihood spread was at most 0.000056 on each dataset.
Independent Toytree rescoring reproduced all native likelihoods within 1e-6;
rescoring RAxML trees with its printed fitted parameters differed from RAxML's
reported score by at most 0.00000047. Printed base frequencies are renormalized
because bestModel rounds them to six decimals.

Native summary reports search_complete=True and coordinate_stall for these cases,
but explicit full neighborhood/joint-neighborhood verification is false.
The 100-taxon accelerated route also emits a final_refinement warning; these
warnings and all completion fields are retained rather than suppressed in results.
No method is certified to have found the global optimum.

On these easy simulated datasets, RAxML single-start is approximately 6–13 times
faster than standard Toytree. Warmed accelerated Toytree is about 2.6 times faster
at 30 taxa and 1.9 times faster at 100 taxa, while RAxML is faster at 10 taxa.
These results do not cover difficult empirical datasets, short internal branches,
gamma mixtures, partitioned alignments, long alignments, larger trees, bootstrap
workloads, multiple replicate datasets per size, or multithreaded scaling.
Use RAxML's multiple starts when search robustness is the priority; the extra
workload should not be interpreted as an external-call overhead penalty.

## Reproduce

Run from the repository root in an environment with Toytree dependencies and
Numba, with RAxML-NG on PATH. Use a fresh NUMBA_CACHE_DIR to repeat cold warm-up.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/toytree-raxml-benchmark-numba python -m validation.raxml_ng_speed.benchmark
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m validation.raxml_ng_speed.check
```

`results.json` contains raw timing, scores, trees, RAxML model parameters,
native summaries, warnings, and medians. The FASTA inputs and generating trees
are saved alongside the scripts. `benchmark.log` preserves the run output.
