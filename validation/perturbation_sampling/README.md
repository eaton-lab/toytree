# Sampling sequence-search perturbations

The fixed and adaptive restart paths now describe NNI neighbors by their changed
split, compute the same topology identifiers used by the public enumerator, and
construct only the sampled tree. The original hash ordering, deduplication rule,
one integer random draw, and node edits are retained. The public `iter_nni_n`
implementation and search budgets are unchanged. This is exact sampling, not
an approximate neighborhood or a change to the search objective.

## Compatibility

Differential tests compare every neighbor at 4, 5, 6, 10 and 30 tips on balanced,
ladder and random trees. Checks include unusual tip names, rooted inputs,
zero/nonuniform lengths, support values, custom features, node indices and child
order. Twelve consecutive seeded steps match the old enumerator and leave the
random-generator state identical. Returned features are independently owned.
A structural test verifies that only the selected tree is updated.

The targeted sampler/search/allocation suite passed 82 tests; after adding the
single-update check and explicit support comparisons, all 17 sampler tests passed.
The broad inference/core/distance/modification/simulation/I/O suite passed 2,863
tests, with one intentional alien-tree skip and the known unrelated time-tree
documentation failure expecting “Compatibility only”. See `regressions.txt`.

## Measurements

Run from the repository root using the project Python environment:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/perturbation_sampling/benchmark.py

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/perturbation_sampling/replay.py
```

`benchmark.py` uses fresh workers with one warm-up and three timed selections.
Every completed old/new pair must return identical Newick trees for all draws.
Peak memory is process high-water RSS, including imports, not just sampler storage.
The 180-second timeout covers the whole worker, including warm-up and all three
measurements. `benchmark.json` preserves unfinished cases.

| Tips | Old median seconds | New median seconds |
|---|---:|---:|
| 30 | 0.13284 | 0.00329 |
| 100 | 4.30115 | 0.11292 |
| 300 | worker exceeded 180 seconds | 4.39537 |

At 30 and 100 tips the measured sampler is about 40 and 38 times faster,
respectively. The 300-tip timeout is not a completed timing or a speedup ratio.
Descriptor hashing still serializes full split collections and scales poorly
for very large trees; this change removes repeated tree construction rather
than making sampling constant-time.

`replay.py` compares end-to-end old/new sampling on the saved 100-tip,
short-internal-edge, BIONJ-start case. All successful runs must match the frozen
score, topology, proposal/refit counts and every restart walk. It measures six
perturbation steps as part of a 600-proposal, 80-fit bounded search. Saved frozen
study files remain unchanged. An initial worker failed a tuple/list comparison
in the validation harness; the comparison was corrected to compare tuples and
the failure remains recorded. Failed workers are excluded from timing summaries.

Workers use one numerical thread. These measurements were taken on a shared
host while other validation work was active; elapsed times vary substantially.
They demonstrate the reduction in sampling overhead, not a universal search
speedup. Likelihood fitting and local candidate optimization remain substantial
costs. Raw timings and process memory are in `replay.json`.

The search tutorial was executed, published and rebuilt. Desktop and 390-pixel
layouts were inspected; its code, figures and numerical results remain unchanged.

The failed original baseline worker was rerun successfully and saved separately
in `replacement-old.json`. Across three completed runs per method, medians were:

| Measurement | Old | New |
|---|---:|---:|
| Whole search, seconds | 58.873 | 24.383 |
| Six sampling steps, seconds | 38.064 | 0.971 |
| Peak process RSS, MiB | 163.523 | 146.086 |

The measured whole-search median decreased by 58.6%.
These are descriptive medians under variable shared-host load, not an isolated
performance guarantee. All six completed runs reproduced the frozen result and
walks. The search remains incomplete at its unchanged proposal budget.
