# Compatible batching with the current accelerated workflow

This refresh measures the existing compatible-move implementation after the
subsequent fitting, pruning, and cache optimizations. No production algorithm or
acceptance tolerance changed. `TOYTREE_NNI_BATCHING=compatible` remains opt-in;
the default is `off`. See the [implementation and safety record](../compatible_nni/README.md)
for disjoint neighborhoods, combined-tree verification, rollback, and budgets.

## Fresh matched-input timings

Five alternating ToyTree pairs follow two warm-ups, single-threaded, with all
other settings held fixed: compiled pruning and NNI, coordinate branch fitting,
screened proposals, and `first_verified` joint starts. Three measured phangorn
2.12.1 runs follow a warm-up. Timings include internal checks and fitting but
exclude external endpoint rescoring. Tests and instrumented runs are separate.

| Dataset | Batching off | Compatible | phangorn | Gap off → compatible |
| --- | ---: | ---: | ---: | ---: |
| Woodmouse, 15 × 965 | 0.1322 s | 0.1323 s | 0.044 s | 3.00× → 3.01× |
| Mammals, 20 × 3,179 | 1.2178 s | 0.7238 s | 0.253 s | 4.81× → 2.86× |

Batching reduces mammal runtime by **40.6%**, proposals from 272 to 170, and
whole-tree fits from eight to five. Woodmouse has no compatible improving batch;
both modes use 72 proposals and three fits, with no measurable benefit.
These fresh results supersede the earlier batching timings for the current
accelerated configuration. They do not establish parity, cold-start performance,
or universal improvement. The matched model is HKY with estimated frequencies;
optimizer and verification policies differ between packages. `first_verified`
also remains an opt-in policy that can miss a better competing fit start.

## Quality and regression checks

All 20 ToyTree and six fresh R endpoints were independently rescored with the
frozen NumPy pruning implementation, agreeing within absolute 1e-7. Batching on
and off reached identical empirical topologies and likelihoods within that
tolerance. R reached the same topologies; identical ToyTree/R optimized parameter
values or likelihoods are not required. Starting tip distances also match.

Six additional noisy 30-tip, 300-site GTR-plus-gamma simulations were rerun in
both modes. Independent rescoring passed, inputs remained unchanged, and paired
topologies and RF errors were identical. RF errors were 8, 10, 2, 6, 12, and 8;
absolute paired likelihood differences were below 2e-10. This is evidence of
preserved quality on these datasets, not a guarantee of the same local optimum
for every alignment.

The batching, fixed-model search, and joint-search tests passed **140 tests**.
The initial run found four test-fixture failures: explicit NumPy caches inherited
the external compiled-screen setting. The fixture now isolates that setting;
parameterized search tests still exercise both strategies. The complete selection
was rerun successfully. Ruff passed. No tutorial examples or figures changed.

## Reproduction

Use the repository development environment, with `OPENBLAS_NUM_THREADS=1`,
`OMP_NUM_THREADS=1`, and `MKL_NUM_THREADS=1`. Run sequentially:

```text
python -m validation.compatible_nni_refresh.benchmark
Rscript validation/compatible_nni_refresh/reference.R
python -m validation.compatible_nni_refresh.quality
python -m validation.compatible_nni_refresh.check
```

Raw timing, separately instrumented work counts, endpoints, R session information,
source hashes, and regression results are retained here. The next performance
target remains the work inside quartet and whole-tree fitting: batching removes
redundant searches but leaves roughly a threefold gap on these small workloads.
