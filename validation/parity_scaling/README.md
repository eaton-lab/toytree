# Matched search scaling and numerical stopping behavior

## Workloads and timing

This study extends the small empirical comparisons to 30 and 100 taxa, each with
1,000 simulated DNA sites. Generating trees have independent positive branch
lengths between 0.01 and 0.06. The generating model is HKY with kappa 3 and
frequencies (0.3, 0.2, 0.15, 0.35), with no rate mixture. Starting trees are three
seeded NNI walk moves from the generating tree; both start RF distances are six.
The saved alignment and exact start are supplied to both programs. This is a
controlled nearby-start benchmark, not a broad recovery study or a distance-start
workflow benchmark.

ToyTree uses compiled pruning and NNI, coordinate branch fits, candidate screening,
compatible batching, first-verified joint starts, and the new guarded adaptive
forward scaling. Numerical checks remain enabled; optional complete-neighbor
verification is off. Limits are 10,000 proposals, 1,000 refits, ten cycles, and
30 local rounds. Both measured runs return `complete=True` with `coordinate_stall`
and no errors. This completion flag does not certify a globally optimal topology
or a fully audited neighborhood.

Both programs initialize HKY with kappa 2 and frequencies (0.3, 0.2, 0.2, 0.3),
then estimate frequencies, kappa, branch lengths, and NNI topology. Phangorn uses
`statefreq='estimated'`, outer epsilon 1e-8, and maxit 100. Timers include complete
inference (and R's `pml` initialization), excluding data reading, start construction,
and independent verification. One warm-up precedes three measured repetitions.
BLAS/OMP/MKL threads are one; timings are serial with no concurrent tests or jobs.
The Python worker has a 300-second limit covering its warm-up and three repetitions;
R has a 300-second limit per fit. No timeout occurred.

| Taxa | ToyTree median (s) | phangorn median (s) | Ratio | RF to generating tree, both |
|---|---:|---:|---:|---:|
| 30 | 0.7120 | 0.230 | 3.10× | 0 |
| 100 | 2.6601 | 0.938 | 2.84× | 0 |

ToyTree evaluated 216 and 776 proposals, respectively, with seven full refits in
each case. Every repeated run returns the same endpoint within each program.
No claim is made that the two algorithms perform identical work.

`check.py` independently evaluates all six ToyTree and six original phangorn
endpoints with frozen NumPy pruning, agreeing with reported scores within 1e-7.
Both programs recover the same generating topology. ToyTree's fitted total log
likelihood is higher by about 2.9e-5 and 5.7e-5, respectively. These are tiny
numerical differences, not evidence of a meaningful biological accuracy advantage.

## Stopping behavior is not identical

`optimality.py` independently evaluates branch and model derivatives at every
saved endpoint, using ToyTree's original parameter coordinates and projected
mean-negative-log-likelihood gradient. The gate in current ToyTree joint fits is
1e-5. This is a diagnostic comparison in a specified coordinate system, not a
universal statistical accuracy criterion.

| Taxa | ToyTree projected gradient | phangorn projected gradient |
|---|---:|---:|
| 30 | 1.19e-8 | 1.17e-4 |
| 100 | 1.99e-7 | 2.21e-4 |

The largest phangorn component is a model parameter. Two independent central
finite-difference steps (1e-4 and 5e-5) confirm those components within 1e-7 using
frozen NumPy likelihoods. All 24 saved endpoints (including the stricter outer
runs below) are independently rescored to 1e-7.

Repeating phangorn with outer epsilon 1e-10 and 1e-12 does not materially change
its endpoint or projected gradient. Median timings remain roughly 0.223–0.235
seconds for 30 taxa and 0.932–0.933 seconds for 100 taxa. Installed phangorn 2.12.1
source is saved alongside this record: `optimBf` uses Nelder–Mead with its own
optimizer controls, and `optimQ` uses L-BFGS-B with its own controls. Changing the
outer epsilon does not directly change these inner controls.

This explains why matching the outer epsilon alone is not a matched numerical
stopping rule. It does **not** establish how much of the speed gap comes from
stopping versus implementation, nor that phangorn is biologically less accurate.
The same topology and tiny likelihood differences are important qualifications.
Conversely, ToyTree's much smaller endpoint gradients suggest possible oversolving
relative to its own acceptance threshold. A useful next experiment is to reduce
that excess optimizer work while keeping all independent acceptance checks intact.
It would be incorrect to claim speed parity by simply weakening those checks or
by slowing a modified R implementation.

## Reproduce

From the repository root in the development environment:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.parity_scaling.prepare
python -m validation.parity_scaling.benchmark
Rscript validation/parity_scaling/reference.R
Rscript validation/parity_scaling/reference_strict.R
python -m validation.parity_scaling.check
python -m validation.parity_scaling.optimality
```

`inputs.json`/`inputs.tsv` and FASTA files retain exact data and starts. Raw timing
and endpoint records, software versions/source hashes, and R sessions are saved.
The host's `timedatectl` warning is nonfatal. No production or tutorial changes,
full regression rerun, peak-memory measurement, or larger-tree claim is made by
this study. Speed parity remains unmet.
