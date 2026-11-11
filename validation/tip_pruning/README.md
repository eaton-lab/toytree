# Tip-state lookup experiment

This is an experimental validation study, not a production backend change.
The preceding goal turn identified full pruning as a remaining cost. This study
asks whether terminal contributions can reuse the fifteen possible DNA indicator
sets rather than recomputing a four-state matrix-vector product at every pattern.

`reference.py` freezes the production compiled pruning kernels. `recomputed.py`
constructs indicator masks during each forward pass. `candidate.py` accepts masks
prepared once per alignment context. The lookup retains state accumulation order,
scaling, missing-data behavior, and all subsequent gradient and acceptance checks.
Only the forward kernel changes; the reverse kernel remains identical.

## Results

Five alternating warmed repetitions, each averaging twenty evaluations, use
30, 100, and 300 taxa with 2,000 simulated sites and a fixed HKY85 model.
All likelihoods and branch gradients match exactly. Recomputing masks brought no
consistent gain (`benchmark.json`). Preparing masks once improved the forward-only
path by 6–11% and likelihood-plus-gradient by 3–6% (`prepared.json`). These
microbenchmarks exclude code preparation and initial compilation. Extra prepared
storage costs one byte per tip per compressed pattern, in addition to existing
partials. No peak-memory reduction is claimed.

The 24 differential checks cover six models, both ambiguity policies, an invariant
rate component, all IUPAC ambiguity sets, zero and tiny branches, long branches,
and stored root distances. They require exact equality, not enlarged tolerances.
An initial test fixture omitted required GTR exchangeabilities; that fixture was
corrected before the successful 24-test run.

`search.py` measures three paired complete mammal searches after warming both
variants. Each constructs its prepared masks within the timed search. All existing
independent fit checks remain enabled. `check.py` additionally rescores every
endpoint with frozen NumPy pruning and compares search work and stop conditions.
See `search-summary.json` for medians and `search.json` for complete raw results.

## Reproduction

Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` and run modules
`validation.tip_pruning.benchmark`, `validation.tip_pruning.search`, and
`validation.tip_pruning.check`. The benchmark currently tests the prepared variant;
the first raw results are retained separately. Run
`pytest validation/tip_pruning/test_candidate.py` for the differential tests.
Do not run benchmarks concurrently with CPU-heavy tests.

## Decision

Do not promote this candidate to production: complete-search medians were
10.599 seconds for the reference and 10.777 seconds for the candidate (about
1.7% slower). All six endpoints passed independent rescoring and retained the
same topology, score tolerance, work counts, stopping condition, and audit flags.
The small kernel benefit is insufficient evidence for adding another persistent
buffer and execution path. No public behavior or production files changed.

Next, examine the reverse/gradient kernel and its pattern-memory layout, where
this experiment did not remove work. Benchmark the complete likelihood-plus-
gradient operation and complete searches before promoting a candidate. Matching
phangorn remains an open goal; this study provides no new parity claim.
