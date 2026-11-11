# Combined guarded kernels and optimizer history

Combine three independently examined candidates: 30-pair L-BFGS history,
positive-bound reverse sibling products, and positive-bound local flank products.
The adaptive-outside-normalization variant is **not** included. The benchmark
alias for the reverse callable is historical; its import identifies the bounded
kernel. No objective, bound, convergence tolerance, five-sweep NNI schedule, or
independent fit-verification requirement changes.

Three alternating measured pairs after a warm-up, one thread and CPU 2:

| Dataset | Production baseline (s) | Candidate (s) | Reduction |
| --- | ---: | ---: | ---: |
| 100 HKY, seed 17 | 2.4573 | 2.1846 | 11.10% |
| 500 HKY, seed 17 | 12.8647 | 11.5140 | 10.50% |
| 100 GTR+Gamma, seed 17 | 11.8666 | 10.1618 | 14.37% |
| 300 HKY, seed 29 | 7.7366 | 6.7107 | 13.26% |

All 24 measured runs completed, with identical topologies within each case and
independent NumPy likelihood checks. The largest within-case score range is
1.24e-10. Raw outputs retain serialized trees, scores, warnings, work and errors.
The second seed is a compatibility check, not a new claim of general recovery.

These are paired ToyTree comparisons. Fresh phangorn measurements are required;
this result does not establish parity. The source archive binds the prototype
measurement to the preceding production baseline and the candidate modules.

Integration uses the guarded reverse in the optional Numba workspace, the local
flank bound in fast refinement, and larger optimizer history only under the
scoped first-verified-start policy. Standard optimizer settings remain unchanged.
`reference_local.py` freezes the pre-guard local implementation for differential
checks. It also anchors the bitwise claim of the older unadopted paired-flank
prototype; those assertions were retained without widening their tolerances.
The production guarded implementation has independent numerical boundary tests.

Integration regression run: 3,882 passed, one pre-existing skip, and one public
documentation check deselected under the hold. Three historical fused-kernel
bitwise checks still compared against moving production; they now use the frozen
pre-guard kernel without changing assertions. The 40-test fused/paired/guarded
and optimizer-policy follow-up passed. Other production regression tests passed.
Fresh matched timing of all twelve primary cases is in progress in
`../complete_guarded_history`. Public documentation remains on hold.
