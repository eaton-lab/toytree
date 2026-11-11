# Final speed pass: matched comparison

This development record compares the compiled ToyTree fast search with
phangorn 2.12.1 after the one-to-one edge mapping and four-site coordinate
updates. It does not describe the default NumPy search route. Public docs
remain on hold.

## Procedure and source ownership

The primary panel has 12 simulated datasets: HKY and GTR with four gamma rate
categories, 100/300/500 taxa, two seeds, and 2,000 sites. Each search starts
from the same perturbed tree (RF distance six from the generating topology).
The initial model parameters are shared. The optimizers estimate branch
lengths and model parameters while searching NNI neighbors; this is a warm
complete-search timing, not just the likelihood kernel.

There is one full-case warm-up and five alternating measured pairs per case.
Each measurement runs in a fresh process on CPU 2, with OpenBLAS, OMP and MKL
thread counts set to one. ToyTree warms/loads compiled kernels on a separate
small case before timing. Startup and compilation are excluded from search
times and retained in the individual ToyTree records. Each search repetition
has a 300-second limit. Incomplete runs are failures, not timing successes.

`runtime-provenance.json` records the isolated runtime, source hashes and input
hashes. The running workers import that copied source, so concurrent workspace
edits cannot alter an experiment halfway through. Only FASTA paths in the
copied manifest were made relative; sequence bytes and case parameters were
preserved. `original-inputs-manifest.json` retains the original paths, and
`inputs.zip` contains the portable manifest and input sequences.
`primary/implementation.json` and `primary/implementation.zip` identify and
archive the measured implementation. The Numba cache belongs to that snapshot.

## Audit and scope

After all timing workers exit, `audit.py` checks source/input hashes and
independently rescores every output using the frozen source's NumPy likelihood
implementation. It checks labels and branch lengths, RF distances to the
generating tree and phangorn result, reported likelihoods, completion, and
median times. The complete numerical report is `primary/audit.json` once the
audit finishes. Five repeats measure timing variation on each dataset; they
are not five independent biological datasets.

The earlier `../parity-acceptance.json` used practical thresholds of 1.20 for
the geometric mean ratio and 1.50 for the maximum. Those historical results
remain intact. This pass reports the actual gaps rather than redefining
strict parity to match those thresholds. Even primary-panel parity alone
would not establish universal parity or global likelihood optimality;
empirical, long-alignment and difficult-recovery controls remain separate.

The user requested a pause soon after the current task. All six HKY cases and
four GTR cases have five completed pairs. The two 500-tip GTR cases remain
unfinished: their roughly one-minute search repetitions would have extended
this pass by about twenty minutes. Session 22228 was intentionally interrupted
(exit 130), then all completed outputs were audited. No inference failure was
recorded. There is no active benchmark. See `pause-summary.json`.

## Results at the pause

All 101 saved measured outputs pass independent likelihood checks; the largest
reported-versus-independent difference is below 8.2e-10. All recover the
generating topology. In the ten fully paired cases, ToyTree has the same
topology as phangorn and slightly higher likelihoods. The unmatched phangorn
500-tip output is checked but is not used for a timing comparison.

The six HKY medians remain 3.0–38.2% slower than phangorn. The two 100-tip GTR
medians are 15.5% and 23.7% faster; the two 300-tip GTR medians are 1.5% and 0.9%
slower. This is not full parity. No aggregate ratio is reported for the
unfinished 12-case panel. The overall completion/quality booleans in the audit
remain false because the primary panel is incomplete; every completed paired
case passes its individual quality checks.

| Dataset | ToyTree median (s) | phangorn median (s) | ToyTree/phangorn |
| --- | ---: | ---: | ---: |

| hky85-100-17 | 1.556 | 1.511 | 1.030 |
| hky85-100-29 | 2.007 | 1.524 | 1.317 |
| gtr-100-17 | 7.553 | 8.940 | 0.845 |
| gtr-100-29 | 7.297 | 9.560 | 0.763 |
| hky85-300-17 | 5.538 | 4.314 | 1.284 |
| hky85-300-29 | 5.703 | 4.125 | 1.382 |
| gtr-300-17 | 26.891 | 26.482 | 1.015 |
| gtr-300-29 | 36.797 | 36.464 | 1.009 |
| hky85-500-17 | 9.076 | 6.870 | 1.321 |
| hky85-500-29 | 9.089 | 6.955 | 1.307 |

The retained code still has 4,217 passing broad regression tests, one existing
skip and one documentation-related deselection (see
`../site_vector_integration/regressions.log`). The later zero-aware scaling
candidate passed 39 checks but had no fresh-cache timing benefit, so it was
not adopted. Public documentation is unchanged.

Resume only when the user asks. The archived implementation and inputs support
restoring the runtime if its temporary directory is removed. With that runtime
intact, the existing harness can resume case indices 10 and 11; completed
outputs are skipped. Keep the five-repetition protocol and the same source
snapshot. Re-run the independent audit after timing ends. Do not mix changed
production code into this unfinished panel.
