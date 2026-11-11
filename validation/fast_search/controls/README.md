# Empirical and long-alignment controls

These controls supplement, rather than replace, the 12 predeclared primary
workloads. `prepare.py` freezes inputs before their new search outcomes are
examined. The manifest records exact inputs, starts, and FASTA SHA256 hashes.

The woodmouse and Laurasiatherian alignments use saved distance-based starts
from the empirical-search study. There is no generating tree or known true
parameter vector. The frequency and kappa values in the manifest are shared
initialization values for both methods; they must not be described as truth.
Consequently RF-to-truth is absent for these results.

The two simulated controls extend the 100-tip seed-17 HKY and GTR+gamma inputs
to 10,000 sites with the same stored generating topology and model. Both
methods receive identical starting trees and model parameters. These tests
probe alignment length, not an exhaustive model-selection or recovery study.

Run `complete_benchmark` serially with this manifest, five repetitions and a
full-case warm-up. The primary timing thresholds are not silently extended or
weakened based on these controls. Report all convergence failures and limits,
and independently rescore the returned models and trees after timing ends.
