# Skip unused quartet flank calculations

## Decision

**Not adopted.** The previous goal turn made verified progress by removing
repeated initial fits; parity remains unachieved. This study tested another
local-kernel optimization, but found no whole-search benefit. Production code,
public defaults, scientific behavior and documentation examples are unchanged.

The prototype omits the target pendant contribution and the unused same-side product when preparing a scalar edge problem. The central-edge calculation is unchanged. It introduces no contribution cache or extra large array.

## Matched measurements

Five alternating paired measured repetitions after two warm-up pairs. All
existing opt-in accelerators, including initial-fit reuse, are identical in
both modes. BLAS threads are fixed to one. Timers cover the public search call,
including internal verification, but exclude parsing, starting-tree construction
and external endpoint rescoring. Tests did not overlap timing. Work instrumentation
runs separately. Both modes are compiled; the legacy label `compiled` identifies
the prototype, not a comparison of compiled versus interpreted evaluation.

| Dataset | Current median (seconds) | Prototype median (seconds) |
| --- | ---: | ---: |
| woodmouse | 0.145505 | 0.146063 |
| laurasiatherian | 0.788928 | 0.811470 |

Small timing differences should not be overinterpreted, but these results provide
no reason to retain the change. There is no new phangorn measurement. For context,
`summary.json` includes ratios to the previously saved adaptive-scaling study's
R times; these ratios are not evidence of a new speedup or identical optimizer work.

## Correctness and reproduction

`check_kernels.py` passed **72 exact sweep comparisons** across six nucleotide
models and three rate mixtures, including ambiguity/missing observations. Scalar
checks (where applicable) cover zero, 1e-12, 0.01, 0.5 and ten. Sweep comparisons
include fitted lengths, evaluation counts and status, with unchanged tolerances.
`check.py` independently rescores **20 new empirical endpoints** with frozen NumPy
pruning, verifies paired topology and scores within 1e-7, and compares proposals,
termination and verification flags. It also rechecks six previously measured R
endpoints. No new R run is claimed.

Set OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1 and run, serially:

- `python -m validation.quartet_factor_pruning.benchmark`
- `python -m validation.quartet_factor_pruning.check_kernels`
- `python -m validation.quartet_factor_pruning.check`

Versions and source hashes are recorded in `environment.json`. Ruff passes.
No production regression rerun or documentation rebuild is needed or claimed:
only isolated experimental scripts and validation records changed. Cold-start
compilation and peak memory were not measured. These experiments suggest that
reducing local fitting work deserves priority over these arithmetic rewrites;
they do not prove that other compiled-kernel changes cannot help.
