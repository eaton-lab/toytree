# Cached numerical NNI probes

The optional compiled NNI backend now reuses fixed likelihood factors while
checking a candidate's optimized five-edge neighborhood. Optimization and its
analytical gradients still use the complete local scorer. Each cached scalar
baseline must agree with the complete score to 1e-10 per site before its factors
are used. Adaptive finite differences, stationarity, feasible perturbations and
full refits retain their existing thresholds.

The private probe kernel computes likelihood values only. It supports all six
reversible model families, partial ambiguity and rate mixtures. Unchanged
subtrees remain scaled; fully unknown sites contribute exactly zero. Probe
counts include baseline checks and fallback evaluations.

## Precision guards

Probes at lengths at or below 1e-8 use the original complete scorer. Extremely
short branches with rare equilibrium bases can amplify differences between
algebraically equivalent factorizations. If a cached baseline disagrees, the
caller's baseline is independently checked before disabling caching for that
edge. Multi-edge trials and gradient requests also use the complete scorer.
Cached numerical derivative checks that do not converge or disagree with the
analytical score are retried using the complete scorer with unchanged criteria.
Any apparent feasible improvement is confirmed with that scorer before rejection.
These fallbacks preserve the original verification route rather than relax it.

`stress.py` covers F81/HKY85/GTR with a base frequency as small as 1e-9 and
strongly unequal exchangeabilities. It records cache-versus-complete agreement
separately from existing compiled-versus-NumPy differences. The latter reach
approximately 3.6e-6 in mean negative log likelihood for extreme HKY85 inputs;
this is a pre-existing transition calculation precision issue, **not resolved by
this optimization**. Stable short-distance transition construction needs separate
investigation before asserting accuracy in that regime. `stress.json` preserves
all nine cases, including this limitation.

## Final measurements

| Complete search | Before median | After median |
| --- | ---: | ---: |
| woodmouse | 1.557 s | 1.521 s |
| laurasiatherian | 12.123 s | 9.381 s |

The mammal search improved in every paired repetition (about 12–23%), with a
23% median reduction. Timing ranges still overlap, and the smaller workload is
essentially unchanged. All 12 final endpoints retained topology, likelihood
(within 1e-7 absolute), proposal/refit counts, stopping reasons and audit flags;
frozen NumPy pruning independently reproduced their scores. This is progress
on complete searches, not phangorn parity or evidence of a global optimum.
Fresh-process search peaks changed from approximately 236.4 to 237.5 MiB for
mammals and 219.0 to 220.2 MiB for woodmouse, including compiler/runtime storage.

| 60 complete local fits | Before median | After median | Reduction |
| --- | ---: | ---: | ---: |
| One rate category | 0.915 s | 0.592 s | 35% |
| Four gamma categories | 2.895 s | 1.846 s | 36% |

The local benchmark retains optimization and all numerical verification. It
checks returned lengths and scores before timing. `local-fits.json` and
`summary.json` include individual repetitions rather than just selected best
runs. Compiler warm-up is excluded from timings; first-call behavior will differ.

## Reproduction

Run from the repository root with `OPENBLAS_NUM_THREADS=1`,
`OMP_NUM_THREADS=1`, and `MKL_NUM_THREADS=1`:

```bash
python -m validation.nni_probe_cache.benchmark
python -m validation.nni_probe_cache.check
python -m validation.nni_probe_cache.local_fits
python -m validation.nni_probe_cache.stress
```

`reference.py` freezes the preceding complete-verification implementation with
import roots adjusted for replay. Search runs alternate three fresh-process
repetitions per mode and dataset, warm compiled kernels, and impose a five-minute
process limit. `check.py` independently rescores every endpoint with frozen NumPy
pruning and compares topology, score, proposal/refit counts, stop and audit flags.
The woodmouse workload exhausts its specified refit budget; the mammal workload
stops at a coordinate stall. Neither demonstrates a global optimum.

`local_fits.py` compares six identical local NNI candidates on a simulated 30-tip,
2,000-site HKY alignment with one or four gamma categories, checking returned
lengths and scores before timing. Each of three alternating measured repetitions
contains 60 complete local fits, including numerical verification.

`pilot-runs`, `pilot-summary.json`, and `pilot-probes.py` retain the first
implementation, which reused a scalar kernel that also calculated derivatives.
`value-runs`, `value-summary.json`, and `value-local-fits.json` retain subsequent
value-only measurements before the final precision guards. They are development
records, not the final benchmark results in `runs/` and `summary.json`.

## Regression results

The accelerated inference/core/distance/rooting run passed 2,655 tests; the
default-backend inference run passed 2,164. Each had one intentional alien-tree
skip and three warnings. The focused probe/verification run passed 29 tests.
An earlier parallel default run terminated with exit 143 before completion;
the separate rerun above completed successfully. Its termination cause was not
established. Ruff passed, the documentation rebuilt, and the updated tutorial
was inspected at desktop and 620-pixel widths. See `regressions.json` for scope
and the remaining extreme-input precision limitation.
