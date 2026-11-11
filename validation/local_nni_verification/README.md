# Local NNI derivative verification

The historical woodmouse probe in `../inference_release/study.json` stopped after
five proposals because a fixed finite-difference step falsely rejected a local
fit. That record remains unchanged.

At the rejected candidate, two branches were about 0.00104 substitutions/site.
The analytic mean-objective derivatives were about -1.75e-8 and -3.43e-8;
the fixed-step numerical estimates were -2.89e-5 and -2.99e-5. Independently
refining the finite differences gave -6.20e-8 and -8.01e-8. The optimizer's
projected score was already below the existing 1e-5 acceptance threshold.

Local NNI now uses the same bounded adaptive finite-difference verifier as
full-tree fits. Refinement depends only on numerical estimates and roundoff,
not on agreement with the analytic gradient. Unconverged estimates are rejected.
Derivative agreement, projected optimality, nonworsening and feasible-improvement
thresholds remain unchanged. This fixes verification accuracy; it does not relax
acceptance or change the likelihood or optimizer.

## Reproduction and result

From the repository root, with the development environment active:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python validation/inference_release/study.py '["woodmouse",0,15]'
python -m pytest tests/infer/test_local_nni_verification.py
```

`woodmouse.json` records the follow-up using the same data, model and budgets.
The score improves from -1759.4588502683512 to -1758.4805100422336, independently
rescored using full-tree pruning. The run reaches 72 proposals and 30 full refits,
then stops at `max_refits`, without numerical errors. It does **not** certify
neighborhood completion or a global optimum. Input alignment and tip/link/length
invariants are checked by the reused study script. Data provenance and software
context are in the historical release record.

Regression tests also check a short-branch objective with a known minimum,
rejection of unconverged numerical estimates, and rejection of an incorrect
analytic score. See `regressions.txt` for the full inference-suite result.
