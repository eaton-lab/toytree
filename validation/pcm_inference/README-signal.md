# Phylogenetic signal hardening (2026-10-06)

Reproduce the focused checks from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest -q \
  tests/pcm/test_phylosignal_k.py \
  tests/pcm/test_phylosignal_lambda.py \
  tests/pcm/test_inference_hardening.py \
  tests/pcm/test_phylosignal_hardening.py
```

Result in the toytree-dev environment: **88 passed**. This includes 12 new
regression cases, independent dense-solve calculations, and existing stored R
reference checks. Two SciPy RuntimeWarnings occur while probing singular trial
covariances in the zero-error lambda limit; the returned estimates pass the
zero-error and unit-invariance checks. Invalid trial likelihoods remain infinite,
without diagonal jitter.

## Cases and corrections

- **Permutation ties:** every assignment on an equal-length star has K = 1.
  Floating-point differences previously gave p = 0.51 for the eight-tip,
  length-three fixture. Counting numerical ties within relative tolerance
  1e-12 returns p = 1, also checked at branch lengths 0.1 and 1e-9.
- **K with unequal errors:** the former variance search stopped at the no-error
  rate estimate (2.43858 in the six-tip fixture). An independent Gaussian
  likelihood optimization places the ML rate near 3.28. The expanding search
  recovers this optimum, its likelihood, and the resulting K. The returned
  rate and K covariance retain the established n/(n-1) correction; the
  likelihood uses the uncorrected ML rate.
- **Invalid lambda likelihoods:** `(a:0,b:1,c:2);` without observation error
  has no valid covariance for this model. It now raises an informative error
  instead of returning an apparent likelihood-ratio p-value of one.
- **Identification:** star-tree covariance does not depend on lambda. Zero
  fitted process variance with observation error likewise removes lambda's
  effect. Both return `identifiable=False`, representative lambda zero, and
  no p-value. This is a structural check, not a general diagnostic of weak
  identification. Returned search bounds describe the supported nonnegative
  branch-length transformation.
- **Failed optimization:** a finite but unconverged lambda fit has no reported
  test p-value. A failed error-aware K permutation fit aborts the test.
- **Independent references:** a hand-built non-ultrametric covariance and
  direct linear solves check K and its seeded upper tail. Additional checks
  cover the zero-error limit, trait rescaling, offsets, and matched SE units.
  Existing tests cover labeled alignment and branch-unit invariance.

K now reuses its original covariance factorization through ordinary
permutations. Likelihood calculations center observations before profiling the
mean, reducing cancellation from large trait offsets.

## Scope

These checks establish numerical behavior on specified cases, not general
Type I error calibration or power. Lambda retains a conventional chi-square(1)
likelihood-ratio reference, whose boundary and small-sample limitations remain.
Stored R fixtures compare K with and without SE on two four-tip trees and
lambda likelihoods at fixed parameters; they do not compare all optimized
lambda fits or randomization p-values. See the [main validation record](README.md)
and [fixtures](fixtures) for the original study and matched assumptions.

The executed teaching notebook uses a BM realization and a permutation of the
same values (seeds 61 and 64 on a 24-tip tree, seed 60). K is 1.032 versus 0.586,
with permutation p-values 0.017 versus 0.529 (999 permutations, seed 62).
Estimated lambda is 0.845 versus zero. These are illustrations, not a new
recovery study or a dataset chosen to estimate power.
