# Ancestral-state CLI readiness and hardening

Audit date: 2026-10-21. This records the supported reconstruction scope; it does
not declare every inference configuration or every dataset scientifically adequate.
The public numerical objectives, sampler defaults, convergence thresholds and
reference-test tolerances are unchanged.

## Readiness decision

All ten existing commands can remain exposed within their documented scope.
No placeholder implementation or numerical release blocker was found in this
audit. The first run passed **448 tests**, with 6 archived research tests deselected
and 5 expected short-chain mixing warnings. It included the existing 53 CLI tests
and independent scientific references, not only CLI-to-Python comparisons.

| Command | Evidence inspected and exercised | Qualification retained |
|---|---|---|
| conjunctive | `test_ancestral_conjunctive.py`; unanimous descendants, missing observations, state types and HyPhy exports | Deterministic classification, no uncertainty or fit |
| ctmc | `test_ctmc_pruning.py`, `test_ctmc_state_labels.py`; independent enumeration and node evidence | Probabilities condition on fitted rates and the root prior |
| hidden-ctmc | `test_hidden_optimized_references.py`; saved matched corHMM fixtures and independent compound-state checks | Hidden classes may be weakly identified; convergence and boundaries matter |
| correlated-ctmc | `test_correlated_validation.py`; independent binary compound-state and phytools references | Reconstruction does not establish calibrated significance of dependence |
| threshold | `test_threshold_release.py`, execution/resume tests, BM R references; [threshold evidence](README-threshold.md), [OU evidence](README-threshold-ou.md), [root probability audit](README-threshold-root.md) | Completion, coordinate mixing, probability MCSE and biological adequacy are separate checks |
| continuous | `test_gaussian_tree.py`, inference hardening; independent Gaussian conditioning | Conditional variance excludes fitted-parameter uncertainty |
| continuous-regime | `test_continuous_regime_ml.py`; independent transition and dense Gaussian checks | Only documented sharing and root conventions are supported |
| multivariate-continuous | `test_multivariate_r_references.py`; matched mvMORPH covariance and conditioning references | Conditional covariance is not full parameter-integrated uncertainty |
| pic | `test_pic.py`; independent contrast fixtures and multifurcation checks | Point estimates; no fabricated model fit |
| pgls | `test_pgls.py`, `test_pgls_pruning.py`, inference hardening; independent dense conditioning | Conditional response variance; missing-predictor fallback is reported |

Broader completed studies and their unsuccessful cases remain in
[the inference record](README.md). In particular, this CLI work does not resolve
rare-category MCMC mixing, correlated-model significance calibration, or the
multivariate study's undercoverage when fitted parameters are treated as known.
Archived experimental samplers remain outside public CLI discovery.

## Repairs and execution contract

- Ordinary CTMC, continuous reconstruction and PIC now validate `inplace` as a
  Python/NumPy Boolean. PGLS validates its two predictor-warning/use controls.
  Previously a string such as `"no"` could enable mutation or predictor use.
  PIC validates epsilon before reading observations. Public signatures, valid
  inputs and inference defaults are unchanged.
- Shared threshold execution and extension validators serve both the Python
  lifecycle and CLI preflight. Argument-only failures precede input reads;
  scientific/tree-dependent checks remain with the public methods.
- Model-specific bounds and selection flags reject explicitly irrelevant uses;
  omitted contextual defaults remain accepted. Prefixes start with a letter and
  contain only letters, digits and underscores. Schemas describe these rules.
- Collision checks include attributes and metadata declarations. PGLS resolves
  its response with the existing formula preparer before fitting. Whole results
  are validated and installed on a staged copy before changing the working tree.
- Results require unique integer node identities, complete finite probabilities,
  finite continuous estimates, nonnegative variances, and correctly ordered PSD
  node covariances. Existing scientific tolerances are reused. Missing conjunctive
  states and unavailable MCSE remain distinct from invalid numerical results.
- Tree files use the shared staged publisher, preserving existing permissions.
  Bundle rollback remains in place if tree publication fails. Atomic replacement
  is per file, not a cross-filesystem transaction. Checkpoints are never rolled
  back or deleted with a failed reconstruction export.
- Result JSON retains requested API settings and separately records effective
  public fit settings, including state order and threshold sampler settings.
  Conditional variance, posterior liability intervals and MCSE are distinguished
  in generated feature metadata.

## Reproduction

Use the development environment with `OPENBLAS_NUM_THREADS=1`. The focused new
regressions are `tests/pcm/test_ancestral_controls.py` and
`tests/cli/test_anc_state_hardening.py`. Existing adapter, storage, resume,
serialization and publication tests remain in `tests/cli/test_anc_state_cli.py`.
The validation runs and documentation results below are updated after execution.

### Completed verification

The independent-reference baseline passed 448 tests (6 archived research tests
deselected). The final CLI/core/PCM-control group passed 368 tests; the complete
I/O and data suites passed 473. The separate threshold lifecycle/budget/release
group passed 106 tests: **947 tests across the three disjoint acceptance groups**.
Machine-readable counts and environment versions are in
[`results-cli-readiness.json`](results-cli-readiness.json). These groups are
reported separately from the overlapping initial baseline.

All 21 rendered method help examples ran at their advertised defaults using
appropriate metadata-bearing inputs. The reproducible runner is
`validate_cli_examples.py`; threshold examples are execution checks, not evidence
that their default budgets meet every diagnostic threshold. The default command
warnings are retained in the temporary run logs.

The CLI documentation suite passed all 13 tests, including executable workflows
and their drawing/metadata outputs. The canonical ancestral-state overview has
only a Markdown cell; its updated prose was republished with existing outputs.
The documentation build succeeded and 409 guide links, assets, incoming links,
and CLI help links passed checks. All ten method help pages were reviewed for
framing, groups, lowercase metavars, examples and workflow links.

One combined verification run ended with SIGTERM before a summary, without a
reported test failure. The acceptance groups were rerun separately to obtain
complete results. No test assertion or scientific tolerance was relaxed. A new
root-prior test compares exactly with the public API's resolved prior rather
than assuming its floating-point stationary distribution is exactly uniform.
