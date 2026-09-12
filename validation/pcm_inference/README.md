# PCM inference hardening and validation

This developer roadmap tracks work on `fix/pcm-inference-hardening`, branched
from local `main`. Baseline: 217 PCM tests pass. Existing working notebooks
`docs/pcm-fit-discrete.ipynb` and `docs/make-ultrametric-old.ipynb` are protected.

## Contract

Keep public method names, simulator contracts, and result types. Labeled data
align by explicit node identity; arrays remain positional where supported.
Reject duplicate/ambiguous identities and invalid branches before transforming
trees. Continuous single-trait observations must be complete; CTMC missing
observations are marginalized; regression uses formula-based row filtering.
Zero branches are valid, while explicit epsilon floors are approximations.
Singular Gaussian covariance must raise an actionable error, without hidden
adaptive jitter. Keep root conventions and distinguish conditional ancestral
variance from uncertainty in fitted parameters.

## Ordered milestones

1. Shared validation, regression tests for K alignment and CTMC underflow;
   covariance, BM, PIC, PGLS and Gaussian ancestral conditioning checked against
   independent dense calculations. Preserve root-height normalization in PGLS.
2. Stable OU/EB kernels, validated bounds and boundary evaluation; K and Pagel's
   covariance lambda with observation error; seeded corrected permutation tests.
3. Log-domain CTMC likelihood and posterior messages, ER/SYM/ARD constraints,
   state order, separate root prior, optimizer diagnostics and independent
   enumeration checks; stochastic-map uniformization and rejection regressions.
4. Bounded PGLM family/link, IRLS, dispersion, penalty, convergence and uncertainty
   audit. Report latent simulator/fitter mismatch separately; do not replace the
   estimator or call its approximate objective an integrated likelihood.
5. Reproducible fit/score studies, stored external reference fixtures, executed
   canonical notebooks and published pages for all eight inference topics;
   focused tests, docs build, coherent commits and full-suite integration.

Failed fits remain inspectable but cannot receive normalized model weights.
Undefined AICc must be explicit. Exact correctness gates are separate from
empirical bias, RMSE, coverage, convergence, boundaries and timing diagnostics.
Include balanced/asymmetric/polytomous/non-ultrametric trees, reordered and
missing data, zero edges, constant traits, weak signal, saturation and rescaling.

## Reproducible evidence

The runner will provide suite selection, quick/confirmation modes, separate
fit/score stages and task-level multiprocessing. Each task uses independent
deterministic streams and is cached with configuration and numerical-source
provenance. Documentation edits must not invalidate fits. Track compact scored
summaries; bulky fit caches stay ignored. Scoring must never refit.

Independent references include dense Gaussian equations and exhaustive CTMC
enumeration. External comparisons target ape PIC, phytools signal and geiger
continuous fitting after matching root, units, error and bounds. Never label
unexecuted or unmatched external comparisons as verified parity.

## Remote execution protocol

Before a substantial remote study, finish local focused tests and commit the
reviewable implementation, then explicitly push the study branch:

```bash
git switch fix/pcm-inference-hardening
git status --short
git push -u origin fix/pcm-inference-hardening
# On the remote checkout (with its own clean working tree):
git fetch origin
git switch --track origin/fix/pcm-inference-hardening
git pull --ff-only
python -m pip install -e '.[test,docs]'
python validation/pcm_inference/run_validation.py --mode confirmation --stage fit --ncores 8
python validation/pcm_inference/run_validation.py --mode confirmation --stage score
```

Record `git rev-parse HEAD` and runner provenance. Return compact result JSON
and logs using scp/rsync into this directory; transfer caches separately only
when needed. Inspect returned results before committing them locally. Do not
switch branches over uncommitted changes or sync over the protected notebooks.
This protocol does not initiate a remote run or publish changes automatically.

## Progress

- Baseline confirmed: 217 PCM tests pass.
- Implementation and evidence are recorded below as milestones complete.
