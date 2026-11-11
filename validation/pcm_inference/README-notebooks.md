# Canonical PCM notebook audit

Audit date: 2026-10-17. Sources are the 44 PCM, PGLS, related PGLS Cookbook,
and phylogenetic-signal notebooks in `docs/src`. Working notebooks outside
that directory were left unchanged.

## Findings and repairs

The initial static audit found no syntax errors, executable placeholders, or
saved uncaught exceptions. Twenty-six notebooks had nonsequential execution
histories, including 22 import-only cells without execution counts and one
unexecuted discrete-model fitting cell. A fresh kernel run distinguishes these
history problems from broken examples.

- **Bayesian PGLS:** retain the dataset used by its independent posterior
  integration, explicitly distinguish its lambda-0.8 predictor simulation from
  the frequentist tutorial's Brownian predictor, and show its own observed
  traits before fitting. Added labeled tip tiles, a scatter plot, and references;
  moved numerical posterior interpretation before posterior predictive checks.
  Comparisons between estimators must use the same observations and lambda bounds.
- **Ancestral PGLS:** replace the stale normal-test coefficient output with the
  current fixed-lambda Student-t output. Clarify the distinction between these
  coefficient tests and conditional ancestral intervals. The fitted means and
  ancestral variances are unchanged.
- **Tree annotations:** replace the six manually positioned canvas color scales
  in continuous fitting, regime fitting, covariance, and PIC with scales derived
  from annotation marks. Retain shared color mappings in comparisons. Add
  attached headings to unlabeled trait columns and an observed-state legend to
  hidden-rate reconstruction. Show terminal branch lengths in the covariance
  example and offset the labels from the edges.
- **Code presentation:** keep imports separate, expose phylogenetic-signal calls
  as standalone assignments, and construct their comparison table afterward.
- **Nonlinear PGLS:** give each notebook execution its own temporary checkpoint
  directory. A fresh tutorial run no longer implicitly reuses a developer's
  fixed `/tmp` checkpoint paths. Explain persistent paths and explicit resume
  for an actual analysis. Sampling budgets, seeds, model settings, and recorded
  validation-study results remain unchanged. The default-prior width summary now
  uses the computed sigmoid fit; narrower and wider prior results are explicitly
  identified as archived companion-study comparisons.

Scientific Python implementations were not edited for this audit. Existing
warnings, unsuccessful convergence examples, failed-recovery qualifications,
and inconclusive validation results remain visible.

## Execution and publication

All 44 notebooks were reviewed: three contain navigation only, and 41 contain
525 executable cells. Forty executable notebooks completed fresh kernel runs.
All sampling in the nonlinear hierarchical Cookbook was also performed during
this audit. Its step fit continued the audit's own fresh checkpoint after two
completed chains; its sigmoid fit started from scratch. All downstream cells,
figures, and the short predictive demonstration were executed. The sigmoid fit
was repeated to a retained checkpoint after the first full notebook run cleaned
up its temporary files. No pre-audit fit checkpoint supplied the final published
outputs. Notebook metadata record this continuation; the displayed source uses
independently executable fresh-run paths.
The final table correction was executed by replaying these newly generated fits
without additional sampling, so the default-prior row uses the computed result.

As an additional check, the nonlinear notebook was replayed against pre-audit
checkpoints. Both passed current sampler-source and environment compatibility
checks, and the public fit calls verified matching inputs, priors, settings, and
chain counts. Scientific summaries were unchanged. The completed fresh runs
reproduce all 32,000 retained draws exactly, including every recorded draw field:
2,000 step draws and 6,000 sigmoid draws per chain, with four chains each. Sampling budgets,
seeds, priors, and model settings remain unchanged.

All published cells match their canonical sources, with no saved uncaught
exceptions. Inference budgets and defaults were not shortened to pass this audit.

The Bayesian PGLS rerun reproduces its saved summary and diagnostics: slope mean
0.713195, 95% credible interval 0.597331–0.831220; all four chains complete and
pass the convergence gate, with no divergences or depth-limit hits. The
hierarchical replicate-measurement PGLS example also reproduces its numerical
summary and diagnostics. Wall times and object addresses naturally differ.

The nonlinear Cookbook explicitly reads archived companion-study summaries and
width draws from `validation/pcm_inference/pgls_nonlinear`. Executing the
notebook checks those displayed records and runs its own fits; it does not rerun
the entire external validation study or establish new calibration evidence.

Reviewed 144 rendered figures, including full-size checks of updated plots and
reduced-width contact sheets. Adjusted simulation tile offsets, multivariate
color-scale spacing, and a histogram axis-title offset where labels overlapped.
The documentation build passes, and 6,157 local links and fragments across the
selected published pages resolve. Static SVG and stylesheet checks were used;
interactive browser inspection at mobile widths was not performed.

## Reproduction

Use an environment with the optional Bayesian dependencies and a Jupyter kernel
pointing to that environment. This audit used Python 3.12.4, NumPy 1.26.4,
SciPy 1.14.0, pandas 2.2.2, Pyro 1.9.2, and CPU PyTorch 2.14.1. Set
`OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` to avoid nested thread pools.
Exact versions and notebook source hashes are in the companion JSON record.

Execute and publish selected notebooks through the repository helper, for example:

```bash
python docs/nb_to_md.py pgls-bayesian pcm-asr-pgls pcm-covariance
python -m zensical build -f mkdocs.yml
```

The full set is listed in `results-notebook-audit.json`. The longer threshold and
nonlinear examples retain their full teaching budgets; completion alone does
not establish convergence or statistical calibration.
