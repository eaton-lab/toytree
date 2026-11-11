# Hidden-rate tutorial example and hardening audit

The fitting and reconstruction tutorials use a selected simulated character to
show when a hidden-rate model can help. This is a teaching example, not a random
sample for estimating recovery rates or calibration. Selection used both
observed-data model support and ancestral scores against simulation truth.

## Selected dataset

`contrast-256-804` uses a 256-tip birth–death tree (crown age 10, birth rate 1,
death rate 0.1, tree seed 801). A binary character changes at 0.15 in slow H1
and 3.0 in fast H2, with symmetric regime switching at 0.05. Simulation seed
804 and a uniform compound root prior make the example reproducible. Only tip
character states are fitted. Ancestors and all regimes are withheld.

The fitted model has two binary ER regimes and symmetric switching: three free
rates. Ordinary ER has one free rate. Both use a uniform observed root marginal.
Rates have units of inverse branch time. Hidden names are exchangeable here;
comparisons align regimes by their fitted observed-change rates.

With ten starts and optimizer seed 406:

- Hidden log likelihood: approximately −121.97024; ordinary ER: −135.76718.
- AIC advantage for hidden ER: 23.59387 (ER AIC minus hidden AIC).
- Fitted slow/fast rates: approximately 0.12535 and 3.90057; switching: 0.056369.
- Binary ancestral Brier score: 0.093573 versus 0.113485 for ER, about 17.5% lower.
- Classification error: 16.08% versus 15.69% for ER (41 versus 40 of 255 ancestors).

The Brier score here is `mean((P(present) - true_present)**2)` over all internal
nodes, including the root. Some other validation tables use the sum over both
binary categories, which is twice this value. The lower Brier score concerns
probability quality; it does not imply more correct most-probable assignments.
Nodes on the same tree are correlated, and no sampling uncertainty is inferred
from treating these nodes as independent replicates.

## Search and sensitivity checks

The [JSON report](results-hidden-tutorial-audit.json) retains all 28 newly explored candidate datasets, including
cases favoring ER and cases with nearly zero or indistinguishable fitted rates.
The first 16 candidates used ten starts; the final 12 used six starts for
screening. The selected example was then refitted with ten and twenty starts.
Initial screening files retain their original, more compact diagnostics.
The reproducible case definitions are in `hidden_tutorial_audit.py`.

Checks on the selected realization use:

- Ten starts, seed 406, default rate bounds (the tutorials).
- Twenty starts, seed 407, default bounds.
- Twenty starts, seed 408, direct-rate bounds from 1e-5 to 100.
- Ten starts, seed 406, branch durations multiplied by 100 and default bounds.

All four selected fits converge away from their bounds. Best log likelihoods
agree within 1e-7 and ancestral Brier scores within 1e-6. After adjustment for
time units, rates agree within relative tolerance 1e-4. The final check
preserves likelihood and probabilities while dividing rates by 100. Restart records remain available to distinguish poorer local
solutions from disagreement about the best fit. These checks assess numerical
stability of this example, not uniqueness of the likelihood maximum or
uncertainty in the rates.

The prior 48-tip tutorial example (unittree height 3, tree seed 301, character
seed 302, observed rates 0.12/1.3, switching 0.2) had saturated fitted rates and
little support over ordinary ER. Its lesson remains relevant: convergence and
`boundary=False` do not establish identifiability. The new example emphasizes a
benefit while retaining that qualification in the fitting guidance.

## Reproduction

Run from the repository root in the toytree development environment. Setting
BLAS threads to one substantially reduces overhead for these small matrices.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.hidden_tutorial_audit \
  --case contrast-256-804 --nstarts 10 --optimizer-seed 406 --output /tmp/hidden-main.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.hidden_tutorial_audit \
  --case contrast-256-804 --nstarts 20 --optimizer-seed 407 --output /tmp/hidden-restarts.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.hidden_tutorial_audit \
  --case contrast-256-804 --nstarts 20 --optimizer-seed 408 \
  --rate-bounds 1e-5 100 --output /tmp/hidden-bounds.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.hidden_tutorial_audit \
  --case contrast-256-804 --time-scale 100 --output /tmp/hidden-units.json
```

Omit `--case` to rerun all candidates. Use `--nstarts 6` when reproducing the
final contrast-group screening. Both canonical notebooks in `docs/src` contain
standalone simulation and fitting code; no cached fit is required.

## Implementation hardening

- Check every observed label before deduplication, preventing Boolean values
  from being silently treated as integer states.
- Preserve declared state order and absent categories from tree features,
  categorical Series, and per-column metadata. Hidden and observed columns
  carry their own label orders.
- Attach appropriate labels to reconstructed character, regime, and joint
  probability features, including when storing them on the tree.
- Validate returned optimizer vectors and independently recompute finite
  objectives at those rates. Invalid starts remain recorded as failures and
  cannot displace a valid result. The rate-fitting helper is shared with the
  correlated model.

The regression suite covers these cases alongside independent compound-state
enumeration, CTMC reductions, and existing numerical tests. Broader performance
evidence remains in `results-hidden-confirmation.json`; this selected example
must not replace that study.
