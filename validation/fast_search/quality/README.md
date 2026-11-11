# Fast-search recovery and stress panel

This development-only panel tests preservation of inference quality while pursuing
phangorn parity. It is not a timing study: each method is run once per input, in a
fresh process, with a 300-second search limit. The inputs were saved before search
outcomes were examined. FASTA hashes, exact starting/generating trees, model
parameters, and seeds are in `inputs/manifest.json`.

## Design

The 24 inputs cross 8/16/30 tips, seeds 17/29, and four scenarios:

- **Distance start:** 2,000 HKY sites, starting from TN93 distances, BIONJ, and a
  nonnegative distance-based branch refit.
- **Short and missing:** 500 GTR + four-category gamma sites, with independently
  masked 10% observations, using the same distance-start construction.
- **Distant start:** 1,000 HKY sites and an independently generated random starting
  topology; starting RF distances range from 8 to 50.
- **Misspecified model:** 1,000 GTR + gamma sites fitted with constant-rate HKY,
  starting from distance inference.

The generating trees are clocklike with height 0.3 before suppression of their
binary drawing root. These are small, moderately divergent simulations. Seventeen
of the eighteen distance-derived starts already have the generating splits;
one short/missing input has starting RF 6. The six independent random starts
supply the deliberately difficult topology starts. Do not describe every case
as difficult, or extrapolate this panel to severe composition heterogeneity,
large arbitrary empirical starts, or long alignments.

The previous accelerated standard policy, experimental fast policy, and
phangorn 2.12.1 receive identical alignments and starting trees, matching initial
models/frequencies and gamma settings. ToyTree retains its full numerical
verification; phangorn completion means its optimizer returned normally. This is
not a claim that both programs use identical termination certificates.

## Results

All **72 results** completed, with no recorded inference errors or timeouts, and
passed independent ToyTree NumPy likelihood rescoring using their returned models
and gamma shapes. The checker retains missing/failed results; it does not discover
cases only through successful phangorn output files.

Fast and accelerated standard search have the same topology in **24/24 cases**,
and no fast result has a lower likelihood outside the existing numerical
comparison tolerance. Fast and phangorn agree on topology in **23/24 cases**;
none of the fast likelihoods is lower outside that tolerance. These are observed
results, not proof that the search heuristics are equivalent on arbitrary inputs.

Exact recovery of the generating topology is **20/24** for both ToyTree policies
and **21/24** for phangorn. The exception is `short_missing-30-29`: both ToyTree
policies return RF 2 from the generating tree, versus RF 0 for phangorn, while
ToyTree's log likelihood is higher by 0.05933. A higher observed-data likelihood
can favor a different topology in finite noisy data. This result must not be
hidden behind a claim of uniformly better or identical recovery.

`summary.json` retains every case, signed score differences, between-method RF
distances, and generating-tree RF distances. `results/checked-summary.json`
contains the independently rescored values. Single-run times are retained as
raw diagnostics but are not used to claim speed parity.

## Reproduction and remaining scope

Run `prepare.py` as a module from the repository root. Set one BLAS thread and
use `complete_benchmark` with:

- `TOYTREE_PARITY_MANIFEST=validation/fast_search/quality/inputs/manifest.json`
- `TOYTREE_PARITY_OUTPUT=validation/fast_search/quality/results`
- `TOYTREE_PARITY_REPETITIONS=1`
- `TOYTREE_PARITY_WARMUPS=0`

Pass case indices 0 through 23. Run `check_complete` with the same manifest and
results directory, then `python -m validation.fast_search.quality.check`.
Existing outputs are retained; use a new directory to measure changed source.

The large primary panel, empirical controls, long-alignment cases, and exhaustive
small-tree comparisons of the new policy still remain. This panel supports the
new implementation's compatibility with the previous search on its tested inputs;
it does not satisfy every performance or recovery gate of the overall goal.

The panel's source snapshot predates the subsequent cache-lifetime cleanup. That
cleanup does not change numerical operations; its separate five-pair 500-tip
comparison verifies identical serialized trees, scores, and work, with dedicated
lifetime/fallback tests. The 72 quality runs are not claimed as a rerun of that
later source snapshot.
