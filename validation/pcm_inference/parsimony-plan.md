# Move parsimony trait indices into PCM and validate them

Independent worker review completed without repository edits. Implementation
starts only after the ANOVA work is complete.

## Findings

The method studies traits on an existing topology and belongs in PCM. The
current multifurcating Fitch traversal undercounts changes: a three-state
three-tip star scores 1 instead of 2 and produces CI=2; an AABB four-tip star
scores 1 instead of 2. Scoring mutates every node's `fitch` feature and leaves
the final permutation's annotations behind. Mixed selectors can overwrite the
same tip. Tuple-valued states break permutation-array construction, and floats,
Booleans, and strings are accepted as permutation counts. Undefined CI/RI
values are replaced with 1, and RI clipping conceals score errors.

These defects were independently checked against installed phangorn 2.12.1.
The source is `toytree/infer/src/parsimony.py`; eight existing tests mostly
exercise small binary trees.

## API and migration

Expose the implementation from `toytree/pcm/src/traits/parsimony.py` as:

```python
toytree.pcm.consistency_and_retention_indices(
    tree, trait, npermutations=10_000, rng=None,
) -> pd.DataFrame

tree.pcm.consistency_and_retention_indices(
    trait, npermutations=10_000, rng=None,
)
```

Keep positional compatibility, the four result rows and five columns, existing
metadata keys, and `rng`. Apply the shared simulation RNG contract, including
SeedSequence support. Keep the old infer entry point as a forwarding wrapper
with a call-time DeprecationWarning. Previously importable helpers also forward
from the old source module, without becoming new public PCM methods.

## Scoring and validation rules

Use equal-cost unordered Sankoff dynamic programming for all tree shapes. For
each child cost vector D, add `min(D[a], 1 + min(D))` to the parent cost for
state a; minimize the root costs. This is exact in O(edges * states), including
hard polytomies, and agrees with Fitch on binary trees. Do not resolve
polytomies or infer a different topology. Symmetric scores ignore rooting and
branch lengths; zero-length edges remain edges.

Normalize complete tip mappings, labeled Series, or feature names into tip
index order, encode atomic hashable states once, and precompute topology arrays
for reuse across permutations. Reject missing/nonfinite numeric states,
unhashable states, duplicate labels or resolved aliases, ambiguous tip names,
foreign/internal nodes, Boolean indices, and incomplete or unsupported inputs.
Tuples remain atomic states. Character labels such as '?' and '-' are ordinary
states, not inferred missing/ambiguity notation. Do not mutate the tree or data.

For n tips, K states, maximum state frequency M, and score s, calculate:

- minimum steps m = K - 1;
- maximum steps g = n - M;
- CI = m/s; RI = (g-s)/(g-m); RCI = CI*RI.

Return NaN for undefined ratios and propagate it to that index's null summaries
and p-values. Keep valid scores and score tests for constant, singleton, and
one-tip cases. Remove clipping; violations of m <= s <= g indicate an internal
error. Add compact metadata for m, g, K, informative status, undefined reasons,
and `polytomy_mode='hard'`.

Require a non-Boolean integer permutation count >=0. Zero requests descriptive
indices only. Preserve inclusive tails and `(exceedances + 1)/(B + 1)`. Explain
that defined indices are monotone transformations of the same score at fixed
state frequencies, so their matching signal tests are not independent evidence.

## Independent verification

1. Regressions for both star defects, mutation, aliases, tuple states, undefined
   ratios, and invalid permutation counts.
2. Exhaustively enumerate internal-state assignments on small binary,
   asymmetric, multifurcating, and differently rooted trees, directly counting
   changed edges; calculate index formulas independently.
3. Check invariance to rooting, child order, state names, observation order,
   branch rescaling, and zero branches, and complete preservation of inputs.
4. Enumerate small permutation distributions; verify both tails, ties,
   correction, undefined propagation, zero permutations, and RNG advancement.
5. Store reproducible R phangorn Sankoff/CI/RI fixtures with trees, traits,
   generator script, and versions. Compare NaN-aware values; ordinary tests
   must not require R.
6. Extend the validation runner's exact gates and benchmark 100/500 tips with
   2/4 states. Report runtime without flaky timing thresholds.
7. Test PCM exports and the old warning shim; run focused PCM/infer tests and
   integration, execute notebooks, build docs, and inspect figures/tables.

## Documentation

Revise the canonical `pcm-parsimony-CI-RI` notebook and generated page, retaining
its URL, and move its navigation entry from infer to PCM. Keep useful original
wording and the seeded 20-tip, three-state simulation.

Explain minimum-change fit and its distinction from CTMC transition rates or
actual historical event counts. Draw the simulated tree with labeled tip tiles
before analysis. Work through m, s, and g alongside the observed results.
Compare the trait with a frequency-preserving shuffle on the same tree. Add
small exact clustered/interleaved examples, a hard-polytomy example, and
constant/singleton examples explaining undefined ratios and zero permutations.

In the four-tip AABB star example, the hard-polytomy score is 2, CI is 0.5,
and RI is 0, but every count-preserving permutation has exactly the same score.
Use this to distinguish descriptive homoplasy from evidence against the
permutation null. Also explain why singleton-only characters can have CI=1
without informative shared-state groupings. Minimum-change scores do not count
unobserved reversals or repeated historical transitions.

Keep a didactic visual style, automatic Toyplot HTML rendering, references
cited throughout, and a near-end validation section with precisely scoped R
agreement. Do not claim that RCI generally makes unrelated datasets comparable;
state frequencies and taxon counts still matter. Link simulation, CTMC fitting,
and phylogenetic-signal pages. Preserve protected user notebooks.

References include [Kluge & Farris (1969)](https://doi.org/10.1093/sysbio/18.1.1),
[Fitch (1971)](https://doi.org/10.1093/sysbio/20.4.406),
[Sankoff (1975)](https://doi.org/10.1137/0128004), [Farris (1989)](https://doi.org/10.1111/j.1096-0031.1989.tb00573.x), and
[phangorn CI/RI documentation](https://klausvigo.github.io/phangorn/reference/CI.html).
No tree search, new cost models, ambiguity/missing-state inference, or ancestral
reconstruction is included in this work.

## Performance refinement from independent prototypes

Precomputing topology alone still leaves substantial interpreter overhead at
10,000 permutations. Use one private Sankoff scorer with an added batch axis,
including batch size one for the observed trait. Generate each permutation
separately, in replicate order, preserving Generator advancement. Retain one
integer null-score vector and derive the index summaries from those scores.

Choose an internal batch size no greater than 64 and adapt it to a 16 MiB
DP-workspace target using `nnodes * nstates * sizeof(int32)` per replicate.
This is a workspace target, not a total-process memory guarantee; at least one
replicate must fit. Handle partial final batches. No new public control or
parallelism is required. When `g == m`, all scores must equal `m`; skip DP
allocation but retain one Generator.permutation call per requested replicate.

The independent temporary prototype matched exhaustive ancestral assignments
on four small topologies (268 permutation checks). Batch sizes 1, 16, 32, 64,
and 128 produced identical scores and final Generator states over 1,003 draws.
A high-state case (500 tips, 400 states) selected batch 10 and matched scalar
scores and Generator state using about 16 MB of DP storage.

Under the concurrent ANOVA workload, measured CPU time for 10,000 batched draws
was 1.18–1.22 seconds at 100 tips and 5.55–5.68 seconds at 500 tips (two/four
states). Scalar times extrapolated from 200 draws were roughly 50 and 255
seconds respectively. These are prototype feasibility measurements, not
performance claims for the final implementation. For 500 tips/four states,
peak traced allocation was 1,531,528 bytes, including a 1,022,976-byte DP array.
Repeat and record final implementation benchmarks after correctness checks.
