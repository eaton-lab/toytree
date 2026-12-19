# Full joint-likelihood pruning optimization

This pass profiles and accelerates the existing joint fitter without changing
models, optimizers, numerical tolerances, starts, search budgets, or public APIs.
It follows the [joint verification cache](../joint_fit_cache/README.md).

## Development and testing plan

1. Profile a 100-tip, 500-site HKY85 fit with four gamma categories and fitted
   kappa, frequencies, and gamma shape.
2. Optimize demonstrated pruning costs; keep the previous implementation as a
   frozen differential reference.
3. Test exact pattern likelihoods and branch/model/rate scores, independent
   derivatives, complete fits, input ownership, and temporary-cache lifetime.
4. Compare complete fits in isolated single-threaded processes, including an
   ablation that uses only the normalization optimization.
5. Recheck longer, unbalanced inputs, record unsuccessful fits/timeouts, and
   publish performance limits alongside executed tutorials.

## Profile and retained changes

`profile-before.txt` records the preceding implementation. In that instrumented
100-tip gamma fit, `_evaluate_category` accumulated about 16 seconds, including
8.6 seconds in normalization. Model-coordinate decoding, gamma category creation,
and spectral model derivatives were each below 0.2 seconds. Profiling adds
instrumentation cost; use the separate uninstrumented benchmarks for speed claims.
The follow-up `profile-after.txt` records normalization at about 3.2 seconds
and full category evaluation at 10.8 seconds in the instrumented fit, versus
8.6 and 16.0 seconds before. There are 330,388 normalization calls rather than
400,520; avoided category forward passes account for the reduction. Model and
gamma construction remain small costs, so broader parameter caching was not
introduced.

Four-state normalization now obtains each row maximum with three column-wise
NumPy maximum operations. It avoids repeatedly reducing strided rows of four
states and retains the same maximum and subsequent division. It does not change
scaling frequency, underflow handling, site order, or summation order.

A mixture gradient first needs the likelihood of every category to compute its
posterior weight. Previously it then repeated each forward traversal during the
reverse score calculation. The new path temporarily retains forward partials,
child contributions, transition matrices, and root probabilities/likelihoods for
that evaluation. The same reverse calculation uses those states once. Category
order and arithmetic are unchanged. Model derivatives and gamma calculations are
not approximated or reused across different parameter values.

The private cap is **32 MiB of retained array payload**, computed before retaining
states. It is not a cap on total process memory: working arrays, Python objects,
pattern compression, optimization, and the separate verification cache also use
memory. Above the cap, the original two-pass algorithm runs. No cross-evaluation
cache keys or invalidation rules are needed: states are local, released as used,
and discarded on return or exception. Nongradient and homogeneous evaluations
retain their existing paths. No dependencies or user-facing controls were added.
Existing evaluation counters still count category evaluation requests, including
score passes; they are not counts of distinct forward traversals. Runtime and
explicit transition-call tests measure the avoided work.

## Numerical and regression evidence

`tests/infer/test_joint_pruning.py` adds 254 checks. Cached and uncached paths are
exactly compared with the frozen reference across K80, HKY85, TN93, GTR, both
ambiguity policies, homogeneous/gamma/zero-rate mixtures, balanced and ladder
trees, stars, unary roots, singleton trees, zero edges, stored stems, and several
length scales. Weak references check cache release. Transition-call counts check
that caching actually avoids the second forward pass, while the disabled path
retains it. Changed models are reevaluated without stale states.
Eight complete-fit comparisons additionally require exact fitted parameter and
edge tables, model matrices, gamma mixtures, trees, likelihoods, and failed-start
records, while preserving the input tree and alignment.

Existing gradient tests independently compare derivatives against finite
differences and matrix-exponential Frechet derivatives. Existing joint/cache,
root-allocation, likelihood-enumeration, gamma, and search checks also remain.
The broad run reports **2,781 passed, one skipped, one failed**. The failure is the
known unrelated `test_public_docs_have_scoped_statuses_without_selector_claims`,
which expects "Compatibility only" in the time-tree overview. The skip concerns
alien-tree tests pending redesign. See `regressions.log`.

## Reproducible performance study

Use [RESULTS.md](RESULTS.md) for measured results. All runs use seed 17, one BLAS
thread, the same unchanged fitting options, full final rescoring, and a
five-minute per-process timeout. `reference_sequence_tree.py` freezes the
preceding pruning implementation; the reference worker swaps only the private
pruning context. It retains the preceding cached verification, rather than
comparing against an older slower verifier.

The main matrix is 30/100 tips, 500 sites, homogeneous/four-category gamma,
with one warm-up followed by three measured fresh processes per version.
Elapsed time covers complete fitting and independent rescoring, not simulation
or setup. Peak RSS covers the whole process. Ablation uses the old pruning
context with only the new normalization helper, on the 100-tip gamma workload.
Hard cases use 30/60-tip ladders and 2,000 sites with gamma; these are single
paired stress checks, not repeated timing estimates. Wrong-topology search
recovery is outside this performance comparison. A separate recovery phase
replays the earlier 60-tip ladder timeouts with their original seed 29, 2,000
sites, gamma rates, and both original-topology and random-topology starts. Those
are fixed-topology fits, not topology searches; capped runs remain unfinished.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python validation/joint_pruning/study.py benchmark
python validation/joint_pruning/study.py ablation
python validation/joint_pruning/study.py hard
python validation/joint_pruning/study.py recovery
python validation/joint_pruning/summarize.py
python -m pytest tests/infer tests/core tests/distance tests/mod tests/rtree tests/io -q
```

The runner resumes saved results. Move existing results aside before regenerating.
`normalization-only.json` and `forward-reuse.json` are exploratory measurements,
not the final repeated comparison. Tests and notebook execution finished before
final benchmark runs; one runner executes the benchmark phases serially.

## Documentation and limits

The sequence-tree and sequence-search notebooks were executed and published,
and documentation rebuilt. The updated explanation was visually checked at
1280- and 430-pixel widths. Existing figures and code presentation were retained.

These changes improve calculation speed, not statistical identifiability or
search coverage. Longer alignments, difficult starting lengths, and gamma fits
can still require many optimizer iterations. Temporary memory is bounded only
for the new forward cache, not for the whole inference workflow. The next
scientific development stage should test search recovery across diverse starting
topologies and difficult simulations, separately from numerical optimization.
