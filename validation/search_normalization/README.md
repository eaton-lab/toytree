# Normalize search trees without constructing discarded likelihood caches

## Change and invariants

Starting-tree normalization previously created an `EdgeLikelihoodCache` only to
call its graph materializer, discarding all messages and transitions. Fixed-model
search additionally retained that unused cache during its initial fit. Both
search entry points now call the same `NNIState.materialize` method directly.
Explicit backend/strategy validation remains before numerical fitting, including
zero-round or zero-cycle requests. Tree validation, node indexing, child order,
metadata reset, deep ownership of tip features, unrooting and stem removal retain
the existing materializer's behavior. Public signatures and fitting rules do not
change. This applies to default and optional backends.

Separate instrumentation counts six→three constructed caches on woodmouse and
eight→five on mammals. Proposal and actual-fit counts are unchanged (72/3 and
170/5 respectively). No gradient, likelihood or acceptance check is removed;
the removed messages were never used by these fits or searches.

## Complete-search timings

Single-threaded BLAS; accelerated searches use all existing opt-in accelerators,
two warm-ups and five alternating paired measurements. Timings include public
search calls and internal checks, exclude external rescoring and input creation,
and do not overlap other benchmarks or tests.

| Accelerated HKY search | Previous | Direct normalization |
| --- | ---: | ---: |
| Woodmouse | 0.13756 s | 0.13368 s |
| Mammals | 0.73803 s | 0.72988 s |

These are small median reductions of 2.8% and 1.1%, not a large speedup. Relative
to previously measured phangorn medians (0.043/0.251 seconds), the remaining ratios
are 3.11/2.91; R was not retimed here and optimization policies differ.

The default configuration (NumPy, SciPy, checked local fits, all joint starts,
batching off) was also measured with one warm-up and three paired repetitions:
woodmouse 1.84834→1.73880 seconds and mammals 10.08415→10.52468 seconds. The mammal
run drifted substantially over the sequence of measurements, and paired directions
vary. These data do not establish a default-backend runtime benefit; the unfavorable
median is retained rather than omitted. No claim of a universal speedup is made.

## Fresh-process memory study

Three separate processes per implementation, 300 tips × 2,000 simulated sites,
a tiny independent warm-up, compiled pruning/NNI and coordinate fitting. Each
request uses `max_rounds=0`: it normalizes and fits the starting tree but performs
**no topology search**. The fit's expected stop reason is `max_rounds`.

| Median | Previous | Direct normalization |
| --- | ---: | ---: |
| Peak process memory | 535.7 MiB | 432.7 MiB |
| Timed initialization and fit | 1.3175 s | 1.1373 s |

Peak memory falls **19.2%** and this bounded workload's runtime falls **13.7%**.
Linux `ru_maxrss` is read before external rescoring; its units are converted from
KiB to MiB. The baseline process high-water mark is approximately 203 MiB in both
implementations. These are full process peaks, not incremental allocation totals.
All six fitted scores and topologies agree exactly, with one actual fit each.
These memory and timing results must not be presented as measurements of complete
300-tip topology inference or extrapolated to an out-of-core capability.

## Verification and reproduction

`check.py` independently rescores 32 new empirical endpoints (20 accelerated,
12 default) and six previously saved R endpoints with frozen NumPy pruning.
Reported and paired scores agree within 1e-7; topologies, proposals, refit counts
and stopping metadata agree. Tests ensure that zero-round/cycle runs construct
no likelihood cache solely for normalization, preserve source trees and aliased
tip features, and reject invalid backend settings before fitting.

From the repository root, with OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1,
MKL_NUM_THREADS=1, run timing commands serially:

- `python -m validation.search_normalization.benchmark`
- `python -m validation.search_normalization.default_benchmark`
- `python -m validation.search_normalization.memory reference 300 2000`
- `python -m validation.search_normalization.memory production 300 2000`
- Repeat each memory command in three fresh processes and save its JSON output.
- `python -m validation.search_normalization.cache_counts`
- `python -m validation.search_normalization.check`

Memory repetitions used a five-minute process limit; all finished normally.
`reference_search.py` and `reference_joint.py` freeze the previous control flow.
Versions, hashes and final regression/documentation outcomes are recorded nearby.
The full parity goal remains open; this removes provably unused work and memory,
while the more expensive local and joint numerical fitting still remains.

## Final checks

The accelerated inference/core/distance/rooting selection passed **2,806 tests**
(one intentional skip, three existing warnings). A separate default-configuration
search selection passed **160 tests**. One failure-injection test was updated to
fail the first real cache after the initial fit rather than counting the removed
normalization cache; the complete selection was then rerun. Ruff passed.

Prose-only canonical notebook changes retained verified outputs, were published
and built, and passed generated-HTML checks. No live browser inspection was
performed. The detailed outcomes and measurement boundaries remain explicit in
the JSON records rather than treating this bounded memory study as full-search
speed parity.
