# Guarded adaptive scaling in compiled pruning

## Implementation and safety

The optional compiled pruning backend now rescales a pattern's partials when its
maximum falls below 1e-32, instead of dividing four values and taking a logarithm
after every child. Scale factors remain in log space. This changes internal
normalization and floating-point accumulation, not the likelihood model, search
policy, stopping tolerances, or public API. The default NumPy backend is unchanged.

The original compiled forward routine remains `_forward_scaled`. The new forward
routine bypasses its fast path if a positive transition probability or stationary
frequency is below 1e-64. It also restarts the original routine if any positive
partial product falls below 1e-64. Restart resets internal partials and log scales
and overwrites saved contributions, retaining the context's immutable tip data.

The guard is deliberately conservative. Before a guarded multiplication, positive
partials are at least 1e-64. With transition entries also at least 1e-64, a
four-state nonnegative dot product followed by a partial product cannot fall below
1e-192 solely from those multiplications. Thus the guard detects a newly small
partial before it can propagate into underflow. Tiny stationary frequencies use
the original routine as well, protecting the final root contraction. Exact zero
entries remain zero; probabilities are not clipped to either threshold. These
thresholds control arithmetic strategy, not likelihood acceptance or convergence.

The unguarded prototype (`candidate.py`) is retained as experimental evidence,
not used by production. `guarded.py` preserves the prototype guard. Production
contains the same approach with the original fallback in the same module.

## Measured results

Complete searches enable compiled pruning/NNI, coordinate branch fitting,
screening, compatible batching, and first-verified joint fitting in both modes.
Only the forward calculation changes. Five alternating measured pairs follow two
warm-up pairs, with single-threaded numerical libraries and no concurrent tests
or benchmarks. Timers cover the public search call, excluding data reading,
starting-tree construction, and external verification. Instrumentation is separate.

| Empirical input | Original scaling (s) | Adaptive scaling (s) | Runtime reduction | Fresh phangorn (s) |
|---|---:|---:|---:|---:|
| woodmouse | 0.1708 | 0.1679 | 1.7% | 0.043 |
| laurasiatherian | 0.9733 | 0.8730 | 10.3% | 0.251 |

Woodmouse's small change is not treated as a strong benefit. The remaining ratios
are 3.90× and 3.48× respectively: speed parity is not achieved. R uses phangorn
2.12.1 with matching HKY assumptions, estimated frequencies, constant rates, and
identical starting topology/path lengths. Its timer includes `pml` initialization
and optimization. Search schedules and stopping rules differ, so this is a
matched-input/model comparison, not identical work. The existing host
`timedatectl` warning is nonfatal.

`final.json` and `final-work.json` are production measurements. `production.json`
and `guarded.json` are earlier prototype runs and are not headline estimates.
Legacy `reference`/`compiled` labels mean original/adaptive; both are compiled.

Fixed-topology parameter fits use 1,000 sites, one warm-up and three measured pairs.
These runs retain the default all-starts policy, showing that the calculation gain
does not depend on accepting the first verified starting point:

| Taxa and model | Original (s) | Adaptive (s) | Reduction |
|---|---:|---:|---:|
| 30, HKY plus four gamma categories | 0.7123 | 0.5918 | 16.9% |
| 30, GTR | 0.3928 | 0.3293 | 16.2% |
| 100, HKY | 0.8692 | 0.7291 | 16.1% |

These are warmed timings, not cold-compilation or peak-memory measurements.
Results on larger complete searches remain to be established.

## Verification

`check.py` independently rescores all 20 empirical ToyTree and six R endpoints
with frozen NumPy pruning. Reported scores agree within 1e-7 log-likelihood units;
paired ToyTree topology, proposal/refit counts, stopping reasons, and verification
flags match. R and ToyTree starting path lengths are checked. All 18 saved
scaling-fit scores agree between implementations; those rows retain numerical
results and are not serialized endpoints in the frozen-reference rescore.

The focused run passed 429 existing pruning, cached-edge, parameter-fitting, and
independent-verification tests. Thirteen new tests exercise rare transitions,
rare root priors, a restart caused by an intermediate product, impossible patterns,
unknown sites, saved contributions, and 300-tip balanced, ladder, and star trees
with gamma rates. Guarded cases compare fallback buffers exactly with the original
routine; ordinary cases verify that adaptive scaling really was exercised.
Deep-tree likelihoods and branch derivatives are checked against independent NumPy
pruning. No existing numerical acceptance tolerance was increased.

The initial full run had one failure: a legacy adapter test required identical
internal partial/log-scale normalization between two backends. It now compares
the represented log probabilities at the same tolerance, retaining poisoned-buffer
checks and independent edge probes. This is an intentional representation change,
not a relaxation of numerical acceptance. Full regression results, including the
initial failure and final rerun, are recorded in `regressions.json`. The tutorial update is
prose-only: existing verified outputs were reused, then the page was republished
and documentation rebuilt. `docs-check.json` records generated-HTML checks; no live
browser inspection is claimed.

## Reproduction

From the repository root in the development environment:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.adaptive_pruning_scale.production_benchmark
python -m validation.adaptive_pruning_scale.scaling
Rscript validation/adaptive_pruning_scale/reference.R
python -m validation.adaptive_pruning_scale.check
python -m pytest tests/infer/test_adaptive_pruning_scale.py -q
```

`reference.py` freezes the previous kernels. `production_benchmark.py` explicitly
compares the production forward kernel with that reference. Earlier prototype
drivers compare against the currently installed kernel and therefore should not
be used to reproduce the pre-adaptive baseline after production changed.
Versions, source hashes, raw timings, and R session details are retained alongside
this record. Complete-search quality on these limited examples is not a guarantee
of global-optimum recovery on other alignments.
