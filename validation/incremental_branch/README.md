# Incremental coordinate warm-start experiment

This is an experimental validation-only implementation. No public fitting or
search call uses it. The cache updates an edge length, invalidates directional
messages whose component contains that edge, and lazily reconstructs only the
messages needed for the next coordinate. It never changes the input tree.

`check.py` compares objectives and analytical derivatives after 180 arbitrary
edge changes with independent frozen full-tree pruning. It includes binary
roots, unary branches, a multifurcation, partial ambiguity, missing observations,
and a mixture containing invariant sites. The stored checks pass.

`benchmark.py` measures zero, one, or two coordinate sweeps followed by the
unchanged, independently verified public branch fitter. Both current compiled
backends are enabled. Three warm repetitions use HKY with fixed initial
frequencies on the two empirical alignments. `near-start.json` uses the original
distance starts; `benchmark.json` uses starts perturbed by three seeded NNIs.
These are fixed-model branch fits, not whole topology searches.

**Do not promote this warm-start approach:** one sweep increases runtime from
about 0.011 to 0.039 seconds on woodmouse and from 0.092 to 0.158 seconds on the
perturbed mammal example. Two sweeps cost still more. The unperturbed results
also regress. Final scores agree numerically, but the coordinate work does not
save enough of the following verified fit to cover its cost. This rejects the
tested Python/SciPy warm-start implementation, not all incremental optimizers.
A direct compiled coordinate solver would require its own convergence evidence,
edge-group allocation handling, and end-to-end validation.

Reproduce with single-thread BLAS settings:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.incremental_branch.check
python -m validation.incremental_branch.benchmark
```

The prototype uses individual stored edges. It is not a replacement for public
fitting's observable edge groups, fixed allocation rules, or failure contracts.

## Implication for the next experiment

Inspection of the installed phangorn 2.12.1 functions (saved alongside this
record) shows `optimEdge` calling the compiled `optE` routine for branch sweeps,
then rescoring the tree. Its NNI loop alternates `pml.nni` and `optimEdge`.
Our failed prototype adds coordinate sweeps before a full global optimizer;
it does not reproduce that direct compiled optimization strategy.

Test a direct compiled solver next, with independently checked convergence
rather than assuming warm starts suffice. For fixed flanks, reversible spectral
transitions allow precomputing four eigencomponent coefficients per pattern.
Trial likelihoods and first/second length derivatives can then use scalar
exponentials and weighted sums instead of repeated four-by-four matrix products.
Near-zero cancellation, invariant categories, edge bounds, and unidentified
stored-edge allocations need explicit validation and safe fallbacks. Existing
full-tree verification must still determine whether a returned fit is usable.

The follow-up [direct compiled solver experiment](../direct_branch) now records
spectral derivative checks, larger fitting pilots, and a matched phangorn
comparison. It remains outside public inference pending its remaining gates.
