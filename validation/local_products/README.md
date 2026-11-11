# Local NNI kernel experiments

Four small candidates were benchmarked without changing production code:

- `division.py`: normalize right-side derivative products once per vector.
- `adjoint.py`: share central-edge adjoint propagation between right gradients.
- `inlined.py`: explicitly inline the four-state normalization helper.
- `candidate.py`: additionally expand the normalization into four scalar divides.

Five alternating warmed repetitions averaged 100 complete local-objective calls
with 30/100 taxa, 2,000 sites, and constant/four-category gamma rates. Transition
construction and marginalization were included. The division, adjoint, and inline
variants generally changed medians by about 0–1%; the final fixed-state variant
was slightly slower in every measured configuration (0.06–0.37%). No convincing
benefit was established, so none were promoted. Raw results are in the corresponding
JSON files; `benchmark.json` measures the final candidate.

The adjoint candidate changes gradient summation order but leaves likelihoods
unchanged. All 36 model/ambiguity/mixture tests passed, including all neighborhood
orientations at short and long lengths. Benchmarks also verify each result against
the frozen compiled kernel. Gradient comparisons use 1e-12 relative and 1e-10
absolute tolerance, tighter than existing reference tests. The other variants
preserve the arithmetic order.

Run `python -m validation.local_products.benchmark` and
`pytest validation/local_products/test_candidate.py`, with
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`.
The benchmark currently selects `candidate.py`; rejected variants remain separate.
Do not run CPU-heavy work concurrently with timing. This study provides negative
optimization evidence, not a new speed or parity claim.
