# Joint optimizer stopping experiments (not adopted)

Tested gradient stopping targets multiplied by 10/100, function tolerances
1e-12/1e-10 instead of 1e-14, and a callback stopping on the original-coordinate
projected gradient. Independent acceptance checks and their tolerances stayed
unchanged. These are experimental scripts, not production changes.

Three paired repetitions for tolerance experiments and five for the callback,
with warm-ups and single-threaded BLAS, showed no compelling benefit. The
callback improved medians only about 0.6–1%; relaxed function tolerances made
both empirical searches slower. See `summary.json` for every measured median.
`check.py` independently rescored all 56 endpoints with frozen NumPy pruning
within 1e-7. This verifies reported scores, not general endpoint equivalence.

Tracing instead identified later calls with exactly the same tree distances,
model and mixture as previously verified outputs. Outputs can still differ by
floating-point amounts. This motivated the separately validated
`../verified_fit_reuse` optimization, restricted to first-verified mode.
