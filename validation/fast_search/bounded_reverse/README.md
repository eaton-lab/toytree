# Bounded reverse normalization experiment

For a parent with at most three children, strictly positive transition entries
and priors at least 1e-16 establish a safe range for unnormalized sibling and
context products. The forward kernel keeps each maximum partial at least 1e-32.
Thus each contribution is at least 1e-48, and a context combining two siblings
and normalized outside information is at least 1e-112. The denominator remains
normal. Propagated outside information is still normalized. Unsupported inputs
use the original reverse kernel, including zero transitions and small priors.

Twenty-one boundary tests passed, including independent branch/model gradients,
mixtures, zero/tiny branches, multifurcations and skewed priors. Kernel timings
improved full likelihood-and-gradient evaluation by 8–13% across five cases.

Three alternating complete-search pairs after warm-up showed 5.30% improvement
for 100 HKY, 1.26% for 500 HKY, and 4.00% for 100 GTR+Gamma. All 18 completed,
recovered the generating topology and passed independent NumPy likelihood checks;
within-case final-score ranges were at most 5.83e-11.

Not yet integrated. The adaptive-normalization variant and optimizer-history
experiments are being evaluated before selecting production changes. These
paired ToyTree timings do not establish parity with phangorn.
