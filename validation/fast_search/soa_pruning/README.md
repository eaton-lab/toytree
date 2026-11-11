# Temporary state-major pruning storage (rejected)

Use a persistent node/state/pattern scratch array, copying observations in and
internal partials back to preserve the existing reverse/capture contract. The
extra layout conversion and storage outweighed possible vectorization gains:
forward evaluations were 7–16% slower and gradient evaluations 19–24% slower.
Twenty-one independent boundary tests passed. This is not integrated.
