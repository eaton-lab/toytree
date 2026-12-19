# Compile-time local edge specialization

Not adopted. Twelve boundary and independent likelihood tests passed; local
scans retained exact lengths, scores, evaluation counts and sweep decisions.
One thread, CPU 2, two warm-ups and five alternating measured pairs, fresh
Numba cache. Median reductions were only 1.9% for constant rates and 1.9% for
gamma rates. Multiplying compiled edge specializations is not justified by
these small local-only gains. No complete-search gain is claimed.
