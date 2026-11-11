# Zero-aware flank scaling: not adopted

The prototype distinguishes exact zero from tiny positive likelihood factors,
checks source partials and central transitions, and otherwise keeps the original
normalization, optimizer and verification paths. Thirty-nine tests passed:
boundary refinements, invalid/tiny factor guards, independent likelihoods and
derivatives, extreme priors, unknown/impossible patterns, and retention of
improving proposals in nine sparse simulated neighborhoods.

Source-bound fresh-cache local measurements do not reproduce the historical
prototype's large reported gain. With two warm-ups and five alternating measured
pairs, the candidate was 0.2% slower for constant rates and 0.5% slower for gamma
rates, with identical scores in this timing sample. See `micro-results/` for
raw times, source archives and hashes. It is not integrated, and no full-search
speed benefit is claimed. Historical cached-kernel results are not acceptance
evidence for current source.
