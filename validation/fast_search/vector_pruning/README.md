# Pattern-loop reordering (rejected)

Keep the original node/pattern/state storage and move independent pattern
iterations inside each state calculation. State summation order and the positive
bound/fallback policy are unchanged. Independent boundary checks passed, but
likelihood-and-gradient evaluations were 5–16% slower in the recorded cases.
The small forward-only gains do not justify adopting this implementation.
