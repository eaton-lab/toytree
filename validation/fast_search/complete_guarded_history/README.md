# Guarded local factors, bounded reverse traversal, and longer optimizer history

Development record only. Public documentation remains on hold.

All 120 measured fast/phangorn runs completed and passed independent NumPy rescoring. Each method recovered the generating topology in all 12 cases. ToyTree final log likelihoods were slightly higher (0.00020–0.00334 units), not lower, than phangorn on these data. This does not establish universal inference superiority.

One full warm-up and five alternating measured pairs per case, one thread and CPU affinity 2, fresh process per run, isolated source-bound compiler cache. Source and versions are saved in implementation.json/zip.

| Dataset | ToyTree median seconds | phangorn median seconds | Ratio |
|---|---:|---:|---:|
| gtr-100-17 | 10.573 | 9.548 | 1.107 |
| gtr-100-29 | 9.898 | 10.108 | 0.979 |
| gtr-300-17 | 33.927 | 26.728 | 1.269 |
| gtr-300-29 | 35.406 | 28.299 | 1.251 |
| gtr-500-17 | 62.090 | 55.677 | 1.115 |
| gtr-500-29 | 68.148 | 42.785 | 1.593 |
| hky85-100-17 | 2.196 | 1.810 | 1.213 |
| hky85-100-29 | 2.308 | 1.620 | 1.424 |
| hky85-300-17 | 6.835 | 4.336 | 1.576 |
| hky85-300-29 | 6.495 | 4.268 | 1.522 |
| hky85-500-17 | 11.254 | 7.462 | 1.508 |
| hky85-500-29 | 10.984 | 7.446 | 1.475 |

Geometric mean ratio: **1.3209**. Maximum: **1.5928**. The <=1.20 geometric-mean and <=1.50 per-case targets are **not met**.

The standard Python route was not rerun in this matched panel. The checker explicitly records those 60 missing results and does not report the broader primary panel as complete. Empirical, long-alignment and inference-quality controls also remain required. No parity claim is justified.
