# Benchmark measurements

Medians of three fresh-process runs; seconds exclude setup/imports, whereas peak MiB includes them. Missing repetitions and failures are reported explicitly. Ratios below one favor the optimized version.

| Case | Baseline seconds | Optimized seconds | Time ratio | Baseline MiB | Optimized MiB | Memory ratio |
|---|---:|---:|---:|---:|---:|---:|
| n=30, stage=nj | 0.002259 | 0.001949 | 0.863 | 93.0 | 92.8 | 0.997 |
| n=100, stage=nj | 0.011462 | 0.008769 | 0.765 | 94.0 | 93.6 | 0.996 |
| n=300, stage=nj | 0.129991 | 0.127629 | 0.982 | 102.7 | 100.4 | 0.978 |
| n=500, stage=nj | 0.544450 | 0.508037 | 0.933 | 117.4 | 115.0 | 0.979 |
| n=1000, stage=nj | 5.086434 | 4.393065 | 0.864 | 187.0 | 184.4 | 0.986 |
| n=30, stage=bionj | 0.003767 | 0.003294 | 0.874 | 93.2 | 92.7 | 0.995 |
| n=100, stage=bionj | 0.021598 | 0.014994 | 0.694 | 94.3 | 94.1 | 0.997 |
| n=300, stage=bionj | 0.243813 | 0.172230 | 0.706 | 102.0 | 100.4 | 0.984 |
| n=500, stage=bionj | 0.995340 | 0.637666 | 0.641 | 116.5 | 115.5 | 0.991 |
| n=1000, stage=bionj | 7.358892 | 4.307010 | 0.585 | 189.5 | 184.7 | 0.975 |
| n=30, stage=upgma | 0.002230 | 0.001890 | 0.847 | 93.1 | 93.1 | 1.001 |
| n=100, stage=upgma | 0.010375 | 0.007393 | 0.713 | 93.9 | 94.1 | 1.002 |
| n=300, stage=upgma | 0.101206 | 0.077206 | 0.763 | 100.7 | 100.4 | 0.997 |
| n=500, stage=upgma | 0.388697 | 0.253903 | 0.653 | 115.4 | 115.5 | 1.000 |
| n=1000, stage=upgma | 2.689042 | 1.724621 | 0.641 | 184.7 | 184.6 | 1.000 |
| n=100, sites=1000, stage=encoding | 0.000239 | 0.000258 | 1.077 | 94.3 | 94.0 | 0.997 |
| n=100, sites=10000, stage=encoding | 0.002393 | 0.002414 | 1.009 | 102.9 | 102.7 | 0.998 |
| n=100, sites=100000, stage=encoding | 0.026053 | 0.025562 | 0.981 | 188.7 | 188.2 | 0.997 |
| n=300, sites=1000, stage=encoding | 0.000744 | 0.000744 | 0.999 | 100.5 | 100.5 | 1.000 |
| n=300, sites=10000, stage=encoding | 0.007363 | 0.007826 | 1.063 | 124.1 | 124.1 | 1.000 |
| n=500, sites=1000, stage=encoding | 0.001243 | 0.001346 | 1.083 | 115.5 | 115.4 | 0.999 |
| n=500, sites=10000, stage=encoding | 0.012624 | 0.012257 | 0.971 | 148.6 | 148.3 | 0.998 |
| n=100, sites=1000, stage=distance | 0.120175 | 0.029355 | 0.244 | 94.5 | 94.0 | 0.995 |
| n=100, sites=10000, stage=distance | 0.542641 | 0.159114 | 0.293 | 107.5 | 102.8 | 0.956 |
| n=100, sites=100000, stage=distance | 4.664727 | 1.470987 | 0.315 | 227.8 | 188.4 | 0.827 |
| n=300, sites=1000, stage=distance | 1.125690 | 0.261327 | 0.232 | 101.1 | 100.5 | 0.994 |
| n=300, sites=10000, stage=distance | 4.677570 | 1.392677 | 0.298 | 136.1 | 124.3 | 0.913 |
| n=500, sites=1000, stage=distance | 3.102328 | 0.739026 | 0.238 | 115.6 | 115.5 | 0.999 |
| n=500, sites=10000, stage=distance | 13.283730 | 3.917639 | 0.295 | 168.0 | 147.8 | 0.880 |
| n=30, shape=balanced, stage=fit | 0.269827 | 0.301557 | 1.118 | 124.5 | 123.4 | 0.992 |
| n=30, shape=unbalanced, stage=fit | 0.328296 | 0.343542 | 1.046 | 124.2 | 123.7 | 0.996 |
| n=100, shape=balanced, stage=fit | 0.442176 | 0.416709 | 0.942 | 125.7 | 124.8 | 0.993 |
| n=100, shape=unbalanced, stage=fit | 0.446138 | 0.445431 | 0.998 | 127.2 | 126.2 | 0.992 |
| n=300, shape=balanced, stage=fit | 2.728543 | 2.284344 | 0.837 | 141.9 | 141.8 | 0.999 |
| n=300, shape=unbalanced, stage=fit | 7.807021 | 7.624693 | 0.977 | 361.5 | 361.4 | 1.000 |
| n=500, shape=balanced, stage=fit | 9.402894 | 9.638327 | 1.025 | 239.3 | 239.2 | 1.000 |
| n=30, shape=balanced, stage=diagnostics | 0.002575 | 0.000891 | 0.346 | 93.0 | 92.8 | 0.998 |
| n=30, shape=unbalanced, stage=diagnostics | 0.001784 | 0.000908 | 0.509 | 93.2 | 92.9 | 0.997 |
| n=100, shape=balanced, stage=diagnostics | 0.027469 | 0.001849 | 0.067 | 94.1 | 94.0 | 0.998 |
| n=100, shape=unbalanced, stage=diagnostics | 0.013877 | 0.001936 | 0.140 | 94.0 | 94.1 | 1.001 |
| n=300, shape=balanced, stage=diagnostics | 0.295342 | 0.007740 | 0.026 | 100.5 | 100.8 | 1.003 |
| n=300, shape=unbalanced, stage=diagnostics | 0.122609 | 0.007181 | 0.059 | 101.2 | 101.2 | 1.000 |
| n=500, shape=balanced, stage=diagnostics | 0.873222 | 0.015325 | 0.018 | 115.4 | 115.4 | 1.001 |
| n=500, shape=unbalanced, stage=diagnostics | 0.366734 | 0.015257 | 0.042 | 117.3 | 117.3 | 1.000 |
| distance_method=likelihood, n=15, replicates=10, sites=500, stage=bootstrap | 1.742038 | 1.678298 | 0.963 | 125.1 | 125.0 | 0.999 |
| n=100, sites=2000, stage=bootstrap | 20.634767 | 7.153513 | 0.347 | 148.6 | 149.1 | 1.004 |
| n=300, sites=2000, stage=bootstrap | 184.733565 | 65.919659 | 0.357 | 205.4 | 206.2 | 1.004 |
| n=100, sites=2000, stage=workflow | 22.915755 | 9.283765 | 0.405 | 150.1 | 164.3 | 1.094 |
| n=300, sites=2000, stage=workflow | 186.406228 | 67.980778 | 0.365 | 214.3 | 215.1 | 1.004 |
| n=30, sites=500, stage=likelihood_fit | 2.653669 | 2.539656 | 0.957 | 126.3 | 126.1 | 0.998 |
| n=100, sites=500, stage=likelihood_fit | 25.404568 | 25.366921 | 0.999 | 132.2 | 131.8 | 0.997 |

## Incomplete or failed cases

- n=500, shape=unbalanced, stage=fit
  - baseline repetition 0: RecursionError: maximum recursion depth exceeded
  - baseline repetition 1: RecursionError: maximum recursion depth exceeded
  - baseline repetition 2: RecursionError: maximum recursion depth exceeded
  - optimized repetition 0: RecursionError: maximum recursion depth exceeded
  - optimized repetition 1: RecursionError: maximum recursion depth exceeded
  - optimized repetition 2: RecursionError: maximum recursion depth exceeded
