# Measured update, rooting, and pruning performance

Times are median milliseconds; positive reduction means faster.

| Shape | Tips | Operation | Before ms | After ms | Reduction |
|---|---:|---|---:|---:|---:|
| baltree | 100 | update | 0.096 | 0.077 | 19.6% |
| baltree | 100 | root | 1.165 | 0.962 | 17.4% |
| baltree | 100 | prune_half | 3.049 | 0.945 | 69.0% |
| baltree | 100 | prune_sparse | 1.703 | 0.872 | 48.8% |
| unittree | 100 | update | 0.104 | 0.090 | 13.5% |
| unittree | 100 | root | 1.165 | 0.942 | 19.2% |
| unittree | 100 | prune_half | 3.144 | 0.991 | 68.5% |
| unittree | 100 | prune_sparse | 1.841 | 0.857 | 53.4% |
| imbtree | 100 | update | 0.088 | 0.075 | 14.6% |
| imbtree | 100 | root | 1.444 | 2.577 | -78.5% |
| imbtree | 100 | prune_half | 5.763 | 1.039 | 82.0% |
| imbtree | 100 | prune_sparse | 3.302 | 0.903 | 72.6% |
| baltree | 1000 | update | 0.911 | 0.765 | 16.0% |
| baltree | 1000 | root | 10.701 | 9.117 | 14.8% |
| baltree | 1000 | prune_half | 149.253 | 9.708 | 93.5% |
| baltree | 1000 | prune_sparse | 15.572 | 8.074 | 48.1% |
| unittree | 1000 | update | 0.937 | 0.810 | 13.6% |
| unittree | 1000 | root | 10.875 | 8.885 | 18.3% |
| unittree | 1000 | prune_half | 149.654 | 9.805 | 93.4% |
| unittree | 1000 | prune_sparse | 16.659 | 7.904 | 52.6% |
| imbtree | 1000 | update | 0.874 | 0.744 | 14.9% |
| imbtree | 1000 | root | 13.985 | 11.910 | 14.8% |
| imbtree | 1000 | prune_half | 409.895 | 9.737 | 97.6% |
| imbtree | 1000 | prune_sparse | 116.160 | 8.105 | 93.0% |
| baltree | 10000 | update | 10.537 | 10.677 | -1.3% |
| baltree | 10000 | root | 111.862 | 116.789 | -4.4% |
| baltree | 10000 | prune_half | 16568.726 | 161.958 | 99.0% |
| baltree | 10000 | prune_sparse | 215.926 | 118.650 | 45.1% |
| unittree | 10000 | update | 14.985 | 17.343 | -15.7% |
| unittree | 10000 | root | 157.074 | 166.152 | -5.8% |
| unittree | 10000 | prune_half | 16502.409 | 166.337 | 99.0% |
| unittree | 10000 | prune_sparse | 238.331 | 107.860 | 54.7% |
| imbtree | 10000 | update | 12.300 | 14.748 | -19.9% |
| imbtree | 10000 | root | 197.710 | 187.410 | 5.2% |
| imbtree | 10000 | prune_half | 51141.969 | 151.511 | 99.7% |
| imbtree | 10000 | prune_sparse | 11745.620 | 99.662 | 99.2% |
