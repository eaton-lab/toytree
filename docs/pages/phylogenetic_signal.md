<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic signal

Blomberg’s K measures trait resemblance relative to Brownian expectations. Pagel’s lambda fits the strength of shared covariance while preserving tip variances. These statistics answer related but different questions.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=60)
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, tips_only=True, seed=61)
K = tree.pcm.phylogenetic_signal_k(y, nsims=199, seed=62)
K
```




    {'K': np.float64(1.0323446779184229),
     'P-value': np.float64(0.01),
     'permutations': 199}



K > 1 means relatives are more similar than expected under BM; K < 1 means less similarity. The seed follows the simulator contract: integers, SeedSequence, Generator, or None. A supplied Generator advances in place. The permutation p-value uses `(exceedances + 1)/(nsims + 1)`, so it cannot be zero.


```python
reordered = tree.pcm.phylogenetic_signal_k(y.iloc[::-1], nsims=199, seed=62)
assert K == reordered
reordered
```




    {'K': np.float64(1.0323446779184229),
     'P-value': np.float64(0.01),
     'permutations': 199}



## Fit covariance lambda with and without error

Pagel’s covariance lambda is not the smoothing lambda used in penalized-likelihood dating. Labeled Series/DataFrames align by exact node identity; arrays are positional. Observations must be complete and finite, errors finite and nonnegative; constant traits are rejected.


```python
se = pd.Series(np.linspace(0.05, 0.2, tree.ntips), index=y.index)
plain = tree.pcm.phylogenetic_signal_lambda(y, intervals=8)
with_error = tree.pcm.phylogenetic_signal_lambda(y, error=se, intervals=8)
pd.DataFrame([plain, with_error], index=['no_error', 'known_error'])
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>lambda</th>
      <th>converged</th>
      <th>optimizer_message</th>
      <th>boundary</th>
      <th>P-value</th>
      <th>LR_test</th>
      <th>log-likelihood_λ</th>
      <th>log-likelihood_λ0</th>
      <th>sig2</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>no_error</th>
      <td>0.845414</td>
      <td>True</td>
      <td>Solution found.</td>
      <td>False</td>
      <td>0.030553</td>
      <td>4.677893</td>
      <td>-29.788163</td>
      <td>-32.127109</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>known_error</th>
      <td>0.867540</td>
      <td>True</td>
      <td>CONVERGENCE: NORM OF PROJECTED GRADIENT &lt;= PGTOL</td>
      <td>False</td>
      <td>0.030662</td>
      <td>4.671764</td>
      <td>-29.738338</td>
      <td>-32.074220</td>
      <td>0.453003</td>
    </tr>
  </tbody>
</table>
</div>




```python
tree.pcm.phylogenetic_signal_k(y, error=se, nsims=49, seed=63)
```




    {'K': np.float64(1.070463652906586),
     'P-value': np.float64(0.04),
     'permutations': 49,
     'log-likelihood': np.float64(-30.128545701728747),
     'sig2': np.float64(0.5356856835727073),
     'convergence': True}



Known SE² is added as absolute observation variance, not rescaled by the process variance. Error-aware K retains the conventional n/(n−1) rate correction; its log-likelihood reports the ML optimum before that correction. Trait/error pairs move together in permutations. Lambda endpoints are evaluated explicitly. The likelihood-ratio p-value uses the conventional chi-square(1) reference; boundary and small-sample calibration are not guaranteed. Inspect convergence and boundary diagnostics, especially on star-like trees or weak-signal traits.

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
