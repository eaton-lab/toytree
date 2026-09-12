<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic covariance

The Brownian tip covariance is shared root-to-MRCA time. Diagonal entries are root-to-tip time. The root is conditioned, so its state contributes no random covariance.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```


```python
tree = toytree.tree('((a:1,b:2):1,(c:1,d:3):2);')
V = tree.pcm.get_vcv_matrix_from_tree(df=True)
V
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
      <th>a</th>
      <th>b</th>
      <th>c</th>
      <th>d</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>2.0</td>
      <td>1.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>b</th>
      <td>1.0</td>
      <td>3.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>3.0</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>2.0</td>
      <td>5.0</td>
    </tr>
  </tbody>
</table>
</div>



Actual branches must be finite and nonnegative. Zero lengths are preserved and can yield singular covariance. No trait observations or missing-data filtering are involved. Rows follow tree tip order; labeled tables use tip names. Multiplying V by sigma2 in trait²/time gives covariance in trait² units.


```python
tree.pcm.get_corr_matrix_from_tree(df=True)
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
      <th>a</th>
      <th>b</th>
      <th>c</th>
      <th>d</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>1.000000</td>
      <td>0.408248</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>b</th>
      <td>0.408248</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>1.000000</td>
      <td>0.516398</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.516398</td>
      <td>1.000000</td>
    </tr>
  </tbody>
</table>
</div>



## Simulate and verify shared path times

For a and b, shared time is 1; for c and d, shared time is 2. Pairs crossing the two root children have covariance zero.


```python
assert V.loc['a', 'b'] == 1
assert V.loc['c', 'd'] == 2
assert V.loc['a', 'c'] == 0
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, root_state=0.4, tips_only=True, seed=71)
fit = tree.pcm.fit_continuous_ml(y, model='BM')
pd.Series({'fitted_root_mean': fit.mu, 'fitted_diffusion': fit.sigma2, 'log_likelihood': fit.log_likelihood})
```




    fitted_root_mean    0.956271
    fitted_diffusion    0.054369
    log_likelihood     -1.855501
    dtype: float64



## Diagnose singular models

A singular covariance can describe a valid deterministic simulation but cannot provide an ordinary full-dimensional Gaussian density for arbitrary observations. The fitter reports an actionable error rather than adding hidden jitter.


```python
singular = toytree.tree('((a:0,b:0):1,c:2);')
try:
    singular.pcm.fit_continuous_ml(pd.Series([0., 1., 2.]), model='BM')
except toytree.utils.ToytreeError as exc:
    print(exc)
```

    Singular or non-positive-definite covariance; check zero-length paths and redundant observations, or specify observation error in a model that supports it. No diagonal jitter was added.


PGLS separately normalizes tree root height to one; single-trait BM/OU/EB fitting uses the original branch units. Correlations are undefined for tips with zero marginal variance.

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
