<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic generalized least squares

PGLS fits a Gaussian response with phylogenetic residual covariance. The working tree is normalized to root height one, so residual variance is on that scale.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a regression

Predictor and response tables align by exact tip names or indices. Patsy creates the design matrix and filters rows missing formula variables.


```python
tree = toytree.rtree.unittree(32, treeheight=5, seed=31)
data = pd.DataFrame({'x': np.random.default_rng(32).normal(size=tree.ntips)}, index=tree.get_tip_labels())
data['y'] = tree.pcm.simulate_pgls_trait('y ~ x', betas={'Intercept': 0.3, 'x': 0.8}, data=data, sigma2=0.5, lambda_=0.6, seed=33)
data.head()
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
      <th>x</th>
      <th>y</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>r0</th>
      <td>0.909145</td>
      <td>0.695836</td>
    </tr>
    <tr>
      <th>r1</th>
      <td>0.751397</td>
      <td>0.265683</td>
    </tr>
    <tr>
      <th>r2</th>
      <td>-0.025538</td>
      <td>1.353940</td>
    </tr>
    <tr>
      <th>r3</th>
      <td>0.652506</td>
      <td>0.653853</td>
    </tr>
    <tr>
      <th>r4</th>
      <td>-0.650954</td>
      <td>0.314922</td>
    </tr>
  </tbody>
</table>
</div>




```python
fit = tree.pcm.pgls('y ~ x', data=data.iloc[::-1])
fit
```




<div style='font-family:sans-serif;line-height:1.3;'><div style='font-weight:600;margin-bottom:4px;'>PCMPGLSResult</div><table style='border-collapse:collapse;margin-bottom:6px;'><tr><th style='text-align:left;padding:2px 8px 2px 0;'>response</th><td style='text-align:left;padding:2px 0;'>y</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>nobs</th><td style='text-align:left;padding:2px 0;'>32</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>k_params</th><td style='text-align:left;padding:2px 0;'>2</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda</th><td style='text-align:left;padding:2px 0;'>0.43655</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_optimized</th><td style='text-align:left;padding:2px 0;'>True</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_bounds</th><td style='text-align:left;padding:2px 0;'>(0, 1.11111)</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>log_likelihood</th><td style='text-align:left;padding:2px 0;'>-26.3985</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>sigma2</th><td style='text-align:left;padding:2px 0;'>0.353172</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>R_squared</th><td style='text-align:left;padding:2px 0;'>0.724786</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>converged</th><td style='text-align:left;padding:2px 0;'>True</td></tr></table><table class="dataframe toytree-pgls-coef">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>coef</th>
      <th>std err</th>
      <th>z</th>
      <th>p</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.306716</td>
      <td>0.166125</td>
      <td>1.846297</td>
      <td>0.064849</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.896101</td>
      <td>0.100074</td>
      <td>8.954356</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table><div style='margin-top:6px;'><strong>optimizer_message:</strong> Solution found.</div></div>



## Validate a fixed covariance

`pgls_matrix` provides a dense statsmodels result. The two implementations should agree on coefficients at the same lambda and root normalization.


```python
pruning = tree.pcm.pgls('y ~ x', data=data, lambda_=0.6)
dense = tree.pcm.pgls_matrix('y ~ x', data=data, lambda_=0.6)
pd.DataFrame({'pruning': pruning.params, 'matrix': dense.params, 'difference': pruning.params - dense.params})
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
      <th>pruning</th>
      <th>matrix</th>
      <th>difference</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.310057</td>
      <td>0.310057</td>
      <td>1.110223e-16</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.894841</td>
      <td>0.894841</td>
      <td>-2.220446e-16</td>
    </tr>
  </tbody>
</table>
</div>



## Include absolute measurement error

`y_stderr` is in response units. The covariance is `sigma2 * V_lambda + diag(SE**2)`: known error variances are not multiplied by the process variance. Nonzero errors require numerical profiling of sigma2 using a dense tip covariance.


```python
se = pd.Series(np.linspace(0.05, 0.2, tree.ntips), index=data.index)
fit_error = tree.pcm.pgls('y ~ x', data=data, y_stderr=se)
pd.DataFrame({'coefficient': fit_error.params, 'standard_error': fit_error.bse})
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
      <th>coefficient</th>
      <th>standard_error</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.300995</td>
      <td>0.156777</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.894766</td>
      <td>0.097780</td>
    </tr>
  </tbody>
</table>
</div>



Inspect `converged`, `optimizer_message`, and the lambda bounds. Coefficient standard errors condition on covariance estimates. Without measurement error, reported sigma2 uses residual degrees of freedom; with error, it is the ML process variance. Rank-deficient designs are rejected. Pagel’s covariance lambda is unrelated to penalized-likelihood smoothing lambda. The explicit positive epsilon floor approximates zero paths and never repairs negative edges.


```python
pd.Series({'converged': fit_error.converged, 'lambda': fit_error.lambda_, 'lambda_bounds': fit_error.lambda_bounds, 'sigma2': fit_error.sigma2, 'message': fit_error.optimizer_message})
```




    converged                             True
    lambda                            0.414236
    lambda_bounds    (0.0, 1.1111111111111112)
    sigma2                            0.315265
    message                    Solution found.
    dtype: object



## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
