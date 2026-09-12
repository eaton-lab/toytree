<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit continuous traits

Fit Brownian motion (BM), Ornstein–Uhlenbeck (OU), and early-burst (EB) models by Gaussian maximum likelihood. A single trait may give weak information about OU attraction or EB time trends.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a known model

Branch lengths are time. BM diffusion `sigma2` has trait²/time units; OU `alpha` and EB `r` have inverse-time units. OU defaults to root state equal to the optimum, matching this fitter.


```python
tree = toytree.rtree.unittree(32, treeheight=2, seed=12)
y = tree.pcm.simulate_continuous_trait('OU', params=(0.7, 0.8), root_state=0.4, seed=14, tips_only=True)
y.head()
```




    0   -0.373413
    1   -0.342145
    2    0.512609
    3   -0.249520
    4   -0.528735
    Name: X, dtype: float64



## Fit and inspect diagnostics

Series rows align by exact node names or indices. Reordering is safe; duplicate identities and missing tip traits are errors. Zero edges are valid when the covariance remains nonsingular. No adaptive jitter is added.


```python
fits = tree.pcm.fit_continuous_ml(y.iloc[::-1], bounds_alpha=(0, 10), bounds_r=(-5, 5))
fits['model_table']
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
      <th>model</th>
      <th>loglik</th>
      <th>k</th>
      <th>AIC</th>
      <th>converged</th>
      <th>nobs</th>
      <th>AICc_defined</th>
      <th>AICc</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>evidence_ratio_vs_best_AIC</th>
      <th>dAICc</th>
      <th>weight_AICc</th>
      <th>evidence_ratio_vs_best_AICc</th>
      <th>weight</th>
      <th>evidence_ratio_vs_best</th>
      <th>rank_by</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BM</td>
      <td>-31.878091</td>
      <td>2</td>
      <td>67.756183</td>
      <td>True</td>
      <td>32</td>
      <td>True</td>
      <td>68.169976</td>
      <td>0.000000</td>
      <td>0.533934</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.588464</td>
      <td>1.000000</td>
      <td>0.588464</td>
      <td>1.000000</td>
      <td>AICc</td>
    </tr>
    <tr>
      <th>1</th>
      <td>EB</td>
      <td>-31.707185</td>
      <td>3</td>
      <td>69.414370</td>
      <td>True</td>
      <td>32</td>
      <td>True</td>
      <td>70.271513</td>
      <td>1.658187</td>
      <td>0.233033</td>
      <td>2.291241</td>
      <td>2.101537</td>
      <td>0.205768</td>
      <td>2.859848</td>
      <td>0.205768</td>
      <td>2.859848</td>
      <td>AICc</td>
    </tr>
    <tr>
      <th>2</th>
      <td>OU</td>
      <td>-31.707185</td>
      <td>3</td>
      <td>69.414370</td>
      <td>True</td>
      <td>32</td>
      <td>True</td>
      <td>70.271513</td>
      <td>1.658187</td>
      <td>0.233033</td>
      <td>2.291241</td>
      <td>2.101537</td>
      <td>0.205768</td>
      <td>2.859848</td>
      <td>0.205768</td>
      <td>2.859848</td>
      <td>AICc</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame([{'model': name, 'sigma2': f.sigma2, 'alpha': f.alpha, 'r': f.r, 'converged': f.converged, 'boundary': f.boundary, 'message': f.optimizer_message} for name, f in fits['model_fits'].items()])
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
      <th>model</th>
      <th>sigma2</th>
      <th>alpha</th>
      <th>r</th>
      <th>converged</th>
      <th>boundary</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BM</td>
      <td>0.295720</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>True</td>
      <td>False</td>
      <td>closed-form</td>
    </tr>
    <tr>
      <th>1</th>
      <td>OU</td>
      <td>0.417421</td>
      <td>0.266519</td>
      <td>NaN</td>
      <td>True</td>
      <td>False</td>
      <td>Solution found.</td>
    </tr>
    <tr>
      <th>2</th>
      <td>EB</td>
      <td>0.143742</td>
      <td>NaN</td>
      <td>0.533036</td>
      <td>True</td>
      <td>False</td>
      <td>Solution found.</td>
    </tr>
  </tbody>
</table>
</div>



## Interpret fitted parameters

The best AICc model is conditional on this candidate set and this realization. Boundary estimates can indicate weak identification. Failed fits remain visible but receive no normalized weight; AICc is undefined when `n <= k + 1`. Constant traits have no finite Gaussian ML optimum.


```python
bm = tree.pcm.fit_continuous_ml(y, model='BM')
scaled = tree.mod.edges_scale_to_root_height(20)
bm_scaled = scaled.pcm.fit_continuous_ml(y, model='BM')
pd.Series({'rate_original': bm.sigma2, 'rate_rescaled_times_10': bm_scaled.sigma2 * 10, 'loglik_difference': bm_scaled.log_likelihood - bm.log_likelihood})
```




    rate_original             2.957199e-01
    rate_rescaled_times_10    2.957199e-01
    loglik_difference        -7.105427e-15
    dtype: float64



Rescaling time changes diffusion units, not the likelihood. For reconstructed means and conditional variances, see [ancestral reconstruction](pcm-ancestral-state-reconstruction.md).

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
