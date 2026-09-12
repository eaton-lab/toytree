<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic independent contrasts

PIC standardizes trait differences by their Brownian branch-variance contributions. A fully resolved tree with n tips supplies n−1 contrasts; polytomies use sequential precision-weighted combinations.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=50)
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, tips_only=True, seed=51)
contrasts = tree.pcm.get_phylogenetic_independent_contrasts(y.iloc[::-1])
contrasts.head()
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
      <th>node</th>
      <th>contrast_id</th>
      <th>anc</th>
      <th>anc_var</th>
      <th>contrast_raw</th>
      <th>contrast_var</th>
      <th>contrast</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>24</td>
      <td>0</td>
      <td>-0.986392</td>
      <td>0.714286</td>
      <td>1.592402</td>
      <td>1.714286</td>
      <td>1.216217</td>
    </tr>
    <tr>
      <th>1</th>
      <td>25</td>
      <td>0</td>
      <td>-0.986006</td>
      <td>0.725275</td>
      <td>0.001004</td>
      <td>1.857143</td>
      <td>0.000737</td>
    </tr>
    <tr>
      <th>2</th>
      <td>26</td>
      <td>0</td>
      <td>-0.017759</td>
      <td>0.766764</td>
      <td>-2.875398</td>
      <td>2.153846</td>
      <td>-1.959254</td>
    </tr>
    <tr>
      <th>3</th>
      <td>27</td>
      <td>0</td>
      <td>0.549772</td>
      <td>0.815511</td>
      <td>1.836384</td>
      <td>2.481050</td>
      <td>1.165859</td>
    </tr>
    <tr>
      <th>4</th>
      <td>28</td>
      <td>0</td>
      <td>-0.130537</td>
      <td>0.857143</td>
      <td>-0.146946</td>
      <td>2.285714</td>
      <td>-0.097195</td>
    </tr>
  </tbody>
</table>
</div>



Complete finite tip observations are required. Series align by exact names/indices; duplicate identities and ambiguous tip names are rejected. Raw contrasts have trait units, variance contributions have time units, and standardized contrasts have trait/sqrt(time) units.


```python
pd.Series({'contrasts': len(contrasts), 'expected_count': tree.ntips - 1, 'mean_squared_standardized_contrast': np.mean(contrasts['contrast']**2), 'generating_sigma2': 0.7})
```




    contrasts                             23.000000
    expected_count                        23.000000
    mean_squared_standardized_contrast     0.875169
    generating_sigma2                      0.700000
    dtype: float64



The mean squared contrast estimates the diffusion scale over repeated simulations; it need not equal the generating value in one small dataset. Signs depend on child order. The stored ape comparison uses squared contrasts to avoid node-order and sign conventions.


```python
poly = toytree.tree('(a:1,b:2,c:3,d:4);')
poly.pcm.get_phylogenetic_independent_contrasts(pd.Series([0.1, 0.3, 1.2, -0.5]))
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
      <th>node</th>
      <th>contrast_id</th>
      <th>anc</th>
      <th>anc_var</th>
      <th>contrast_raw</th>
      <th>contrast_var</th>
      <th>contrast</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>4</td>
      <td>0</td>
      <td>0.252</td>
      <td>0.48</td>
      <td>-0.200000</td>
      <td>3.000000</td>
      <td>-0.115470</td>
    </tr>
    <tr>
      <th>1</th>
      <td>4</td>
      <td>1</td>
      <td>0.252</td>
      <td>0.48</td>
      <td>-1.033333</td>
      <td>3.666667</td>
      <td>-0.539641</td>
    </tr>
    <tr>
      <th>2</th>
      <td>4</td>
      <td>2</td>
      <td>0.252</td>
      <td>0.48</td>
      <td>0.854545</td>
      <td>4.545455</td>
      <td>0.400817</td>
    </tr>
  </tbody>
</table>
</div>



Zero branches are valid, with an explicit finite positive `epsilon` approximation when variance paths collapse. Negative lengths are rejected. The `anc_var` column is a pruning contribution, not a posterior confidence interval. See [ancestral reconstruction](pcm-ancestral-state-reconstruction.md) for conditional Gaussian uncertainty.

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
