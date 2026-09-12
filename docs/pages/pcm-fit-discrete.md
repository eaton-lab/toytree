<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit discrete CTMC traits

Fit ER, SYM, or ARD continuous-time Markov chains. Off-diagonal Q entries are direct transition rates per branch-time unit; they are not normalized to one expected transition.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Simulate and retain state order

The order in `state_names` defines Q rows/columns. The simulator carries this order into fitting. The root prior determines the root distribution separately from stationary frequencies derived from Q.


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=23)
rates = np.array([[0., 0.5], [1.2, 0.]])
y = tree.pcm.simulate_discrete_trait(nstates=2, model='ARD', relative_rates=rates, state_names=['absent', 'present'], root_prior=[0.8, 0.2], tips_only=True, seed=25)
y.head()
```




    0     absent
    1    present
    2     absent
    3     absent
    4     absent
    Name: X, dtype: object



## Fit and compare

Exact labels or integer node indices align observations. Missing tip states are marginalized. Supplied internal states act as fixed evidence. Zero branches permit only identical endpoint states.


```python
fits = [tree.pcm.fit_discrete_ctmc(y.iloc[::-1], nstates=2, model=model, root_prior=[0.8, 0.2]) for model in ['ER', 'SYM', 'ARD']]
toytree.pcm.aic_table(fits, nobs=tree.ntips)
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
      <td>ER</td>
      <td>-9.552097</td>
      <td>1</td>
      <td>21.104195</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>21.286013</td>
      <td>0.000000</td>
      <td>0.379052</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.396008</td>
      <td>1.00000</td>
      <td>0.379052</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>-9.552097</td>
      <td>1</td>
      <td>21.104195</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>21.286013</td>
      <td>0.000000</td>
      <td>0.379052</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.396008</td>
      <td>1.00000</td>
      <td>0.379052</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-9.001265</td>
      <td>2</td>
      <td>22.002530</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>22.573959</td>
      <td>0.898335</td>
      <td>0.241896</td>
      <td>1.567007</td>
      <td>1.287946</td>
      <td>0.207984</td>
      <td>1.90403</td>
      <td>0.241896</td>
      <td>1.567007</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame([{'model': f.model, 'converged': f.converged, 'boundary': f.boundary, 'iterations': f.optimizer_nit, 'evaluations': f.optimizer_nfev, 'message': f.optimizer_message} for f in fits])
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
      <th>converged</th>
      <th>boundary</th>
      <th>iterations</th>
      <th>evaluations</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ER</td>
      <td>True</td>
      <td>False</td>
      <td>4</td>
      <td>36</td>
      <td>CONVERGENCE: NORM OF PROJECTED GRADIENT &lt;= PGTOL</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>True</td>
      <td>False</td>
      <td>4</td>
      <td>36</td>
      <td>CONVERGENCE: NORM OF PROJECTED GRADIENT &lt;= PGTOL</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>True</td>
      <td>False</td>
      <td>12</td>
      <td>150</td>
      <td>CONVERGENCE: NORM OF PROJECTED GRADIENT &lt;= PGTOL</td>
    </tr>
  </tbody>
</table>
</div>




```python
fit = fits[-1]
pd.DataFrame(fit.qmatrix, index=fit.state_labels, columns=fit.state_labels)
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
      <th>absent</th>
      <th>present</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent</th>
      <td>-0.335514</td>
      <td>0.335514</td>
    </tr>
    <tr>
      <th>present</th>
      <td>2.280360</td>
      <td>-2.280360</td>
    </tr>
  </tbody>
</table>
</div>



## Interpret rates and constraints

A large rate can describe saturated transitions, with little information about its upper limit. The deterministic multistart optimizer reports its search-limit boundary. Fixed off-diagonal entries may be zero; `np.nan` marks a free entry. ER/SYM fixed entries must respect their equality constraints.


```python
fixed = tree.pcm.fit_discrete_ctmc(y, nstates=2, model='ARD', fixed_rates=rates, root_prior=[0.8, 0.2])
pd.Series({'free_parameters': fixed.nparams, 'log_likelihood': fixed.log_likelihood, 'converged': fixed.converged})
```




    free_parameters            0
    log_likelihood    -10.501719
    converged               True
    dtype: object



Impossible observations return `log_likelihood=-inf` and `converged=False`; they never acquire positive mass through clipping. Reconstruction then raises a zero-mass diagnostic. See [ancestral reconstruction](pcm-ancestral-state-reconstruction.md) and [stochastic mapping](pcm-stochastic-mapping.md).

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
