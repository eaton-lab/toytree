<div class="nb-md-page-hook" aria-hidden="true"></div>

# Ancestral state reconstruction

Reconstruction conditions unobserved nodes on observed data and a fitted model. Conditional uncertainty excludes uncertainty in estimated parameters; it is not a full Bayesian posterior over models and trees.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Continuous Gaussian reconstruction

The OU default conditions the root at the fitted optimum; BM/EB also use a fitted fixed root mean. Complete finite tip observations are required.


```python
tree = toytree.rtree.unittree(16, treeheight=2, seed=80)
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, root_state=0.4, tips_only=True, name='trait', seed=81)
continuous = tree.pcm.infer_ancestral_states_continuous_ml(y, model='BM')
continuous['data'].tail()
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
      <th>trait_anc</th>
      <th>trait_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>26</th>
      <td>1.322466</td>
      <td>0.171190</td>
    </tr>
    <tr>
      <th>27</th>
      <td>1.318189</td>
      <td>0.143236</td>
    </tr>
    <tr>
      <th>28</th>
      <td>1.039457</td>
      <td>0.141533</td>
    </tr>
    <tr>
      <th>29</th>
      <td>0.959102</td>
      <td>0.122169</td>
    </tr>
    <tr>
      <th>30</th>
      <td>0.827135</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.Series({'converged': continuous['model_fit'].converged, 'root_conditional_variance': continuous['data']['trait_anc_var'].iloc[-1]})
```




    converged                    True
    root_conditional_variance     0.0
    dtype: object



The observed tips and conditioned root have zero variance. Internal variances are in squared trait units. All-node covariance is allocated only for reconstruction. Singular conditioning raises an error without adaptive jitter.

## Discrete reconstruction

Missing observations are marginalized. Entered internal states are fixed constraints, so their evidence propagates to descendants as well as the root. Posterior tuples follow Q/state-label order.


```python
states = tree.pcm.simulate_discrete_trait(nstates=2, model='ER', state_names=['absent', 'present'], tips_only=True, name='state', seed=82)
states.iloc[0] = np.nan
discrete = tree.pcm.infer_ancestral_states_discrete_ctmc(states, nstates=2, model='ER')
discrete['data'].tail()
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
      <th>state_anc</th>
      <th>state_anc_posterior</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>26</th>
      <td>present</td>
      <td>(0.14755525552925428, 0.8524447444707455)</td>
    </tr>
    <tr>
      <th>27</th>
      <td>present</td>
      <td>(0.18633897326752788, 0.813661026732473)</td>
    </tr>
    <tr>
      <th>28</th>
      <td>present</td>
      <td>(0.32983984006722894, 0.6701601599327713)</td>
    </tr>
    <tr>
      <th>29</th>
      <td>present</td>
      <td>(0.3855591587274068, 0.614440841272593)</td>
    </tr>
    <tr>
      <th>30</th>
      <td>present</td>
      <td>(0.3851527500044183, 0.6148472499955819)</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.Series({'state_order': discrete['model_fit'].state_labels, 'converged': discrete['model_fit'].converged, 'boundary': discrete['model_fit'].boundary})
```




    state_order    (absent, present)
    converged                   True
    boundary                   False
    dtype: object



These probabilities condition on fitted rates and the resolved root prior. Impossible data have no posterior and produce an explicit error. To sample complete histories, use [stochastic mapping](pcm-stochastic-mapping.md); both uniformization and rejection remain available.

## Regression-conditioned reconstruction

`infer_node_states_pgls` extends a fitted Gaussian regression to nodes. Internal predictor information must be available to reconstruct the full regression mean; the result flags its documented fallback when predictors are unavailable. Measurement errors enter as absolute SE². Pagel’s transform scales internal/shared paths while preserving tip variances.


```python
frame = pd.DataFrame({'y': y.to_numpy()}, index=tree.get_tip_labels())
pgls_states = tree.pcm.infer_node_states_pgls('y ~ 1', data=frame, lambda_=1)
pgls_states['data'][['mean', 'variance']].tail()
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
      <th>mean</th>
      <th>variance</th>
    </tr>
    <tr>
      <th>idx</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>26</th>
      <td>1.322466</td>
      <td>0.182603</td>
    </tr>
    <tr>
      <th>27</th>
      <td>1.318189</td>
      <td>0.152785</td>
    </tr>
    <tr>
      <th>28</th>
      <td>1.039457</td>
      <td>0.150969</td>
    </tr>
    <tr>
      <th>29</th>
      <td>0.959102</td>
      <td>0.130313</td>
    </tr>
    <tr>
      <th>30</th>
      <td>0.827135</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



For the full fitting assumptions and diagnostics, see [continuous fitting](pcm-fit-continuous.md), [discrete fitting](pcm-fit-discrete.md), [PGLS](pgls.md), and [PIC](pcm-pic.md).

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
