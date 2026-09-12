<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic generalized linear models

PGLM uses a pruning-based IRLS approximation. Its observation-family objective is not the integrated likelihood of the latent Gaussian model used by the simulator. Treat recovery and interval coverage as empirical diagnostics.


```python
import numpy as np
import pandas as pd
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a latent regression

The simulator draws a latent phylogenetic predictor, applies the inverse link, then samples the response. The latent covariance uses a tree normalized to root height one.


```python
tree = toytree.rtree.unittree(24, seed=40)
data = pd.DataFrame({'x': np.random.default_rng(41).normal(size=tree.ntips)}, index=tree.get_tip_labels())
data['y'] = tree.pcm.simulate_pglm_trait('y ~ x', betas={'Intercept': 0.3, 'x': 0.8}, family='poisson', link='log', lambda_=0.5, sigma2=0.3, data=data, seed=42)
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
      <td>-1.231665</td>
      <td>1</td>
    </tr>
    <tr>
      <th>r1</th>
      <td>0.267119</td>
      <td>0</td>
    </tr>
    <tr>
      <th>r2</th>
      <td>-0.006926</td>
      <td>0</td>
    </tr>
    <tr>
      <th>r3</th>
      <td>0.501535</td>
      <td>4</td>
    </tr>
    <tr>
      <th>r4</th>
      <td>-1.326728</td>
      <td>1</td>
    </tr>
  </tbody>
</table>
</div>




```python
fit = tree.pcm.pglm('y ~ x', data=data, family='poisson', link='log', lambda_=0.5)
pd.DataFrame({'coefficient': fit.params, 'standard_error': fit.bse})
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
      <td>0.373460</td>
      <td>0.305488</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.896421</td>
      <td>0.170840</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.Series({'converged': fit.converged, 'iterations': fit.irls_iterations, 'message': fit.optimizer_message, 'observation_loglik': fit.log_likelihood, 'penalized_objective': fit.penalized_log_likelihood})
```




    converged                                                          False
    iterations                                                             4
    message                IRLS stalled: no improving step; approximate s...
    observation_loglik                                            -35.969894
    penalized_objective                                           -32.654247
    dtype: object



## Understand the implemented paths

| Family | Link | Dispersion |
| --- | --- | --- |
| Binomial | logit | Bernoulli response |
| Poisson | log | variance equals mean |
| Negative binomial | log | `alpha`, variance `mu + alpha*mu**2` |
| Gamma | log | `dispersion`, variance `dispersion*mu**2` |
| Beta | logit | `phi`, variance `mu*(1-mu)/(1+phi)` |

Gamma inverse-link input is validated but fitting is not implemented. Beta boundary squeezing is optional and changes the modeled data. Missing formula rows are filtered; invalid responses and rank-deficient designs are rejected.

## Diagnose convergence and uncertainty

The binomial/Poisson Firth score under phylogenetic dependence is approximate, and Beta IRLS uses a quasi-score. A line search can stall because the score and objective disagree; this is reported as nonconvergence. Do not interpret finite coefficients alone as a successful fit. The penalty and covariance now use the returned coefficients, and Gamma uncertainty includes dispersion. Standard errors condition on lambda/dispersion and need not have latent-model coverage.


```python
short_fit = tree.pcm.pglm('y ~ x', data=data, family='poisson', link='log', lambda_=0.5, max_iter=1)
pd.Series({'converged': short_fit.converged, 'iterations': short_fit.irls_iterations, 'message': short_fit.optimizer_message})
```




    converged                                                False
    iterations                                                   1
    message       IRLS failed to converge; IRLS failed to converge
    dtype: object



The recovery study compares zero and positive latent variance separately. Its nonconvergence rates remain visible; a replacement estimator is outside this audit.

## Validation and reproducibility

Exact checks and reproducible recovery diagnostics are recorded in the
[developer validation study](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference).
The study separates numerical correctness from convergence, bias, RMSE, coverage,
and weak identifiability. See the stored R fixtures and the fit/score runner to reproduce comparisons.
