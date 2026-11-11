<div class="nb-md-page-hook" aria-hidden="true"></div>

# Analyze stochastic character histories

When a derived character appears in separate clades, did it originate independently, or was it inherited from an ancestor and subsequently lost? Stochastic mapping lets us examine possible gains and losses conditional on observed states and a fitted model. This tutorial asks how often a gain is placed on one focal branch and how that answer changes between ER and ARD.

Start with [simulating stochastic maps](pcm-simulate-stochastic-map.md) for the sampling interface, result tables, and replicate counts. Use the [annotation tutorial](anno-add-edge-stochastic-map.md) for drawing options. Here we focus on the biological interpretation of repeated histories. The approach builds on Nielsen (2002), Huelsenbeck et al. (2003), and Bollback (2006); see [references](#references).

Both candidate models are fitted to the same observed tips. Their sampled maps condition on estimated rates and the supplied phylogeny, so this comparison does not integrate parameter or tree uncertainty.


```python
import numpy as np
import pandas as pd
import toytree

```


```python
# Use a small tree to examine one branch in detail.
tree = toytree.rtree.unittree(ntips=12, treeheight=1.0, seed=123)

```

## Branch-Specific Gains

A common use of stochastic maps is to estimate how often a particular transition occurred on a particular branch. In this example a rare derived trait appears in two separated clades, suggesting that it evolved twice. We will ask how often stochastic maps place a transition to the derived state on the branch subtending one of those clades.

We compare an `ER` model to an `ARD` model. The `ARD` model allows asymmetric transition rates. For binary data this is a gain-loss model with different forward and reverse rates.


```python
# set derived state in two clades
derived_tips = {"r2", "r3", "r10", "r11"}
btree = tree.set_node_data(
    feature="rare_trait",
    data={i: "derived" if i in derived_tips else "ancestral" for i in tree.get_tip_labels()},
    default=np.nan,
)

# select a focal edge
target_node = btree.get_mrca_node("r2", "r3")

# Map the focal child to the edge-table identifier explicitly.
target_edge = int(np.flatnonzero(btree.get_edges("idx")[:, 0] == target_node.idx)[0])
```


```python
# set vectors of edge colors and widths in node idx order
edge_colors = ["darkorange" if node.idx == target_node.idx else "black" for node in btree]
edge_widths = [5 if node.idx == target_node.idx else 2 for node in btree]

# draw the tree with tip states and focal edge highlighted
canvas, axes, mark = btree.draw(
    width=550,
    height=350,
    node_sizes=10,
    node_mask=(1, 0, 0),
    node_colors=("rare_trait", "Set2"),
    edge_colors=edge_colors,
    edge_widths=edge_widths,
)
```


<div class="toyplot" id="taa3565069bef46a591d95c77453c8a19" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="550.0px" height="350.0px" viewBox="0 0 550.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf840599b13bb4ef0a59b52f88354c68f"><g class="toyplot-coordinates-Cartesian" id="t9102e6a8e6e2447b8e0e129fb370effb"><clipPath id="t0e815068ffb2464aa9e2f1393a0cfbcb"><rect x="35.0" y="35.0" width="480.0" height="280.0"></rect></clipPath><g clip-path="url(#t0e815068ffb2464aa9e2f1393a0cfbcb)"><g class="toytree-mark-Toytree" id="ta08698f10f774cf19341b73ecf0b5d09"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 221.0 282.1 L 221.0 292.8 L 467.9 292.8" id="12,0" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 282.1 L 221.0 271.4 L 467.9 271.4" id="12,1" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 239.3 L 385.6 250.0 L 467.9 250.0" id="13,2" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 239.3 L 385.6 228.6 L 467.9 228.6" id="13,3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 223.2 L 303.3 207.1 L 467.9 207.1" id="14,4" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 169.6 L 303.3 185.7 L 467.9 185.7" id="16,5" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 153.6 L 385.6 164.3 L 467.9 164.3" id="15,6" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 153.6 L 385.6 142.9 L 467.9 142.9" id="15,7" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 102.7 L 138.7 121.4 L 467.9 121.4" id="21,8" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 84.0 L 221.0 100.0 L 467.9 100.0" id="20,9" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 67.9 L 303.3 78.6 L 467.9 78.6" id="19,10" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 67.9 L 303.3 57.2 L 467.9 57.2" id="19,11" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 239.3 L 138.7 282.1 L 221.0 282.1" id="18,12" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 223.2 L 303.3 239.3 L 385.6 239.3" id="14,13" style="stroke:rgb(100.0%,54.9%,0.0%);stroke-opacity:1.0;stroke-width:5"></path><path d="M 221.0 196.4 L 221.0 223.2 L 303.3 223.2" id="17,14" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 169.6 L 303.3 153.6 L 385.6 153.6" id="16,15" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 196.4 L 221.0 169.6 L 303.3 169.6" id="17,16" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 239.3 L 138.7 196.4 L 221.0 196.4" id="18,17" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 56.5 171.0 L 56.5 239.3 L 138.7 239.3" id="22,18" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 84.0 L 221.0 67.9 L 303.3 67.9" id="20,19" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 102.7 L 138.7 84.0 L 221.0 84.0" id="21,20" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 56.5 171.0 L 56.5 102.7 L 138.7 102.7" id="22,21" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,292.823)"><circle r="5.0"></circle></g><g id="Node-1" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,271.4)"><circle r="5.0"></circle></g><g id="Node-2" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,249.978)"><circle r="5.0"></circle></g><g id="Node-3" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,228.556)"><circle r="5.0"></circle></g><g id="Node-4" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,207.133)"><circle r="5.0"></circle></g><g id="Node-5" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,185.711)"><circle r="5.0"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,164.289)"><circle r="5.0"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,142.867)"><circle r="5.0"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,121.444)"><circle r="5.0"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,100.022)"><circle r="5.0"></circle></g><g id="Node-10" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,78.5998)"><circle r="5.0"></circle></g><g id="Node-11" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,57.1775)"><circle r="5.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(467.88,292.823)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(467.88,271.4)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(467.88,249.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(467.88,228.556)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(467.88,207.133)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(467.88,185.711)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(467.88,164.289)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(467.88,142.867)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(467.88,121.444)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(467.88,100.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(467.88,78.5998)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(467.88,57.1775)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The highlighted edge is the branch subtending tips `r2` and `r3`. We will estimate how many sampled maps include a gain from `ancestral` to `derived` on this edge.


```python
# fit a model and simulate maps
fit = btree.pcm.fit_discrete_ctmc("rare_trait", nstates=2, model="ER")
smap = btree.pcm.simulate_stochastic_map("rare_trait", model_fit=fit, nreplicates=200, seed=12)

# extract stats for the specified edge and transition of interest
row = smap.edge_transition_stats.query(
    "edge_id==@target_edge "
    "and from_state=='ancestral' "
    "and to_state=='derived'"
).iloc[0]

# store result
er_result = {
    "model": fit.model,
    "log_likelihood": fit.log_likelihood,
    "mean_gains_on_branch": row['mean'],
    "prob_any_gain_on_branch": row['prob_nonzero'],
}
```

Next we do the same thing but fitting an "ARD" model:


```python
# fit a model and simulate maps
fit = btree.pcm.fit_discrete_ctmc("rare_trait", nstates=2, model="ARD")
smap = btree.pcm.simulate_stochastic_map("rare_trait", model_fit=fit, nreplicates=200, seed=12)

# extract stats for the specified edge and transition of interest
row = smap.edge_transition_stats.query(
    "edge_id==@target_edge "
    "and from_state=='ancestral' "
    "and to_state=='derived'"
).iloc[0]

# store result
ard_result = {
    "model": fit.model,
    "log_likelihood": fit.log_likelihood,
    "mean_gains_on_branch": row['mean'],
    "prob_any_gain_on_branch": row['prob_nonzero'],
}
```

### Result

The final column estimates the conditional frequency, under each fitted model, that at least one gain to the derived state occurred on the target branch. This quantity is computed from the replicate stochastic maps through `edge_transition_stats`. Changing the model can change this branch-specific conclusion because the fitted model changes the probabilities of gains, losses, and node states that condition the sampled histories.


```python
pd.DataFrame([er_result, ard_result]).round(3)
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
      <th>log_likelihood</th>
      <th>mean_gains_on_branch</th>
      <th>prob_any_gain_on_branch</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ER</td>
      <td>-7.437</td>
      <td>0.715</td>
      <td>0.71</td>
    </tr>
    <tr>
      <th>1</th>
      <td>ARD</td>
      <td>-6.967</td>
      <td>0.530</td>
      <td>0.53</td>
    </tr>
  </tbody>
</table>
</div>



About 71% of ER maps and 53% of ARD maps contain at least one gain on the focal branch in this run. These are conditional frequencies from 200 histories per fitted model, with Monte Carlo standard errors of roughly 0.03–0.04. They show both sensitivity to the chosen rate model and uncertainty about where gains occurred.

Neither frequency establishes a unique origin on this branch. Compatible histories can place gains on descendant branches or elsewhere among the ancestors. The `mean_gains_on_branch` column counts events, whereas `prob_any_gain_on_branch` records whether at least one occurred; those quantities need not be equal when a branch can contain repeated gains.

Stochastic maps must be conditioned on the original scalar observations. The implementation samples the root from its posterior, then samples descendants conditional on their sampled parent and descendant-subtree likelihood before simulating each branch from parent to child.

## Related APIs

- `tree.pcm.simulate_stochastic_map()` samples stochastic-map results with segment, event, dwell-time, transition-count, node-state, and branch-specific summary tables.
- `tree.annotate.add_edge_stochastic_map()` draws one replicate on an existing tree plot.
- `tree.pcm.fit_discrete_ctmc()` fits the Mk model used for mapping.
- `tree.pcm.infer_ancestral_states_discrete_ctmc()` estimates marginal node-state posteriors as a separate summary.
- `tree.pcm.simulate_discrete_trait()` creates example discrete traits for testing workflows.

## References

- Nielsen, R. 2002. Mapping mutations on phylogenies. *Systematic Biology* 51:729-739. https://doi.org/10.1080/10635150290102393
- Huelsenbeck, J. P., Nielsen, R., and Bollback, J. P. 2003. Stochastic mapping of morphological characters. *Systematic Biology* 52:131-158. https://doi.org/10.1080/10635150390192780
- Bollback, J. P. 2006. SIMMAP: stochastic character mapping of discrete traits on phylogenies. *BMC Bioinformatics* 7:88. https://doi.org/10.1186/1471-2105-7-88
- Minin, V. N., and Suchard, M. A. 2008. Counting labeled transitions in continuous-time Markov models of evolution. *Journal of Mathematical Biology* 56:391-412. https://doi.org/10.1007/s00285-007-0120-8

