<div class="nb-md-page-hook" aria-hidden="true"></div>

# Stochastic Character Mapping

This page demonstrates the method ``simulate_stochastic_map`` for examining transitions in a discrete character across the edges of a phylogeny.

Stochastic character mapping samples complete histories of a discrete trait on a phylogeny. Instead of assigning one state to each node, it samples where state changes may have occurred along every branch, conditional on observed data and a fitted continuous-time Markov chain (CTMC) model.

The method was introduced for mapping substitutions and character changes on trees by Nielsen (2002) and Huelsenbeck, Nielsen, and Bollback (2003), and popularized for discrete-trait analyses by SIMMAP (Bollback 2006). Related CTMC summaries, such as labeled transition counts, can be interpreted as stochastic-map statistics (Minin and Suchard 2008).

Replicate stochastic maps can be used to compute several practical summaries: total branch time spent in each state (dwell time), counts of transitions among states, directional gains and losses, branch-specific probabilities that a transition occurred, and uncertainty in where along the tree transitions are placed.


```python
import numpy as np
import pandas as pd
import toytree
```

## Setup

A stochastic map requires a tree, observed discrete states, and a fitted Mk model. Here we simulate a small three-state trait only at the tips, then fit an equal-rates model with `fit_discrete_ctmc()`.

The observed tip states are stored to the tree as the node feature `X`. Internal nodes are missing because they will be treated as unknown during fitting and mapping.


```python
# simulate a small tree
tree = toytree.rtree.unittree(ntips=12, treeheight=1.0, seed=123)

# simulate a 3-state trait on the tips
tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ER",
    name="X",
    state_labels="ABC",
    tips_only=True,
    inplace=True,
    seed=2,
)

# fit a CTMC equal-rates model
fit = tree.pcm.fit_discrete_ctmc(data="X", nstates=3, model="ER")
```


```python
tree.draw(
    width=500,
    height=350,
    node_sizes=10,
    node_mask=(1, 0, 0),
    node_colors=("X", "Set2"),
);
```


<div class="toyplot" id="t32956920688246af8657c4467d3bb556" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="350.0px" viewBox="0 0 500.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tac2f94b5b6c7402eacc4f3a19117d249"><g class="toyplot-coordinates-Cartesian" id="tbc89ae551c994027a74960a4366a0521"><clipPath id="tb8df44f7df7d413d953823a9738c4ffa"><rect x="35.0" y="35.0" width="430.0" height="280.0"></rect></clipPath><g clip-path="url(#tb8df44f7df7d413d953823a9738c4ffa)"><g class="toytree-mark-Toytree" id="tb08656896489485aa573d16294e38d2f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 201.0 282.1 L 201.0 292.8 L 417.9 292.8" id="12,0" style=""></path><path d="M 201.0 282.1 L 201.0 271.4 L 417.9 271.4" id="12,1" style=""></path><path d="M 345.6 239.3 L 345.6 250.0 L 417.9 250.0" id="13,2" style=""></path><path d="M 345.6 239.3 L 345.6 228.6 L 417.9 228.6" id="13,3" style=""></path><path d="M 273.3 223.2 L 273.3 207.1 L 417.9 207.1" id="14,4" style=""></path><path d="M 273.3 169.6 L 273.3 185.7 L 417.9 185.7" id="16,5" style=""></path><path d="M 345.6 153.6 L 345.6 164.3 L 417.9 164.3" id="15,6" style=""></path><path d="M 345.6 153.6 L 345.6 142.9 L 417.9 142.9" id="15,7" style=""></path><path d="M 128.7 102.7 L 128.7 121.4 L 417.9 121.4" id="21,8" style=""></path><path d="M 201.0 84.0 L 201.0 100.0 L 417.9 100.0" id="20,9" style=""></path><path d="M 273.3 67.9 L 273.3 78.6 L 417.9 78.6" id="19,10" style=""></path><path d="M 273.3 67.9 L 273.3 57.2 L 417.9 57.2" id="19,11" style=""></path><path d="M 128.7 239.3 L 128.7 282.1 L 201.0 282.1" id="18,12" style=""></path><path d="M 273.3 223.2 L 273.3 239.3 L 345.6 239.3" id="14,13" style=""></path><path d="M 201.0 196.4 L 201.0 223.2 L 273.3 223.2" id="17,14" style=""></path><path d="M 273.3 169.6 L 273.3 153.6 L 345.6 153.6" id="16,15" style=""></path><path d="M 201.0 196.4 L 201.0 169.6 L 273.3 169.6" id="17,16" style=""></path><path d="M 128.7 239.3 L 128.7 196.4 L 201.0 196.4" id="18,17" style=""></path><path d="M 56.4 171.0 L 56.4 239.3 L 128.7 239.3" id="22,18" style=""></path><path d="M 201.0 84.0 L 201.0 67.9 L 273.3 67.9" id="20,19" style=""></path><path d="M 128.7 102.7 L 128.7 84.0 L 201.0 84.0" id="21,20" style=""></path><path d="M 56.4 171.0 L 56.4 102.7 L 128.7 102.7" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(417.936,292.823)"><circle r="5.0"></circle></g><g id="Node-1" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,271.4)"><circle r="5.0"></circle></g><g id="Node-2" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,249.978)"><circle r="5.0"></circle></g><g id="Node-3" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,228.556)"><circle r="5.0"></circle></g><g id="Node-4" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,207.133)"><circle r="5.0"></circle></g><g id="Node-5" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,185.711)"><circle r="5.0"></circle></g><g id="Node-6" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(417.936,164.289)"><circle r="5.0"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(417.936,142.867)"><circle r="5.0"></circle></g><g id="Node-8" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,121.444)"><circle r="5.0"></circle></g><g id="Node-9" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.936,100.022)"><circle r="5.0"></circle></g><g id="Node-10" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(417.936,78.5998)"><circle r="5.0"></circle></g><g id="Node-11" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(417.936,57.1775)"><circle r="5.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(417.936,292.823)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(417.936,271.4)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(417.936,249.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(417.936,228.556)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(417.936,207.133)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(417.936,185.711)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(417.936,164.289)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(417.936,142.867)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(417.936,121.444)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(417.936,100.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(417.936,78.5998)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(417.936,57.1775)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Sample Maps

`simulate_stochastic_map()` samples one or more full branch histories under the fitted model and returns a `PCMStochasticMapResult` object.




```python
result = tree.pcm.simulate_stochastic_map(
    data="X",
    model_fit=fit,
    nreplicates=10,
    seed=3,
)
```

The fundamental result is stored in the `segments` table, where each row in a sampled branch interval that records a state, the edge it belongs to, and its start and end time measured from the child end of that branch.

Each ``map_id`` is one stochastic replicate, representing one sampled history that can be plotted. The `duration` values for all segments on an edge sum to that branch length.


```python
columns = ["map_id", "edge_id", "child", "parent", "state", "t_start", "t_end", "duration"]
result.segments[columns].head(12)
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
      <th>map_id</th>
      <th>edge_id</th>
      <th>child</th>
      <th>parent</th>
      <th>state</th>
      <th>t_start</th>
      <th>t_end</th>
      <th>duration</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.535027</td>
      <td>0.535027</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>C</td>
      <td>0.535027</td>
      <td>0.600000</td>
      <td>0.064973</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0</td>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.282786</td>
      <td>0.282786</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0</td>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>B</td>
      <td>0.282786</td>
      <td>0.600000</td>
      <td>0.317214</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0</td>
      <td>2</td>
      <td>2</td>
      <td>13</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.006069</td>
      <td>0.006069</td>
    </tr>
    <tr>
      <th>5</th>
      <td>0</td>
      <td>2</td>
      <td>2</td>
      <td>13</td>
      <td>B</td>
      <td>0.006069</td>
      <td>0.200000</td>
      <td>0.193931</td>
    </tr>
    <tr>
      <th>6</th>
      <td>0</td>
      <td>3</td>
      <td>3</td>
      <td>13</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.074849</td>
      <td>0.074849</td>
    </tr>
    <tr>
      <th>7</th>
      <td>0</td>
      <td>3</td>
      <td>3</td>
      <td>13</td>
      <td>B</td>
      <td>0.074849</td>
      <td>0.200000</td>
      <td>0.125151</td>
    </tr>
    <tr>
      <th>8</th>
      <td>0</td>
      <td>4</td>
      <td>4</td>
      <td>14</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.264200</td>
      <td>0.264200</td>
    </tr>
    <tr>
      <th>9</th>
      <td>0</td>
      <td>4</td>
      <td>4</td>
      <td>14</td>
      <td>B</td>
      <td>0.264200</td>
      <td>0.400000</td>
      <td>0.135800</td>
    </tr>
    <tr>
      <th>10</th>
      <td>0</td>
      <td>5</td>
      <td>5</td>
      <td>16</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.119265</td>
      <td>0.119265</td>
    </tr>
    <tr>
      <th>11</th>
      <td>0</td>
      <td>5</td>
      <td>5</td>
      <td>16</td>
      <td>C</td>
      <td>0.119265</td>
      <td>0.252036</td>
      <td>0.132771</td>
    </tr>
  </tbody>
</table>
</div>



## Visualize a Map

Use `tree.annotate.add_edge_stochastic_map()` to overlay one replicate on an existing tree drawing.


```python
canvas, axes, mark = tree.draw(width=550, height=350)
tree.annotate.add_edge_stochastic_map(
    axes,
    data=result,
    map_id=0,
    color="Set2",
    width=4,
);
tree.annotate.add_tip_markers(axes, color=("X", "Set2"), size=10);
```


<div class="toyplot" id="tfb1cc86c3d594096b3d308f863830b8b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="550.0px" height="350.0px" viewBox="0 0 550.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta7e12727af794cbc8c20f2694eb464b9"><g class="toyplot-coordinates-Cartesian" id="t7d91569784674af7b709620d99774934"><clipPath id="t8147c71871dd4f629389cff791872d31"><rect x="35.0" y="35.0" width="480.0" height="280.0"></rect></clipPath><g clip-path="url(#t8147c71871dd4f629389cff791872d31)"><g class="toytree-mark-Toytree" id="t05d11f8a8b51492b8be30944d7e0472c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 217.7 282.1 L 217.7 292.8 L 467.8 292.8" id="12,0" style=""></path><path d="M 217.7 282.1 L 217.7 271.4 L 467.8 271.4" id="12,1" style=""></path><path d="M 384.5 239.3 L 384.5 250.0 L 467.8 250.0" id="13,2" style=""></path><path d="M 384.5 239.3 L 384.5 228.6 L 467.8 228.6" id="13,3" style=""></path><path d="M 301.1 223.2 L 301.1 207.1 L 467.8 207.1" id="14,4" style=""></path><path d="M 301.1 169.6 L 301.1 185.7 L 467.8 185.7" id="16,5" style=""></path><path d="M 384.5 153.6 L 384.5 164.3 L 467.8 164.3" id="15,6" style=""></path><path d="M 384.5 153.6 L 384.5 142.9 L 467.8 142.9" id="15,7" style=""></path><path d="M 134.4 102.7 L 134.4 121.4 L 467.8 121.4" id="21,8" style=""></path><path d="M 217.7 84.0 L 217.7 100.0 L 467.8 100.0" id="20,9" style=""></path><path d="M 301.1 67.9 L 301.1 78.6 L 467.8 78.6" id="19,10" style=""></path><path d="M 301.1 67.9 L 301.1 57.2 L 467.8 57.2" id="19,11" style=""></path><path d="M 134.4 239.3 L 134.4 282.1 L 217.7 282.1" id="18,12" style=""></path><path d="M 301.1 223.2 L 301.1 239.3 L 384.5 239.3" id="14,13" style=""></path><path d="M 217.7 196.4 L 217.7 223.2 L 301.1 223.2" id="17,14" style=""></path><path d="M 301.1 169.6 L 301.1 153.6 L 384.5 153.6" id="16,15" style=""></path><path d="M 217.7 196.4 L 217.7 169.6 L 301.1 169.6" id="17,16" style=""></path><path d="M 134.4 239.3 L 134.4 196.4 L 217.7 196.4" id="18,17" style=""></path><path d="M 51.0 171.0 L 51.0 239.3 L 134.4 239.3" id="22,18" style=""></path><path d="M 217.7 84.0 L 217.7 67.9 L 301.1 67.9" id="20,19" style=""></path><path d="M 134.4 102.7 L 134.4 84.0 L 217.7 84.0" id="21,20" style=""></path><path d="M 51.0 171.0 L 51.0 102.7 L 134.4 102.7" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(467.824,292.823)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(467.824,271.4)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(467.824,249.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(467.824,228.556)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(467.824,207.133)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(467.824,185.711)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(467.824,164.289)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(467.824,142.867)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(467.824,121.444)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(467.824,100.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(467.824,78.5998)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(467.824,57.1775)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Lines" id="tfff849c4aacf4c90bb990b7a1152ee55" style="stroke-linecap:butt"><path id="Line-0" d="M 217.72672 292.82252 L 440.74162 292.82252" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-1" d="M 440.74162 292.82252 L 467.82443 292.82252" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-2" d="M 217.72672 292.82252 L 217.72672 282.11138" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-3" d="M 217.72672 271.40024 L 335.60019 271.40024" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-4" d="M 335.60019 271.40024 L 467.82443 271.40024" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-5" d="M 217.72672 271.40024 L 217.72672 282.11138" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-6" d="M 384.45853 249.97796 L 386.98835 249.97796" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-7" d="M 386.98835 249.97796 L 467.82443 249.97796" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-8" d="M 384.45853 249.97796 L 384.45853 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-9" d="M 384.45853 228.55569 L 415.65771 228.55569" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-10" d="M 415.65771 228.55569 L 467.82443 228.55569" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-11" d="M 384.45853 228.55569 L 384.45853 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-12" d="M 301.09263 207.13341 L 411.219 207.13341" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-13" d="M 411.219 207.13341 L 467.82443 207.13341" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-14" d="M 301.09263 207.13341 L 301.09263 223.20012" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-15" d="M 301.09263 185.71114 L 350.8059 185.71114" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-16" d="M 350.8059 185.71114 L 406.1487 185.71114" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-17" d="M 406.1487 185.71114 L 467.82443 185.71114" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-18" d="M 301.09263 185.71114 L 301.09263 169.64443" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-19" d="M 384.45853 164.28886 L 444.66245 164.28886" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-20" d="M 444.66245 164.28886 L 467.82443 164.28886" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-21" d="M 384.45853 164.28886 L 384.45853 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-22" d="M 384.45853 142.86659 L 467.82443 142.86659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-23" d="M 384.45853 142.86659 L 384.45853 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-24" d="M 134.36082 121.44431 L 362.04941 121.44431" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-25" d="M 362.04941 121.44431 L 407.82624 121.44431" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-26" d="M 407.82624 121.44431 L 467.82443 121.44431" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-27" d="M 134.36082 121.44431 L 134.36082 102.69982" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-28" d="M 217.72672 100.02204 L 407.47722 100.02204" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-29" d="M 407.47722 100.02204 L 467.82443 100.02204" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-30" d="M 217.72672 100.02204 L 217.72672 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-31" d="M 301.09263 78.599759 L 467.82443 78.599759" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-32" d="M 301.09263 78.599759 L 301.09263 67.888622" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-33" d="M 301.09263 57.177484 L 467.82443 57.177484" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-34" d="M 301.09263 57.177484 L 301.09263 67.888622" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-35" d="M 134.36082 282.11138 L 217.72672 282.11138" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-36" d="M 134.36082 282.11138 L 134.36082 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-37" d="M 301.09263 239.26683 L 384.45853 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-38" d="M 301.09263 239.26683 L 301.09263 223.20012" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-39" d="M 217.72672 223.20012 L 301.09263 223.20012" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-40" d="M 217.72672 223.20012 L 217.72672 196.42228" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-41" d="M 301.09263 153.57772 L 384.45853 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-42" d="M 301.09263 153.57772 L 301.09263 169.64443" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-43" d="M 217.72672 169.64443 L 301.09263 169.64443" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-44" d="M 217.72672 169.64443 L 217.72672 196.42228" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-45" d="M 134.36082 196.42228 L 217.72672 196.42228" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-46" d="M 134.36082 196.42228 L 134.36082 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-47" d="M 50.994915 239.26683 L 134.36082 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-48" d="M 50.994915 239.26683 L 50.994915 170.98332" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-49" d="M 217.72672 67.888622 L 301.09263 67.888622" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-50" d="M 217.72672 67.888622 L 217.72672 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-51" d="M 134.36082 83.955328 L 217.72672 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-52" d="M 134.36082 83.955328 L 134.36082 102.69982" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-53" d="M 50.994915 102.69982 L 134.36082 102.69982" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-54" d="M 50.994915 102.69982 L 50.994915 170.98332" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path></g><g class="toytree-Annotation-Markers" id="ta4b0f15ffc3f4645a6d6fcf3048c11df" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(467.824,292.823)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,271.4)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,249.978)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,228.556)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,207.133)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,185.711)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(467.824,164.289)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(467.824,142.867)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,121.444)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,100.022)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(467.824,78.5998)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(467.824,57.1775)"><circle r="5.0"></circle></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The colored edge segments show the sampled state through time. This is one possible history, not a single best reconstruction. Repeating the mapping samples alternative histories that are also compatible with the model and data.

## Interpret Statistics

In addition to the `segments` table, the `PCMStochasticMapResult` object also stores several summary properties computed across replicates maps.

### `dwell`
The `dwell` table reports total branch time spent in each state for each map replicate.


```python
result.dwell.head(9)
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
      <th>map_id</th>
      <th>state_idx</th>
      <th>state</th>
      <th>total_time</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>0</td>
      <td>A</td>
      <td>5.428091</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>1</td>
      <td>B</td>
      <td>1.208776</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0</td>
      <td>2</td>
      <td>C</td>
      <td>0.363133</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1</td>
      <td>0</td>
      <td>A</td>
      <td>1.522841</td>
    </tr>
    <tr>
      <th>4</th>
      <td>1</td>
      <td>1</td>
      <td>B</td>
      <td>4.421019</td>
    </tr>
    <tr>
      <th>5</th>
      <td>1</td>
      <td>2</td>
      <td>C</td>
      <td>1.056140</td>
    </tr>
    <tr>
      <th>6</th>
      <td>2</td>
      <td>0</td>
      <td>A</td>
      <td>0.810572</td>
    </tr>
    <tr>
      <th>7</th>
      <td>2</td>
      <td>1</td>
      <td>B</td>
      <td>5.631331</td>
    </tr>
    <tr>
      <th>8</th>
      <td>2</td>
      <td>2</td>
      <td>C</td>
      <td>0.558097</td>
    </tr>
  </tbody>
</table>
</div>



### ``dwell_stats``

The `dwell_stats` table summarizes dwell times across replicate simulations.

Dwell time is measured in the same units as branch lengths. Averaging over replicates gives a compact summary of sampled histories, while the variation among replicates shows uncertainty in those histories.


```python
result.dwell_stats.round(3)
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
      <th>state_idx</th>
      <th>state</th>
      <th>mean_total_time</th>
      <th>sd_total_time</th>
      <th>q025_total_time</th>
      <th>q50_total_time</th>
      <th>q975_total_time</th>
      <th>prob_nonzero_total_time</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>A</td>
      <td>1.849</td>
      <td>1.445</td>
      <td>0.546</td>
      <td>1.414</td>
      <td>4.821</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>B</td>
      <td>4.480</td>
      <td>1.390</td>
      <td>1.647</td>
      <td>5.081</td>
      <td>5.588</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>C</td>
      <td>0.670</td>
      <td>0.359</td>
      <td>0.249</td>
      <td>0.592</td>
      <td>1.201</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>



### ``transition_stats``

Transition counts are sampled events, not fitted rate parameters. A large count for one state change means that transition occurred often in the sampled histories. It does not by itself imply a high instantaneous rate unless branch lengths, state frequencies, and model uncertainty are also considered.


```python
result.transition_stats.round(3)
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
      <th>from_state_idx</th>
      <th>to_state_idx</th>
      <th>from_state</th>
      <th>to_state</th>
      <th>mean</th>
      <th>sd</th>
      <th>q025</th>
      <th>q50</th>
      <th>q975</th>
      <th>prob_nonzero</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>2.3</td>
      <td>1.703</td>
      <td>0.225</td>
      <td>2.0</td>
      <td>4.775</td>
      <td>0.9</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>2</td>
      <td>A</td>
      <td>C</td>
      <td>0.9</td>
      <td>1.370</td>
      <td>0.000</td>
      <td>0.0</td>
      <td>3.550</td>
      <td>0.4</td>
    </tr>
    <tr>
      <th>2</th>
      <td>1</td>
      <td>0</td>
      <td>B</td>
      <td>A</td>
      <td>1.9</td>
      <td>1.663</td>
      <td>0.000</td>
      <td>1.5</td>
      <td>4.775</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1</td>
      <td>2</td>
      <td>B</td>
      <td>C</td>
      <td>2.1</td>
      <td>1.197</td>
      <td>0.225</td>
      <td>2.0</td>
      <td>3.775</td>
      <td>0.9</td>
    </tr>
    <tr>
      <th>4</th>
      <td>2</td>
      <td>0</td>
      <td>C</td>
      <td>A</td>
      <td>0.9</td>
      <td>0.738</td>
      <td>0.000</td>
      <td>1.0</td>
      <td>2.000</td>
      <td>0.7</td>
    </tr>
    <tr>
      <th>5</th>
      <td>2</td>
      <td>1</td>
      <td>C</td>
      <td>B</td>
      <td>0.7</td>
      <td>0.675</td>
      <td>0.000</td>
      <td>1.0</td>
      <td>1.775</td>
      <td>0.6</td>
    </tr>
  </tbody>
</table>
</div>



### ``edge_transition_stats``

This table summarizes all possible transition events on each edge of the tree across all simulations. It provides stats to investigate questions like "how frequently did state A change to B on branch 10?".


```python
result.edge_transition_stats.head(10)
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
      <th>edge_id</th>
      <th>child</th>
      <th>parent</th>
      <th>from_state_idx</th>
      <th>to_state_idx</th>
      <th>from_state</th>
      <th>to_state</th>
      <th>mean</th>
      <th>sd</th>
      <th>q025</th>
      <th>q50</th>
      <th>q975</th>
      <th>prob_nonzero</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>0.0</td>
      <td>0.000000</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.000</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>0</td>
      <td>2</td>
      <td>A</td>
      <td>C</td>
      <td>0.2</td>
      <td>0.421637</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>1.000</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>1</td>
      <td>0</td>
      <td>B</td>
      <td>A</td>
      <td>0.0</td>
      <td>0.000000</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.000</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>1</td>
      <td>2</td>
      <td>B</td>
      <td>C</td>
      <td>0.8</td>
      <td>0.421637</td>
      <td>0.0</td>
      <td>1.0</td>
      <td>1.000</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>2</td>
      <td>0</td>
      <td>C</td>
      <td>A</td>
      <td>0.0</td>
      <td>0.000000</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.000</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>5</th>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>2</td>
      <td>1</td>
      <td>C</td>
      <td>B</td>
      <td>0.0</td>
      <td>0.000000</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.000</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>0.2</td>
      <td>0.421637</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>1.000</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>7</th>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>0</td>
      <td>2</td>
      <td>A</td>
      <td>C</td>
      <td>0.0</td>
      <td>0.000000</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.000</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>1</td>
      <td>0</td>
      <td>B</td>
      <td>A</td>
      <td>0.0</td>
      <td>0.000000</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.000</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>9</th>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>1</td>
      <td>2</td>
      <td>B</td>
      <td>C</td>
      <td>0.1</td>
      <td>0.316228</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.775</td>
      <td>0.1</td>
    </tr>
  </tbody>
</table>
</div>



## Replicates and `map_id`

Increasing `nreplicates` gives more sampled histories. The `map_id` key is also useful for further examining statistics across replicates.


```python
replicate_dwell = (
    result.dwell.pivot(index="map_id", columns="state", values="total_time")
    .round(3)
)
replicate_dwell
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
      <th>state</th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>map_id</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>5.428</td>
      <td>1.209</td>
      <td>0.363</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1.523</td>
      <td>4.421</td>
      <td>1.056</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0.811</td>
      <td>5.631</td>
      <td>0.558</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0.477</td>
      <td>5.297</td>
      <td>1.226</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0.785</td>
      <td>5.437</td>
      <td>0.778</td>
    </tr>
    <tr>
      <th>5</th>
      <td>1.182</td>
      <td>5.352</td>
      <td>0.466</td>
    </tr>
    <tr>
      <th>6</th>
      <td>1.304</td>
      <td>5.425</td>
      <td>0.271</td>
    </tr>
    <tr>
      <th>7</th>
      <td>2.364</td>
      <td>4.011</td>
      <td>0.625</td>
    </tr>
    <tr>
      <th>8</th>
      <td>2.729</td>
      <td>3.154</td>
      <td>1.116</td>
    </tr>
    <tr>
      <th>9</th>
      <td>1.892</td>
      <td>4.865</td>
      <td>0.243</td>
    </tr>
  </tbody>
</table>
</div>



Also use `map_id` to select which replicate to draw. Compared to the drawing above, this uses the same tree, observations, and fitted model, but a different `map_id`. Differences among replicates represent uncertainty in where transitions occurred and which states occupied unsampled parts of the tree.


```python
canvas, axes, mark = tree.draw(width=550, height=350)
tree.annotate.add_edge_stochastic_map(
    axes,
    data=result,
    map_id=1,
    color="Set2",
    width=4,
);
tree.annotate.add_tip_markers(axes, color=("X", "Set2"), size=10);
```


<div class="toyplot" id="t5579c60920054e8087701b8d399d1fb8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="550.0px" height="350.0px" viewBox="0 0 550.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9888ae1d157c480782721463697e59bc"><g class="toyplot-coordinates-Cartesian" id="tf2f283c4cb9e4fef87e54e797ca7831a"><clipPath id="t310a9887be7a44398a10f9de6bd8afda"><rect x="35.0" y="35.0" width="480.0" height="280.0"></rect></clipPath><g clip-path="url(#t310a9887be7a44398a10f9de6bd8afda)"><g class="toytree-mark-Toytree" id="te748f20a6d8a4d10ae0a44554e38c194"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 217.7 282.1 L 217.7 292.8 L 467.8 292.8" id="12,0" style=""></path><path d="M 217.7 282.1 L 217.7 271.4 L 467.8 271.4" id="12,1" style=""></path><path d="M 384.5 239.3 L 384.5 250.0 L 467.8 250.0" id="13,2" style=""></path><path d="M 384.5 239.3 L 384.5 228.6 L 467.8 228.6" id="13,3" style=""></path><path d="M 301.1 223.2 L 301.1 207.1 L 467.8 207.1" id="14,4" style=""></path><path d="M 301.1 169.6 L 301.1 185.7 L 467.8 185.7" id="16,5" style=""></path><path d="M 384.5 153.6 L 384.5 164.3 L 467.8 164.3" id="15,6" style=""></path><path d="M 384.5 153.6 L 384.5 142.9 L 467.8 142.9" id="15,7" style=""></path><path d="M 134.4 102.7 L 134.4 121.4 L 467.8 121.4" id="21,8" style=""></path><path d="M 217.7 84.0 L 217.7 100.0 L 467.8 100.0" id="20,9" style=""></path><path d="M 301.1 67.9 L 301.1 78.6 L 467.8 78.6" id="19,10" style=""></path><path d="M 301.1 67.9 L 301.1 57.2 L 467.8 57.2" id="19,11" style=""></path><path d="M 134.4 239.3 L 134.4 282.1 L 217.7 282.1" id="18,12" style=""></path><path d="M 301.1 223.2 L 301.1 239.3 L 384.5 239.3" id="14,13" style=""></path><path d="M 217.7 196.4 L 217.7 223.2 L 301.1 223.2" id="17,14" style=""></path><path d="M 301.1 169.6 L 301.1 153.6 L 384.5 153.6" id="16,15" style=""></path><path d="M 217.7 196.4 L 217.7 169.6 L 301.1 169.6" id="17,16" style=""></path><path d="M 134.4 239.3 L 134.4 196.4 L 217.7 196.4" id="18,17" style=""></path><path d="M 51.0 171.0 L 51.0 239.3 L 134.4 239.3" id="22,18" style=""></path><path d="M 217.7 84.0 L 217.7 67.9 L 301.1 67.9" id="20,19" style=""></path><path d="M 134.4 102.7 L 134.4 84.0 L 217.7 84.0" id="21,20" style=""></path><path d="M 51.0 171.0 L 51.0 102.7 L 134.4 102.7" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(467.824,292.823)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(467.824,271.4)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(467.824,249.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(467.824,228.556)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(467.824,207.133)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(467.824,185.711)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(467.824,164.289)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(467.824,142.867)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(467.824,121.444)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(467.824,100.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(467.824,78.5998)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(467.824,57.1775)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Lines" id="t733404ec2c1146c38bf6ff5195e515a7" style="stroke-linecap:butt"><path id="Line-0" d="M 217.72672 292.82252 L 340.98662 292.82252" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-1" d="M 340.98662 292.82252 L 467.82443 292.82252" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-2" d="M 217.72672 292.82252 L 217.72672 282.11138" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-3" d="M 217.72672 271.40024 L 271.16941 271.40024" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-4" d="M 271.16941 271.40024 L 394.83211 271.40024" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-5" d="M 394.83211 271.40024 L 467.82443 271.40024" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-6" d="M 217.72672 271.40024 L 217.72672 282.11138" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-7" d="M 384.45853 249.97796 L 467.82443 249.97796" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-8" d="M 384.45853 249.97796 L 384.45853 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-9" d="M 384.45853 228.55569 L 467.82443 228.55569" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-10" d="M 384.45853 228.55569 L 384.45853 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-11" d="M 301.09263 207.13341 L 467.82443 207.13341" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-12" d="M 301.09263 207.13341 L 301.09263 223.20012" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-13" d="M 301.09263 185.71114 L 467.82443 185.71114" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-14" d="M 301.09263 185.71114 L 301.09263 169.64443" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-15" d="M 384.45853 164.28886 L 467.82443 164.28886" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-16" d="M 384.45853 164.28886 L 384.45853 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-17" d="M 384.45853 142.86659 L 440.27478 142.86659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-18" d="M 440.27478 142.86659 L 467.82443 142.86659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-19" d="M 384.45853 142.86659 L 384.45853 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-20" d="M 134.36082 121.44431 L 467.82443 121.44431" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-21" d="M 134.36082 121.44431 L 134.36082 102.69982" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-22" d="M 217.72672 100.02204 L 356.46529 100.02204" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-23" d="M 356.46529 100.02204 L 467.82443 100.02204" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-24" d="M 217.72672 100.02204 L 217.72672 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-25" d="M 301.09263 78.599759 L 467.82443 78.599759" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-26" d="M 301.09263 78.599759 L 301.09263 67.888622" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-27" d="M 301.09263 57.177484 L 467.82443 57.177484" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-28" d="M 301.09263 57.177484 L 301.09263 67.888622" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-29" d="M 134.36082 282.11138 L 217.72672 282.11138" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-30" d="M 134.36082 282.11138 L 134.36082 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-31" d="M 301.09263 239.26683 L 384.45853 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-32" d="M 301.09263 239.26683 L 301.09263 223.20012" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-33" d="M 217.72672 223.20012 L 301.09263 223.20012" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-34" d="M 217.72672 223.20012 L 217.72672 196.42228" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-35" d="M 301.09263 153.57772 L 333.91085 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-36" d="M 333.91085 153.57772 L 384.45853 153.57772" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-37" d="M 301.09263 153.57772 L 301.09263 169.64443" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-38" d="M 217.72672 169.64443 L 301.09263 169.64443" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-39" d="M 217.72672 169.64443 L 217.72672 196.42228" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-40" d="M 134.36082 196.42228 L 217.72672 196.42228" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-41" d="M 134.36082 196.42228 L 134.36082 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-42" d="M 50.994915 239.26683 L 134.36082 239.26683" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-43" d="M 50.994915 239.26683 L 50.994915 170.98332" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-44" d="M 217.72672 67.888622 L 301.09263 67.888622" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-45" d="M 217.72672 67.888622 L 217.72672 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-46" d="M 134.36082 83.955328 L 166.07931 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-47" d="M 166.07931 83.955328 L 217.72672 83.955328" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-48" d="M 134.36082 83.955328 L 134.36082 102.69982" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-49" d="M 50.994915 102.69982 L 134.36082 102.69982" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-50" d="M 50.994915 102.69982 L 50.994915 170.98332" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path></g><g class="toytree-Annotation-Markers" id="t13cba7af5bfa4590a1ccca5bac92b230" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(467.824,292.823)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,271.4)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,249.978)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,228.556)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,207.133)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,185.711)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(467.824,164.289)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(467.824,142.867)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,121.444)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(467.824,100.022)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(467.824,78.5998)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(467.824,57.1775)"><circle r="5.0"></circle></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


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


<div class="toyplot" id="t7c6dd85ca428484bb5c40dbb974df374" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="550.0px" height="350.0px" viewBox="0 0 550.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3868fa51cebe4beb94ec08c4a39da6df"><g class="toyplot-coordinates-Cartesian" id="t356922470a2247e68e87b6c45d02e61a"><clipPath id="te8d6786f6fa74f7c89685a19107318f4"><rect x="35.0" y="35.0" width="480.0" height="280.0"></rect></clipPath><g clip-path="url(#te8d6786f6fa74f7c89685a19107318f4)"><g class="toytree-mark-Toytree" id="td04693e7e35a4b32a22ce95d0cd5d948"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 221.0 282.1 L 221.0 292.8 L 467.9 292.8" id="12,0" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 282.1 L 221.0 271.4 L 467.9 271.4" id="12,1" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 239.3 L 385.6 250.0 L 467.9 250.0" id="13,2" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 239.3 L 385.6 228.6 L 467.9 228.6" id="13,3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 223.2 L 303.3 207.1 L 467.9 207.1" id="14,4" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 169.6 L 303.3 185.7 L 467.9 185.7" id="16,5" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 153.6 L 385.6 164.3 L 467.9 164.3" id="15,6" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 385.6 153.6 L 385.6 142.9 L 467.9 142.9" id="15,7" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 102.7 L 138.7 121.4 L 467.9 121.4" id="21,8" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 84.0 L 221.0 100.0 L 467.9 100.0" id="20,9" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 67.9 L 303.3 78.6 L 467.9 78.6" id="19,10" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 67.9 L 303.3 57.2 L 467.9 57.2" id="19,11" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 239.3 L 138.7 282.1 L 221.0 282.1" id="18,12" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 223.2 L 303.3 239.3 L 385.6 239.3" id="14,13" style="stroke:rgb(100.0%,54.9%,0.0%);stroke-opacity:1.0;stroke-width:5"></path><path d="M 221.0 196.4 L 221.0 223.2 L 303.3 223.2" id="17,14" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 303.3 169.6 L 303.3 153.6 L 385.6 153.6" id="16,15" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 196.4 L 221.0 169.6 L 303.3 169.6" id="17,16" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 239.3 L 138.7 196.4 L 221.0 196.4" id="18,17" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 56.5 171.0 L 56.5 239.3 L 138.7 239.3" id="22,18" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 221.0 84.0 L 221.0 67.9 L 303.3 67.9" id="20,19" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 138.7 102.7 L 138.7 84.0 L 221.0 84.0" id="21,20" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path><path d="M 56.5 171.0 L 56.5 102.7 L 138.7 102.7" id="22,21" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-width:2"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,292.823)"><circle r="5.0"></circle></g><g id="Node-1" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,271.4)"><circle r="5.0"></circle></g><g id="Node-2" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,249.978)"><circle r="5.0"></circle></g><g id="Node-3" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,228.556)"><circle r="5.0"></circle></g><g id="Node-4" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,207.133)"><circle r="5.0"></circle></g><g id="Node-5" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,185.711)"><circle r="5.0"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,164.289)"><circle r="5.0"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,142.867)"><circle r="5.0"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,121.444)"><circle r="5.0"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.88,100.022)"><circle r="5.0"></circle></g><g id="Node-10" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,78.5998)"><circle r="5.0"></circle></g><g id="Node-11" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(467.88,57.1775)"><circle r="5.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(467.88,292.823)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(467.88,271.4)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(467.88,249.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(467.88,228.556)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(467.88,207.133)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(467.88,185.711)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(467.88,164.289)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(467.88,142.867)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(467.88,121.444)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(467.88,100.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(467.88,78.5998)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(467.88,57.1775)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
    "edge_id==@target_node.idx "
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
    "edge_id==@target_node.idx "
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



Here we can see the probability of a transition to the derived state on branch ancestral to tips "r2" and "r3" is higher under the "ER" model than the "ARD" model. But in both it is only around 50% probability. This suggests that we can not state with high confidence that a single transition occurred in their ancestor. Instead, transitions could have occurred independently on the long branches leading to each tip, or in a different ancestor. We could compute and plot the probabilities of this transition on each of those branches if we cared to examine it more explicitly.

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

