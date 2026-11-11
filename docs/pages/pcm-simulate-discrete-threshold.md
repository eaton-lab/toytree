<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate threshold characters

Some discrete traits describe degrees of an underlying continuous tendency: absent versus present, or low, intermediate, and high expression. A **threshold model** represents that tendency as a continuous *liability*, with category boundaries placed along its axis. It is useful when an ordered character could arise from continuous evolutionary change, and when we want simulated data with which to study category frequencies or ancestral reconstruction. The evolutionary use of this model builds on [Felsenstein (2005, 2012)](#references).

`simulate_discrete_threshold_trait` evolves a continuous liability on the tree and returns both its value and its category at each node. Brownian motion is the default; `model="OU"` adds attraction toward one optimum or different optima in supplied environments. We will first explain the liability model, then visualize a three-category simulation, reduce it to a binary trait, and then add OU attraction and supplied environments. The [threshold inference page](pcm-fit-discrete-threshold.md) uses categories like these to estimate model parameters and ancestral states.

## A quick example

The required model argument is `thresholds`. A single cut at zero divides the liability into two states: values below zero and values at or above zero.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```


```python
# This example tree has a crown age of 1.5 million years.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=28,
    crown_age=1.5,
    seed=921,
)
```


```python
# One cut defines two categories; default liability diffusion is 1.
quick = tree.pcm.simulate_discrete_threshold_trait(thresholds=[0], seed=123)
quick.head()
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
      <th>X</th>
      <th>X_liability</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>-0.136595</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>-0.149892</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0</td>
      <td>-0.068415</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1</td>
      <td>0.932467</td>
    </tr>
    <tr>
      <th>4</th>
      <td>1</td>
      <td>0.797579</td>
    </tr>
  </tbody>
</table>
</div>



The `X` column holds the category and `X_liability` holds the continuous value that generated it. Rows use numeric node indices, with tips first. By default, internal-node values are also returned; these are known simulation truth.

The returned table also carries **metadata for each feature**. The categorical column records every state in increasing liability order, including states that happened not to appear. The liability column stays continuous. With `inplace=True`, the same declarations are stored on the tree; this lets later analysis and drawing methods preserve the meaning of the categories.

## How a liability becomes a character

On a branch of duration $t$, the child liability $L_c$ is the parent liability plus a Brownian increment:

$$L_c = L_p + \epsilon, \qquad \epsilon \sim N(0,\sigma^2 t).$$

At a branching event, both descendants begin at their parent's liability and subsequently receive independent increments. Shared evolutionary history therefore produces correlated liability values among relatives, just as in [continuous BM simulation](pcm-simulate-continuous.md).

The observed state is determined by the interval containing that liability. With cuts at 0 and 0.9, the categories are:

| Liability interval | Category |
| --- | --- |
| $L < 0$ | low |
| $0 \leq L < 0.9$ | middle |
| $L \geq 0.9$ | high |

The category order is part of the model. It should represent an ordered progression that makes sense for the character being studied. The liability itself need not be a directly measurable quantity; its scale can represent an underlying propensity.

A lineage close to a cut has a greater chance of changing category over a short branch than a lineage far inside the same interval. Knowing only its category does not tell us that distance. Thus the categories alone do not follow the memoryless finite-state process used by an [ER, SYM, or ARD CTMC](pcm-simulate-discrete.md). This distinction matters when choosing a simulation model for an evolutionary hypothesis.

## Parameters and returned data

| Argument | Meaning and useful choices |
| --- | --- |
| `thresholds` | Strictly increasing finite cutpoints in liability units. Two cuts define three ordered states; use one cut for a binary character. Equality at a cut enters the higher category. |
| `root_state` | The fixed **root liability**, default 0. This is a continuous starting value, not a category label. Its position relative to the cuts affects the distribution of descendant categories. |
| `sigma2` | Brownian diffusion variance per unit of branch time, default 1. A duration of 2 Myr adds variance `2 * sigma2`. This is a variance rate, not a standard deviation. Zero gives a deterministic liability. |
| `state_labels` | Unique labels in their intended order. The default is integers `0, 1, ...`; the order is retained even if a category is absent from a realization. |
| `name` | Category column name, default `"X"`. The liability column is named `"X_liability"`, or the corresponding name with `_liability` appended. |
| `tips_only` | Default `False` retains all nodes. `True` restricts the returned rows to tips. |
| `inplace` | Default `False` returns data without storing features. `True` also stores both columns on the tree; storing tips only leaves internal values missing. |
| `seed` | An integer repeats the same realization. Reusing a NumPy Generator produces successive realizations; independent child seeds are useful for replicate studies. |

Branch lengths must be finite and nonnegative. A zero-length branch copies its parent's liability and category exactly. Trees need not be ultrametric and can have polytomies. On a non-ultrametric tree, tips have experienced different total durations of liability evolution. This method currently uses BM liabilities and generates node values; it does not return complete paths or threshold-crossing times.

## Three ordered categories on a tree

Imagine that species are scored as having low, middle, or high expression of a character. We choose a root liability of 0.35, which lies within the middle category. The upper cut is at 0.9, and `sigma2=1` lets variation accumulate at one liability unit squared per million years. These are illustrative settings, not estimates from a biological dataset.


```python
state_labels = ["low", "middle", "high"]
state_colors = {"low": "darkcyan", "middle": "goldenrod", "high": "salmon"}

# Generate data (liability and observed category) at every node.
truth = tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9],
    root_state=0.35,
    sigma2=1.0,
    state_labels=state_labels,
    name="expression",
    inplace=True,
    seed=922,
)

# peek at the data
truth.head()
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
      <th>expression</th>
      <th>expression_liability</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>middle</td>
      <td>0.756197</td>
    </tr>
    <tr>
      <th>1</th>
      <td>high</td>
      <td>1.305873</td>
    </tr>
    <tr>
      <th>2</th>
      <td>middle</td>
      <td>0.308095</td>
    </tr>
    <tr>
      <th>3</th>
      <td>low</td>
      <td>-0.705664</td>
    </tr>
    <tr>
      <th>4</th>
      <td>low</td>
      <td>-0.314275</td>
    </tr>
  </tbody>
</table>
</div>



The `expression` feature now remembers its complete state order. This is different from storing the simulation settings: knowing that `low < middle < high` does not tell an inference method the true cut locations. The root and cuts must still be estimated unless you explicitly fix them.


```python
# Inspect the declaration stored alongside the categorical node values.
# No categorical state labels are attached to expression_liability.
tree.feature_metadata["expression"]
```




    {'state_labels': ('low', 'middle', 'high'), 'type': 'categorical'}



Now let's visualize the data in an annotated tree drawing:


```python
# Node colors show categories; tip tiles show the underlying liability.
# The tiles start beyond the tip labels so both remain easy to read.
canvas, axes, mark = tree.draw(
    width=700, height=600,
    layout="r",
    scale_bar=True,
    label="Ordered expression categories and their liabilities",
)

# add categorical data to tree nodes
nodes = tree.annotate.add_node_markers(
    axes,
    size=9,
    color=[state_colors[value] for value in truth.expression],
    mask=False,
)

# add legend for discrete node states
tree.annotate.add_legend(
    axes,
    entries=state_colors,
    marker="o",
    side="height",
    gap=28,
    marker_style={"stroke": "#262626"},
    label="Expression",
)

# add liability data to tips
liability_tiles = tree.annotate.add_tip_tiles(
    axes,
    color=(
        "expression_liability",
        toyplot.color.brewer.map("BlueRed", domain_min=-3, domain_max=3),
    ),
    offset=45,
    depth=24,
    style={"stroke": "white", "stroke-width": 1},
)

# add legend for liability scores
tree.annotate.add_color_scale_from_annotation_marker(
    axes,
    liability_tiles,
    side="span",
    ticks=[-3, -1.5, 0, 1.5],
    label="Liability",
);
```


<div class="toyplot" id="t7d5d9488d2a549af9e4e3e7c43658d96" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="600.0px" viewBox="0 0 700.0 600.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t97c0e656fc374c98b8e099d3d4cf2aa3"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="te25a004d5119496e9feadc36623e7eee-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t097a471b82d241beb407fec9ae37fd67"><clipPath id="t30de909c03c9470fb5ae857548186b8d"><rect x="50.0" y="64.24837682385771" width="600.0" height="500.0"></rect></clipPath><g clip-path="url(#t30de909c03c9470fb5ae857548186b8d)"></g><g class="toyplot-coordinates-Axis" id="tb290d9cf9f52499594f538aad562630a" transform="translate(50.0,564.2483768238577)"><line x1="5.982253503615506" y1="0" x2="456.0769511255185" y2="0" style=""></line><g><line x1="5.982253503615506" y1="0" x2="5.982253503615506" y2="-5.0" style=""></line><line x1="80.99803644059934" y1="0" x2="80.99803644059934" y2="-5.0" style=""></line><line x1="156.01381937758316" y1="0" x2="156.01381937758316" y2="-5.0" style=""></line><line x1="231.02960231456703" y1="0" x2="231.02960231456703" y2="-5.0" style=""></line><line x1="306.04538525155084" y1="0" x2="306.04538525155084" y2="-5.0" style=""></line><line x1="381.0611681885346" y1="0" x2="381.0611681885346" y2="-5.0" style=""></line><line x1="456.0769511255185" y1="0" x2="456.0769511255185" y2="-5.0" style=""></line></g><g><g transform="translate(5.982253503615506,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(80.99803644059934,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.25</text></g><g transform="translate(156.01381937758316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(231.02960231456703,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><g transform="translate(306.04538525155084,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(381.0611681885346,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(456.0769511255185,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t84c2e4b219594bdc9d32343a445079d2"><clipPath id="t62f8f9cc8a2648899cbf63b9e0ae611d"><rect x="35.0" y="35.0" width="630.0" height="530.0"></rect></clipPath><g clip-path="url(#t62f8f9cc8a2648899cbf63b9e0ae611d)"><g class="toytree-Annotation-TipTiles" id="t1fc6bc5d9d6c432abe28c509c788d380" style="stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"><path id="TipTile-0" d="M 551.07695 535.09454 L 575.07695 535.09454 L 575.07695 549.00222 L 551.07695 549.00222 Z" style="fill:rgb(98.3%,80.4%,71.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-1" d="M 551.07695 521.18685 L 575.07695 521.18685 L 575.07695 535.09454 L 551.07695 535.09454 Z" style="fill:rgb(93.6%,59.9%,47.3%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-2" d="M 551.07695 507.27917 L 575.07695 507.27917 L 575.07695 521.18685 L 551.07695 521.18685 Z" style="fill:rgb(98.1%,91.2%,87.2%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-3" d="M 551.07695 493.37149 L 575.07695 493.37149 L 575.07695 507.27917 L 551.07695 507.27917 Z" style="fill:rgb(77.6%,87.6%,92.9%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-4" d="M 551.07695 479.46381 L 575.07695 479.46381 L 575.07695 493.37149 L 551.07695 493.37149 Z" style="fill:rgb(89.1%,93.2%,95.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-5" d="M 551.07695 465.55613 L 575.07695 465.55613 L 575.07695 479.46381 L 551.07695 479.46381 Z" style="fill:rgb(97.4%,94.4%,92.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-6" d="M 551.07695 451.64844 L 575.07695 451.64844 L 575.07695 465.55613 L 551.07695 465.55613 Z" style="fill:rgb(37.5%,64.8%,80.3%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-7" d="M 551.07695 437.74076 L 575.07695 437.74076 L 575.07695 451.64844 L 551.07695 451.64844 Z" style="fill:rgb(97.7%,76.8%,66.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-8" d="M 551.07695 423.83308 L 575.07695 423.83308 L 575.07695 437.74076 L 551.07695 437.74076 Z" style="fill:rgb(97.5%,94.0%,92.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-9" d="M 551.07695 409.9254 L 575.07695 409.9254 L 575.07695 423.83308 L 551.07695 423.83308 Z" style="fill:rgb(98.1%,91.0%,86.8%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-10" d="M 551.07695 396.01772 L 575.07695 396.01772 L 575.07695 409.9254 L 551.07695 409.9254 Z" style="fill:rgb(97.7%,92.8%,90.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-11" d="M 551.07695 382.11004 L 575.07695 382.11004 L 575.07695 396.01772 L 551.07695 396.01772 Z" style="fill:rgb(97.7%,76.7%,66.3%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-12" d="M 551.07695 368.20235 L 575.07695 368.20235 L 575.07695 382.11004 L 551.07695 382.11004 Z" style="fill:rgb(98.4%,89.8%,84.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-13" d="M 551.07695 354.29467 L 575.07695 354.29467 L 575.07695 368.20235 L 551.07695 368.20235 Z" style="fill:rgb(46.4%,70.4%,83.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-14" d="M 551.07695 340.38699 L 575.07695 340.38699 L 575.07695 354.29467 L 551.07695 354.29467 Z" style="fill:rgb(65.7%,81.6%,89.5%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-15" d="M 551.07695 326.47931 L 575.07695 326.47931 L 575.07695 340.38699 L 551.07695 340.38699 Z" style="fill:rgb(32.6%,61.6%,78.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-16" d="M 551.07695 312.57163 L 575.07695 312.57163 L 575.07695 326.47931 L 551.07695 326.47931 Z" style="fill:rgb(60.6%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-17" d="M 551.07695 298.66394 L 575.07695 298.66394 L 575.07695 312.57163 L 551.07695 312.57163 Z" style="fill:rgb(7.9%,30.3%,53.9%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-18" d="M 551.07695 284.75626 L 575.07695 284.75626 L 575.07695 298.66394 L 551.07695 298.66394 Z" style="fill:rgb(12.5%,39.2%,66.3%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-19" d="M 551.07695 270.84858 L 575.07695 270.84858 L 575.07695 284.75626 L 551.07695 284.75626 Z" style="fill:rgb(21.7%,51.6%,73.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-20" d="M 551.07695 256.9409 L 575.07695 256.9409 L 575.07695 270.84858 L 551.07695 270.84858 Z" style="fill:rgb(97.0%,96.0%,95.5%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-21" d="M 551.07695 243.03322 L 575.07695 243.03322 L 575.07695 256.9409 L 551.07695 256.9409 Z" style="fill:rgb(98.7%,88.4%,82.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-22" d="M 551.07695 229.12554 L 575.07695 229.12554 L 575.07695 243.03322 L 551.07695 243.03322 Z" style="fill:rgb(69.0%,83.2%,90.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-23" d="M 551.07695 215.21785 L 575.07695 215.21785 L 575.07695 229.12554 L 551.07695 229.12554 Z" style="fill:rgb(98.8%,87.6%,81.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-24" d="M 551.07695 201.31017 L 575.07695 201.31017 L 575.07695 215.21785 L 551.07695 215.21785 Z" style="fill:rgb(89.9%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-25" d="M 551.07695 187.40249 L 575.07695 187.40249 L 575.07695 201.31017 L 551.07695 201.31017 Z" style="fill:rgb(94.2%,61.3%,48.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-26" d="M 551.07695 173.49481 L 575.07695 173.49481 L 575.07695 187.40249 L 551.07695 187.40249 Z" style="fill:rgb(97.5%,75.8%,65.2%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-27" d="M 551.07695 159.58713 L 575.07695 159.58713 L 575.07695 173.49481 L 551.07695 173.49481 Z" style="fill:rgb(95.9%,96.4%,96.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path></g><g class="toytree-mark-Toytree" id="t444b6e8581e24a72a2b59008bf93f2de"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 433.7 535.1 L 433.7 542.0 L 506.1 542.0" id="28,0" style=""></path><path d="M 433.7 535.1 L 433.7 528.1 L 506.1 528.1" id="28,1" style=""></path><path d="M 236.7 494.2 L 236.7 514.2 L 506.1 514.2" id="32,2" style=""></path><path d="M 337.1 489.9 L 337.1 500.3 L 506.1 500.3" id="30,3" style=""></path><path d="M 394.0 479.5 L 394.0 486.4 L 506.1 486.4" id="29,4" style=""></path><path d="M 394.0 479.5 L 394.0 472.5 L 506.1 472.5" id="29,5" style=""></path><path d="M 260.3 474.2 L 260.3 458.6 L 506.1 458.6" id="31,6" style=""></path><path d="M 295.8 437.7 L 295.8 444.7 L 506.1 444.7" id="33,7" style=""></path><path d="M 295.8 437.7 L 295.8 430.8 L 506.1 430.8" id="33,8" style=""></path><path d="M 496.3 409.9 L 496.3 416.9 L 506.1 416.9" id="35,9" style=""></path><path d="M 496.3 409.9 L 496.3 403.0 L 506.1 403.0" id="35,10" style=""></path><path d="M 435.8 382.1 L 435.8 389.1 L 506.1 389.1" id="36,11" style=""></path><path d="M 435.8 382.1 L 435.8 375.2 L 506.1 375.2" id="36,12" style=""></path><path d="M 499.4 354.3 L 499.4 361.2 L 506.1 361.2" id="39,13" style=""></path><path d="M 499.4 354.3 L 499.4 347.3 L 506.1 347.3" id="39,14" style=""></path><path d="M 428.1 326.5 L 428.1 333.4 L 506.1 333.4" id="40,15" style=""></path><path d="M 428.1 326.5 L 428.1 319.5 L 506.1 319.5" id="40,16" style=""></path><path d="M 481.3 298.7 L 481.3 305.6 L 506.1 305.6" id="41,17" style=""></path><path d="M 481.3 298.7 L 481.3 291.7 L 506.1 291.7" id="41,18" style=""></path><path d="M 457.2 288.2 L 457.2 277.8 L 506.1 277.8" id="42,19" style=""></path><path d="M 407.9 256.9 L 407.9 263.9 L 506.1 263.9" id="44,20" style=""></path><path d="M 407.9 256.9 L 407.9 250.0 L 506.1 250.0" id="44,21" style=""></path><path d="M 283.1 212.6 L 283.1 236.1 L 506.1 236.1" id="50,22" style=""></path><path d="M 360.4 215.2 L 360.4 222.2 L 506.1 222.2" id="46,23" style=""></path><path d="M 360.4 215.2 L 360.4 208.3 L 506.1 208.3" id="46,24" style=""></path><path d="M 357.1 204.8 L 357.1 194.4 L 506.1 194.4" id="47,25" style=""></path><path d="M 340.2 173.5 L 340.2 180.4 L 506.1 180.4" id="48,26" style=""></path><path d="M 340.2 173.5 L 340.2 166.5 L 506.1 166.5" id="48,27" style=""></path><path d="M 56.0 450.5 L 56.0 535.1 L 433.7 535.1" id="54,28" style=""></path><path d="M 337.1 489.9 L 337.1 479.5 L 394.0 479.5" id="30,29" style=""></path><path d="M 260.3 474.2 L 260.3 489.9 L 337.1 489.9" id="31,30" style=""></path><path d="M 236.7 494.2 L 236.7 474.2 L 260.3 474.2" id="32,31" style=""></path><path d="M 194.3 466.0 L 194.3 494.2 L 236.7 494.2" id="34,32" style=""></path><path d="M 194.3 466.0 L 194.3 437.7 L 295.8 437.7" id="34,33" style=""></path><path d="M 191.5 431.0 L 191.5 466.0 L 194.3 466.0" id="38,34" style=""></path><path d="M 275.1 396.0 L 275.1 409.9 L 496.3 409.9" id="37,35" style=""></path><path d="M 275.1 396.0 L 275.1 382.1 L 435.8 382.1" id="37,36" style=""></path><path d="M 191.5 431.0 L 191.5 396.0 L 275.1 396.0" id="38,37" style=""></path><path d="M 132.3 365.9 L 132.3 431.0 L 191.5 431.0" id="53,38" style=""></path><path d="M 141.3 300.8 L 141.3 354.3 L 499.4 354.3" id="52,39" style=""></path><path d="M 417.4 307.4 L 417.4 326.5 L 428.1 326.5" id="43,40" style=""></path><path d="M 457.2 288.2 L 457.2 298.7 L 481.3 298.7" id="42,41" style=""></path><path d="M 417.4 307.4 L 417.4 288.2 L 457.2 288.2" id="43,42" style=""></path><path d="M 263.6 282.1 L 263.6 307.4 L 417.4 307.4" id="45,43" style=""></path><path d="M 263.6 282.1 L 263.6 256.9 L 407.9 256.9" id="45,44" style=""></path><path d="M 203.8 247.4 L 203.8 282.1 L 263.6 282.1" id="51,45" style=""></path><path d="M 357.1 204.8 L 357.1 215.2 L 360.4 215.2" id="47,46" style=""></path><path d="M 298.3 189.1 L 298.3 204.8 L 357.1 204.8" id="49,47" style=""></path><path d="M 298.3 189.1 L 298.3 173.5 L 340.2 173.5" id="49,48" style=""></path><path d="M 283.1 212.6 L 283.1 189.1 L 298.3 189.1" id="50,49" style=""></path><path d="M 203.8 247.4 L 203.8 212.6 L 283.1 212.6" id="51,50" style=""></path><path d="M 141.3 300.8 L 141.3 247.4 L 203.8 247.4" id="52,51" style=""></path><path d="M 132.3 365.9 L 132.3 300.8 L 141.3 300.8" id="53,52" style=""></path><path d="M 56.0 450.5 L 56.0 365.9 L 132.3 365.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(506.077,542.048)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(506.077,528.141)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(506.077,514.233)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(506.077,500.325)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(506.077,486.418)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(506.077,472.51)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(506.077,458.602)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(506.077,444.695)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(506.077,430.787)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(506.077,416.879)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(506.077,402.972)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(506.077,389.064)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(506.077,375.156)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(506.077,361.249)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(506.077,347.341)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(506.077,333.433)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(506.077,319.525)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(506.077,305.618)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(506.077,291.71)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(506.077,277.802)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(506.077,263.895)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(506.077,249.987)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(506.077,236.079)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(506.077,222.172)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(506.077,208.264)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(506.077,194.356)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(506.077,180.449)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(506.077,166.541)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="t5c87ccd3cdca43ceab692316bb17dc1d" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,542.048)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(506.077,528.141)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,514.233)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,500.325)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,486.418)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,472.51)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,458.602)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,444.695)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,430.787)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,416.879)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,402.972)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,389.064)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,375.156)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,361.249)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,347.341)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,333.433)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,319.525)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,305.618)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,291.71)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,277.802)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,263.895)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,249.987)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,236.079)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,222.172)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,208.264)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(506.077,194.356)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(506.077,180.449)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(506.077,166.541)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(433.688,535.095)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(393.954,479.464)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(337.081,489.895)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(260.344,474.248)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(236.655,494.241)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(295.801,437.741)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(194.275,465.991)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(496.294,409.925)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(435.753,382.11)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(275.123,396.018)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(191.535,431.004)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(499.425,354.295)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(428.093,326.479)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(481.328,298.664)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(457.181,288.233)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(417.433,307.356)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(407.928,256.941)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(263.607,282.149)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(360.381,215.218)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(357.074,204.787)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(340.184,173.495)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(298.343,189.141)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(283.106,212.61)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(203.826,247.379)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(141.325,300.837)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(132.34,365.921)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(55.9823,450.508)"><circle r="4.5"></circle></g></g><g id="tc0acc9864f444216a33812154a910527" class="toytree-Annotation-Legend" transform="translate(254.609602314567,72.14096682264108)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.419999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="te25a004d5119496e9feadc36623e7eee" class="toytree-Annotation-ColorScale" transform="translate(607.7509511255186,166.54096682264108)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#te25a004d5119496e9feadc36623e7eee-gradient-0)" x="0" y="0.0" width="12.0" height="375.5074100012166"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="375.5074100012166" x2="17.0" y2="375.5074100012166"></line><g transform="translate(17.0,375.5074100012166)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="281.63055750091246" x2="17.0" y2="281.63055750091246"></line><g transform="translate(17.0,281.63055750091246)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.5</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="187.75370500060833" x2="17.0" y2="187.75370500060833"></line><g transform="translate(17.0,187.75370500060833)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="93.87685250030418" x2="17.0" y2="93.87685250030418"></line><g transform="translate(17.0,93.87685250030418)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(6.0,-22.4)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-166.509" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Ordered expression categories and their liabilities</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t97c0e656fc374c98b8e099d3d4cf2aa3";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot.coordinates.Axis"] = (
        function(canvas)
        {
            function sign(x)
            {
                return x < 0 ? -1 : x > 0 ? 1 : 0;
            }

            function mix(a, b, amount)
            {
                return ((1.0 - amount) * a) + (amount * b);
            }

            function log(x, base)
            {
                return Math.log(Math.abs(x)) / Math.log(base);
            }

            function in_range(a, x, b)
            {
                var left = Math.min(a, b);
                var right = Math.max(a, b);
                return left <= x && x <= right;
            }

            function inside(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.min, range, segment.range.max))
                        return true;
                }
                return false;
            }

            function to_domain(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.bounds.min, range, segment.range.bounds.max))
                    {
                        if(segment.scale == "linear")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            return mix(segment.domain.min, segment.domain.max, amount)
                        }
                        else if(segment.scale[0] == "log")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            var base = segment.scale[1];
                            return sign(segment.domain.min) * Math.pow(base, mix(log(segment.domain.min, base), log(segment.domain.max, base), amount));
                        }
                    }
                }
            }

            var axes = {};

            function display_coordinates(e)
            {
                var current = canvas.createSVGPoint();
                current.x = e.clientX;
                current.y = e.clientY;

                for(var axis_id in axes)
                {
                    var axis = document.querySelector("#" + axis_id);
                    var coordinates = axis.querySelector(".toyplot-coordinates-Axis-coordinates");
                    if(coordinates)
                    {
                        var projection = axes[axis_id];
                        var local = current.matrixTransform(axis.getScreenCTM().inverse());
                        if(inside(local.x, projection))
                        {
                            var domain = to_domain(local.x, projection);
                            coordinates.style.visibility = "visible";
                            coordinates.setAttribute("transform", "translate(" + local.x + ")");
                            var text = coordinates.querySelector("text");
                            text.textContent = domain.toFixed(2);
                        }
                        else
                        {
                            coordinates.style.visibility= "hidden";
                        }
                    }
                }
            }

            canvas.addEventListener("click", display_coordinates);

            var module = {};
            module.show_coordinates = function(axis_id, projection)
            {
                axes[axis_id] = projection;
            }

            return module;
        })(modules["toyplot/canvas"]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb290d9cf9f52499594f538aad562630a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.47964256067080724, "min": -1.5199366495602693}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Closely related tips often share a category because their liabilities share part of their evolutionary history. Within a category, however, the liabilities can differ substantially. The tiles preserve this continuous information, while the node colors show what would remain if only the ordered categories were recorded.

## See what the category boundaries discard

Plot each tip's liability against its recorded category. The cuts at 0 and 0.9 split a continuous axis into three intervals. Values within an interval can be quite different while producing the same observation. This figure holds the evolutionary realization fixed and examines only its measurement rule.


```python
# Draw the category rule using known simulated tip liabilities.
tip_truth = truth.iloc[:tree.ntips]
category_index = tip_truth.expression.map({"low": 0, "middle": 1, "high": 2})
canvas = toyplot.Canvas(width=650, height=320)
axes = canvas.cartesian(
    bounds=(70, 590, 40, 250), xlabel="Simulated liability", ylabel="Observed category",
    ymin=-0.5, ymax=2.5,
)
axes.y.ticks.locator = toyplot.locator.Explicit([0, 1, 2], ["low", "middle", "high"])
axes.vlines([0, 0.9], color="#888888", style={"stroke-dasharray": "4,4"})
axes.scatterplot(
    tip_truth.expression_liability, category_index,
    color=[state_colors[value] for value in tip_truth.expression], size=7,
);
```


<div class="toyplot" id="td9db9b4bbd2243beb6ee17e508c0b2c0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="320.0px" viewBox="0 0 650.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfe9543fadea44ea5ae1130b56cbeab41"><g class="toyplot-coordinates-Cartesian" id="tb12dcc6dbcea446f92ea75f9e055ca51"><clipPath id="t7fe7892cf926484381a4ca966ae64e2a"><rect x="60.0" y="30.0" width="540.0" height="230.0"></rect></clipPath><g clip-path="url(#t7fe7892cf926484381a4ca966ae64e2a)"><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t818cb68a79104ea6a6dcc863d45597cf"><g class="toyplot-Series"><line class="toyplot-Datum" x1="430.05501724529046" x2="430.05501724529046" y1="40.0" y2="250.0" style="opacity:1.0;stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0"></line><line class="toyplot-Datum" x1="538.0715224188776" x2="538.0715224188776" y1="40.0" y2="250.0" style="opacity:1.0;stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Point" id="t15660cfab75b42bb83563e2eb2bcdd09"><g class="toyplot-Series"><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(520.8124823729129, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(586.7836919900707, 75.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(467.0321161286382, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(345.36234091872166, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(392.3362339258365, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(445.88088523273615, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(240.21493750155648, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(533.0948054512504, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(448.7311768362458, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(468.552913114148, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(456.4173002451983, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(533.26975963853, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.6099573649367, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(260.82383801501186, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(310.7051441967395, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(228.61629477711088, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(295.64002014801423, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.9322162291574, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(139.17155080289584, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(189.47041013060607, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(435.39771384186565, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(485.5343136068844, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(320.30645050809983, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(490.7350035276235, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(396.51723976760286, 215.0)"><circle r="3.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(583.0750393809566, 75.0)"><circle r="3.5"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(536.2654949902989, 145.0)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(425.6407082943555, 215.0)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tffdb3ea34d714863bf5147295a2f43e3" transform="translate(70.0,250.0)translate(0,10.0)"><line x1="38.93221622915741" y1="0" x2="516.7836919900708" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(120.0183390817635,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(240.036678163527,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(360.05501724529046,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(480.073356327054,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(260.0,22)"><text x="-51.018" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Simulated liability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t45af9e89c227480cb49918c7f9f350d3" transform="translate(70.0,250.0)rotate(-90.0)translate(0,-10.0)"><line x1="35.0" y1="0" x2="175.0" y2="0" style=""></line><g><g transform="translate(35.0,-6)"><text x="-7.5" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(105.0,-6)"><text x="-14.725" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(175.0,-6)"><text x="-9.450000000000001" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g></g><g transform="translate(105.0,-22)"><text x="-54.354000000000006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed category</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/tables"] = (function()
    {
        var tables = [];

        var module = {};

        module.set = function(owner, key, names, columns)
        {
            tables.push({owner: owner, key: key, names: names, columns: columns});
        }

        module.get = function(owner, key)
        {
            for(var i = 0; i != tables.length; ++i)
            {
                var table = tables[i];
                if(table.owner != owner)
                    continue;
                if(table.key != key)
                    continue;
                return {names: table.names, columns: table.columns};
            }
        }

        module.get_csv = function(owner, key)
        {
            var table = module.get(owner, key);
            if(table != undefined)
            {
                var csv = "";
                csv += table.names.join(",") + "\n";
                for(var i = 0; i != table.columns[0].length; ++i)
                {
                  for(var j = 0; j != table.columns.length; ++j)
                  {
                    if(j)
                      csv += ",";
                    csv += table.columns[j][i];
                  }
                  csv += "\n";
                }
                return csv;
            }
        }

        return module;
    })();
modules["toyplot/root/id"] = "td9db9b4bbd2243beb6ee17e508c0b2c0";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tfe9543fadea44ea5ae1130b56cbeab41";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot/menus/context"] = (function(root, canvas)
    {
        var wrapper = document.createElement("div");
        wrapper.innerHTML = "<ul class='toyplot-context-menu' style='background:#eee; border:1px solid #b8b8b8; border-radius:5px; box-shadow: 0px 0px 8px rgba(0%,0%,0%,0.25); margin:0; padding:3px 0; position:fixed; visibility:hidden;'></ul>"
        var menu = wrapper.firstChild;

        root.appendChild(menu);

        var items = [];

        var ignore_mouseup = null;
        function open_menu(e)
        {
            var show_menu = false;
            for(var index=0; index != items.length; ++index)
            {
                var item = items[index];
                if(item.show(e))
                {
                    item.item.style.display = "block";
                    show_menu = true;
                }
                else
                {
                    item.item.style.display = "none";
                }
            }

            if(show_menu)
            {
                ignore_mouseup = true;
                menu.style.left = (e.clientX + 1) + "px";
                menu.style.top = (e.clientY - 5) + "px";
                menu.style.visibility = "visible";
                e.stopPropagation();
                e.preventDefault();
            }
        }

        function close_menu()
        {
            menu.style.visibility = "hidden";
        }

        function contextmenu(e)
        {
            open_menu(e);
        }

        function mousemove(e)
        {
            ignore_mouseup = false;
        }

        function mouseup(e)
        {
            if(ignore_mouseup)
            {
                ignore_mouseup = false;
                return;
            }
            close_menu();
        }

        function keydown(e)
        {
            if(e.key == "Escape" || e.key == "Esc" || e.keyCode == 27)
            {
                close_menu();
            }
        }

        canvas.addEventListener("contextmenu", contextmenu);
        canvas.addEventListener("mousemove", mousemove);
        document.addEventListener("mouseup", mouseup);
        document.addEventListener("keydown", keydown);

        var module = {};
        module.add_item = function(label, show, activate)
        {
            var wrapper = document.createElement("div");
            wrapper.innerHTML = "<li class='toyplot-context-menu-item' style='background:#eee; color:#333; padding:2px 20px; list-style:none; margin:0; text-align:left;'>" + label + "</li>"
            var item = wrapper.firstChild;

            items.push({item: item, show: show});

            function mouseover()
            {
                this.style.background = "steelblue";
                this.style.color = "white";
            }

            function mouseout()
            {
                this.style.background = "#eee";
                this.style.color = "#333";
            }

            function choose_item(e)
            {
                close_menu();
                activate();

                e.stopPropagation();
                e.preventDefault();
            }

            item.addEventListener("mouseover", mouseover);
            item.addEventListener("mouseout", mouseout);
            item.addEventListener("mouseup", choose_item);
            item.addEventListener("contextmenu", choose_item);

            menu.appendChild(item);
        };
        return module;
    })(modules["toyplot/root"],modules["toyplot/canvas"]);
modules["toyplot/io"] = (function()
    {
        var module = {};
        module.save_file = function(mime_type, charset, data, filename)
        {
            var uri = "data:" + mime_type + ";charset=" + charset + "," + data;
            uri = encodeURI(uri);

            var link = document.createElement("a");
            if(typeof link.download != "undefined")
            {
              link.href = uri;
              link.style = "visibility:hidden";
              link.download = filename;

              document.body.appendChild(link);
              link.click();
              document.body.removeChild(link);
            }
            else
            {
              window.open(uri);
            }
        };
        return module;
    })();
modules["toyplot.coordinates.Axis"] = (
        function(canvas)
        {
            function sign(x)
            {
                return x < 0 ? -1 : x > 0 ? 1 : 0;
            }

            function mix(a, b, amount)
            {
                return ((1.0 - amount) * a) + (amount * b);
            }

            function log(x, base)
            {
                return Math.log(Math.abs(x)) / Math.log(base);
            }

            function in_range(a, x, b)
            {
                var left = Math.min(a, b);
                var right = Math.max(a, b);
                return left <= x && x <= right;
            }

            function inside(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.min, range, segment.range.max))
                        return true;
                }
                return false;
            }

            function to_domain(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.bounds.min, range, segment.range.bounds.max))
                    {
                        if(segment.scale == "linear")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            return mix(segment.domain.min, segment.domain.max, amount)
                        }
                        else if(segment.scale[0] == "log")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            var base = segment.scale[1];
                            return sign(segment.domain.min) * Math.pow(base, mix(log(segment.domain.min, base), log(segment.domain.max, base), amount));
                        }
                    }
                }
            }

            var axes = {};

            function display_coordinates(e)
            {
                var current = canvas.createSVGPoint();
                current.x = e.clientX;
                current.y = e.clientY;

                for(var axis_id in axes)
                {
                    var axis = document.querySelector("#" + axis_id);
                    var coordinates = axis.querySelector(".toyplot-coordinates-Axis-coordinates");
                    if(coordinates)
                    {
                        var projection = axes[axis_id];
                        var local = current.matrixTransform(axis.getScreenCTM().inverse());
                        if(inside(local.x, projection))
                        {
                            var domain = to_domain(local.x, projection);
                            coordinates.style.visibility = "visible";
                            coordinates.setAttribute("transform", "translate(" + local.x + ")");
                            var text = coordinates.querySelector("text");
                            text.textContent = domain.toFixed(2);
                        }
                        else
                        {
                            coordinates.style.visibility= "hidden";
                        }
                    }
                }
            }

            canvas.addEventListener("click", display_coordinates);

            var module = {};
            module.show_coordinates = function(axis_id, projection)
            {
                axes[axis_id] = projection;
            }

            return module;
        })(modules["toyplot/canvas"]);
(function(tables, context_menu, io, owner_id, key, label, names, columns, filename)
        {
            tables.set(owner_id, key, names, columns);

            var owner = document.querySelector("#" + owner_id);
            function show_item(e)
            {
                return owner.contains(e.target);
            }

            function choose_item()
            {
                io.save_file("text/csv", "utf-8", tables.get_csv(owner_id, key), filename + ".csv");
            }

            context_menu.add_item("Save " + label + " as CSV", show_item, choose_item);
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t15660cfab75b42bb83563e2eb2bcdd09","data","point",["x", "y0"],[[0.756196643129623, 1.3058727186518349, 0.30809540580424777, -0.7056644590696359, -0.31427516501255537, 0.13186208131629068, -1.5817589311447136, 0.8585336957193116, 0.1556108819189046, 0.32076677750581484, 0.2196521231805106, 0.8599914245015797, 0.3878985534696514, -1.4100443359325985, -0.9944303009162863, -1.6783995180182238, -1.1199538181052895, -2.6756144392013748, -2.423658489759868, -2.0045653768861453, 0.04451566850075615, 0.4622568249657092, -0.9144316408380184, 0.5055892853257554, -0.27943877355976204, 1.2749720026655256, 0.8849520711384917, -0.03678028695204427], [1.0, 2.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 2.0, 1.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tffdb3ea34d714863bf5147295a2f43e3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.332671189906616, "min": -3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 520.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t45af9e89c227480cb49918c7f9f350d3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## A binary character from the same liabilities

Suppose the research question concerns whether expression is detectable at all. Keeping only the cut at zero merges the middle and high categories. We can make that change directly from the saved liabilities without generating a new evolutionary history. This isolates the effect of the observation rule: the underlying continuous evolution is held fixed.


```python
# Reclassify the existing liabilities; no new random values are drawn.
binary = pd.Series(
    np.where(truth.expression_liability < 0, "absent", "present"),
    index=truth.index,
    name="detectable",
)
tree.set_node_data("detectable", binary, inplace=True)

# draw the tree
canvas, axes, mark = tree.draw(
    width=700, height=600,
    layout="r",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="The same liability history observed as a binary trait",
)

# add binary character to nodes
binary_nodes = tree.annotate.add_node_markers(
    axes,
    color="detectable",
    size=9,
    mask=False,
)

# add legend
binary_key = tree.annotate.add_legend_from_annotation_marker(
    axes,
    binary_nodes,
    label="Detectable",
)
```


<div class="toyplot" id="te2bb42ccc85846b5a29a938d6aebd3f4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="600.0px" viewBox="0 0 700.0 600.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf6593f8cf2b34f9882c5c1a7094dc3a0"><g class="toyplot-coordinates-Cartesian" id="t4ea739c513874c999ef00ac9e645f417"><clipPath id="tdb85df787a8845339d2aa2b7d7c09260"><rect x="50.0" y="65.03299486349522" width="600.0" height="500.0"></rect></clipPath><g clip-path="url(#tdb85df787a8845339d2aa2b7d7c09260)"></g><g class="toyplot-coordinates-Axis" id="t6ddeeda1d4a84a0faaf7b202da139d54" transform="translate(50.0,565.0329948634952)"><line x1="5.998534508475849" y1="0" x2="567.6678989993152" y2="0" style=""></line><g><line x1="5.998534508475849" y1="0" x2="5.998534508475849" y2="-5.0" style=""></line><line x1="99.61009525694907" y1="0" x2="99.61009525694907" y2="-5.0" style=""></line><line x1="193.2216560054223" y1="0" x2="193.2216560054223" y2="-5.0" style=""></line><line x1="286.8332167538955" y1="0" x2="286.8332167538955" y2="-5.0" style=""></line><line x1="380.4447775023687" y1="0" x2="380.4447775023687" y2="-5.0" style=""></line><line x1="474.0563382508419" y1="0" x2="474.0563382508419" y2="-5.0" style=""></line><line x1="567.6678989993152" y1="0" x2="567.6678989993152" y2="-5.0" style=""></line></g><g><g transform="translate(5.998534508475849,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(99.61009525694907,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.25</text></g><g transform="translate(193.2216560054223,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(286.8332167538955,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><g transform="translate(380.4447775023687,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(474.0563382508419,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(567.6678989993152,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfff2858282414fb5b203e23d057d5d8d"><clipPath id="tdacd455b53614d258adef98225ca6b37"><rect x="35.0" y="35.0" width="630.0" height="530.0"></rect></clipPath><g clip-path="url(#tdacd455b53614d258adef98225ca6b37)"><g class="toytree-mark-Toytree" id="t282bd9cb5d114d23923122bfe8d62b62"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 527.3 535.2 L 527.3 542.8 L 617.7 542.8" id="28,0" style=""></path><path d="M 527.3 535.2 L 527.3 527.6 L 617.7 527.6" id="28,1" style=""></path><path d="M 281.5 490.4 L 281.5 512.3 L 617.7 512.3" id="32,2" style=""></path><path d="M 406.8 485.6 L 406.8 497.1 L 617.7 497.1" id="30,3" style=""></path><path d="M 477.8 474.2 L 477.8 481.8 L 617.7 481.8" id="29,4" style=""></path><path d="M 477.8 474.2 L 477.8 466.6 L 617.7 466.6" id="29,5" style=""></path><path d="M 311.0 468.5 L 311.0 451.3 L 617.7 451.3" id="31,6" style=""></path><path d="M 355.3 428.4 L 355.3 436.1 L 617.7 436.1" id="33,7" style=""></path><path d="M 355.3 428.4 L 355.3 420.8 L 617.7 420.8" id="33,8" style=""></path><path d="M 605.5 397.9 L 605.5 405.6 L 617.7 405.6" id="35,9" style=""></path><path d="M 605.5 397.9 L 605.5 390.3 L 617.7 390.3" id="35,10" style=""></path><path d="M 529.9 367.4 L 529.9 375.1 L 617.7 375.1" id="36,11" style=""></path><path d="M 529.9 367.4 L 529.9 359.8 L 617.7 359.8" id="36,12" style=""></path><path d="M 609.4 336.9 L 609.4 344.6 L 617.7 344.6" id="39,13" style=""></path><path d="M 609.4 336.9 L 609.4 329.3 L 617.7 329.3" id="39,14" style=""></path><path d="M 520.4 306.4 L 520.4 314.1 L 617.7 314.1" id="40,15" style=""></path><path d="M 520.4 306.4 L 520.4 298.8 L 617.7 298.8" id="40,16" style=""></path><path d="M 586.8 275.9 L 586.8 283.5 L 617.7 283.5" id="41,17" style=""></path><path d="M 586.8 275.9 L 586.8 268.3 L 617.7 268.3" id="41,18" style=""></path><path d="M 556.7 264.5 L 556.7 253.0 L 617.7 253.0" id="42,19" style=""></path><path d="M 495.2 230.2 L 495.2 237.8 L 617.7 237.8" id="44,20" style=""></path><path d="M 495.2 230.2 L 495.2 222.5 L 617.7 222.5" id="44,21" style=""></path><path d="M 339.4 181.5 L 339.4 207.3 L 617.7 207.3" id="50,22" style=""></path><path d="M 435.9 184.4 L 435.9 192.0 L 617.7 192.0" id="46,23" style=""></path><path d="M 435.9 184.4 L 435.9 176.8 L 617.7 176.8" id="46,24" style=""></path><path d="M 431.7 173.0 L 431.7 161.5 L 617.7 161.5" id="47,25" style=""></path><path d="M 410.7 138.7 L 410.7 146.3 L 617.7 146.3" id="48,26" style=""></path><path d="M 410.7 138.7 L 410.7 131.0 L 617.7 131.0" id="48,27" style=""></path><path d="M 56.0 442.4 L 56.0 535.2 L 527.3 535.2" id="54,28" style=""></path><path d="M 406.8 485.6 L 406.8 474.2 L 477.8 474.2" id="30,29" style=""></path><path d="M 311.0 468.5 L 311.0 485.6 L 406.8 485.6" id="31,30" style=""></path><path d="M 281.5 490.4 L 281.5 468.5 L 311.0 468.5" id="32,31" style=""></path><path d="M 228.6 459.4 L 228.6 490.4 L 281.5 490.4" id="34,32" style=""></path><path d="M 228.6 459.4 L 228.6 428.4 L 355.3 428.4" id="34,33" style=""></path><path d="M 225.2 421.1 L 225.2 459.4 L 228.6 459.4" id="38,34" style=""></path><path d="M 329.5 382.7 L 329.5 397.9 L 605.5 397.9" id="37,35" style=""></path><path d="M 329.5 382.7 L 329.5 367.4 L 529.9 367.4" id="37,36" style=""></path><path d="M 225.2 421.1 L 225.2 382.7 L 329.5 382.7" id="38,37" style=""></path><path d="M 151.3 349.7 L 151.3 421.1 L 225.2 421.1" id="53,38" style=""></path><path d="M 162.5 278.3 L 162.5 336.9 L 609.4 336.9" id="52,39" style=""></path><path d="M 507.1 285.5 L 507.1 306.4 L 520.4 306.4" id="43,40" style=""></path><path d="M 556.7 264.5 L 556.7 275.9 L 586.8 275.9" id="42,41" style=""></path><path d="M 507.1 285.5 L 507.1 264.5 L 556.7 264.5" id="43,42" style=""></path><path d="M 315.1 257.8 L 315.1 285.5 L 507.1 285.5" id="45,43" style=""></path><path d="M 315.1 257.8 L 315.1 230.2 L 495.2 230.2" id="45,44" style=""></path><path d="M 240.5 219.7 L 240.5 257.8 L 315.1 257.8" id="51,45" style=""></path><path d="M 431.7 173.0 L 431.7 184.4 L 435.9 184.4" id="47,46" style=""></path><path d="M 358.4 155.8 L 358.4 173.0 L 431.7 173.0" id="49,47" style=""></path><path d="M 358.4 155.8 L 358.4 138.7 L 410.7 138.7" id="49,48" style=""></path><path d="M 339.4 181.5 L 339.4 155.8 L 358.4 155.8" id="50,49" style=""></path><path d="M 240.5 219.7 L 240.5 181.5 L 339.4 181.5" id="51,50" style=""></path><path d="M 162.5 278.3 L 162.5 219.7 L 240.5 219.7" id="52,51" style=""></path><path d="M 151.3 349.7 L 151.3 278.3 L 162.5 278.3" id="53,52" style=""></path><path d="M 56.0 442.4 L 56.0 349.7 L 151.3 349.7" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(617.668,542.833)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(617.668,527.581)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(617.668,512.329)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(617.668,497.077)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(617.668,481.825)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(617.668,466.573)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(617.668,451.321)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(617.668,436.068)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(617.668,420.816)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(617.668,405.564)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(617.668,390.312)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(617.668,375.06)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(617.668,359.808)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(617.668,344.556)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(617.668,329.304)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(617.668,314.052)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(617.668,298.8)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(617.668,283.548)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(617.668,268.296)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(617.668,253.044)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(617.668,237.791)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(617.668,222.539)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(617.668,207.287)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(617.668,192.035)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(617.668,176.783)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(617.668,161.531)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(617.668,146.279)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(617.668,131.027)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="tb4d80917a029446d84d7a68dfd0c16f9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,542.833)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,527.581)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,512.329)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,497.077)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,481.825)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,466.573)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,451.321)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,436.068)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,420.816)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,405.564)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,390.312)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,375.06)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,359.808)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,344.556)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,329.304)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,314.052)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,298.8)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,283.548)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,268.296)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,253.044)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,237.791)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,222.539)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,207.287)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,192.035)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,176.783)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,161.531)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(617.668,146.279)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(617.668,131.027)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(527.334,535.207)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(477.75,474.199)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(406.779,485.638)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(311.02,468.479)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(281.459,490.404)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(355.266,428.442)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(228.572,459.423)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(605.46,397.938)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(529.911,367.434)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(329.463,382.686)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(225.154,421.055)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(609.367,336.93)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(520.352,306.426)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(586.783,275.922)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(556.651,264.483)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(507.05,285.454)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(495.188,230.165)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(315.091,257.81)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(435.855,184.409)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(431.728,172.97)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(410.652,138.653)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(358.438,155.812)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(339.425,181.549)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(240.492,219.68)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(162.497,278.305)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(151.284,349.68)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(55.9985,442.443)"><circle r="4.5"></circle></g></g><g id="tc2bfbe20ee6f4670b07a364eecbc39a7" class="toytree-Annotation-Legend" transform="translate(308.1982167538955,72.0269747377082)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.635,-15.2)"><text x="-30.342000000000002" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Detectable</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-170.40099999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The same liability history observed as a binary trait</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf6593f8cf2b34f9882c5c1a7094dc3a0";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot.coordinates.Axis"] = (
        function(canvas)
        {
            function sign(x)
            {
                return x < 0 ? -1 : x > 0 ? 1 : 0;
            }

            function mix(a, b, amount)
            {
                return ((1.0 - amount) * a) + (amount * b);
            }

            function log(x, base)
            {
                return Math.log(Math.abs(x)) / Math.log(base);
            }

            function in_range(a, x, b)
            {
                var left = Math.min(a, b);
                var right = Math.max(a, b);
                return left <= x && x <= right;
            }

            function inside(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.min, range, segment.range.max))
                        return true;
                }
                return false;
            }

            function to_domain(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.bounds.min, range, segment.range.bounds.max))
                    {
                        if(segment.scale == "linear")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            return mix(segment.domain.min, segment.domain.max, amount)
                        }
                        else if(segment.scale[0] == "log")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            var base = segment.scale[1];
                            return sign(segment.domain.min) * Math.pow(base, mix(log(segment.domain.min, base), log(segment.domain.max, base), amount));
                        }
                    }
                }
            }

            var axes = {};

            function display_coordinates(e)
            {
                var current = canvas.createSVGPoint();
                current.x = e.clientX;
                current.y = e.clientY;

                for(var axis_id in axes)
                {
                    var axis = document.querySelector("#" + axis_id);
                    var coordinates = axis.querySelector(".toyplot-coordinates-Axis-coordinates");
                    if(coordinates)
                    {
                        var projection = axes[axis_id];
                        var local = current.matrixTransform(axis.getScreenCTM().inverse());
                        if(inside(local.x, projection))
                        {
                            var domain = to_domain(local.x, projection);
                            coordinates.style.visibility = "visible";
                            coordinates.setAttribute("transform", "translate(" + local.x + ")");
                            var text = coordinates.querySelector("text");
                            text.textContent = domain.toFixed(2);
                        }
                        else
                        {
                            coordinates.style.visibility= "hidden";
                        }
                    }
                }
            }

            canvas.addEventListener("click", display_coordinates);

            var module = {};
            module.show_coordinates = function(axis_id, projection)
            {
                axes[axis_id] = projection;
            }

            return module;
        })(modules["toyplot/canvas"]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6ddeeda1d4a84a0faaf7b202da139d54",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0863464425284998, "min": -1.51601974815}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The binary observation cannot distinguish a lineage just above zero from one with a much higher liability. This is useful when the observed character really is binary, but discards information when finer categories are available.

## OU liability: attraction toward a preferred value

Brownian liability can wander without a preferred level. OU adds attraction toward
an optimum while retaining random evolutionary changes. This is useful for generating
ordered traits whose underlying propensity tends to return toward a characteristic
level. On a branch of duration $t$, the expected child liability is
$e^{-\alpha t}L_p+(1-e^{-\alpha t})\theta$, where $\theta$ is the optimum.

Set `model="OU"` and supply `alpha`. Alpha has inverse branch-time units; its
half-life is `np.log(2)/alpha`. An optimum is a liability value, not a category or
a transition rate between categories. The example uses a half-life of about 0.58
on a tree with crown age 1.5, so attraction has time to act.


```python
# Keep a fixed generating root, here chosen to equal the global optimum.
ou_tree = tree.copy()
ou_truth = ou_tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9],
    model="OU",
    alpha=1.2,
    optimum=0.35,
    root_state=0.35,
    state_labels=["low", "middle", "high"],
    name="ou_trait",
    seed=940,
    inplace=True,
)

# See the categories and the liability that generated them before analysis.
canvas, axes, mark = ou_tree.draw(
    width=700, height=600, layout="r", scale_bar=True,
    label="A threshold character with OU liability",
)
tip_mark = ou_tree.annotate.add_tip_markers(
    axes, color=("ou_trait", "Set2"), size=10,
)
liability_mark = ou_tree.annotate.add_tip_tiles(
    axes, color=("ou_trait_liability", "BlueRed"), offset=45, depth=20,
    style={"stroke": "#262626"},
)

ou_tree.annotate.add_legend_from_annotation_marker(axes, tip_mark, label="Expression")
ou_tree.annotate.add_color_scale_from_annotation_marker(
    axes, liability_mark, gap=15, label="Liability",
);
```


<div class="toyplot" id="tc981097b4add4a72aa91c31337ec69f6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="600.0px" viewBox="0 0 700.0 600.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5fbebbe7094a49739b5149c09b1ad5fc"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t2272b78b37444b7abd6189642531476b-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t864c3dad65c940c9aedc6b9db592b50e"><clipPath id="t761d89f1cbb14edba9c48fe8e0cadd8f"><rect x="50.0" y="64.01427576908645" width="600.0" height="500.0"></rect></clipPath><g clip-path="url(#t761d89f1cbb14edba9c48fe8e0cadd8f)"></g><g class="toyplot-coordinates-Axis" id="t92b4748927554d8d85eb078ad33dc130" transform="translate(50.0,564.0142757690865)"><line x1="0.998889563183434" y1="0" x2="437.1390478394376" y2="0" style=""></line><g><line x1="0.998889563183434" y1="0" x2="0.998889563183434" y2="-5.0" style=""></line><line x1="73.68891594255912" y1="0" x2="73.68891594255912" y2="-5.0" style=""></line><line x1="146.3789423219348" y1="0" x2="146.3789423219348" y2="-5.0" style=""></line><line x1="219.0689687013105" y1="0" x2="219.0689687013105" y2="-5.0" style=""></line><line x1="291.7589950806862" y1="0" x2="291.7589950806862" y2="-5.0" style=""></line><line x1="364.4490214600619" y1="0" x2="364.4490214600619" y2="-5.0" style=""></line><line x1="437.1390478394376" y1="0" x2="437.1390478394376" y2="-5.0" style=""></line></g><g><g transform="translate(0.998889563183434,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(73.68891594255912,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.25</text></g><g transform="translate(146.3789423219348,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(219.0689687013105,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><g transform="translate(291.7589950806862,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(364.4490214600619,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(437.1390478394376,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t384b17eecf5340ab9e449d298fe86d39"><clipPath id="t348e99f05f0b4424af5b42d95d1d8a4a"><rect x="35.0" y="35.0" width="630.0" height="530.0"></rect></clipPath><g clip-path="url(#t348e99f05f0b4424af5b42d95d1d8a4a)"><g class="toytree-Annotation-TipTiles" id="taa47d6c07a624640b8314c4b9bb0a972" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"><path id="TipTile-0" d="M 532.13905 534.62825 L 552.13905 534.62825 L 552.13905 549.0003 L 532.13905 549.0003 Z" style="fill:rgb(7.4%,29.3%,52.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-1" d="M 532.13905 520.25621 L 552.13905 520.25621 L 552.13905 534.62825 L 532.13905 534.62825 Z" style="fill:rgb(51.9%,73.9%,85.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-2" d="M 532.13905 505.88417 L 552.13905 505.88417 L 552.13905 520.25621 L 532.13905 520.25621 Z" style="fill:rgb(97.6%,93.5%,91.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-3" d="M 532.13905 491.51212 L 552.13905 491.51212 L 552.13905 505.88417 L 532.13905 505.88417 Z" style="fill:rgb(42.0%,67.6%,81.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-4" d="M 532.13905 477.14008 L 552.13905 477.14008 L 552.13905 491.51212 L 532.13905 491.51212 Z" style="fill:rgb(97.5%,75.5%,64.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-5" d="M 532.13905 462.76803 L 552.13905 462.76803 L 552.13905 477.14008 L 532.13905 477.14008 Z" style="fill:rgb(93.5%,59.6%,47.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-6" d="M 532.13905 448.39599 L 552.13905 448.39599 L 552.13905 462.76803 L 532.13905 462.76803 Z" style="fill:rgb(50.5%,73.0%,84.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-7" d="M 532.13905 434.02394 L 552.13905 434.02394 L 552.13905 448.39599 L 532.13905 448.39599 Z" style="fill:rgb(25.8%,57.1%,76.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-8" d="M 532.13905 419.6519 L 552.13905 419.6519 L 552.13905 434.02394 L 532.13905 434.02394 Z" style="fill:rgb(6.8%,28.1%,50.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-9" d="M 532.13905 405.27986 L 552.13905 405.27986 L 552.13905 419.6519 L 532.13905 419.6519 Z" style="fill:rgb(86.1%,91.8%,94.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-10" d="M 532.13905 390.90781 L 552.13905 390.90781 L 552.13905 405.27986 L 532.13905 405.27986 Z" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-11" d="M 532.13905 376.53577 L 552.13905 376.53577 L 552.13905 390.90781 L 532.13905 390.90781 Z" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-12" d="M 532.13905 362.16372 L 552.13905 362.16372 L 552.13905 376.53577 L 532.13905 376.53577 Z" style="fill:rgb(85.5%,41.3%,33.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-13" d="M 532.13905 347.79168 L 552.13905 347.79168 L 552.13905 362.16372 L 532.13905 362.16372 Z" style="fill:rgb(63.7%,80.5%,88.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-14" d="M 532.13905 333.41964 L 552.13905 333.41964 L 552.13905 347.79168 L 532.13905 347.79168 Z" style="fill:rgb(11.4%,37.1%,63.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-15" d="M 532.13905 319.04759 L 552.13905 319.04759 L 552.13905 333.41964 L 532.13905 333.41964 Z" style="fill:rgb(7.4%,29.3%,52.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-16" d="M 532.13905 304.67555 L 552.13905 304.67555 L 552.13905 319.04759 L 532.13905 319.04759 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-17" d="M 532.13905 290.3035 L 552.13905 290.3035 L 552.13905 304.67555 L 532.13905 304.67555 Z" style="fill:rgb(4.8%,24.4%,45.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-18" d="M 532.13905 275.93146 L 552.13905 275.93146 L 552.13905 290.3035 L 532.13905 290.3035 Z" style="fill:rgb(13.1%,40.2%,67.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-19" d="M 532.13905 261.55941 L 552.13905 261.55941 L 552.13905 275.93146 L 532.13905 275.93146 Z" style="fill:rgb(13.7%,41.0%,67.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-20" d="M 532.13905 247.18737 L 552.13905 247.18737 L 552.13905 261.55941 L 532.13905 261.55941 Z" style="fill:rgb(46.7%,70.6%,83.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-21" d="M 532.13905 232.81533 L 552.13905 232.81533 L 552.13905 247.18737 L 532.13905 247.18737 Z" style="fill:rgb(90.1%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-22" d="M 532.13905 218.44328 L 552.13905 218.44328 L 552.13905 232.81533 L 532.13905 232.81533 Z" style="fill:rgb(97.4%,94.3%,92.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-23" d="M 532.13905 204.07124 L 552.13905 204.07124 L 552.13905 218.44328 L 532.13905 218.44328 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-24" d="M 532.13905 189.69919 L 552.13905 189.69919 L 552.13905 204.07124 L 532.13905 204.07124 Z" style="fill:rgb(51.5%,73.6%,85.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-25" d="M 532.13905 175.32715 L 552.13905 175.32715 L 552.13905 189.69919 L 532.13905 189.69919 Z" style="fill:rgb(25.0%,56.0%,75.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-26" d="M 532.13905 160.95511 L 552.13905 160.95511 L 552.13905 175.32715 L 532.13905 175.32715 Z" style="fill:rgb(97.0%,96.2%,95.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-27" d="M 532.13905 146.58306 L 552.13905 146.58306 L 552.13905 160.95511 L 532.13905 160.95511 Z" style="fill:rgb(31.6%,61.0%,78.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path></g><g class="toytree-mark-Toytree" id="t3780595be28649d696d26353e1b7a625"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 417.0 534.6 L 417.0 541.8 L 487.1 541.8" id="28,0" style=""></path><path d="M 417.0 534.6 L 417.0 527.4 L 487.1 527.4" id="28,1" style=""></path><path d="M 226.1 492.4 L 226.1 513.1 L 487.1 513.1" id="32,2" style=""></path><path d="M 323.4 487.9 L 323.4 498.7 L 487.1 498.7" id="30,3" style=""></path><path d="M 378.5 477.1 L 378.5 484.3 L 487.1 484.3" id="29,4" style=""></path><path d="M 378.5 477.1 L 378.5 470.0 L 487.1 470.0" id="29,5" style=""></path><path d="M 249.0 471.8 L 249.0 455.6 L 487.1 455.6" id="31,6" style=""></path><path d="M 283.4 434.0 L 283.4 441.2 L 487.1 441.2" id="33,7" style=""></path><path d="M 283.4 434.0 L 283.4 426.8 L 487.1 426.8" id="33,8" style=""></path><path d="M 477.7 405.3 L 477.7 412.5 L 487.1 412.5" id="35,9" style=""></path><path d="M 477.7 405.3 L 477.7 398.1 L 487.1 398.1" id="35,10" style=""></path><path d="M 419.0 376.5 L 419.0 383.7 L 487.1 383.7" id="36,11" style=""></path><path d="M 419.0 376.5 L 419.0 369.3 L 487.1 369.3" id="36,12" style=""></path><path d="M 480.7 347.8 L 480.7 355.0 L 487.1 355.0" id="39,13" style=""></path><path d="M 480.7 347.8 L 480.7 340.6 L 487.1 340.6" id="39,14" style=""></path><path d="M 411.6 319.0 L 411.6 326.2 L 487.1 326.2" id="40,15" style=""></path><path d="M 411.6 319.0 L 411.6 311.9 L 487.1 311.9" id="40,16" style=""></path><path d="M 463.2 290.3 L 463.2 297.5 L 487.1 297.5" id="41,17" style=""></path><path d="M 463.2 290.3 L 463.2 283.1 L 487.1 283.1" id="41,18" style=""></path><path d="M 439.8 279.5 L 439.8 268.7 L 487.1 268.7" id="42,19" style=""></path><path d="M 392.0 247.2 L 392.0 254.4 L 487.1 254.4" id="44,20" style=""></path><path d="M 392.0 247.2 L 392.0 240.0 L 487.1 240.0" id="44,21" style=""></path><path d="M 271.1 201.4 L 271.1 225.6 L 487.1 225.6" id="50,22" style=""></path><path d="M 346.0 204.1 L 346.0 211.3 L 487.1 211.3" id="46,23" style=""></path><path d="M 346.0 204.1 L 346.0 196.9 L 487.1 196.9" id="46,24" style=""></path><path d="M 342.8 193.3 L 342.8 182.5 L 487.1 182.5" id="47,25" style=""></path><path d="M 326.4 161.0 L 326.4 168.1 L 487.1 168.1" id="48,26" style=""></path><path d="M 326.4 161.0 L 326.4 153.8 L 487.1 153.8" id="48,27" style=""></path><path d="M 51.0 447.2 L 51.0 534.6 L 417.0 534.6" id="54,28" style=""></path><path d="M 323.4 487.9 L 323.4 477.1 L 378.5 477.1" id="30,29" style=""></path><path d="M 249.0 471.8 L 249.0 487.9 L 323.4 487.9" id="31,30" style=""></path><path d="M 226.1 492.4 L 226.1 471.8 L 249.0 471.8" id="32,31" style=""></path><path d="M 185.0 463.2 L 185.0 492.4 L 226.1 492.4" id="34,32" style=""></path><path d="M 185.0 463.2 L 185.0 434.0 L 283.4 434.0" id="34,33" style=""></path><path d="M 182.3 427.1 L 182.3 463.2 L 185.0 463.2" id="38,34" style=""></path><path d="M 263.3 390.9 L 263.3 405.3 L 477.7 405.3" id="37,35" style=""></path><path d="M 263.3 390.9 L 263.3 376.5 L 419.0 376.5" id="37,36" style=""></path><path d="M 182.3 427.1 L 182.3 390.9 L 263.3 390.9" id="38,37" style=""></path><path d="M 125.0 359.8 L 125.0 427.1 L 182.3 427.1" id="53,38" style=""></path><path d="M 133.7 292.5 L 133.7 347.8 L 480.7 347.8" id="52,39" style=""></path><path d="M 401.2 299.3 L 401.2 319.0 L 411.6 319.0" id="43,40" style=""></path><path d="M 439.8 279.5 L 439.8 290.3 L 463.2 290.3" id="42,41" style=""></path><path d="M 401.2 299.3 L 401.2 279.5 L 439.8 279.5" id="43,42" style=""></path><path d="M 252.2 273.2 L 252.2 299.3 L 401.2 299.3" id="45,43" style=""></path><path d="M 252.2 273.2 L 252.2 247.2 L 392.0 247.2" id="45,44" style=""></path><path d="M 194.3 237.3 L 194.3 273.2 L 252.2 273.2" id="51,45" style=""></path><path d="M 342.8 193.3 L 342.8 204.1 L 346.0 204.1" id="47,46" style=""></path><path d="M 285.8 177.1 L 285.8 193.3 L 342.8 193.3" id="49,47" style=""></path><path d="M 285.8 177.1 L 285.8 161.0 L 326.4 161.0" id="49,48" style=""></path><path d="M 271.1 201.4 L 271.1 177.1 L 285.8 177.1" id="50,49" style=""></path><path d="M 194.3 237.3 L 194.3 201.4 L 271.1 201.4" id="51,50" style=""></path><path d="M 133.7 292.5 L 133.7 237.3 L 194.3 237.3" id="52,51" style=""></path><path d="M 125.0 359.8 L 125.0 292.5 L 133.7 292.5" id="53,52" style=""></path><path d="M 51.0 447.2 L 51.0 359.8 L 125.0 359.8" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(487.139,541.814)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(487.139,527.442)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(487.139,513.07)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(487.139,498.698)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(487.139,484.326)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(487.139,469.954)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(487.139,455.582)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(487.139,441.21)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(487.139,426.838)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(487.139,412.466)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(487.139,398.094)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(487.139,383.722)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(487.139,369.35)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(487.139,354.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(487.139,340.606)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(487.139,326.234)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(487.139,311.862)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(487.139,297.49)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(487.139,283.117)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(487.139,268.745)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(487.139,254.373)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(487.139,240.001)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(487.139,225.629)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(487.139,211.257)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(487.139,196.885)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(487.139,182.513)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(487.139,168.141)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(487.139,153.769)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="t139b02d2b6e4418696cd89f3a0ecd00b" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,541.814)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,527.442)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,513.07)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,498.698)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,484.326)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(487.139,469.954)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,455.582)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,441.21)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,426.838)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,412.466)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,398.094)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,383.722)"><circle r="5.0"></circle></g><g id="Mark-12" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(487.139,369.35)"><circle r="5.0"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,354.978)"><circle r="5.0"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,340.606)"><circle r="5.0"></circle></g><g id="Mark-15" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,326.234)"><circle r="5.0"></circle></g><g id="Mark-16" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,311.862)"><circle r="5.0"></circle></g><g id="Mark-17" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,297.49)"><circle r="5.0"></circle></g><g id="Mark-18" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,283.117)"><circle r="5.0"></circle></g><g id="Mark-19" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,268.745)"><circle r="5.0"></circle></g><g id="Mark-20" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,254.373)"><circle r="5.0"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,240.001)"><circle r="5.0"></circle></g><g id="Mark-22" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,225.629)"><circle r="5.0"></circle></g><g id="Mark-23" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(487.139,211.257)"><circle r="5.0"></circle></g><g id="Mark-24" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,196.885)"><circle r="5.0"></circle></g><g id="Mark-25" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,182.513)"><circle r="5.0"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.139,168.141)"><circle r="5.0"></circle></g><g id="Mark-27" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(487.139,153.769)"><circle r="5.0"></circle></g></g><g id="t66259d1f4acb47538426c0f8713d2420" class="toytree-Annotation-Legend" transform="translate(242.7739687013105,72.3690836488806)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.294999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="t2272b78b37444b7abd6189642531476b" class="toytree-Annotation-ColorScale" transform="translate(584.8130478394376,153.7690836488806)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t2272b78b37444b7abd6189642531476b-gradient-0)" x="0" y="0.0" width="12.0" height="388.0451921202058"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="388.0451921202058" x2="17.0" y2="388.0451921202058"></line><g transform="translate(17.0,388.0451921202058)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.4172</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="291.0338940901544" x2="17.0" y2="291.0338940901544"></line><g transform="translate(17.0,291.0338940901544)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05315</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="194.0225960601029" x2="17.0" y2="194.0225960601029"></line><g transform="translate(17.0,194.0225960601029)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5236</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="97.01129803005142" x2="17.0" y2="97.01129803005142"></line><g transform="translate(17.0,97.01129803005142)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.994</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.464</text></g><g transform="translate(6.0,-22.4)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-126.812" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">A threshold character with OU liability</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t5fbebbe7094a49739b5149c09b1ad5fc";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot.coordinates.Axis"] = (
        function(canvas)
        {
            function sign(x)
            {
                return x < 0 ? -1 : x > 0 ? 1 : 0;
            }

            function mix(a, b, amount)
            {
                return ((1.0 - amount) * a) + (amount * b);
            }

            function log(x, base)
            {
                return Math.log(Math.abs(x)) / Math.log(base);
            }

            function in_range(a, x, b)
            {
                var left = Math.min(a, b);
                var right = Math.max(a, b);
                return left <= x && x <= right;
            }

            function inside(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.min, range, segment.range.max))
                        return true;
                }
                return false;
            }

            function to_domain(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.bounds.min, range, segment.range.bounds.max))
                    {
                        if(segment.scale == "linear")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            return mix(segment.domain.min, segment.domain.max, amount)
                        }
                        else if(segment.scale[0] == "log")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            var base = segment.scale[1];
                            return sign(segment.domain.min) * Math.pow(base, mix(log(segment.domain.min, base), log(segment.domain.max, base), amount));
                        }
                    }
                }
            }

            var axes = {};

            function display_coordinates(e)
            {
                var current = canvas.createSVGPoint();
                current.x = e.clientX;
                current.y = e.clientY;

                for(var axis_id in axes)
                {
                    var axis = document.querySelector("#" + axis_id);
                    var coordinates = axis.querySelector(".toyplot-coordinates-Axis-coordinates");
                    if(coordinates)
                    {
                        var projection = axes[axis_id];
                        var local = current.matrixTransform(axis.getScreenCTM().inverse());
                        if(inside(local.x, projection))
                        {
                            var domain = to_domain(local.x, projection);
                            coordinates.style.visibility = "visible";
                            coordinates.setAttribute("transform", "translate(" + local.x + ")");
                            var text = coordinates.querySelector("text");
                            text.textContent = domain.toFixed(2);
                        }
                        else
                        {
                            coordinates.style.visibility= "hidden";
                        }
                    }
                }
            }

            canvas.addEventListener("click", display_coordinates);

            var module = {};
            module.show_coordinates = function(axis_id, projection)
            {
                axes[axis_id] = projection;
            }

            return module;
        })(modules["toyplot/canvas"]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t92b4748927554d8d85eb078ad33dc130",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5601213820950369, "min": -1.5034354422915261}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


During simulation, `optimum=None` uses the fixed generating root as the optimum.
During [OU fitting](pcm-fit-discrete-threshold-ou.md), `optimum=None` instead means
estimate the optimum. The simulator permits `alpha=0` as the exact BM limit.
With `sigma2=0`, OU follows a deterministic attraction trajectory; it need not
remain at its starting value.

## Different optima in supplied environments

To generate environment-associated differences, label each incoming edge with a
regime and supply a complete mapping from labels to optima. Alpha, diffusion, and
cutpoints remain shared. A regime switch changes the force acting along a branch;
it does not reset liability to the new optimum. Here one clade has a higher
preferred liability, illustrating a simple supplied history.


```python
regime_tree = tree.copy()
regimes = pd.Series("background", index=range(regime_tree.nnodes))

# A label at a child node describes the full branch leading into that node.
for node in regime_tree.treenode.children[0].traverse():
    regimes.loc[node.idx] = "exposed"
regime_tree.set_node_data("environment", regimes, inplace=True)

regime_truth = regime_tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9],
    model="OU",
    alpha=1.8,
    optimum={"background": -0.15, "exposed": 1.1},
    regime="environment",
    root_state=-0.15,
    state_labels=["low", "middle", "high"],
    name="regime_trait",
    seed=941,
    inplace=True,
)

canvas, axes, mark = regime_tree.draw(
    width=700, height=600, layout="r", scale_bar=True,
    edge_colors=("environment", "Dark2"),
    label="Different preferred liabilities in two environments",
)
tip_mark = regime_tree.annotate.add_tip_markers(
    axes, color=("regime_trait", "Set2"), size=10,
)
liability_mark = regime_tree.annotate.add_tip_tiles(
    axes, color=("regime_trait_liability", "BlueRed"), offset=45, depth=20,
    style={"stroke": "#262626"},
)

regime_tree.annotate.add_legend_from_annotation_marker(axes, tip_mark, label="Expression")
regime_tree.annotate.add_color_scale_from_annotation_marker(
    axes, liability_mark, gap=15, label="Liability",
);
```


<div class="toyplot" id="t3e1a1561aceb4a27bb2140276bc965c8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="600.0px" viewBox="0 0 700.0 600.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te2ca7ad44e524e809654123de16465ed"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="tebc51aa5dbe248f8bc5b13e3f1178aba-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t404316d2b9044ba9b6a831b5d2e2a0bf"><clipPath id="t96361aac57b94c33bd9ebf9f8f7d3465"><rect x="50.0" y="64.01427576908645" width="600.0" height="500.0"></rect></clipPath><g clip-path="url(#t96361aac57b94c33bd9ebf9f8f7d3465)"></g><g class="toyplot-coordinates-Axis" id="t3e9bb5d94d1b4e3ab7dfb99ed7465410" transform="translate(50.0,564.0142757690865)"><line x1="0.9989709906246326" y1="0" x2="439.799018117488" y2="0" style=""></line><g><line x1="0.9989709906246326" y1="0" x2="0.9989709906246326" y2="-5.0" style=""></line><line x1="74.1323121784352" y1="0" x2="74.1323121784352" y2="-5.0" style=""></line><line x1="147.26565336624577" y1="0" x2="147.26565336624577" y2="-5.0" style=""></line><line x1="220.39899455405634" y1="0" x2="220.39899455405634" y2="-5.0" style=""></line><line x1="293.5323357418669" y1="0" x2="293.5323357418669" y2="-5.0" style=""></line><line x1="366.6656769296775" y1="0" x2="366.6656769296775" y2="-5.0" style=""></line><line x1="439.799018117488" y1="0" x2="439.799018117488" y2="-5.0" style=""></line></g><g><g transform="translate(0.9989709906246326,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(74.1323121784352,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.25</text></g><g transform="translate(147.26565336624577,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(220.39899455405634,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><g transform="translate(293.5323357418669,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(366.6656769296775,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(439.799018117488,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta356bf01b82b4105a8ae0ba2104c0103"><clipPath id="t6762f4d599bf4d6da8f723771b1774ec"><rect x="35.0" y="35.0" width="630.0" height="530.0"></rect></clipPath><g clip-path="url(#t6762f4d599bf4d6da8f723771b1774ec)"><g class="toytree-Annotation-TipTiles" id="t2309da40557a4d4180b164078cc72cdd" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"><path id="TipTile-0" d="M 534.79902 534.62825 L 554.79902 534.62825 L 554.79902 549.0003 L 534.79902 549.0003 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-1" d="M 534.79902 520.25621 L 554.79902 520.25621 L 554.79902 534.62825 L 534.79902 534.62825 Z" style="fill:rgb(45.8%,1.7%,13.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-2" d="M 534.79902 505.88417 L 554.79902 505.88417 L 554.79902 520.25621 L 534.79902 520.25621 Z" style="fill:rgb(99.0%,86.9%,79.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-3" d="M 534.79902 491.51212 L 554.79902 491.51212 L 554.79902 505.88417 L 534.79902 505.88417 Z" style="fill:rgb(21.4%,51.2%,73.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-4" d="M 534.79902 477.14008 L 554.79902 477.14008 L 554.79902 491.51212 L 534.79902 491.51212 Z" style="fill:rgb(91.4%,54.8%,43.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-5" d="M 534.79902 462.76803 L 554.79902 462.76803 L 554.79902 477.14008 L 534.79902 477.14008 Z" style="fill:rgb(12.1%,38.4%,65.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-6" d="M 534.79902 448.39599 L 554.79902 448.39599 L 554.79902 462.76803 L 534.79902 462.76803 Z" style="fill:rgb(90.8%,94.0%,95.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-7" d="M 534.79902 434.02394 L 554.79902 434.02394 L 554.79902 448.39599 L 534.79902 448.39599 Z" style="fill:rgb(67.0%,82.2%,89.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-8" d="M 534.79902 419.6519 L 554.79902 419.6519 L 554.79902 434.02394 L 534.79902 434.02394 Z" style="fill:rgb(72.9%,85.2%,91.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-9" d="M 534.79902 405.27986 L 554.79902 405.27986 L 554.79902 419.6519 L 534.79902 419.6519 Z" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-10" d="M 534.79902 390.90781 L 554.79902 390.90781 L 554.79902 405.27986 L 534.79902 405.27986 Z" style="fill:rgb(85.2%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-11" d="M 534.79902 376.53577 L 554.79902 376.53577 L 554.79902 390.90781 L 534.79902 390.90781 Z" style="fill:rgb(97.5%,75.7%,65.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-12" d="M 534.79902 362.16372 L 554.79902 362.16372 L 554.79902 376.53577 L 534.79902 376.53577 Z" style="fill:rgb(84.9%,91.2%,94.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-13" d="M 534.79902 347.79168 L 554.79902 347.79168 L 554.79902 362.16372 L 534.79902 362.16372 Z" style="fill:rgb(3.3%,21.4%,41.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-14" d="M 534.79902 333.41964 L 554.79902 333.41964 L 554.79902 347.79168 L 534.79902 347.79168 Z" style="fill:rgb(30.7%,60.5%,78.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-15" d="M 534.79902 319.04759 L 554.79902 319.04759 L 554.79902 333.41964 L 534.79902 333.41964 Z" style="fill:rgb(19.1%,48.2%,71.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-16" d="M 534.79902 304.67555 L 554.79902 304.67555 L 554.79902 319.04759 L 534.79902 319.04759 Z" style="fill:rgb(63.3%,80.3%,88.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-17" d="M 534.79902 290.3035 L 554.79902 290.3035 L 554.79902 304.67555 L 534.79902 304.67555 Z" style="fill:rgb(18.0%,46.6%,70.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-18" d="M 534.79902 275.93146 L 554.79902 275.93146 L 554.79902 290.3035 L 534.79902 290.3035 Z" style="fill:rgb(73.1%,85.3%,91.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-19" d="M 534.79902 261.55941 L 554.79902 261.55941 L 554.79902 275.93146 L 534.79902 275.93146 Z" style="fill:rgb(19.7%,49.0%,72.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-20" d="M 534.79902 247.18737 L 554.79902 247.18737 L 554.79902 261.55941 L 534.79902 261.55941 Z" style="fill:rgb(40.4%,66.6%,81.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-21" d="M 534.79902 232.81533 L 554.79902 232.81533 L 554.79902 247.18737 L 534.79902 247.18737 Z" style="fill:rgb(32.4%,61.5%,78.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-22" d="M 534.79902 218.44328 L 554.79902 218.44328 L 554.79902 232.81533 L 534.79902 232.81533 Z" style="fill:rgb(96.2%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-23" d="M 534.79902 204.07124 L 554.79902 204.07124 L 554.79902 218.44328 L 534.79902 218.44328 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-24" d="M 534.79902 189.69919 L 554.79902 189.69919 L 554.79902 204.07124 L 534.79902 204.07124 Z" style="fill:rgb(83.4%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-25" d="M 534.79902 175.32715 L 554.79902 175.32715 L 554.79902 189.69919 L 534.79902 189.69919 Z" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-26" d="M 534.79902 160.95511 L 554.79902 160.95511 L 554.79902 175.32715 L 534.79902 175.32715 Z" style="fill:rgb(81.1%,89.4%,93.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-27" d="M 534.79902 146.58306 L 554.79902 146.58306 L 554.79902 160.95511 L 534.79902 160.95511 Z" style="fill:rgb(95.5%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path></g><g class="toytree-mark-Toytree" id="t6cea49c0011f4c859c36d1ba230d1a29"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 419.2 534.6 L 419.2 541.8 L 489.8 541.8" id="28,0" style="stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0"></path><path d="M 419.2 534.6 L 419.2 527.4 L 489.8 527.4" id="28,1" style="stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0"></path><path d="M 227.1 492.4 L 227.1 513.1 L 489.8 513.1" id="32,2" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 325.0 487.9 L 325.0 498.7 L 489.8 498.7" id="30,3" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 380.5 477.1 L 380.5 484.3 L 489.8 484.3" id="29,4" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 380.5 477.1 L 380.5 470.0 L 489.8 470.0" id="29,5" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 250.2 471.8 L 250.2 455.6 L 489.8 455.6" id="31,6" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 284.8 434.0 L 284.8 441.2 L 489.8 441.2" id="33,7" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 284.8 434.0 L 284.8 426.8 L 489.8 426.8" id="33,8" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 480.3 405.3 L 480.3 412.5 L 489.8 412.5" id="35,9" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 480.3 405.3 L 480.3 398.1 L 489.8 398.1" id="35,10" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 421.2 376.5 L 421.2 383.7 L 489.8 383.7" id="36,11" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 421.2 376.5 L 421.2 369.3 L 489.8 369.3" id="36,12" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 483.3 347.8 L 483.3 355.0 L 489.8 355.0" id="39,13" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 483.3 347.8 L 483.3 340.6 L 489.8 340.6" id="39,14" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 413.8 319.0 L 413.8 326.2 L 489.8 326.2" id="40,15" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 413.8 319.0 L 413.8 311.9 L 489.8 311.9" id="40,16" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 465.7 290.3 L 465.7 297.5 L 489.8 297.5" id="41,17" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 465.7 290.3 L 465.7 283.1 L 489.8 283.1" id="41,18" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 442.1 279.5 L 442.1 268.7 L 489.8 268.7" id="42,19" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 394.1 247.2 L 394.1 254.4 L 489.8 254.4" id="44,20" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 394.1 247.2 L 394.1 240.0 L 489.8 240.0" id="44,21" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 272.4 201.4 L 272.4 225.6 L 489.8 225.6" id="50,22" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 347.8 204.1 L 347.8 211.3 L 489.8 211.3" id="46,23" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 347.8 204.1 L 347.8 196.9 L 489.8 196.9" id="46,24" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 344.5 193.3 L 344.5 182.5 L 489.8 182.5" id="47,25" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 328.1 161.0 L 328.1 168.1 L 489.8 168.1" id="48,26" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 328.1 161.0 L 328.1 153.8 L 489.8 153.8" id="48,27" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 51.0 447.2 L 51.0 534.6 L 419.2 534.6" id="54,28" style="stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0"></path><path d="M 325.0 487.9 L 325.0 477.1 L 380.5 477.1" id="30,29" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 250.2 471.8 L 250.2 487.9 L 325.0 487.9" id="31,30" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 227.1 492.4 L 227.1 471.8 L 250.2 471.8" id="32,31" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 185.8 463.2 L 185.8 492.4 L 227.1 492.4" id="34,32" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 185.8 463.2 L 185.8 434.0 L 284.8 434.0" id="34,33" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 183.2 427.1 L 183.2 463.2 L 185.8 463.2" id="38,34" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 264.6 390.9 L 264.6 405.3 L 480.3 405.3" id="37,35" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 264.6 390.9 L 264.6 376.5 L 421.2 376.5" id="37,36" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 183.2 427.1 L 183.2 390.9 L 264.6 390.9" id="38,37" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 125.4 359.8 L 125.4 427.1 L 183.2 427.1" id="53,38" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 134.2 292.5 L 134.2 347.8 L 483.3 347.8" id="52,39" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 403.4 299.3 L 403.4 319.0 L 413.8 319.0" id="43,40" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 442.1 279.5 L 442.1 290.3 L 465.7 290.3" id="42,41" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 403.4 299.3 L 403.4 279.5 L 442.1 279.5" id="43,42" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 253.4 273.2 L 253.4 299.3 L 403.4 299.3" id="45,43" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 253.4 273.2 L 253.4 247.2 L 394.1 247.2" id="45,44" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 195.1 237.3 L 195.1 273.2 L 253.4 273.2" id="51,45" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 344.5 193.3 L 344.5 204.1 L 347.8 204.1" id="47,46" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 287.3 177.1 L 287.3 193.3 L 344.5 193.3" id="49,47" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 287.3 177.1 L 287.3 161.0 L 328.1 161.0" id="49,48" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 272.4 201.4 L 272.4 177.1 L 287.3 177.1" id="50,49" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 195.1 237.3 L 195.1 201.4 L 272.4 201.4" id="51,50" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 134.2 292.5 L 134.2 237.3 L 195.1 237.3" id="52,51" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 125.4 359.8 L 125.4 292.5 L 134.2 292.5" id="53,52" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path><path d="M 51.0 447.2 L 51.0 359.8 L 125.4 359.8" id="54,53" style="stroke:rgb(10.6%,62.0%,46.7%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(489.799,541.814)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(489.799,527.442)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(489.799,513.07)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(489.799,498.698)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(489.799,484.326)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(489.799,469.954)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(489.799,455.582)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(489.799,441.21)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(489.799,426.838)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(489.799,412.466)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(489.799,398.094)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(489.799,383.722)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(489.799,369.35)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(489.799,354.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(489.799,340.606)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(489.799,326.234)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(489.799,311.862)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(489.799,297.49)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(489.799,283.117)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(489.799,268.745)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(489.799,254.373)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(489.799,240.001)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(489.799,225.629)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(489.799,211.257)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(489.799,196.885)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(489.799,182.513)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(489.799,168.141)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(489.799,153.769)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="tf313fd78292f40cf99aa846e22100293" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(489.799,541.814)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(489.799,527.442)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,513.07)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,498.698)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,484.326)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,469.954)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,455.582)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,441.21)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,426.838)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,412.466)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,398.094)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,383.722)"><circle r="5.0"></circle></g><g id="Mark-12" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,369.35)"><circle r="5.0"></circle></g><g id="Mark-13" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,354.978)"><circle r="5.0"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,340.606)"><circle r="5.0"></circle></g><g id="Mark-15" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,326.234)"><circle r="5.0"></circle></g><g id="Mark-16" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,311.862)"><circle r="5.0"></circle></g><g id="Mark-17" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,297.49)"><circle r="5.0"></circle></g><g id="Mark-18" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,283.117)"><circle r="5.0"></circle></g><g id="Mark-19" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,268.745)"><circle r="5.0"></circle></g><g id="Mark-20" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,254.373)"><circle r="5.0"></circle></g><g id="Mark-21" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,240.001)"><circle r="5.0"></circle></g><g id="Mark-22" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,225.629)"><circle r="5.0"></circle></g><g id="Mark-23" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,211.257)"><circle r="5.0"></circle></g><g id="Mark-24" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,196.885)"><circle r="5.0"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,182.513)"><circle r="5.0"></circle></g><g id="Mark-26" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(489.799,168.141)"><circle r="5.0"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(489.799,153.769)"><circle r="5.0"></circle></g></g><g id="t7f0131e13ce64cd9bbb42eca7ebec89a" class="toytree-Annotation-Legend" transform="translate(244.10399455405636,72.3690836488806)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.294999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="tebc51aa5dbe248f8bc5b13e3f1178aba" class="toytree-Annotation-ColorScale" transform="translate(587.473018117488,153.7690836488806)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tebc51aa5dbe248f8bc5b13e3f1178aba-gradient-0)" x="0" y="0.0" width="12.0" height="388.0451921202058"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="388.0451921202058" x2="17.0" y2="388.0451921202058"></line><g transform="translate(17.0,388.0451921202058)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.7478</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="291.0338940901544" x2="17.0" y2="291.0338940901544"></line><g transform="translate(17.0,291.0338940901544)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.3158</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="194.0225960601029" x2="17.0" y2="194.0225960601029"></line><g transform="translate(17.0,194.0225960601029)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1162</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="97.01129803005148" x2="17.0" y2="97.01129803005148"></line><g transform="translate(17.0,97.01129803005148)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5482</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.9802</text></g><g transform="translate(6.0,-22.4)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-163.37300000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Different preferred liabilities in two environments</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te2ca7ad44e524e809654123de16465ed";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot.coordinates.Axis"] = (
        function(canvas)
        {
            function sign(x)
            {
                return x < 0 ? -1 : x > 0 ? 1 : 0;
            }

            function mix(a, b, amount)
            {
                return ((1.0 - amount) * a) + (amount * b);
            }

            function log(x, base)
            {
                return Math.log(Math.abs(x)) / Math.log(base);
            }

            function in_range(a, x, b)
            {
                var left = Math.min(a, b);
                var right = Math.max(a, b);
                return left <= x && x <= right;
            }

            function inside(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.min, range, segment.range.max))
                        return true;
                }
                return false;
            }

            function to_domain(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.bounds.min, range, segment.range.bounds.max))
                    {
                        if(segment.scale == "linear")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            return mix(segment.domain.min, segment.domain.max, amount)
                        }
                        else if(segment.scale[0] == "log")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            var base = segment.scale[1];
                            return sign(segment.domain.min) * Math.pow(base, mix(log(segment.domain.min, base), log(segment.domain.max, base), amount));
                        }
                    }
                }
            }

            var axes = {};

            function display_coordinates(e)
            {
                var current = canvas.createSVGPoint();
                current.x = e.clientX;
                current.y = e.clientY;

                for(var axis_id in axes)
                {
                    var axis = document.querySelector("#" + axis_id);
                    var coordinates = axis.querySelector(".toyplot-coordinates-Axis-coordinates");
                    if(coordinates)
                    {
                        var projection = axes[axis_id];
                        var local = current.matrixTransform(axis.getScreenCTM().inverse());
                        if(inside(local.x, projection))
                        {
                            var domain = to_domain(local.x, projection);
                            coordinates.style.visibility = "visible";
                            coordinates.setAttribute("transform", "translate(" + local.x + ")");
                            var text = coordinates.querySelector("text");
                            text.textContent = domain.toFixed(2);
                        }
                        else
                        {
                            coordinates.style.visibility= "hidden";
                        }
                    }
                }
            }

            canvas.addEventListener("click", display_coordinates);

            var module = {};
            module.show_coordinates = function(axis_id, projection)
            {
                axes[axis_id] = projection;
            }

            return module;
        })(modules["toyplot/canvas"]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3e9bb5d94d1b4e3ab7dfb99ed7465410",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5476331973918256, "min": -1.5034148959093063}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The edge colors identify the two environments. These are supplied histories, not
inferred shifts. Every nonroot node needs a regime label, including zero-length
edges; labels and optimum keys must match exactly. For fitting separate optima,
contrast uncertainty, and the value of repeated environments, see the
[supplied-regime threshold tutorial](pcm-fit-discrete-threshold-regime.md).

## Prepare category-only observations

The analysis should receive the categories that would have been measured. Keep liabilities and ancestral states in `truth` for later assessment. The selected Series retains the ordered state metadata.


```python
# This is the data object to pass to the threshold fitter.
observed_categories = truth["expression"].iloc[:tree.ntips]
observed_categories.value_counts().reindex(state_labels, fill_value=0)
```




    expression
    low       13
    middle    13
    high       2
    Name: count, dtype: int64



## Fit the ordered observations

Fit the BM threshold model to the selected categories with four chains. Its fixed diffusion of 1 and first cut of 0 match our generating scale. The remaining cut and root liability are estimated from observations. We use the same sampling budget as the [BM fitting tutorial](pcm-fit-discrete-threshold.md); the diagnostic columns determine whether this particular run supports a posterior interpretation.


```python
# The fit receives categories, never the simulated liabilities or ancestors.
threshold_fit = tree.pcm.fit_discrete_threshold_mcmc(
    data=observed_categories, nstates=3,
    nchains=4, nsteps=12000, burnin=3000, seed=923,
)
threshold_fit.parameter_summary[
    ["mean", "lower", "upper", "rhat", "ess_bulk", "status"]
]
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
      <th>lower</th>
      <th>upper</th>
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>status</th>
    </tr>
    <tr>
      <th>quantity</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root_liability</th>
      <td>0.328438</td>
      <td>-0.809990</td>
      <td>1.486445</td>
      <td>1.000971</td>
      <td>3490.387627</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.454396</td>
      <td>0.826284</td>
      <td>2.221599</td>
      <td>1.002266</td>
      <td>1721.259482</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.343723</td>
      <td>-0.190816</td>
      <td>0.798227</td>
      <td>1.002266</td>
      <td>1721.259482</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



The displayed sampled parameters pass their convergence checks in this run. The estimated upper cut has posterior mean about 1.45, compared with the generating value of 0.9, which lies inside its reported interval. The root mean is about 0.33, close to the generating 0.35. Even under the correct model, tip categories need not determine the cut locations precisely. Convergence checks assess the sampling, not whether a posterior mean equals simulation truth.

## From simulated categories to analysis

The [threshold fitting and ancestral reconstruction notebook](pcm-fit-discrete-threshold.md) demonstrates posterior estimation from tip categories, including uncertainty in ancestral liabilities and categories. Use only the observed category column as input. Selecting that column from the returned table preserves its feature metadata, so the threshold fitter can read the state order without a repeated `state_labels` argument. Subset to the tips if those are the observations available in the intended study. The simulated liabilities and internal states are truth with which to evaluate an analysis.

For different biological questions, [ordinary discrete simulation](pcm-simulate-discrete.md) models direct transitions between states, [hidden-state simulation](pcm-simulate-discrete-hidden.md) models changes among unobserved rate regimes, and [correlated-character simulation](pcm-simulate-discrete-correlated.md) models dependence between two binary traits. Choose among them according to the evolutionary process and observations you intend to study.

For repeated recovery experiments, follow [design a simulation study](pcm-simulation-study.md). Retain the generating settings and fitting diagnostics for every replicate.

The call above supplies `data=observed_categories`. Follow the [MCMC diagnostics guide](pcm-fit-discrete-threshold-optimization.md) before interpreting a run with flagged diagnostics. The BM fitter fixes diffusion to 1 and the first cut to 0; those match this example. For other generating scales, compare equivalent normalized parameters rather than raw liability values. Use [single-optimum OU fitting](pcm-fit-discrete-threshold-ou.md) or [supplied-regime OU fitting](pcm-fit-discrete-threshold-regime.md) for the corresponding extensions. A short run without satisfactory diagnostics is not evidence of parameter recovery.

## Validation

Independent Gaussian calculations check liabilities and category probabilities, including joint probabilities inherited through shared branches. Separate studies cover BM and OU, with supplied optima, zero branches, deterministic limits, and category boundaries. Metadata tests follow state order through storage and inference. The evidence concerns the generating process; fitting also requires an identified liability scale and adequate posterior sampling.

Detailed evidence: [confirmation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-threshold-analytic.json); [independent reference](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/run_threshold_analytic.py); [regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_threshold_analytic.py); [saved results](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-threshold-ou-analytic.json).

## References

- Felsenstein, J. (2005). [Using the quantitative genetic threshold model for inferences between and within species](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569509/). *Philosophical Transactions of the Royal Society B*, 360, 1427–1434. Evolutionary interpretation of continuous liabilities underlying discrete characters.
- Felsenstein, J. (2012). [A comparative method for both discrete and continuous characters using the threshold model](https://doi.org/10.1086/663681). *The American Naturalist*, 179, 145–156. Comparative inference using evolving liabilities.
- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Ordered-state ancestral reconstruction through latent liabilities.
- Butler, M. A. and King, A. A. (2004). [Phylogenetic comparative analysis: a modeling approach for adaptive evolution](https://doi.org/10.1086/426002). *The American Naturalist*, 164, 683–695.
