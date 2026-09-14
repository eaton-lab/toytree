<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate threshold characters

Some discrete traits describe degrees of an underlying continuous tendency: absent versus present, or low, intermediate, and high expression. A **threshold model** represents that tendency as a continuous *liability*, with category boundaries placed along its axis. It is useful when an ordered character could arise from continuous evolutionary change, and when we want simulated data with which to study category frequencies or ancestral reconstruction. The evolutionary use of this model builds on [Felsenstein (2005, 2012)](#references).

`simulate_discrete_threshold_trait` evolves a Brownian liability on the tree and returns both its value and its category at each node. We will first explain the liability model, then visualize a three-category simulation, reduce it to a binary trait, and examine how root position and diffusion affect the observations. The [threshold inference page](pcm-fit-discrete-threshold.md) uses categories like these to estimate model parameters and ancestral states.

## A quick example

The required model argument is `thresholds`. A single cut at zero divides the liability into two states: values below zero and values at or above zero.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

# This example tree has a crown age of 1.5 million years.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=28,
    crown_age=1.5,
    seed=921,
)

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
| `state_names` | Unique labels in their intended order. The default is integers `0, 1, ...`; the order is retained even if a category is absent from a realization. |
| `name` | Category column name, default `"X"`. The liability column is named `"X_liability"`, or the corresponding name with `_liability` appended. |
| `tips_only` | Default `False` retains all nodes. `True` restricts the returned rows to tips. |
| `inplace` | Default `False` returns data without storing features. `True` also stores both columns on the tree; storing tips only leaves internal values missing. |
| `seed` | An integer repeats the same realization. Reusing a NumPy Generator produces successive realizations; independent child seeds are useful for replicate studies. |

Branch lengths must be finite and nonnegative. A zero-length branch copies its parent's liability and category exactly. Trees need not be ultrametric and can have polytomies. On a non-ultrametric tree, tips have experienced different total durations of liability evolution. This method currently uses BM liabilities and generates node values; it does not return complete paths or threshold-crossing times.

## Three ordered categories on a tree

Imagine that species are scored as having low, middle, or high expression of a character. We choose a root liability of 0.35, which lies within the middle category. The upper cut is at 0.9, and `sigma2=1` lets variation accumulate at one liability unit squared per million years. These are illustrative settings, not estimates from a biological dataset.


```python
state_names = ["low", "middle", "high"]
state_colors = {"low": "darkcyan", "middle": "goldenrod", "high": "salmon"}

# Retain the liability as well as the observed category at every node.
truth = tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9],
    root_state=0.35,
    sigma2=1.0,
    state_names=state_names,
    name="expression",
    inplace=True,
    seed=922,
)

# Node colors show categories; tip tiles show the underlying liability.
# The tiles start beyond the tip labels so both remain easy to read.
canvas, axes, mark = tree.draw(
    width=650,
    height=430,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="Ordered expression categories and their liabilities",
)

nodes = tree.annotate.add_node_markers(
    axes,
    size=9,
    color=[state_colors[value] for value in truth.expression],
    mask=False,
)
liability_tiles = tree.annotate.add_tip_tiles(
    axes,
    color=(
        "expression_liability",
        toyplot.color.brewer.map("BlueRed", domain_min=-3, domain_max=1.5),
    ),
    offset=45,
    depth=24,
    style={"stroke": "white", "stroke-width": 1},
)

# Separate keys explain the categorical and continuous encodings.
category_key = tree.annotate.add_legend(
    axes,
    entries=state_colors,
    marker="o",
    side="height-",
    gap=28,
    marker_style={"stroke": "#262626"},
    label="Expression",
)
liability_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes,
    liability_tiles,
    side="height",
    ticks=[-3, -1.5, 0, 1.5],
    label="Liability",
)
```


<div class="toyplot" id="tf50728839e574fc0852a708bc6faa986" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="430.0px" viewBox="0 0 650.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t782e3a4becf044cda6520bd6c7d28079"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="ta2c11508c11246ac884512e802dc362b-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t5bf34590d43548688588d8f77302e7f0"><clipPath id="tc2597251b1b34118b421d6d3b5ed73e5"><rect x="127.44984123572829" y="50.0" width="550.0" height="330.0"></rect></clipPath><g clip-path="url(#tc2597251b1b34118b421d6d3b5ed73e5)"></g><g class="toyplot-coordinates-Axis" id="t5310ade2289f4654a56a66a5dc33e3a2" transform="translate(127.44984123572829,380.0)rotate(-90.0)"><line x1="69.8775039792365" y1="0" x2="300.45179831735146" y2="0" style=""></line><g><line x1="69.8775039792365" y1="0" x2="69.8775039792365" y2="5.0" style=""></line><line x1="146.73560209194147" y1="0" x2="146.73560209194147" y2="5.0" style=""></line><line x1="223.59370020464644" y1="0" x2="223.59370020464644" y2="5.0" style=""></line><line x1="300.45179831735146" y1="0" x2="300.45179831735146" y2="5.0" style=""></line></g><g><g transform="translate(69.8775039792365,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(146.73560209194147,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(223.59370020464644,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(300.45179831735146,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t180aaa11a89c4d59be998ca0150bc257"><clipPath id="t90b28182595b4ab9af41cf7cfd731323"><rect x="35.0" y="35.0" width="580.0" height="360.0"></rect></clipPath><g clip-path="url(#t90b28182595b4ab9af41cf7cfd731323)"><g class="toytree-Annotation-TipTiles" id="tb853c50c687248e7b691344162bc74d6" style="stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"><path id="TipTile-0" d="M 142.81655 355.1225 L 156.48313 355.1225 L 156.48313 379.1225 L 142.81655 379.1225 Z" style="fill:rgb(79.0%,27.8%,25.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-1" d="M 156.48313 355.1225 L 170.14972 355.1225 L 170.14972 379.1225 L 156.48313 379.1225 Z" style="fill:rgb(53.1%,4.1%,14.2%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-2" d="M 170.14972 355.1225 L 183.81631 355.1225 L 183.81631 379.1225 L 170.14972 379.1225 Z" style="fill:rgb(91.6%,55.2%,43.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-3" d="M 183.81631 355.1225 L 197.4829 355.1225 L 197.4829 379.1225 L 183.81631 379.1225 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-4" d="M 197.4829 355.1225 L 211.14948 355.1225 L 211.14948 379.1225 L 197.4829 379.1225 Z" style="fill:rgb(99.1%,86.2%,78.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-5" d="M 211.14948 355.1225 L 224.81607 355.1225 L 224.81607 379.1225 L 211.14948 379.1225 Z" style="fill:rgb(95.8%,65.6%,52.1%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-6" d="M 224.81607 355.1225 L 238.48266 355.1225 L 238.48266 379.1225 L 224.81607 379.1225 Z" style="fill:rgb(61.0%,79.2%,88.1%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-7" d="M 238.48266 355.1225 L 252.14924 355.1225 L 252.14924 379.1225 L 238.48266 379.1225 Z" style="fill:rgb(75.8%,21.4%,22.5%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-8" d="M 252.14924 355.1225 L 265.81583 355.1225 L 265.81583 379.1225 L 252.14924 379.1225 Z" style="fill:rgb(95.5%,64.4%,50.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-9" d="M 265.81583 355.1225 L 279.48242 355.1225 L 279.48242 379.1225 L 265.81583 379.1225 Z" style="fill:rgb(91.2%,54.4%,43.1%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-10" d="M 279.48242 355.1225 L 293.14901 355.1225 L 293.14901 379.1225 L 279.48242 379.1225 Z" style="fill:rgb(93.9%,60.5%,47.8%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-11" d="M 293.14901 355.1225 L 306.81559 355.1225 L 306.81559 379.1225 L 293.14901 379.1225 Z" style="fill:rgb(75.8%,21.3%,22.5%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-12" d="M 306.81559 355.1225 L 320.48218 355.1225 L 320.48218 379.1225 L 306.81559 379.1225 Z" style="fill:rgb(89.5%,50.4%,40.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-13" d="M 320.48218 355.1225 L 334.14877 355.1225 L 334.14877 379.1225 L 320.48218 379.1225 Z" style="fill:rgb(70.4%,83.9%,90.8%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-14" d="M 334.14877 355.1225 L 347.81535 355.1225 L 347.81535 379.1225 L 334.14877 379.1225 Z" style="fill:rgb(88.8%,93.0%,95.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-15" d="M 347.81535 355.1225 L 361.48194 355.1225 L 361.48194 379.1225 L 347.81535 379.1225 Z" style="fill:rgb(55.3%,76.0%,86.4%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-16" d="M 361.48194 355.1225 L 375.14853 355.1225 L 375.14853 379.1225 L 361.48194 379.1225 Z" style="fill:rgb(84.6%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-17" d="M 375.14853 355.1225 L 388.81512 355.1225 L 388.81512 379.1225 L 375.14853 379.1225 Z" style="fill:rgb(9.9%,34.1%,59.2%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-18" d="M 388.81512 355.1225 L 402.4817 355.1225 L 402.4817 379.1225 L 388.81512 379.1225 Z" style="fill:rgb(16.7%,45.0%,70.0%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-19" d="M 402.4817 355.1225 L 416.14829 355.1225 L 416.14829 379.1225 L 402.4817 379.1225 Z" style="fill:rgb(32.8%,61.8%,78.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-20" d="M 416.14829 355.1225 L 429.81488 355.1225 L 429.81488 379.1225 L 416.14829 379.1225 Z" style="fill:rgb(96.5%,69.7%,57.3%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-21" d="M 429.81488 355.1225 L 443.48146 355.1225 L 443.48146 379.1225 L 429.81488 379.1225 Z" style="fill:rgb(87.5%,45.9%,36.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-22" d="M 443.48146 355.1225 L 457.14805 355.1225 L 457.14805 379.1225 L 443.48146 379.1225 Z" style="fill:rgb(91.4%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-23" d="M 457.14805 355.1225 L 470.81464 355.1225 L 470.81464 379.1225 L 457.14805 379.1225 Z" style="fill:rgb(86.4%,43.3%,34.6%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-24" d="M 470.81464 355.1225 L 484.48123 355.1225 L 484.48123 379.1225 L 470.81464 379.1225 Z" style="fill:rgb(99.1%,84.9%,76.8%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-25" d="M 484.48123 355.1225 L 498.14781 355.1225 L 498.14781 379.1225 L 484.48123 379.1225 Z" style="fill:rgb(55.1%,4.7%,14.5%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-26" d="M 498.14781 355.1225 L 511.8144 355.1225 L 511.8144 379.1225 L 498.14781 379.1225 Z" style="fill:rgb(75.0%,19.8%,21.8%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-27" d="M 511.8144 355.1225 L 525.48099 355.1225 L 525.48099 379.1225 L 511.8144 379.1225 Z" style="fill:rgb(97.2%,73.5%,62.2%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"></path></g><g class="toytree-mark-Toytree" id="t7e4c8d8f8337434b9d4807270806ffa3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 156.5 273.0 L 149.6 273.0 L 149.6 310.1" id="28,0" style=""></path><path d="M 156.5 273.0 L 163.3 273.0 L 163.3 310.1" id="28,1" style=""></path><path d="M 196.6 172.1 L 177.0 172.1 L 177.0 310.1" id="32,2" style=""></path><path d="M 200.9 223.5 L 190.6 223.5 L 190.6 310.1" id="30,3" style=""></path><path d="M 211.1 252.7 L 204.3 252.7 L 204.3 310.1" id="29,4" style=""></path><path d="M 211.1 252.7 L 218.0 252.7 L 218.0 310.1" id="29,5" style=""></path><path d="M 216.3 184.2 L 231.6 184.2 L 231.6 310.1" id="31,6" style=""></path><path d="M 252.1 202.4 L 245.3 202.4 L 245.3 310.1" id="33,7" style=""></path><path d="M 252.1 202.4 L 259.0 202.4 L 259.0 310.1" id="33,8" style=""></path><path d="M 279.5 305.1 L 272.6 305.1 L 272.6 310.1" id="35,9" style=""></path><path d="M 279.5 305.1 L 286.3 305.1 L 286.3 310.1" id="35,10" style=""></path><path d="M 306.8 274.1 L 300.0 274.1 L 300.0 310.1" id="36,11" style=""></path><path d="M 306.8 274.1 L 313.6 274.1 L 313.6 310.1" id="36,12" style=""></path><path d="M 334.1 306.7 L 327.3 306.7 L 327.3 310.1" id="39,13" style=""></path><path d="M 334.1 306.7 L 341.0 306.7 L 341.0 310.1" id="39,14" style=""></path><path d="M 361.5 270.2 L 354.6 270.2 L 354.6 310.1" id="40,15" style=""></path><path d="M 361.5 270.2 L 368.3 270.2 L 368.3 310.1" id="40,16" style=""></path><path d="M 388.8 297.4 L 382.0 297.4 L 382.0 310.1" id="41,17" style=""></path><path d="M 388.8 297.4 L 395.6 297.4 L 395.6 310.1" id="41,18" style=""></path><path d="M 399.1 285.1 L 409.3 285.1 L 409.3 310.1" id="42,19" style=""></path><path d="M 429.8 259.8 L 423.0 259.8 L 423.0 310.1" id="44,20" style=""></path><path d="M 429.8 259.8 L 436.6 259.8 L 436.6 310.1" id="44,21" style=""></path><path d="M 473.4 195.9 L 450.3 195.9 L 450.3 310.1" id="50,22" style=""></path><path d="M 470.8 235.5 L 464.0 235.5 L 464.0 310.1" id="46,23" style=""></path><path d="M 470.8 235.5 L 477.6 235.5 L 477.6 310.1" id="46,24" style=""></path><path d="M 481.1 233.8 L 491.3 233.8 L 491.3 310.1" id="47,25" style=""></path><path d="M 511.8 225.1 L 505.0 225.1 L 505.0 310.1" id="48,26" style=""></path><path d="M 511.8 225.1 L 518.6 225.1 L 518.6 310.1" id="48,27" style=""></path><path d="M 239.6 79.5 L 156.5 79.5 L 156.5 273.0" id="54,28" style=""></path><path d="M 200.9 223.5 L 211.1 223.5 L 211.1 252.7" id="30,29" style=""></path><path d="M 216.3 184.2 L 200.9 184.2 L 200.9 223.5" id="31,30" style=""></path><path d="M 196.6 172.1 L 216.3 172.1 L 216.3 184.2" id="32,31" style=""></path><path d="M 224.4 150.4 L 196.6 150.4 L 196.6 172.1" id="34,32" style=""></path><path d="M 224.4 150.4 L 252.1 150.4 L 252.1 202.4" id="34,33" style=""></path><path d="M 258.8 149.0 L 224.4 149.0 L 224.4 150.4" id="38,34" style=""></path><path d="M 293.1 191.8 L 279.5 191.8 L 279.5 305.1" id="37,35" style=""></path><path d="M 293.1 191.8 L 306.8 191.8 L 306.8 274.1" id="37,36" style=""></path><path d="M 258.8 149.0 L 293.1 149.0 L 293.1 191.8" id="38,37" style=""></path><path d="M 322.7 118.7 L 258.8 118.7 L 258.8 149.0" id="53,38" style=""></path><path d="M 386.7 123.3 L 334.1 123.3 L 334.1 306.7" id="52,39" style=""></path><path d="M 380.3 264.7 L 361.5 264.7 L 361.5 270.2" id="43,40" style=""></path><path d="M 399.1 285.1 L 388.8 285.1 L 388.8 297.4" id="42,41" style=""></path><path d="M 380.3 264.7 L 399.1 264.7 L 399.1 285.1" id="43,42" style=""></path><path d="M 405.0 185.9 L 380.3 185.9 L 380.3 264.7" id="45,43" style=""></path><path d="M 405.0 185.9 L 429.8 185.9 L 429.8 259.8" id="45,44" style=""></path><path d="M 439.2 155.3 L 405.0 155.3 L 405.0 185.9" id="51,45" style=""></path><path d="M 481.1 233.8 L 470.8 233.8 L 470.8 235.5" id="47,46" style=""></path><path d="M 496.4 203.7 L 481.1 203.7 L 481.1 233.8" id="49,47" style=""></path><path d="M 496.4 203.7 L 511.8 203.7 L 511.8 225.1" id="49,48" style=""></path><path d="M 473.4 195.9 L 496.4 195.9 L 496.4 203.7" id="50,49" style=""></path><path d="M 439.2 155.3 L 473.4 155.3 L 473.4 195.9" id="51,50" style=""></path><path d="M 386.7 123.3 L 439.2 123.3 L 439.2 155.3" id="52,51" style=""></path><path d="M 322.7 118.7 L 386.7 118.7 L 386.7 123.3" id="53,52" style=""></path><path d="M 239.6 79.5 L 322.7 79.5 L 322.7 118.7" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(149.65,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(163.316,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(176.983,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(190.65,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(204.316,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(217.983,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(231.649,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(245.316,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(258.983,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(272.649,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(286.316,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(299.982,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(313.649,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(327.315,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(340.982,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(354.649,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(368.315,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(381.982,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(395.648,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(409.315,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(422.982,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(436.648,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(450.315,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(463.981,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(477.648,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(491.315,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(504.981,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(518.648,310.122)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="tc19f29685c984989b9dff48c6fa0bba7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(149.65,310.122)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(163.316,310.122)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(176.983,310.122)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(190.65,310.122)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(204.316,310.122)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(217.983,310.122)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(231.649,310.122)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(245.316,310.122)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(258.983,310.122)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(272.649,310.122)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(286.316,310.122)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(299.982,310.122)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(313.649,310.122)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(327.315,310.122)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(340.982,310.122)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(354.649,310.122)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(368.315,310.122)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(381.982,310.122)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(395.648,310.122)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(409.315,310.122)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(422.982,310.122)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(436.648,310.122)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(450.315,310.122)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(463.981,310.122)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(477.648,310.122)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(491.315,310.122)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(504.981,310.122)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(518.648,310.122)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(156.483,273.039)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(211.149,252.684)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(200.9,223.549)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(216.274,184.239)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(196.629,172.103)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(252.149,202.402)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(224.389,150.393)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(279.482,305.111)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(306.816,274.097)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(293.149,191.81)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(258.769,148.989)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(334.149,306.715)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(361.482,270.173)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(388.815,297.444)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(399.065,285.074)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(380.273,264.712)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(429.815,259.843)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(405.044,185.91)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(470.815,235.485)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(481.065,233.791)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(511.814,225.139)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(496.439,203.705)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(473.377,195.899)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(439.211,155.286)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(386.68,123.267)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(322.724,118.665)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(239.604,79.5482)"><circle r="4.5"></circle></g></g><g id="t2f3a08ce7f1f4ac2b4ed558882c9bdcb" class="toytree-Annotation-Legend" transform="translate(55.683841235728295,176.43534885170604)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.419999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="ta2c11508c11246ac884512e802dc362b" class="toytree-Annotation-ColorScale" transform="translate(557.5216939817641,79.54820168264854)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#ta2c11508c11246ac884512e802dc362b-gradient-0)" x="0" y="0.0" width="12.0" height="230.57429433811495"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="230.57429433811495" x2="17.0" y2="230.57429433811495"></line><g transform="translate(17.0,230.57429433811495)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="153.71619622541" x2="17.0" y2="153.71619622541"></line><g transform="translate(17.0,153.71619622541)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.5</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="76.85809811270502" x2="17.0" y2="76.85809811270502"></line><g transform="translate(17.0,76.85809811270502)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(6.0,-22.4)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-166.509" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Ordered expression categories and their liabilities</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t782e3a4becf044cda6520bd6c7d28079";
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
        })(modules["toyplot.coordinates.Axis"],"t5310ade2289f4654a56a66a5dc33e3a2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.6922256886926799, "min": -0.45458777731377037}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Closely related tips often share a category because their liabilities share part of their evolutionary history. Within a category, however, the liabilities can differ substantially. The tiles preserve this continuous information, while the node colors show what would remain if only the ordered categories were recorded.

The next figure places the tip liabilities directly on their scale. Each point is a tip, and each dashed line is a category boundary. A point's horizontal position determines its category; its vertical row simply groups tips by that category.


```python
# Show explicitly where the simulated tip values lie relative to each cut.
tips = truth.iloc[:tree.ntips]
category_positions = tips.expression.map({state: i for i, state in enumerate(state_names)})

canvas = toyplot.Canvas(width=600, height=300)
axes = canvas.cartesian(
    bounds=(85, 555, 50, 230),
    xlabel="Simulated liability",
    label="The same continuous values, divided into categories",
    ymin=-0.4,
    ymax=2.4,
)
axes.y.ticks.locator = toyplot.locator.Explicit(range(3), labels=state_names)
axes.y.ticks.labels.angle = -90
axes.vlines([0.0, 0.9], color="#888888", style={"stroke-dasharray": "4,4"})
axes.scatterplot(
    tips.expression_liability,
    category_positions,
    color=[state_colors[value] for value in tips.expression],
    size=8,
    opacity=0.8,
);
```


<div class="toyplot" id="tdfc5f4b0410b4b50bd12b50608b32686" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="300.0px" viewBox="0 0 600.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9ff5df8b8af64b3f83c8f658ca49730e"><g class="toyplot-coordinates-Cartesian" id="t73f59d4e353643938a342e5e95a72e55"><clipPath id="t21057b06bea14b02808876930cb4738b"><rect x="75.0" y="40.0" width="490.0" height="200.0"></rect></clipPath><g clip-path="url(#t21057b06bea14b02808876930cb4738b)"><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t9ee1ac0655d544f6b79d81da337ec340"><g class="toyplot-Series"><line class="toyplot-Datum" x1="409.90293061431635" x2="409.90293061431635" y1="50.0" y2="230.0" style="opacity:1.0;stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0"></line><line class="toyplot-Datum" x1="507.37380979861126" x2="507.37380979861126" y1="50.0" y2="230.0" style="opacity:1.0;stroke:rgb(53.3%,53.3%,53.3%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Point" id="tad0e651624424f92b0ed94dbde05ae96"><g class="toyplot-Series"><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(491.7997657721573, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.8;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(551.3302217140716, 75.7142857142857)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(443.2699640325187, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(333.47878035361936, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(375.866623237024, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(424.18372283317177, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(238.596893196221, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(502.8829685377643, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(426.7557411379598, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(444.64228596609956, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(433.69147012665127, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(503.0408419888976, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(451.9127228820976, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(257.19375160077675, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.20515759452377, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(228.1306232323907, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(288.6108380626158, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(120.13127311748062, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(147.41834857056665, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(192.80654209488296, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.72402099903337, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(459.9657963235923, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(310.8690906294063, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(464.65874411082825, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(379.63943846203733, 204.28571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.8;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(547.9836439867274, 75.7142857142857)"><circle r="4.0"></circle></g><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(505.74410440301796, 140.0)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:0.8;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(405.91958960779806, 204.28571428571428)"><circle r="4.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t8dcd91f8c9da4d61900581159642c34a" transform="translate(85.0,230.0)translate(0,10.0)"><line x1="35.13127311748061" y1="0" x2="466.3302217140716" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(108.30097687143878,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(216.60195374287755,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(324.90293061431635,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(433.2039074857551,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(235.0,22)"><text x="-51.018" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Simulated liability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tfb259eda5367418dbfd0f09ca0f1c05b" transform="translate(85.0,230.0)rotate(-90.0)translate(0,-10.0)"><line x1="25.71428571428572" y1="0" x2="154.2857142857143" y2="0" style=""></line><g><g transform="translate(25.71428571428572,-6)rotate(90)"><text x="-15.0" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(90.0,-6)rotate(90)"><text x="-29.45" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(154.2857142857143,-6)rotate(90)"><text x="-18.900000000000002" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(320.0,42.0)"><text x="-175.833" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The same continuous values, divided into categories</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tdfc5f4b0410b4b50bd12b50608b32686";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t9ff5df8b8af64b3f83c8f658ca49730e";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tad0e651624424f92b0ed94dbde05ae96","data","point",["x", "y0"],[[0.756196643129623, 1.3058727186518349, 0.30809540580424777, -0.7056644590696359, -0.31427516501255537, 0.13186208131629068, -1.5817589311447136, 0.8585336957193116, 0.1556108819189046, 0.32076677750581484, 0.2196521231805106, 0.8599914245015797, 0.3878985534696514, -1.4100443359325985, -0.9944303009162863, -1.6783995180182238, -1.1199538181052895, -2.6756144392013748, -2.423658489759868, -2.0045653768861453, 0.04451566850075615, 0.4622568249657092, -0.9144316408380184, 0.5055892853257554, -0.27943877355976204, 1.2749720026655256, 0.8849520711384917, -0.03678028695204427], [1.0, 2.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 2.0, 1.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8dcd91f8c9da4d61900581159642c34a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.3397577157399472, "min": -3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 470.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tfb259eda5367418dbfd0f09ca0f1c05b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.4, "min": -0.4}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 180.0, "min": 0.0}, "scale": "linear"}]);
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

canvas, axes, mark = tree.draw(
    width=600,
    height=350,
    layout="d",
    scale_bar=True,
    tip_labels_style={"font-size": 12},
    label="The same liability history observed as a binary trait",
)

binary_nodes = tree.annotate.add_node_markers(
    axes,
    color="detectable",
    size=9,
    mask=False,
)
binary_key = tree.annotate.add_legend_from_annotation_marker(
    axes,
    binary_nodes,
    label="Detectable",
)
```


<div class="toyplot" id="t992f2af90e954bb58f5c4396c776ff8d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="350.0px" viewBox="0 0 600.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t693f162925334bd09a545bf2ac444b13"><g class="toyplot-coordinates-Cartesian" id="td832466f362a467aaa1196fb188fc7aa"><clipPath id="t23fa0045f109442b8d650dab85b5fb47"><rect x="34.96544203299146" y="50.0" width="499.99999999999994" height="250.0"></rect></clipPath><g clip-path="url(#t23fa0045f109442b8d650dab85b5fb47)"></g><g class="toyplot-coordinates-Axis" id="t33cb61bdc15f42a78dd149a2a4dfc883" transform="translate(34.96544203299146,300.0)rotate(-90.0)"><line x1="32.24118670126947" y1="0" x2="244.01833270848434" y2="0" style=""></line><g><line x1="32.24118670126947" y1="0" x2="32.24118670126947" y2="5.0" style=""></line><line x1="102.83356870367443" y1="0" x2="102.83356870367443" y2="5.0" style=""></line><line x1="173.42595070607936" y1="0" x2="173.42595070607936" y2="5.0" style=""></line><line x1="244.01833270848434" y1="0" x2="244.01833270848434" y2="5.0" style=""></line></g><g><g transform="translate(32.24118670126947,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(102.83356870367443,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(173.42595070607936,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(244.01833270848434,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1a1b775442ff4029971180298e998045"><clipPath id="t04bdef8c633646bb9ea8a6bfb352bf1b"><rect x="35.0" y="35.0" width="530.0" height="280.0"></rect></clipPath><g clip-path="url(#t04bdef8c633646bb9ea8a6bfb352bf1b)"><g class="toytree-mark-Toytree" id="t0a79b71b21bd471784511e77582d5252"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 64.8 233.7 L 57.2 233.7 L 57.2 267.8" id="28,0" style=""></path><path d="M 64.8 233.7 L 72.4 233.7 L 72.4 267.8" id="28,1" style=""></path><path d="M 109.4 141.0 L 87.6 141.0 L 87.6 267.8" id="32,2" style=""></path><path d="M 114.2 188.2 L 102.8 188.2 L 102.8 267.8" id="30,3" style=""></path><path d="M 125.6 215.0 L 118.0 215.0 L 118.0 267.8" id="29,4" style=""></path><path d="M 125.6 215.0 L 133.2 215.0 L 133.2 267.8" id="29,5" style=""></path><path d="M 131.3 152.1 L 148.4 152.1 L 148.4 267.8" id="31,6" style=""></path><path d="M 171.2 168.8 L 163.6 168.8 L 163.6 267.8" id="33,7" style=""></path><path d="M 171.2 168.8 L 178.8 168.8 L 178.8 267.8" id="33,8" style=""></path><path d="M 201.5 263.2 L 193.9 263.2 L 193.9 267.8" id="35,9" style=""></path><path d="M 201.5 263.2 L 209.1 263.2 L 209.1 267.8" id="35,10" style=""></path><path d="M 231.9 234.7 L 224.3 234.7 L 224.3 267.8" id="36,11" style=""></path><path d="M 231.9 234.7 L 239.5 234.7 L 239.5 267.8" id="36,12" style=""></path><path d="M 262.3 264.6 L 254.7 264.6 L 254.7 267.8" id="39,13" style=""></path><path d="M 262.3 264.6 L 269.9 264.6 L 269.9 267.8" id="39,14" style=""></path><path d="M 292.7 231.1 L 285.1 231.1 L 285.1 267.8" id="40,15" style=""></path><path d="M 292.7 231.1 L 300.3 231.1 L 300.3 267.8" id="40,16" style=""></path><path d="M 323.1 256.1 L 315.5 256.1 L 315.5 267.8" id="41,17" style=""></path><path d="M 323.1 256.1 L 330.7 256.1 L 330.7 267.8" id="41,18" style=""></path><path d="M 334.5 244.8 L 345.9 244.8 L 345.9 267.8" id="42,19" style=""></path><path d="M 368.7 221.6 L 361.1 221.6 L 361.1 267.8" id="44,20" style=""></path><path d="M 368.7 221.6 L 376.3 221.6 L 376.3 267.8" id="44,21" style=""></path><path d="M 417.2 162.8 L 391.5 162.8 L 391.5 267.8" id="50,22" style=""></path><path d="M 414.3 199.2 L 406.7 199.2 L 406.7 267.8" id="46,23" style=""></path><path d="M 414.3 199.2 L 421.9 199.2 L 421.9 267.8" id="46,24" style=""></path><path d="M 425.7 197.7 L 437.1 197.7 L 437.1 267.8" id="47,25" style=""></path><path d="M 459.9 189.7 L 452.3 189.7 L 452.3 267.8" id="48,26" style=""></path><path d="M 459.9 189.7 L 467.5 189.7 L 467.5 267.8" id="48,27" style=""></path><path d="M 157.2 56.0 L 64.8 56.0 L 64.8 233.7" id="54,28" style=""></path><path d="M 114.2 188.2 L 125.6 188.2 L 125.6 215.0" id="30,29" style=""></path><path d="M 131.3 152.1 L 114.2 152.1 L 114.2 188.2" id="31,30" style=""></path><path d="M 109.4 141.0 L 131.3 141.0 L 131.3 152.1" id="32,31" style=""></path><path d="M 140.3 121.1 L 109.4 121.1 L 109.4 141.0" id="34,32" style=""></path><path d="M 140.3 121.1 L 171.2 121.1 L 171.2 168.8" id="34,33" style=""></path><path d="M 178.5 119.8 L 140.3 119.8 L 140.3 121.1" id="38,34" style=""></path><path d="M 216.7 159.1 L 201.5 159.1 L 201.5 263.2" id="37,35" style=""></path><path d="M 216.7 159.1 L 231.9 159.1 L 231.9 234.7" id="37,36" style=""></path><path d="M 178.5 119.8 L 216.7 119.8 L 216.7 159.1" id="38,37" style=""></path><path d="M 249.6 91.9 L 178.5 91.9 L 178.5 119.8" id="53,38" style=""></path><path d="M 320.8 96.1 L 262.3 96.1 L 262.3 264.6" id="52,39" style=""></path><path d="M 313.6 226.1 L 292.7 226.1 L 292.7 231.1" id="43,40" style=""></path><path d="M 334.5 244.8 L 323.1 244.8 L 323.1 256.1" id="42,41" style=""></path><path d="M 313.6 226.1 L 334.5 226.1 L 334.5 244.8" id="43,42" style=""></path><path d="M 341.2 153.7 L 313.6 153.7 L 313.6 226.1" id="45,43" style=""></path><path d="M 341.2 153.7 L 368.7 153.7 L 368.7 221.6" id="45,44" style=""></path><path d="M 379.2 125.5 L 341.2 125.5 L 341.2 153.7" id="51,45" style=""></path><path d="M 425.7 197.7 L 414.3 197.7 L 414.3 199.2" id="47,46" style=""></path><path d="M 442.8 170.0 L 425.7 170.0 L 425.7 197.7" id="49,47" style=""></path><path d="M 442.8 170.0 L 459.9 170.0 L 459.9 189.7" id="49,48" style=""></path><path d="M 417.2 162.8 L 442.8 162.8 L 442.8 170.0" id="50,49" style=""></path><path d="M 379.2 125.5 L 417.2 125.5 L 417.2 162.8" id="51,50" style=""></path><path d="M 320.8 96.1 L 379.2 96.1 L 379.2 125.5" id="52,51" style=""></path><path d="M 249.6 91.9 L 320.8 91.9 L 320.8 96.1" id="53,52" style=""></path><path d="M 157.2 56.0 L 249.6 56.0 L 249.6 91.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1654,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(72.3635,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(87.5616,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(102.76,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(117.958,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(133.156,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(148.354,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(163.552,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(178.75,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(193.948,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(209.146,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(224.344,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(239.542,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(254.741,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(269.939,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(285.137,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(300.335,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(315.533,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(330.731,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(345.929,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(361.127,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(376.325,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(391.523,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(406.721,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(421.92,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(437.118,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(452.316,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(467.514,267.759)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="t6077c441a3ba485a81520c9f8a27aded" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(57.1654,267.759)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(72.3635,267.759)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(87.5616,267.759)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(102.76,267.759)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(117.958,267.759)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(133.156,267.759)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(148.354,267.759)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(163.552,267.759)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(178.75,267.759)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(193.948,267.759)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(209.146,267.759)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(224.344,267.759)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(239.542,267.759)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(254.741,267.759)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(269.939,267.759)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(285.137,267.759)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(300.335,267.759)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(315.533,267.759)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(330.731,267.759)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(345.929,267.759)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(361.127,267.759)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(376.325,267.759)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(391.523,267.759)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(406.721,267.759)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(421.92,267.759)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(437.118,267.759)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(452.316,267.759)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(467.514,267.759)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(64.7645,233.698)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(125.557,215.003)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(114.158,188.243)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(131.256,152.137)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(109.409,140.991)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(171.151,168.82)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(140.28,121.051)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(201.547,263.156)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(231.943,234.67)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(216.745,159.091)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(178.513,119.761)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(262.34,264.629)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(292.736,231.066)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(323.132,256.114)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(334.531,244.752)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(313.633,226.05)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(368.726,221.578)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(341.18,153.672)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(414.321,199.206)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(425.719,197.65)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(459.915,189.704)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(442.817,170.016)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(417.17,162.847)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(379.175,125.545)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0" transform="translate(320.757,96.1368)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(249.635,91.9092)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0" transform="translate(157.2,55.9817)"><circle r="4.5"></circle></g></g><g id="tc7ea240fc1944e95b81278d3a39fa3c7" class="toytree-Annotation-Legend" transform="translate(491.4208197968798,154.6702402951231)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(60.0%,83.5%,58.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">absent</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,34.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">present</text></g><g transform="translate(28.635,-15.2)"><text x="-30.342000000000002" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Detectable</text></g></g></g><g transform="translate(300.0,42.0)"><text x="-170.40099999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The same liability history observed as a binary trait</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t693f162925334bd09a545bf2ac444b13";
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
        })(modules["toyplot.coordinates.Axis"],"t33cb61bdc15f42a78dd149a2a4dfc883",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5423676544256, "min": -0.22836165735398384}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The binary observation cannot distinguish a lineage just above zero from one with a much higher liability. This is useful when the observed character really is binary, but discards information when finer categories are available. To generate a new independent binary dataset directly, call `simulate_discrete_threshold_trait(thresholds=[0], state_names=["absent", "present"], ...)`.

## Root position and diffusion affect category probabilities

Starting closer to a boundary makes it easier to reach the adjacent category. Greater diffusion spreads descendant liabilities farther from their starting value, increasing access to more distant intervals. The effect is best interpreted relative to both the cutpoints and the elapsed time.

For a tip at time $t$, liability has mean `root_state` and variance `sigma2 * t`. We can therefore calculate the probability of each category directly from a Normal distribution. Below, all tips are 1.5 Myr from the root. The two panels change diffusion while showing how the expected category probabilities vary with root liability. These are model expectations, so the curves have no simulation noise.


```python
from scipy.stats import norm

root_values = np.linspace(-1.0, 2.0, 201)
time_from_root = 1.5
canvas = toyplot.Canvas(width=650, height=340)

for panel, diffusion in enumerate([0.25, 1.0]):
    axes = canvas.cartesian(
        bounds=(65 + 325 * panel, 290 + 325 * panel, 55, 265),
        xlabel="Root liability",
        ylabel="Category probability" if panel == 0 else None,
        label=f"Diffusion variance rate = {diffusion}",
        ymin=0,
        ymax=1,
    )

    # Interval probabilities follow from the two boundary probabilities.
    sd = np.sqrt(diffusion * time_from_root)
    below_first = norm.cdf((0.0 - root_values) / sd)
    below_second = norm.cdf((0.9 - root_values) / sd)
    probabilities = [below_first, below_second - below_first, 1 - below_second]

    for state, probability in zip(state_names, probabilities):
        axes.plot(root_values, probability, color=state_colors[state], stroke_width=2.5)

    axes.vlines([0.0, 0.9], color="#aaaaaa", style={"stroke-dasharray": "3,3"})
```


<div class="toyplot" id="t557bea4e7ebd484da75cc3d02e04cc9e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="340.0px" viewBox="0 0 650.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf0e0eca800d34bdfa3a9b18ebdaa351f"><g class="toyplot-coordinates-Cartesian" id="tcd4f5be9f8da483bb8b6ea399e4a7aa5"><clipPath id="ta167a856038f4480b4102598da3dc904"><rect x="55.0" y="45.0" width="245.0" height="230.0"></rect></clipPath><g clip-path="url(#ta167a856038f4480b4102598da3dc904)"><g class="toyplot-mark-Plot" style="fill:none" id="ta33f956fd9924eddab545164c3c3a590"><g class="toyplot-Series"><path d="M 65.0 65.75939566027368 L 66.125 66.3112400811312 L 67.25 66.88526005326287 L 68.37500000000001 67.4819885618402 L 69.5 68.1019518976754 L 70.625 68.74566842911052 L 71.75 69.41364734546967 L 72.875 70.10638737481524 L 74.0 70.82437547894932 L 75.125 71.5680855287951 L 76.25 72.33797696348138 L 77.375 73.13449343663366 L 78.5 73.95806145354825 L 79.625 74.80908900308803 L 80.75 75.68796418829105 L 81.875 76.5950538598223 L 83.0 77.53070225652809 L 84.125 78.4952296574638 L 85.25 79.48893104986576 L 86.375 80.5120748176194 L 87.5 81.56490145484184 L 88.625 82.6476223092452 L 89.75 83.76041835997586 L 90.875 84.90343903463594 L 92.0 86.07680107018318 L 93.125 87.28058742237653 L 94.25 88.51484622838373 L 95.375 89.77958982709679 L 96.5 91.07479384160736 L 97.625 92.4003963281826 L 98.75 93.75629699594406 L 99.875 95.14235650129905 L 101.0 96.55839582099414 L 102.125 98.00419570746482 L 103.25 99.47949622993687 L 104.375 100.98399640449728 L 105.5 102.5173539160985 L 106.625 104.07918493518412 L 107.75 105.66906403133507 L 108.875 107.28652418602806 L 110.0 108.93105690627803 L 111.125 110.6021124406004 L 112.25 112.29910009838451 L 113.375 114.02138867341093 L 114.5 115.7683069718808 L 115.625 117.5391444449516 L 116.75 119.33315192539469 L 117.875 121.14954246760789 L 119.0 122.98749228983098 L 120.125 124.84614181702709 L 121.25 126.72459682250891 L 122.375 128.62192966600983 L 123.5 130.5371806255233 L 124.625 132.46935931986795 L 125.74999999999997 134.41744621857652 L 126.875 136.38039423535866 L 127.99999999999999 138.3571304010531 L 129.125 140.3465576116643 L 130.25 142.3475564467724 L 131.375 144.3589870533197 L 132.5 146.37969108950875 L 133.625 148.40849372329825 L 134.75 150.4442056797591 L 135.875 152.48562533134913 L 137.0 154.53154082498682 L 138.125 156.58073223965138 L 139.25 158.63197376810788 L 140.375 160.6840359162566 L 141.5 162.73568771353024 L 142.625 164.78569892771844 L 143.75 166.83284227757767 L 144.875 168.87589563659697 L 146.0 170.9136442213243 L 147.125 172.94488275772486 L 148.25 174.96841761913439 L 149.375 176.98306892948827 L 150.5 178.9876726256528 L 151.625 180.9810824728567 L 152.75 182.96217202741184 L 153.875 184.92983654113502 L 155.0 186.88299480211901 L 156.125 188.82059090676472 L 157.25 190.74159595826654 L 158.375 192.6450096870414 L 159.5 194.5298619889095 L 160.625 196.39521437716215 L 161.75 198.2401613449999 L 162.875 200.06383163517458 L 164.0 201.86538941403856 L 165.125 203.64403534757332 L 166.25 205.39900757734972 L 167.375 207.1295825947557 L 168.49999999999997 208.8350760122093 L 169.625 210.51484323046355 L 170.75 212.16828000149027 L 171.875 213.7948228868123 L 173.0 215.3939496115279 L 174.125 216.96517931463976 L 175.25 218.5080726966611 L 176.375 220.02223206582175 L 177.5 221.50730128453486 L 178.625 222.9629656181109 L 179.75 224.38895148801782 L 180.875 225.78502613228017 L 182.0 227.1509971758918 L 183.125 228.48671211437673 L 184.25 229.79205771387691 L 185.375 231.06695933137016 L 186.49999999999997 232.3113801588251 L 187.625 233.52532039528495 L 188.74999999999997 234.70881635103362 L 189.875 235.86193948814187 L 190.99999999999997 236.9847954018096 L 192.125 238.0775227470225 L 193.25 239.1402921151172 L 194.375 240.17330486490812 L 195.5 241.17679191306453 L 196.62499999999997 242.15101248844357 L 197.75 243.09625285507892 L 198.875 244.012825008505 L 200.0 244.90106535005123 L 201.125 245.76133334368373 L 202.25 246.59401015989283 L 203.375 247.39949731103366 L 204.5 248.17821528241666 L 205.625 248.93060216332393 L 206.75 249.65711228198927 L 207.875 250.35821484843402 L 209.0 251.03439260888877 L 210.125 251.68614051536406 L 211.25 252.31396441375455 L 212.375 252.91837975367332 L 213.5 253.49991032302432 L 214.62499999999997 254.05908701012072 L 215.75 254.59644659595492 L 216.87499999999997 255.11253057902263 L 218.0 255.60788403489528 L 219.12499999999997 256.08305451252625 L 220.25 256.53859096906956 L 221.375 256.9750427447817 L 222.50000000000003 257.39295857937236 L 223.625 257.79288567096717 L 224.74999999999997 258.1753687786471 L 225.875 258.5409493693344 L 227.0 258.89016480960595 L 228.125 259.22354760283224 L 229.25 259.5416246718606 L 230.375 259.84491668729595 L 231.49999999999997 260.1339374412642 L 232.625 260.4091932663933 L 233.75 260.6711824995978 L 234.875 260.92039499011634 L 235.99999999999997 261.1573116511211 L 237.125 261.38240405409937 L 238.25 261.59613406509504 L 239.37499999999997 261.79895352179733 L 240.5 261.99130395037025 L 241.625 262.1736163208327 L 242.75000000000003 262.3463108397262 L 243.875 262.5097967787401 L 244.99999999999997 262.66447233790825 L 246.125 262.8107245419435 L 247.24999999999997 262.948929168236 L 248.375 263.07945070501086 L 249.5 263.20264233811594 L 250.62500000000003 263.3188459648957 L 251.75 263.4283922335974 L 252.87499999999997 263.531600606754 L 254.0 263.62877944699295 L 255.12499999999997 263.72022612372996 L 256.25 263.80622713922367 L 257.375 263.88705827248793 L 258.5 263.96298473958495 L 259.625 264.03426136885395 L 260.75 264.1011327896628 L 261.875 264.16383363331227 L 262.99999999999994 264.222588744759 L 264.125 264.2776134038733 L 265.25 264.32911355499044 L 266.375 264.3772860435662 L 267.5 264.42231885879596 L 268.625 264.46439138111145 L 269.75000000000006 264.50367463351967 L 270.875 264.54033153580417 L 271.99999999999994 264.5745171606642 L 273.125 264.60637899091876 L 274.25 264.63605717696066 L 275.375 264.66368479369777 L 276.49999999999994 264.68938809627207 L 277.625 264.7132867739014 L 278.75 264.7354942012391 L 279.875 264.7561176866989 L 281.0 264.7752587172401 L 282.12499999999994 264.7930131991572 L 283.24999999999994 264.80947169446495 L 284.375 264.82471965251204 L 285.5 264.83883763650374 L 286.625 264.8519015446504 L 287.75 264.86398282570116 L 288.875 264.875148688659 L 290.0 264.88546230650684" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta01514f9eef24027ad4815d549aae997"><g class="toyplot-Series"><path d="M 65.0 254.4419652996767 L 66.125 253.90743355994923 L 67.25 253.35208204796373 L 68.37500000000001 252.77547187738014 L 69.5 252.17717635757904 L 70.625 251.55678246113735 L 71.75 250.91389232387763 L 72.875 250.24812477431072 L 74.0 249.55911688904104 L 75.125 248.8465255704644 L 76.25 248.1100291428471 L 77.375 247.34932896264488 L 78.5 246.5641510386936 L 79.625 245.75424765768938 L 80.75 244.91939901016778 L 81.875 244.05941481199974 L 83.0 243.1741359162364 L 84.125 242.2634359099709 L 85.25 241.3272226907298 L 86.375 240.36544001677245 L 87.5 239.37806902555752 L 88.625 238.3651297145372 L 89.75 237.32668237836018 L 90.875 236.26282899650593 L 92.0 235.1737145653382 L 93.125 234.05952836855082 L 94.25 232.9205051799903 L 95.375 231.75692639287618 L 96.5 230.56912106949815 L 97.625 229.3574669055563 L 98.75 228.12239110342296 L 99.875 226.86437114874178 L 101.0 225.58393548494527 L 102.125 224.28166408046235 L 103.25 222.95818888360617 L 104.375 221.6141941603746 L 105.5 220.25041671066617 L 106.625 218.86764595870872 L 107.75 217.4667239138176 L 108.875 216.04854499794249 L 110.0 214.61405573682936 L 111.125 213.1642543120113 L 112.25 211.70018997125104 L 113.375 210.2229622954861 L 114.5 208.73372032077435 L 115.625 207.23366151419953 L 116.75 205.72403060317512 L 117.875 204.206118258075 L 119.0 202.68125962862126 L 120.125 201.15083273497123 L 121.25 199.61625671496444 L 122.375 198.07898992951317 L 123.5 196.54052792864815 L 124.625 195.00240128125782 L 125.74999999999997 193.46617327208617 L 126.875 191.93343747007623 L 127.99999999999999 190.40581517266332 L 129.125 188.88495273112926 L 130.25 187.37251876262786 L 131.375 185.8702012549748 L 132.5 184.37970457076491 L 133.625 182.90274635783297 L 134.75 181.44105437350376 L 135.875 179.99636323049106 L 137.0 178.57041107268856 L 138.125 177.16493618945913 L 139.25 175.7816735773618 L 140.375 174.4223514585587 L 141.5 173.08868776541908 L 142.625 171.78238660107667 L 143.75 170.50513468590367 L 144.875 169.25859780003668 L 146.0 168.04441723222396 L 147.125 166.8642062453632 L 148.25 165.71954656915665 L 149.375 164.61198493033405 L 150.5 163.54302963087528 L 151.625 162.5141471846071 L 152.75 161.52675902245392 L 153.875 160.58223827648436 L 155.0 159.68190665272283 L 156.125 158.82703140248046 L 157.25 158.01882240170934 L 158.375 157.25842934759453 L 159.5 156.5469390812737 L 160.625 155.88537304521435 L 161.75 155.27468488338383 L 162.875 154.71575819192216 L 164.0 154.2094044275688 L 165.125 153.7563609806093 L 166.25 153.35728941859435 L 167.375 153.01277390654337 L 168.49999999999997 152.72331980878485 L 169.625 152.48935247700126 L 170.75 152.31121622844654 L 171.875 152.18917351768496 L 173.0 152.1234043045706 L 174.125 152.1140056205444 L 175.25 152.16099133467398 L 176.375 152.26429212020628 L 177.5 152.4237556217432 L 178.625 152.63914682248947 L 179.75 152.9101486103667 L 180.875 153.23636254113075 L 182.0 153.61730979598897 L 183.125 154.05243233057482 L 184.25 154.54109421151773 L 185.375 155.08258313623776 L 186.49999999999997 155.67611213100588 L 187.625 156.32082142174212 L 188.74999999999997 157.01578047147527 L 189.875 157.75999017786796 L 190.99999999999997 158.55238522371369 L 192.125 159.39183657284542 L 193.25 160.2771541034593 L 194.375 161.20708937045055 L 195.5 162.18033848798856 L 196.62499999999997 163.19554512322077 L 197.75 164.25130359169347 L 198.875 165.34616204481475 L 200.0 166.47862573945753 L 201.125 167.6471603796145 L 202.25 168.85019551986625 L 203.375 170.08612802031547 L 204.5 171.35332554257016 L 205.625 172.65013007632746 L 206.75 173.97486148611864 L 207.875 175.32582106782255 L 209.0 176.7012951046415 L 210.125 178.09955841235433 L 211.25 179.5188778638231 L 212.375 180.95751588292367 L 213.5 182.41373389829997 L 214.62499999999997 183.88579574760408 L 215.75 185.3719710231795 L 216.87499999999997 186.87053835046558 L 218.0 188.3797885907575 L 219.12499999999997 189.89802796033038 L 220.25 191.42358105834222 L 221.375 192.95479379635333 L 222.50000000000003 194.49003622274665 L 223.625 196.02770523579758 L 224.74999999999997 197.56622717961943 L 225.875 199.10406031770702 L 227.0 200.63969717930345 L 228.125 202.17166677432996 L 229.25 203.6985366731393 L 230.375 205.21891494787866 L 231.49999999999997 206.73145197277435 L 232.625 208.23484208118 L 233.75 209.72782507775193 L 234.875 211.20918760463934 L 235.99999999999997 212.67776436108815 L 237.125 214.13243917636416 L 238.25 215.57214593639523 L 239.37499999999997 216.9958693650149 L 240.5 218.4026456611576 L 241.625 219.79156299380705 L 242.75000000000003 221.1617618569349 L 243.875 222.51243528708167 L 244.99999999999997 223.84282894662658 L 246.125 225.15224107616743 L 247.24999999999997 226.4400223197818 L 248.375 227.7055754272693 L 249.5 228.9483548377759 L 250.62500000000003 230.16786614948106 L 251.75 231.3636654802795 L 252.87499999999997 232.53535872461615 L 254.0 233.68260071183218 L 255.12499999999997 234.805094271555 L 256.25 235.90258921180995 L 257.375 236.9748812156539 L 258.5 238.0218106622246 L 259.625 239.04326137816855 L 260.75 240.03915932545436 L 261.875 241.00947123159585 L 262.99999999999994 241.95420316830558 L 264.125 242.87339908457028 L 265.25 243.76713930008844 L 266.375 244.63553896493877 L 267.5 245.47874649125527 L 268.625 246.29694196257228 L 269.75000000000006 247.09033552637317 L 270.875 247.85916577522943 L 271.99999999999994 248.60369812175242 L 273.125 249.32422317240517 L 274.25 250.02105510502864 L 275.375 250.69453005473625 L 276.49999999999994 251.34500451261664 L 277.625 251.97285374146273 L 278.75 252.5784702125155 L 279.875 253.16226206697442 L 281.0 253.72465160578423 L 282.12499999999994 254.2660738109635 L 283.24999999999994 254.78697490148994 L 284.375 255.2878109265106 L 285.5 255.7690463983916 L 286.625 256.23115296787597 L 287.75 256.6746081433684 L 288.875 257.0998940561227 L 290.0 257.5074962728655" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ted5be759ee544cf0984fdfbab1e6fc4c"><g class="toyplot-Series"><path d="M 65.0 264.7986390400496 L 66.125 264.78132635891956 L 67.25 264.7626578987734 L 68.37500000000001 264.7425395607797 L 69.5 264.7208717447455 L 70.625 264.6975491097521 L 71.75 264.6724603306527 L 72.875 264.6454878508741 L 74.0 264.61650763200964 L 75.125 264.5853889007405 L 76.25 264.55199389367147 L 77.375 264.51617760072145 L 78.5 264.47778750775814 L 79.625 264.4366633392226 L 80.75 264.3926368015412 L 81.875 264.34553132817797 L 83.0 264.2951618272355 L 84.125 264.2413344325653 L 85.25 264.18384625940445 L 86.375 264.12248516560817 L 87.5 264.0570295196007 L 88.625 263.9872479762176 L 89.75 263.91289926166394 L 90.875 263.83373196885816 L 92.0 263.7494843644786 L 93.125 263.6598842090727 L 94.25 263.56464859162594 L 95.375 263.46348378002705 L 96.5 263.3560850888945 L 97.625 263.2421367662611 L 98.75 263.121311900633 L 99.875 262.99327234995917 L 101.0 262.8576686940606 L 102.125 262.7141402120728 L 103.25 262.56231488645693 L 104.375 262.4018094351281 L 105.5 262.2322293732353 L 106.625 262.05316910610713 L 107.75 261.8642120548473 L 108.875 261.6649308160294 L 110.0 261.4548873568926 L 111.125 261.2336332473883 L 112.25 261.00070993036445 L 113.375 260.75564903110296 L 114.5 260.49797270734484 L 115.625 260.2271940408489 L 116.75 259.9428174714302 L 117.875 259.6443392743171 L 119.0 259.33124808154776 L 120.125 259.00302544800167 L 121.25 258.6591464625266 L 122.375 258.29908040447697 L 123.5 257.9222914458286 L 124.625 257.52823939887423 L 125.74999999999997 257.1163805093373 L 126.875 256.6861682945651 L 127.99999999999999 256.2370544262836 L 129.125 255.76848965720643 L 130.25 255.27992479059975 L 131.375 254.7708116917055 L 132.5 254.24060433972633 L 133.625 253.6887599188688 L 134.75 253.11473994673713 L 135.875 252.5180114381598 L 137.0 251.89804810232462 L 138.125 251.2543315708895 L 139.25 250.58635265453034 L 140.375 249.89361262518477 L 141.5 249.1756245210507 L 142.625 248.4319144712049 L 143.75 247.66202303651863 L 144.875 246.86550656336632 L 146.0 246.04193854645177 L 147.125 245.19091099691195 L 148.25 244.31203581170894 L 149.375 243.40494614017769 L 150.5 242.46929774347194 L 151.625 241.5047703425362 L 152.75 240.51106895013424 L 153.875 239.4879251823806 L 155.0 238.43509854515816 L 156.125 237.3523776907548 L 157.25 236.23958164002414 L 158.375 235.09656096536406 L 159.5 233.92319892981683 L 160.625 232.71941257762353 L 161.75 231.48515377161627 L 162.875 230.22041017290326 L 164.0 228.92520615839263 L 165.125 227.5996036718174 L 166.25 226.24370300405596 L 167.375 224.85764349870092 L 168.49999999999997 223.44160417900588 L 169.625 221.99580429253515 L 170.75 220.5205037700632 L 171.875 219.01600359550272 L 173.0 217.4826460839015 L 174.125 215.92081506481588 L 175.25 214.33093596866493 L 176.375 212.71347581397197 L 177.5 211.06894309372194 L 178.625 209.3978875593996 L 179.75 207.7008999016155 L 180.875 205.97861132658912 L 182.0 204.2316930281192 L 183.125 202.4608555550484 L 184.25 200.66684807460533 L 185.375 198.8504575323921 L 186.49999999999997 197.012507710169 L 187.625 195.15385818297293 L 188.74999999999997 193.2754031774911 L 189.875 191.37807033399017 L 190.99999999999997 189.46281937447674 L 192.125 187.53064068013208 L 193.25 185.58255378142348 L 194.375 183.6196057646414 L 195.5 181.6428695989469 L 196.62499999999997 179.65344238833566 L 197.75 177.6524435532276 L 198.875 175.6410129466803 L 200.0 173.62030891049127 L 201.125 171.59150627670175 L 202.25 169.5557943202409 L 203.375 167.51437466865087 L 204.5 165.46845917501318 L 205.625 163.41926776034862 L 206.75 161.36802623189212 L 207.875 159.3159640837434 L 209.0 157.26431228646976 L 210.125 155.2143010722816 L 211.25 153.1671577224223 L 212.375 151.12410436340303 L 213.5 149.0863557786757 L 214.62499999999997 147.05511724227514 L 215.75 145.03158238086561 L 216.87499999999997 143.0169310705118 L 218.0 141.01232737434717 L 219.12499999999997 139.01891752714334 L 220.25 137.0378279725882 L 221.375 135.07016345886498 L 222.50000000000003 133.11700519788096 L 223.625 131.17940909323525 L 224.74999999999997 129.25840404173346 L 225.875 127.35499031295859 L 227.0 125.47013801109051 L 228.125 123.60478562283785 L 229.25 121.7598386550001 L 230.375 119.93616836482539 L 231.49999999999997 118.13461058596144 L 232.625 116.3559646524267 L 233.75 114.60099242265026 L 234.875 112.87041740524428 L 235.99999999999997 111.16492398779071 L 237.125 109.48515676953645 L 238.25 107.83171999850975 L 239.37499999999997 106.20517711318774 L 240.5 104.60605038847211 L 241.625 103.03482068536027 L 242.75000000000003 101.49192730333888 L 243.875 99.97776793417825 L 244.99999999999997 98.49269871546515 L 246.125 97.0370343818891 L 247.24999999999997 95.61104851198222 L 248.375 94.21497386771988 L 249.5 92.8490028241082 L 250.62500000000003 91.51328788562324 L 251.75 90.20794228612307 L 252.87499999999997 88.93304066862984 L 254.0 87.6886198411749 L 255.12499999999997 86.47467960471508 L 256.25 85.29118364896638 L 257.375 84.13806051185816 L 258.5 83.0152045981904 L 259.625 81.92247725297749 L 260.75 80.8597078848828 L 261.875 79.8266951350919 L 262.99999999999994 78.82320808693545 L 264.125 77.84898751155644 L 265.25 76.9037471449211 L 266.375 75.98717499149504 L 267.5 75.09893464994877 L 268.625 74.23866665631624 L 269.75000000000006 73.40598984010714 L 270.875 72.60050268896634 L 271.99999999999994 71.82178471758336 L 273.125 71.06939783667612 L 274.25 70.34288771801073 L 275.375 69.641785151566 L 276.49999999999994 68.96560739111126 L 277.625 68.31385948463593 L 278.75 67.68603558624544 L 279.875 67.08162024632671 L 281.0 66.50008967697568 L 282.12499999999994 65.94091298987924 L 283.24999999999994 65.40355340404508 L 284.375 64.88746942097737 L 285.5 64.39211596510471 L 286.625 63.916945487473726 L 287.75 63.46140903093042 L 288.875 63.0249572552183 L 290.0 62.60704142062765" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:3,3" id="t8c6d835850a04b99bc6818c6d823c621"><g class="toyplot-Series"><line class="toyplot-Datum" x1="140.0" x2="140.0" y1="55.0" y2="265.0" style="opacity:1.0;stroke:rgb(66.7%,66.7%,66.7%);stroke-dasharray:3,3;stroke-opacity:1.0"></line><line class="toyplot-Datum" x1="207.5" x2="207.5" y1="55.0" y2="265.0" style="opacity:1.0;stroke:rgb(66.7%,66.7%,66.7%);stroke-dasharray:3,3;stroke-opacity:1.0"></line></g></g></g><g class="toyplot-coordinates-Axis" id="t157a637e250545e0b9ab3ec2b756622b" transform="translate(65.0,265.0)translate(0,10.0)"><line x1="0" y1="0" x2="225.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(75.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(150.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(225.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(112.5,22)"><text x="-36.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root liability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t6cee7cfe9a404d26a3daf1f2f8c2e281" transform="translate(65.0,265.0)rotate(-90.0)translate(0,-10.0)"><line x1="0.11453769349315608" y1="0" x2="202.39295857937236" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(105.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(210.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(105.0,-22)"><text x="-58.344" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Category probability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(177.5,47.0)"><text x="-97.069" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Diffusion variance rate = 0.25</text></g></g><g class="toyplot-coordinates-Cartesian" id="te3f2e3f32e3c42d1b7d4821f6c546cc2"><clipPath id="t9a4c11b617764aec85be14ee5a9e4596"><rect x="380.0" y="45.0" width="245.0" height="230.0"></rect></clipPath><g clip-path="url(#t9a4c11b617764aec85be14ee5a9e4596)"><g class="toyplot-mark-Plot" style="fill:none" id="tfee81552ca7340d7b9754b2e00e743b6"><g class="toyplot-Series"><path d="M 390.0 98.49269871546515 L 391.125 99.23157641714863 L 392.25 99.9777679341782 L 393.375 100.73123263592647 L 394.5 101.49192730333891 L 395.625 102.25980612344163 L 396.75 103.03482068536027 L 397.87499999999994 103.81691997786699 L 399.0 104.60605038847211 L 400.125 105.40215570407491 L 401.25 106.20517711318769 L 402.37499999999994 107.0150532097451 L 403.5 107.83171999850975 L 404.625 108.65511090208405 L 405.75000000000006 109.48515676953645 L 406.875 110.3217858866488 L 408.0 111.16492398779069 L 409.125 112.01449426942452 L 410.25000000000006 112.8704174052443 L 411.375 113.73261156294895 L 412.5 114.60099242265026 L 413.625 115.47547319691336 L 414.75 116.35596465242668 L 415.875 117.24237513329682 L 417.0 118.13461058596141 L 418.125 119.03257458571323 L 419.25 119.93616836482539 L 420.375 120.84529084226753 L 421.5 121.7598386550001 L 422.625 122.67970619083376 L 423.75 123.60478562283782 L 424.875 124.53496694528172 L 426.0 125.47013801109051 L 427.125 126.4101845707956 L 428.25 127.35499031295859 L 429.375 128.30443690604642 L 430.5 129.25840404173346 L 431.625 130.21676947960492 L 432.75 131.17940909323522 L 433.875 132.14619691761263 L 435.0 133.11700519788099 L 436.125 134.0917044393676 L 437.25 135.07016345886498 L 438.375 136.05224943713324 L 439.5 137.03782797258816 L 440.625 138.02676313613975 L 441.75 139.0189175271433 L 442.875 140.0141523304257 L 444.0 141.01232737434717 L 445.125 142.01330118985845 L 446.25 143.01693107051176 L 447.375 144.02307313338355 L 448.5 145.0315823808656 L 449.625 146.04231276328028 L 450.75 147.05511724227514 L 451.875 148.06984785495084 L 453.0 149.0863557786757 L 454.125 150.1044913965403 L 455.25 151.124104363403 L 456.375 152.14504367247886 L 457.5 153.1671577224223 L 458.625 154.19029438485398 L 459.75 155.21430107228156 L 460.875 156.23902480636426 L 462.0 157.26431228646976 L 463.125 158.29000995847275 L 464.25 159.3159640837434 L 465.375 160.342020808274 L 466.5 161.36802623189212 L 467.625 162.39382647750875 L 468.75 163.41926776034862 L 469.875 164.44419645711167 L 471.0 165.46845917501315 L 472.125 166.49190282065143 L 473.25 167.51437466865087 L 474.375 168.53572243002967 L 475.5 169.55579432024086 L 476.625 170.57443912683607 L 477.75 171.59150627670172 L 478.875 172.60684590281804 L 480.0 173.62030891049122 L 481.125 174.6317470430103 L 482.25 175.6410129466803 L 483.375 176.64796023518429 L 484.5 177.6524435532276 L 485.625 178.65431863941785 L 486.75 179.6534423883357 L 487.87499999999994 180.64967291175185 L 489.0 181.64286959894687 L 490.125 182.63289317609085 L 491.25 183.61960576464136 L 492.375 184.60287093871943 L 493.5 185.58255378142346 L 494.625 186.5585209400425 L 495.75 187.53064068013205 L 496.875 188.49878293841556 L 498.0 189.46281937447674 L 499.125 190.42262342120915 L 500.25 191.37807033399017 L 501.375 192.32903723854778 L 502.5 193.27540317749109 L 503.625 194.21704915547514 L 504.75 195.15385818297293 L 505.875 196.08571531862881 L 507.0 197.01250771016902 L 508.125 197.93412463384544 L 509.25 198.8504575323921 L 510.375 199.7614000514734 L 511.5 200.6668480746053 L 512.625 201.56669975653298 L 513.75 202.4608555550484 L 514.875 203.34921826123391 L 516.0 204.2316930281192 L 517.125 205.10818739773998 L 518.25 205.9786113265891 L 519.375 206.84287720945127 L 520.5 207.7008999016155 L 521.625 208.55259673945898 L 522.75 209.3978875593996 L 523.875 210.23669471521418 L 525.0 211.06894309372194 L 526.125 211.8945601288343 L 527.25 212.7134758139719 L 528.375 213.5256227128542 L 529.5 214.33093596866493 L 530.625 215.1293533116018 L 531.75 215.92081506481586 L 532.875 216.70526414875238 L 534.0 217.4826460839015 L 535.125 218.2529089919724 L 536.25 219.01600359550272 L 537.375 219.7718832159191 L 538.5 220.5205037700631 L 539.625 221.26182376520123 L 540.75 221.99580429253513 L 541.875 222.72240901923385 L 543.0 223.44160417900588 L 544.125 224.15335856123497 L 545.25 224.85764349870092 L 546.375 225.55443285390945 L 547.5 226.24370300405596 L 548.625 226.9254328246485 L 549.75 227.5996036718174 L 550.875 228.26619936333748 L 552.0 228.92520615839263 L 553.125 229.57661273611143 L 554.25 230.2204101729032 L 555.375 230.85659191862584 L 556.5 231.48515377161624 L 557.625 232.1060938526159 L 558.75 232.7194125776235 L 559.875 233.3251126297081 L 561.0 233.92319892981683 L 562.125 234.51367860661082 L 563.25 235.09656096536406 L 564.375 235.67185745596043 L 565.5 236.23958164002414 L 566.625 236.79974915721937 L 567.75 237.3523776907548 L 568.875 237.89748693212982 L 570.0 238.43509854515816 L 571.125 238.96523612930588 L 572.25 239.4879251823806 L 573.375 240.00319306260823 L 574.5 240.51106895013424 L 575.625 241.01158380798654 L 576.75 241.5047703425362 L 577.875 241.99066296349287 L 579.0 242.4692977434719 L 580.125 242.94071237716875 L 581.25 243.40494614017766 L 582.375 243.86203984749014 L 583.5 244.31203581170897 L 584.625 244.7549778010136 L 585.75 245.19091099691195 L 586.875 245.6198819518123 L 588.0 246.04193854645177 L 589.125 246.4571299472134 L 590.25 246.86550656336632 L 591.375 247.267120004262 L 592.5 247.6620230365186 L 593.625 248.0502695412264 L 594.75 248.4319144712049 L 595.875 248.80701380834256 L 597.0 249.17562452105068 L 598.125 249.53780452185913 L 599.25 249.89361262518477 L 600.375 250.24310850530017 L 601.5 250.58635265453034 L 602.625 250.92340634170444 L 603.75 251.2543315708895 L 604.875 251.57919104043083 L 606.0 251.8980481023246 L 607.125 252.2109667219465 L 608.25 252.5180114381598 L 609.375 252.8192473238256 L 610.5 253.11473994673713 L 611.625 253.4045553309984 L 612.75 253.6887599188688 L 613.875 253.96742053309165 L 615.0 254.24060433972633" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t81acf3e1dbcb4339840b299fa6618b5a"><g class="toyplot-Series"><path d="M 390.0 234.19333687078026 L 391.125 233.7654126227522 L 392.25 233.3360915504577 L 393.375 232.90547844547547 L 394.5 232.47368008777235 L 395.625 232.04080521104822 L 396.75 231.6069644662057 L 397.87499999999994 231.17227038295167 L 399.0 230.73683732953862 L 400.125 230.30078147065666 L 401.25 229.86422072348842 L 402.37499999999994 229.42727471194127 L 403.5 228.9900647190736 L 404.625 228.55271363773346 L 405.75000000000006 228.1153459194299 L 406.875 227.67808752146007 L 408.0 227.24106585231644 L 409.125 226.80440971540048 L 410.25000000000006 226.36824925107194 L 411.375 225.9327158770643 L 412.5 225.4979422272985 L 413.625 225.06406208913046 L 414.75 224.63121033906836 L 415.875 224.19952287699834 L 417.0 223.76913655895964 L 418.125 223.34018912851073 L 419.25 222.91281914673104 L 420.375 222.487165920905 L 421.5 222.06336943193534 L 422.625 221.64157026053564 L 423.75 221.22190951225406 L 424.875 220.8045287413804 L 426.0 220.38956987379228 L 427.125 219.97717512879566 L 428.25 219.5674869400189 L 429.375 219.16064787541828 L 430.5 218.75680055645694 L 431.625 218.3560875765191 L 432.75 217.95865141862288 L 433.875 217.56463437249673 L 435.0 217.17417845108537 L 436.125 216.7874253065529 L 437.25 216.40451614585007 L 438.375 216.0255916459165 L 439.5 215.6507918685867 L 440.625 215.28025617527146 L 441.75 214.91412314148653 L 442.875 214.5525304713005 L 444.0 214.19561491177586 L 445.125 213.84351216747572 L 446.25 213.49635681511148 L 447.375 213.1542822184054 L 448.5 212.8174204432426 L 449.625 212.48590217318832 L 450.75 212.15985662544466 L 451.875 211.8394114673231 L 453.0 211.52469273330644 L 454.125 211.21582474277736 L 455.25 210.9129300184861 L 456.375 210.6161292058334 L 457.5 210.32554099304286 L 458.625 210.04128203229465 L 459.75 209.7634668618966 L 460.875 209.49220782956223 L 462.0 209.22761501686915 L 463.125 208.96979616496887 L 464.25 208.71885660161684 L 465.375 208.47489916959302 L 466.5 208.23802415657997 L 467.625 208.00832922656616 L 468.75 207.78590935283904 L 469.875 207.57085675263343 L 471.0 207.36326082349657 L 472.125 207.1632080814326 L 473.25 206.97078210088557 L 474.375 206.7860634566191 L 475.5 206.6091296675498 L 476.625 206.44005514258845 L 477.75 206.27891112854257 L 478.875 206.1257656601309 L 480.0 205.980683512159 L 481.125 205.84372615390305 L 482.25 205.71495170574642 L 483.375 205.59441489811252 L 484.5 205.48216703273383 L 485.625 205.37825594629538 L 486.75 205.2827259764897 L 487.87499999999994 205.1956179305157 L 489.0 205.11696905605322 L 490.125 205.0468130147429 L 491.25 204.98517985819646 L 492.375 204.9320960065623 L 493.5 204.88758422966706 L 494.625 204.8516636307531 L 495.75 204.8243496328265 L 496.875 204.80565396763086 L 498.0 204.79558466725672 L 499.125 204.79414605839574 L 500.25 204.80133875924506 L 501.375 204.81715967906484 L 502.5 204.8416020203899 L 503.625 204.87465528389248 L 504.75 204.91630527589206 L 505.875 204.96653411850437 L 507.0 205.02532026241914 L 508.125 205.09263850229434 L 509.25 205.16845999475117 L 510.375 205.2527522789523 L 511.5 205.34547929974187 L 512.625 205.44660143332547 L 513.75 205.55607551546336 L 514.875 205.6738548721496 L 516.0 205.7998893527464 L 517.125 205.93412536554027 L 518.25 206.07650591568608 L 519.375 206.2269706454996 L 520.5 206.38545587706022 L 521.625 206.55189465708136 L 522.75 206.7262168040034 L 523.875 206.9083489572647 L 525.0 207.09821462870033 L 526.125 207.29573425601967 L 527.25 207.50082525830965 L 528.375 207.71340209351007 L 529.5 207.93337631780483 L 530.625 208.160656646871 L 531.75 208.39514901892755 L 532.875 208.6367566595216 L 534.0 208.8853801479906 L 535.125 209.14091748553633 L 536.25 209.40326416484587 L 537.375 209.67231324119254 L 538.5 209.94795540495005 L 539.625 210.2300790554502 L 540.75 210.51857037611572 L 541.875 210.8133134107958 L 543.0 211.11419014123499 L 544.125 211.42108056560107 L 545.25 211.7338627780008 L 546.375 212.0524130489086 L 547.5 212.3766059064353 L 548.625 212.70631421836177 L 549.75 213.04140927486284 L 550.875 213.3817608718468 L 552.0 213.727237394835 L 553.125 214.0777059033064 L 554.25 214.43303221543243 L 555.375 214.79308099312598 L 556.5 215.15771582733063 L 557.625 215.52679932347493 L 558.75 215.90019318701786 L 559.875 216.2777583090114 L 561.0 216.65935485160662 L 562.125 217.04484233343166 L 563.25 217.434079714768 L 564.375 217.8269254824551 L 565.5 218.22323773445257 L 566.625 218.62287426398984 L 567.75 219.0256926432354 L 568.875 219.43155030641796 L 570.0 219.8403046323329 L 571.125 220.25181302616926 L 572.25 220.66593300059233 L 573.375 221.08252225602058 L 574.5 221.50143876003474 L 575.625 221.92254082585885 L 576.75 222.34568718985588 L 577.875 222.7707370879805 L 579.0 223.19755033113339 L 580.125 223.62598737936418 L 581.25 224.0559094148707 L 582.375 224.48717841374378 L 583.5 224.9196572164103 L 584.625 225.35320959672632 L 585.75 225.7877003296771 L 586.875 226.22299525763896 L 588.0 226.65896135516368 L 589.125 227.0954667922456 L 590.25 227.53238099603328 L 591.375 227.96957471095217 L 592.5 228.40692005720337 L 593.625 228.8442905876079 L 594.75 229.28156134276705 L 595.875 229.7186089045116 L 597.0 230.15531144761425 L 598.125 230.5915487897427 L 599.25 231.02720243963114 L 600.375 231.4621556434522 L 601.5 231.89629342937118 L 602.625 232.32950265026795 L 603.75 232.76167202461323 L 604.875 233.1926921754883 L 606.0 233.6224556677385 L 607.125 234.05085704325472 L 608.25 234.47779285437537 L 609.375 234.90316169540822 L 610.5 235.32686423226875 L 611.625 235.74880323023658 L 612.75 236.16888357983214 L 613.875 236.58701232081782 L 615.0 237.00309866432963" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb4c8bf4d02394dfa9c107c96a4e1660c"><g class="toyplot-Series"><path d="M 390.0 252.31396441375455 L 391.125 252.00301096009918 L 392.25 251.6861405153641 L 393.375 251.36328891859807 L 394.5 251.03439260888877 L 395.625 250.69938866551016 L 396.75 250.35821484843402 L 397.87499999999994 250.01080963918133 L 399.0 249.65711228198927 L 400.125 249.29706282526843 L 401.25 248.93060216332393 L 402.37499999999994 248.55767207831366 L 403.5 248.17821528241666 L 404.625 247.7921754601825 L 405.75000000000006 247.39949731103366 L 406.875 247.00012659189113 L 408.0 246.59401015989286 L 409.125 246.181096015175 L 410.25000000000006 245.76133334368373 L 411.375 245.33467255998676 L 412.5 244.90106535005125 L 413.625 244.46046471395618 L 414.75 244.01282500850496 L 415.875 243.55810198970485 L 417.0 243.09625285507892 L 418.125 242.62723628577604 L 419.25 242.15101248844357 L 420.375 241.66754323682744 L 421.5 241.17679191306453 L 422.625 240.6787235486306 L 423.75 240.17330486490812 L 424.875 239.66050431333787 L 426.0 239.1402921151172 L 427.125 238.61264030040874 L 428.25 238.0775227470225 L 429.375 237.5349152185353 L 430.5 236.9847954018096 L 431.625 236.42714294387596 L 432.75 235.86193948814187 L 433.875 235.28916870989067 L 435.0 234.70881635103365 L 436.125 234.1208702540795 L 437.25 233.52532039528495 L 438.375 232.92215891695025 L 439.5 232.3113801588251 L 440.625 231.6929806885888 L 441.75 231.06695933137016 L 442.875 230.43331719827376 L 444.0 229.79205771387694 L 445.125 229.14318664266582 L 446.25 228.48671211437673 L 447.375 227.82264464821105 L 448.5 227.1509971758918 L 449.625 226.47178506353143 L 450.75 225.7850261322802 L 451.875 225.09074067772607 L 453.0 224.38895148801782 L 454.125 223.6796838606823 L 455.25 222.96296561811093 L 456.375 222.2388271216877 L 457.5 221.50730128453486 L 458.625 220.76842358285137 L 459.75 220.0222320658218 L 460.875 219.2687673640735 L 462.0 218.5080726966611 L 463.125 217.74019387655838 L 464.25 216.96517931463976 L 465.375 216.183080022133 L 466.5 215.3939496115279 L 467.625 214.59784429592509 L 468.75 213.7948228868123 L 469.875 212.98494679025492 L 471.0 212.16828000149027 L 472.125 211.34488909791597 L 473.25 210.51484323046355 L 474.375 209.6782141133512 L 475.5 208.83507601220933 L 476.625 207.98550573057548 L 477.75 207.1295825947557 L 478.875 206.26738843705104 L 480.0 205.39900757734975 L 481.125 204.52452680308667 L 482.25 203.64403534757332 L 483.375 202.7576248667032 L 484.5 201.8653894140386 L 485.625 200.96742541428677 L 486.75 200.0638316351746 L 487.87499999999994 199.15470915773247 L 489.0 198.2401613449999 L 490.125 197.32029380916626 L 491.25 196.39521437716218 L 492.375 195.46503305471828 L 493.5 194.5298619889095 L 494.625 193.58981542920438 L 495.75 192.64500968704144 L 496.875 191.69556309395358 L 498.0 190.74159595826654 L 499.125 189.78323052039508 L 500.25 188.82059090676475 L 501.375 187.8538030823874 L 502.5 186.88299480211901 L 503.625 185.90829556063244 L 504.75 184.92983654113502 L 505.875 183.94775056286682 L 507.0 182.96217202741184 L 508.125 181.97323686386022 L 509.25 180.98108247285668 L 510.375 179.9858476695743 L 511.5 178.98767262565283 L 512.625 177.98669881014155 L 513.75 176.98306892948827 L 514.875 175.97692686661645 L 516.0 174.9684176191344 L 517.125 173.95768723671975 L 518.25 172.94488275772486 L 519.375 171.93015214504916 L 520.5 170.9136442213243 L 521.625 169.89550860345966 L 522.75 168.875895636597 L 523.875 167.85495632752114 L 525.0 166.83284227757767 L 526.125 165.80970561514602 L 527.25 164.78569892771844 L 528.375 163.76097519363574 L 529.5 162.73568771353024 L 530.625 161.70999004152725 L 531.75 160.6840359162566 L 532.875 159.657979191726 L 534.0 158.63197376810788 L 535.125 157.60617352249128 L 536.25 156.5807322396514 L 537.375 155.55580354288838 L 538.5 154.53154082498682 L 539.625 153.50809717934857 L 540.75 152.48562533134913 L 541.875 151.46427756997033 L 543.0 150.44420567975914 L 544.125 149.42556087316396 L 545.25 148.4084937232983 L 546.375 147.39315409718193 L 547.5 146.37969108950875 L 548.625 145.36825295698972 L 549.75 144.3589870533197 L 550.875 143.35203976481571 L 552.0 142.3475564467724 L 553.125 141.34568136058215 L 554.25 140.3465576116643 L 555.375 139.35032708824815 L 556.5 138.35713040105313 L 557.625 137.36710682390915 L 558.75 136.38039423535866 L 559.875 135.39712906128057 L 561.0 134.41744621857654 L 562.125 133.4414790599575 L 563.25 132.46935931986795 L 564.375 131.50121706158447 L 565.5 130.5371806255233 L 566.625 129.57737657879082 L 567.75 128.6219296660098 L 568.875 127.67096276145224 L 570.0 126.72459682250891 L 571.125 125.78295084452486 L 572.25 124.84614181702709 L 573.375 123.9142846813712 L 574.5 122.98749228983101 L 575.625 122.06587536615459 L 576.75 121.14954246760789 L 577.875 120.2385999485266 L 579.0 119.33315192539469 L 580.125 118.43330024346704 L 581.25 117.53914444495162 L 582.375 116.6507817387661 L 583.5 115.7683069718808 L 584.625 114.89181260226005 L 585.75 114.02138867341093 L 586.875 113.15712279054873 L 588.0 112.29910009838453 L 589.125 111.44740326054102 L 590.25 110.60211244060041 L 591.375 109.76330528478584 L 592.5 108.93105690627803 L 593.625 108.10543987116569 L 594.75 107.28652418602807 L 595.875 106.47437728714581 L 597.0 105.66906403133507 L 598.125 104.87064668839822 L 599.25 104.07918493518412 L 600.375 103.29473585124762 L 601.5 102.5173539160985 L 602.625 101.74709100802761 L 603.75 100.98399640449728 L 604.875 100.2281167840809 L 606.0 99.47949622993684 L 607.125 98.73817623479879 L 608.25 98.00419570746486 L 609.375 97.27759098076615 L 610.5 96.55839582099414 L 611.625 95.84664143876502 L 612.75 95.14235650129905 L 613.875 94.44556714609055 L 615.0 93.75629699594406" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:3,3" id="t37e6627afd3d4c11b6ed9082eed270ed"><g class="toyplot-Series"><line class="toyplot-Datum" x1="465.00000000000006" x2="465.00000000000006" y1="55.0" y2="265.0" style="opacity:1.0;stroke:rgb(66.7%,66.7%,66.7%);stroke-dasharray:3,3;stroke-opacity:1.0"></line><line class="toyplot-Datum" x1="532.5" x2="532.5" y1="55.0" y2="265.0" style="opacity:1.0;stroke:rgb(66.7%,66.7%,66.7%);stroke-dasharray:3,3;stroke-opacity:1.0"></line></g></g></g><g class="toyplot-coordinates-Axis" id="td282ce120ce44f72b3910741b0625523" transform="translate(390.0,265.0)translate(0,10.0)"><line x1="0" y1="0" x2="225.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(75.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(150.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(225.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(112.5,22)"><text x="-36.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root liability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="td064555cce574a00a91d60204ca367e2" transform="translate(390.0,265.0)rotate(-90.0)translate(0,-10.0)"><line x1="10.759395660273684" y1="0" x2="171.24370300405593" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(105.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(210.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(502.5,47.0)"><text x="-93.177" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Diffusion variance rate = 1.0</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t557bea4e7ebd484da75cc3d02e04cc9e";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tf0e0eca800d34bdfa3a9b18ebdaa351f";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta33f956fd9924eddab545164c3c3a590","data","plot data",["x", "y0"],[[-1.0, -0.985, -0.97, -0.955, -0.94, -0.925, -0.91, -0.895, -0.88, -0.865, -0.85, -0.835, -0.8200000000000001, -0.8049999999999999, -0.79, -0.775, -0.76, -0.745, -0.73, -0.7150000000000001, -0.7, -0.685, -0.67, -0.655, -0.64, -0.625, -0.61, -0.595, -0.5800000000000001, -0.565, -0.55, -0.535, -0.52, -0.505, -0.49, -0.475, -0.45999999999999996, -0.44500000000000006, -0.43000000000000005, -0.41500000000000004, -0.4, -0.385, -0.37, -0.355, -0.3400000000000001, -0.32500000000000007, -0.31000000000000005, -0.29500000000000004, -0.28, -0.265, -0.25, -0.235, -0.21999999999999997, -0.20500000000000007, -0.19000000000000006, -0.17500000000000004, -0.16000000000000003, -0.14500000000000002, -0.13, -0.11499999999999999, -0.10000000000000009, -0.08500000000000008, -0.07000000000000006, -0.05500000000000005, -0.040000000000000036, -0.025000000000000022, -0.010000000000000009, 0.004999999999999893, 0.020000000000000018, 0.03499999999999992, 0.050000000000000044, 0.06499999999999995, 0.08000000000000007, 0.09499999999999997, 0.10999999999999988, 0.125, 0.1399999999999999, 0.15500000000000003, 0.16999999999999993, 0.18500000000000005, 0.19999999999999996, 0.21499999999999986, 0.22999999999999998, 0.24499999999999988, 0.26, 0.2749999999999999, 0.29000000000000004, 0.30499999999999994, 0.31999999999999984, 0.33499999999999996, 0.34999999999999987, 0.365, 0.3799999999999999, 0.395, 0.4099999999999999, 0.42500000000000004, 0.43999999999999995, 0.45499999999999985, 0.47, 0.4849999999999999, 0.5, 0.5149999999999999, 0.53, 0.5449999999999999, 0.56, 0.575, 0.5899999999999999, 0.605, 0.6199999999999999, 0.635, 0.6499999999999999, 0.665, 0.6799999999999999, 0.6949999999999998, 0.71, 0.7249999999999999, 0.74, 0.7549999999999999, 0.77, 0.7849999999999999, 0.7999999999999998, 0.815, 0.8299999999999998, 0.845, 0.8599999999999999, 0.875, 0.8899999999999999, 0.905, 0.9199999999999999, 0.9349999999999998, 0.95, 0.9649999999999999, 0.98, 0.9949999999999999, 1.0099999999999998, 1.025, 1.04, 1.0549999999999997, 1.0699999999999998, 1.085, 1.1, 1.1149999999999998, 1.13, 1.145, 1.1600000000000001, 1.1749999999999998, 1.19, 1.205, 1.2199999999999998, 1.2349999999999999, 1.25, 1.2650000000000001, 1.2799999999999998, 1.295, 1.31, 1.3249999999999997, 1.3399999999999999, 1.355, 1.37, 1.3849999999999998, 1.4, 1.415, 1.4299999999999997, 1.4449999999999998, 1.46, 1.475, 1.4899999999999998, 1.505, 1.52, 1.5349999999999997, 1.5499999999999998, 1.565, 1.58, 1.5949999999999998, 1.6099999999999999, 1.625, 1.6399999999999997, 1.6549999999999998, 1.67, 1.685, 1.6999999999999997, 1.7149999999999999, 1.73, 1.745, 1.7599999999999998, 1.775, 1.79, 1.8049999999999997, 1.8199999999999998, 1.835, 1.85, 1.8649999999999998, 1.88, 1.895, 1.9099999999999997, 1.9249999999999998, 1.94, 1.955, 1.9699999999999998, 1.9849999999999999, 2.0], [0.9487647825701253, 0.9461369519946133, 0.9434035235558911, 0.9405619592293324, 0.9376097528682124, 0.9345444360518547, 0.9313635840691921, 0.9280648220246893, 0.9246458310526223, 0.9211043546247852, 0.917438204935803, 0.9136452693493635, 0.9097235168878655, 0.9056710047471999, 0.9014858848176617, 0.8971664101913224, 0.8927109416355805, 0.8881179540120772, 0.8833860426196869, 0.8785139294399076, 0.8735004692626579, 0.868344655670261, 0.8630456268572578, 0.8576026712636384, 0.8520152329991277, 0.8462829170363023, 0.8404054941505537, 0.8343829055852534, 0.8282152674209173, 0.821902874627702, 0.8154462047812188, 0.8088459214223854, 0.8021028770428851, 0.7952181156787389, 0.7881928750955387, 0.781028588550013, 0.7737268861138167, 0.7662895955467423, 0.7587187427079283, 0.7510165514951045, 0.7431854433034379, 0.735228035997141, 0.7271471423886452, 0.7189457682218527, 0.7106271096577105, 0.7021945502621353, 0.6936516574981205, 0.6850021787256767, 0.6762500367150905, 0.6673993246808234, 0.6584543008451956, 0.6494193825428103, 0.6402991398784605, 0.6310982889530098, 0.6218216846734451, 0.6124743131649588, 0.6030612838045091, 0.5935878208968366, 0.5840592550153696, 0.574481014031811, 0.5648586138594821, 0.555197648936675, 0.5455037824773376, 0.5357827365173851, 0.526040281785777, 0.5162822274302316, 0.5065144106280577, 0.496742686113064, 0.486972915649856, 0.47721095748705517, 0.4674626558210586, 0.4577338303019191, 0.4480302656127415, 0.4383577011536912, 0.42872182086126476, 0.41912824319291314, 0.4095825113064152, 0.4000900834625872, 0.39065632367899134, 0.3812864926612618, 0.37198573903752846, 0.3627590909201679, 0.35361144781777837, 0.34454757291885046, 0.33557208576709774, 0.3266894553468469, 0.3179039935952386, 0.3092198493563115, 0.30064100279029254, 0.29217126024965095, 0.283814249631668, 0.27557341621544906, 0.26745201898947957, 0.2594531274739831, 0.2515796190405225, 0.24383417672946522, 0.23621928756415284, 0.22873724135885848, 0.22139013001589958, 0.21417984730561063, 0.2071080891212626, 0.20017635419947183, 0.19338594529515324, 0.18673797079866594, 0.18023334678146752, 0.17387279945534878, 0.16765686802915747, 0.16158590794585642, 0.1556600944817852, 0.14987942668911924, 0.1442437316617446, 0.13875266910408635, 0.13340573618185908, 0.1282022726332262, 0.12314146611848953, 0.11822235778615192, 0.11344384803302593, 0.10880470243598306, 0.10430355783295753, 0.09993892853092873, 0.09570921261880372, 0.09161269836341068, 0.08764757066717699, 0.08381191756650636, 0.08010373675039695, 0.07652094207940999, 0.07306137008576538, 0.06972278643602846, 0.06650289233862511, 0.06339933087921865, 0.060409693267835414, 0.057531524982508166, 0.05476233179512223, 0.05209958566609171, 0.04954073049545287, 0.04708318771893987, 0.044724361738593794, 0.042461645178446306, 0.04029242395681151, 0.038214082167706144, 0.03622400676489352, 0.034319592043013485, 0.03249824391120424, 0.03075738395555052, 0.029094453287590475, 0.027506916176989527, 0.025992263467330606, 0.02454801577478129, 0.023171726470170545, 0.02186098444574627, 0.020613416668581838, 0.01942669052325537, 0.01829851594704215, 0.01722664736143154, 0.01620888540430943, 0.015243078467631673, 0.014327124045855903, 0.013458969900796638, 0.012636615048922764, 0.011858110577428044, 0.011121560295674978, 0.010425121228840619, 0.00976700396078111, 0.009145472833281801, 0.008558846008971872, 0.00800549540525857, 0.007483846506678972, 0.006992378063076058, 0.006529621680985931, 0.00609416131557166, 0.005684632670363466, 0.005299722511962203, 0.004938167906738028, 0.004598755386409786, 0.004280320049224632, 0.003981744603274993, 0.0037019583582905808, 0.0034399361720320177, 0.0031946973571883182, 0.0029653045544467873, 0.0027508625771621017, 0.0025505172328023646, 0.002363454126096709, 0.002188897448551306, 0.0020261087587418016, 0.0018743857575299029, 0.001733061062092181, 0.0016015009823915512, 0.0014791043034662454, 0.001365301076660141, 0.0012595514226711008, 0.0011613443490528967, 0.0010701965845710227, 0.0009856514325845298, 0.0009072776454050464, 0.000834668321371275, 0.0007674398261727219, 0.0007052307397602835, 0.0006477008299945605, 0.0005945300540047648, 0.000545417588062648]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta01514f9eef24027ad4815d549aae997","data","plot data",["x", "y0"],[[-1.0, -0.985, -0.97, -0.955, -0.94, -0.925, -0.91, -0.895, -0.88, -0.865, -0.85, -0.835, -0.8200000000000001, -0.8049999999999999, -0.79, -0.775, -0.76, -0.745, -0.73, -0.7150000000000001, -0.7, -0.685, -0.67, -0.655, -0.64, -0.625, -0.61, -0.595, -0.5800000000000001, -0.565, -0.55, -0.535, -0.52, -0.505, -0.49, -0.475, -0.45999999999999996, -0.44500000000000006, -0.43000000000000005, -0.41500000000000004, -0.4, -0.385, -0.37, -0.355, -0.3400000000000001, -0.32500000000000007, -0.31000000000000005, -0.29500000000000004, -0.28, -0.265, -0.25, -0.235, -0.21999999999999997, -0.20500000000000007, -0.19000000000000006, -0.17500000000000004, -0.16000000000000003, -0.14500000000000002, -0.13, -0.11499999999999999, -0.10000000000000009, -0.08500000000000008, -0.07000000000000006, -0.05500000000000005, -0.040000000000000036, -0.025000000000000022, -0.010000000000000009, 0.004999999999999893, 0.020000000000000018, 0.03499999999999992, 0.050000000000000044, 0.06499999999999995, 0.08000000000000007, 0.09499999999999997, 0.10999999999999988, 0.125, 0.1399999999999999, 0.15500000000000003, 0.16999999999999993, 0.18500000000000005, 0.19999999999999996, 0.21499999999999986, 0.22999999999999998, 0.24499999999999988, 0.26, 0.2749999999999999, 0.29000000000000004, 0.30499999999999994, 0.31999999999999984, 0.33499999999999996, 0.34999999999999987, 0.365, 0.3799999999999999, 0.395, 0.4099999999999999, 0.42500000000000004, 0.43999999999999995, 0.45499999999999985, 0.47, 0.4849999999999999, 0.5, 0.5149999999999999, 0.53, 0.5449999999999999, 0.56, 0.575, 0.5899999999999999, 0.605, 0.6199999999999999, 0.635, 0.6499999999999999, 0.665, 0.6799999999999999, 0.6949999999999998, 0.71, 0.7249999999999999, 0.74, 0.7549999999999999, 0.77, 0.7849999999999999, 0.7999999999999998, 0.815, 0.8299999999999998, 0.845, 0.8599999999999999, 0.875, 0.8899999999999999, 0.905, 0.9199999999999999, 0.9349999999999998, 0.95, 0.9649999999999999, 0.98, 0.9949999999999999, 1.0099999999999998, 1.025, 1.04, 1.0549999999999997, 1.0699999999999998, 1.085, 1.1, 1.1149999999999998, 1.13, 1.145, 1.1600000000000001, 1.1749999999999998, 1.19, 1.205, 1.2199999999999998, 1.2349999999999999, 1.25, 1.2650000000000001, 1.2799999999999998, 1.295, 1.31, 1.3249999999999997, 1.3399999999999999, 1.355, 1.37, 1.3849999999999998, 1.4, 1.415, 1.4299999999999997, 1.4449999999999998, 1.46, 1.475, 1.4899999999999998, 1.505, 1.52, 1.5349999999999997, 1.5499999999999998, 1.565, 1.58, 1.5949999999999998, 1.6099999999999999, 1.625, 1.6399999999999997, 1.6549999999999998, 1.67, 1.685, 1.6999999999999997, 1.7149999999999999, 1.73, 1.745, 1.7599999999999998, 1.775, 1.79, 1.8049999999999997, 1.8199999999999998, 1.835, 1.85, 1.8649999999999998, 1.88, 1.895, 1.9099999999999997, 1.9249999999999998, 1.94, 1.955, 1.9699999999999998, 1.9849999999999999, 2.0], [0.05027635571582523, 0.05282174495262271, 0.05546627596207743, 0.05821203867914215, 0.061061064963909284, 0.06401532161363177, 0.06707670321963033, 0.07024702488423473, 0.07352801481409033, 0.07692130680731246, 0.08042843265310895, 0.08405081446359575, 0.08778975695860192, 0.09164643972528874, 0.09562190947539151, 0.09971707232381077, 0.10393268611315998, 0.10826935280966243, 0.11272751099652467, 0.11730742849155973, 0.12200919511639274, 0.12683271564506082, 0.13177770296018965, 0.13684367144520992, 0.14202993064124658, 0.14733557919737705, 0.15275949914290332, 0.15830035051011349, 0.1639565663357231, 0.16972634806877962, 0.17560766141227158, 0.18159823262503905, 0.18769554530978438, 0.193896837712084, 0.20019910055425627, 0.20659907542678757, 0.21309325375873256, 0.21967787638710135, 0.22634893374372567, 0.23310216667646433, 0.23993306791986024, 0.24683688422851757, 0.2538086191845189, 0.26084303668816144, 0.26793466513916975, 0.27507780231333556, 0.28226652093726134, 0.28949467496154757, 0.296755906530375, 0.3040436536429941, 0.31135115850016926, 0.3186714765261277, 0.32599748605405643, 0.3333218986606771, 0.340637270132923, 0.347936012047256, 0.3552104039396985, 0.3624526060422416, 0.36965467255891493, 0.37680856545250097, 0.3839061687106432, 0.39093930305793834, 0.3978997410785535, 0.40477922271194733, 0.41156947108243547, 0.4182622086216231, 0.4248491734411344, 0.4313221359116253, 0.4376729154027663, 0.4438933971377301, 0.44997554911474436, 0.4559114390474444, 0.46169325127512406, 0.46731330359350864, 0.4727640639563969, 0.47803816699840923, 0.4831284303291654, 0.48802787054949, 0.49272971894069556, 0.4972274367786458, 0.5015147302251295, 0.5055855647500931, 0.5094341790394794, 0.5130550983447879, 0.51644314723203, 0.5195934616894555, 0.5225015005553151, 0.5251630562289421, 0.5275742646306247, 0.529731614378051, 0.5316319551495508, 0.5332725052069364, 0.5346508580534055, 0.5357649882047558, 0.5366132560550164, 0.5371944118205478, 0.5375075985496638, 0.5375523541878839, 0.5373286126920287, 0.5368367041894939, 0.5360773541821753, 0.5350516817976692, 0.5337611970934919, 0.5322077974231869, 0.530393762876243, 0.5283217508067866, 0.5259947894689632, 0.5234162707798202, 0.5205899422333053, 0.5175198979917042, 0.5142105691834511, 0.5106667134387239, 0.5068934036966015, 0.5028960163197838, 0.4986802185549556, 0.494251955378807, 0.48961743577148314, 0.48478311846085353, 0.47975569718241207, 0.4745420855008822, 0.4691494012406785, 0.4635849505732643, 0.4578562118101607, 0.4519708189508787, 0.44593654503538016, 0.4397612853508216, 0.4334530405422923, 0.42701989967703546, 0.42047002331123096, 0.41381162660783655, 0.40705296255322326, 0.400202305319411, 0.3932679338176193, 0.3862581154875996, 0.379181090365812, 0.3720450554739733, 0.36485814956782137, 0.3576284382841411, 0.35036389972217985, 0.3430724104935557, 0.3357617322726349, 0.3284394988771544, 0.32111320390657416, 0.3137901889632999, 0.30647763247950727, 0.2991825391698574, 0.29191173012790805, 0.28467183358153014, 0.2774692763201221, 0.27031027580390476, 0.26320083296308605, 0.2561467256921936, 0.2491535030424374, 0.24222648011255155, 0.23537073363621314, 0.22859109826183371, 0.22189216351829705, 0.21527827145806172, 0.2087535149669767, 0.20232173672818257, 0.19598652882558767, 0.1897512329706312, 0.18361894133437234, 0.1775924979653842, 0.17167450077249571, 0.16586730405009015, 0.16017302152247856, 0.15459352988278036, 0.14913047280079922, 0.1437852653735477, 0.13855909899138125, 0.13345294659212426, 0.12846756827512093, 0.12360351724681641, 0.1188611460692649, 0.11424061318287693, 0.10974188967473535, 0.1053647662639511, 0.10110886047576938, 0.096973623976482, 0.09295835004164156, 0.08906218113060832, 0.08528411654108017, 0.08162302011795511, 0.07807762799165514, 0.07464655632188014, 0.0713283090236732, 0.06812128545363698, 0.06502378803515886, 0.0620340298025585, 0.05915014184516427, 0.056370180633455266, 0.05369213521055122, 0.05111393423350715, 0.048633452850047824, 0.0462485193975686, 0.04395692191242107, 0.041756414438685975, 0.03964472312681695, 0.03761955211370138, 0.03567858917683087]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ted5be759ee544cf0984fdfbab1e6fc4c","data","plot data",["x", "y0"],[[-1.0, -0.985, -0.97, -0.955, -0.94, -0.925, -0.91, -0.895, -0.88, -0.865, -0.85, -0.835, -0.8200000000000001, -0.8049999999999999, -0.79, -0.775, -0.76, -0.745, -0.73, -0.7150000000000001, -0.7, -0.685, -0.67, -0.655, -0.64, -0.625, -0.61, -0.595, -0.5800000000000001, -0.565, -0.55, -0.535, -0.52, -0.505, -0.49, -0.475, -0.45999999999999996, -0.44500000000000006, -0.43000000000000005, -0.41500000000000004, -0.4, -0.385, -0.37, -0.355, -0.3400000000000001, -0.32500000000000007, -0.31000000000000005, -0.29500000000000004, -0.28, -0.265, -0.25, -0.235, -0.21999999999999997, -0.20500000000000007, -0.19000000000000006, -0.17500000000000004, -0.16000000000000003, -0.14500000000000002, -0.13, -0.11499999999999999, -0.10000000000000009, -0.08500000000000008, -0.07000000000000006, -0.05500000000000005, -0.040000000000000036, -0.025000000000000022, -0.010000000000000009, 0.004999999999999893, 0.020000000000000018, 0.03499999999999992, 0.050000000000000044, 0.06499999999999995, 0.08000000000000007, 0.09499999999999997, 0.10999999999999988, 0.125, 0.1399999999999999, 0.15500000000000003, 0.16999999999999993, 0.18500000000000005, 0.19999999999999996, 0.21499999999999986, 0.22999999999999998, 0.24499999999999988, 0.26, 0.2749999999999999, 0.29000000000000004, 0.30499999999999994, 0.31999999999999984, 0.33499999999999996, 0.34999999999999987, 0.365, 0.3799999999999999, 0.395, 0.4099999999999999, 0.42500000000000004, 0.43999999999999995, 0.45499999999999985, 0.47, 0.4849999999999999, 0.5, 0.5149999999999999, 0.53, 0.5449999999999999, 0.56, 0.575, 0.5899999999999999, 0.605, 0.6199999999999999, 0.635, 0.6499999999999999, 0.665, 0.6799999999999999, 0.6949999999999998, 0.71, 0.7249999999999999, 0.74, 0.7549999999999999, 0.77, 0.7849999999999999, 0.7999999999999998, 0.815, 0.8299999999999998, 0.845, 0.8599999999999999, 0.875, 0.8899999999999999, 0.905, 0.9199999999999999, 0.9349999999999998, 0.95, 0.9649999999999999, 0.98, 0.9949999999999999, 1.0099999999999998, 1.025, 1.04, 1.0549999999999997, 1.0699999999999998, 1.085, 1.1, 1.1149999999999998, 1.13, 1.145, 1.1600000000000001, 1.1749999999999998, 1.19, 1.205, 1.2199999999999998, 1.2349999999999999, 1.25, 1.2650000000000001, 1.2799999999999998, 1.295, 1.31, 1.3249999999999997, 1.3399999999999999, 1.355, 1.37, 1.3849999999999998, 1.4, 1.415, 1.4299999999999997, 1.4449999999999998, 1.46, 1.475, 1.4899999999999998, 1.505, 1.52, 1.5349999999999997, 1.5499999999999998, 1.565, 1.58, 1.5949999999999998, 1.6099999999999999, 1.625, 1.6399999999999997, 1.6549999999999998, 1.67, 1.685, 1.6999999999999997, 1.7149999999999999, 1.73, 1.745, 1.7599999999999998, 1.775, 1.79, 1.8049999999999997, 1.8199999999999998, 1.835, 1.85, 1.8649999999999998, 1.88, 1.895, 1.9099999999999997, 1.9249999999999998, 1.94, 1.955, 1.9699999999999998, 1.9849999999999999, 2.0], [0.0009588617140494637, 0.0010413030527639533, 0.001130200482031496, 0.0012260020915254577, 0.0013291821678783622, 0.001440242334513564, 0.0015597127111776077, 0.0016881530910759501, 0.0018261541332873499, 0.0019743385679023007, 0.00213336241108808, 0.002303916187040733, 0.0024867261535326257, 0.002682555527511399, 0.0028922057069468154, 0.003116517484866854, 0.0033563722512595096, 0.0036126931782604066, 0.0038864463837884333, 0.00417864206853269, 0.0044903356209493595, 0.0048226286846781985, 0.005176670182552523, 0.005553657291151648, 0.0059548363596256815, 0.006381503766320629, 0.006835006706543023, 0.007316743904633105, 0.00782816624335958, 0.008370777303518429, 0.00894613380650966, 0.009555845952575526, 0.01020157764733054, 0.010885046609177107, 0.011608024350205026, 0.012372336023199426, 0.01317986012745076, 0.014032528066156402, 0.01493232354834606, 0.015881281828431182, 0.016881488776701814, 0.01793507977434139, 0.01904423842683589, 0.02021119508998581, 0.021438225203119776, 0.02272764742452915, 0.024081821564618133, 0.025503146312775726, 0.02699405675453448, 0.02855702167618246, 0.030194540654635116, 0.03190914093106201, 0.03370337406748303, 0.03557981238631314, 0.03754104519363188, 0.03958967478778519, 0.04172831225579243, 0.0439595730609218, 0.046286072425715474, 0.04871042051568808, 0.05123521742987469, 0.05386304800538666, 0.05659647644410892, 0.05943804077066761, 0.062390247131787535, 0.06545556394814533, 0.06863641593080794, 0.07193517797531068, 0.07535416894737768, 0.07889564537521476, 0.08256179506419703, 0.08635473065063648, 0.09027648311213443, 0.09432899525280014, 0.09851411518233832, 0.10283358980867763, 0.10728905836441938, 0.11188204598792284, 0.1166139573803131, 0.12148607056009242, 0.1264995307373421, 0.13165534432973902, 0.13695437314274217, 0.14239732873636157, 0.14798476700087226, 0.15371708296369757, 0.15959450584944634, 0.16561709441474637, 0.17178473257908267, 0.17809712537229805, 0.18455379521878124, 0.19115407857761457, 0.19789712295711492, 0.2047818843212611, 0.21180712490446107, 0.218971411449987, 0.22627311388618332, 0.23371040445325764, 0.24128125729207173, 0.2489834485048954, 0.25681455669656206, 0.26477196400285896, 0.2728528576113548, 0.28105423177814715, 0.2893728903422895, 0.2978054497378647, 0.30634834250187937, 0.3149978212743233, 0.32374996328490946, 0.3326006753191766, 0.34154569915480426, 0.3505806174571897, 0.35970086012153935, 0.3689017110469901, 0.3781783153265549, 0.38752568683504107, 0.3969387161954909, 0.4064121791031634, 0.4159407449846304, 0.42551898596818905, 0.4351413861405178, 0.444802351063325, 0.45449621752266234, 0.46421726348261494, 0.4739597182142229, 0.48371777256976844, 0.4934855893719423, 0.5032573138869361, 0.5130270843501439, 0.5227890425129448, 0.5325373441789414, 0.5422661696980808, 0.5519697343872585, 0.5616422988463088, 0.5712781791387351, 0.5808717568070868, 0.5904174886935849, 0.5999099165374127, 0.6093436763210086, 0.6187135073387382, 0.6280142609624716, 0.6372409090798321, 0.6463885521822216, 0.6554524270811496, 0.6644279142329023, 0.6733105446531531, 0.6820960064047614, 0.6907801506436886, 0.6993589972097074, 0.707828739750349, 0.7161857503683321, 0.724426583784551, 0.7325479810105204, 0.7405468725260169, 0.7484203809594774, 0.7561658232705346, 0.7637807124358471, 0.7712627586411416, 0.7786098699841005, 0.7858201526943893, 0.7928919108787373, 0.7998236458005281, 0.8066140547048466, 0.813262029201334, 0.8197666532185324, 0.8261272005446513, 0.8323431319708425, 0.8384140920541436, 0.8443399055182148, 0.8501205733108806, 0.8557562683382554, 0.8612473308959135, 0.866594263818141, 0.8717977273667739, 0.8768585338815105, 0.8817776422138481, 0.886556151966974, 0.8911952975640169, 0.8956964421670424, 0.9000610714690712, 0.9042907873811963, 0.9083873016365893, 0.9123524293328231, 0.9161880824334936, 0.919896263249603, 0.9234790579205899, 0.9269386299142346, 0.9302772135639714, 0.933497107661375, 0.9366006691207813, 0.9395903067321646, 0.9424684750174919, 0.9452376682048778, 0.9479004143339084, 0.9504592695045472, 0.9529168122810602, 0.9552756382614062, 0.9575383548215537, 0.9597075760431885, 0.9617859178322938, 0.9637759932351064]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t157a637e250545e0b9ab3ec2b756622b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6cee7cfe9a404d26a3daf1f2f8c2e281",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tfee81552ca7340d7b9754b2e00e743b6","data","plot data",["x", "y0"],[[-1.0, -0.985, -0.97, -0.955, -0.94, -0.925, -0.91, -0.895, -0.88, -0.865, -0.85, -0.835, -0.8200000000000001, -0.8049999999999999, -0.79, -0.775, -0.76, -0.745, -0.73, -0.7150000000000001, -0.7, -0.685, -0.67, -0.655, -0.64, -0.625, -0.61, -0.595, -0.5800000000000001, -0.565, -0.55, -0.535, -0.52, -0.505, -0.49, -0.475, -0.45999999999999996, -0.44500000000000006, -0.43000000000000005, -0.41500000000000004, -0.4, -0.385, -0.37, -0.355, -0.3400000000000001, -0.32500000000000007, -0.31000000000000005, -0.29500000000000004, -0.28, -0.265, -0.25, -0.235, -0.21999999999999997, -0.20500000000000007, -0.19000000000000006, -0.17500000000000004, -0.16000000000000003, -0.14500000000000002, -0.13, -0.11499999999999999, -0.10000000000000009, -0.08500000000000008, -0.07000000000000006, -0.05500000000000005, -0.040000000000000036, -0.025000000000000022, -0.010000000000000009, 0.004999999999999893, 0.020000000000000018, 0.03499999999999992, 0.050000000000000044, 0.06499999999999995, 0.08000000000000007, 0.09499999999999997, 0.10999999999999988, 0.125, 0.1399999999999999, 0.15500000000000003, 0.16999999999999993, 0.18500000000000005, 0.19999999999999996, 0.21499999999999986, 0.22999999999999998, 0.24499999999999988, 0.26, 0.2749999999999999, 0.29000000000000004, 0.30499999999999994, 0.31999999999999984, 0.33499999999999996, 0.34999999999999987, 0.365, 0.3799999999999999, 0.395, 0.4099999999999999, 0.42500000000000004, 0.43999999999999995, 0.45499999999999985, 0.47, 0.4849999999999999, 0.5, 0.5149999999999999, 0.53, 0.5449999999999999, 0.56, 0.575, 0.5899999999999999, 0.605, 0.6199999999999999, 0.635, 0.6499999999999999, 0.665, 0.6799999999999999, 0.6949999999999998, 0.71, 0.7249999999999999, 0.74, 0.7549999999999999, 0.77, 0.7849999999999999, 0.7999999999999998, 0.815, 0.8299999999999998, 0.845, 0.8599999999999999, 0.875, 0.8899999999999999, 0.905, 0.9199999999999999, 0.9349999999999998, 0.95, 0.9649999999999999, 0.98, 0.9949999999999999, 1.0099999999999998, 1.025, 1.04, 1.0549999999999997, 1.0699999999999998, 1.085, 1.1, 1.1149999999999998, 1.13, 1.145, 1.1600000000000001, 1.1749999999999998, 1.19, 1.205, 1.2199999999999998, 1.2349999999999999, 1.25, 1.2650000000000001, 1.2799999999999998, 1.295, 1.31, 1.3249999999999997, 1.3399999999999999, 1.355, 1.37, 1.3849999999999998, 1.4, 1.415, 1.4299999999999997, 1.4449999999999998, 1.46, 1.475, 1.4899999999999998, 1.505, 1.52, 1.5349999999999997, 1.5499999999999998, 1.565, 1.58, 1.5949999999999998, 1.6099999999999999, 1.625, 1.6399999999999997, 1.6549999999999998, 1.67, 1.685, 1.6999999999999997, 1.7149999999999999, 1.73, 1.745, 1.7599999999999998, 1.775, 1.79, 1.8049999999999997, 1.8199999999999998, 1.835, 1.85, 1.8649999999999998, 1.88, 1.895, 1.9099999999999997, 1.9249999999999998, 1.94, 1.955, 1.9699999999999998, 1.9849999999999999, 2.0], [0.7928919108787373, 0.7893734456326256, 0.7858201526943895, 0.7822322255432073, 0.7786098699841004, 0.7749533041740875, 0.7712627586411416, 0.7675384762958715, 0.7637807124358471, 0.7599897347425004, 0.7561658232705348, 0.7523092704297852, 0.7484203809594774, 0.7444994718948379, 0.7405468725260169, 0.7365629243492915, 0.7325479810105205, 0.7285024082408356, 0.7244265837845509, 0.7203208973192907, 0.7161857503683321, 0.7120215562051745, 0.7078287397503491, 0.7036077374604913, 0.6993589972097075, 0.6950829781632702, 0.6907801506436886, 0.6864509959892022, 0.6820960064047614, 0.6777156848055536, 0.6733105446531532, 0.6688811097843728, 0.6644279142329023, 0.6599515020438305, 0.6554524270811496, 0.6509312528283504, 0.6463885521822217, 0.6418249072399765, 0.6372409090798322, 0.632637157535178, 0.6280142609624715, 0.6233728360030115, 0.6187135073387382, 0.6140369074422227, 0.6093436763210087, 0.6046344612564774, 0.5999099165374129, 0.595170703188449, 0.5904174886935849, 0.5856509467149598, 0.5808717568070869, 0.576080604126745, 0.5712781791387354, 0.566465177317713, 0.5616422988463088, 0.556810248309758, 0.5519697343872585, 0.5471214695402842, 0.542266169698081, 0.5374045539405768, 0.5325373441789414, 0.5276652648340286, 0.5227890425129449, 0.5179094056839797, 0.513027084350144, 0.5081428097215582, 0.5032573138869361, 0.49837132948440965, 0.49348558937194237, 0.48860082629757745, 0.48371777256976844, 0.47883715972803975, 0.473959718214223, 0.469086177044517, 0.46421726348261494, 0.45935370271414444, 0.45449621752266256, 0.4496455279674473, 0.4448023510633251, 0.43996740046277116, 0.43514138614051795, 0.43032501408090335, 0.4255189859681891, 0.42072399888007483, 0.41594074498463046, 0.41116991124086744, 0.40641217910316346, 0.4016682242297531, 0.39693871619549104, 0.3922243182090912, 0.3875256868350412, 0.3828434717203836, 0.378178315326555, 0.37353085266646424, 0.3689017110469902, 0.3642915098170688, 0.3597008601215394, 0.3551303646609087, 0.35058061745718966, 0.346052203625963, 0.34154569915480437, 0.33706167068821363, 0.3326006753191766, 0.3281632603874818, 0.3237499632849095, 0.3193613112674028, 0.3149978212743233, 0.31065999975488856, 0.3063483425018795, 0.30206333449270006, 0.2978054497378648, 0.29357515113698135, 0.2893728903422895, 0.2851991076298096, 0.28105423177814726, 0.27693867995499405, 0.2728528576113548, 0.2687971583835287, 0.264771964002859, 0.2607776442132659, 0.25681455669656206, 0.25288304700555087, 0.24898344850489557, 0.24511608231974202, 0.24128125729207173, 0.23747926994475338, 0.23371040445325775, 0.22997493262498864, 0.22627311388618326, 0.222605195276322, 0.218971411449987, 0.21537198468609958, 0.21180712490446124, 0.208277029689518, 0.2047818843212612, 0.20132186181317213, 0.19789712295711492, 0.19450781637507158, 0.19115407857761457, 0.18783603402900256, 0.18455379521878124, 0.18130746273976894, 0.178097125372298, 0.17492286017458347, 0.17178473257908267, 0.1686827964947074, 0.16561709441474654, 0.1625876575303531, 0.15959450584944646, 0.15663764832087657, 0.15371708296369768, 0.15083279700139013, 0.14798476700087232, 0.1451729590161389, 0.14239732873636157, 0.13965782163828366, 0.13695437314274217, 0.13428690877514593, 0.13165534432973908, 0.12905958603747703, 0.1264995307373421, 0.1239750660509244, 0.12148607056009242, 0.11903241398757991, 0.1166139573803131, 0.11423055329530202, 0.11188204598792278, 0.10956827160241484, 0.10728905836441943, 0.10504422677538683, 0.10283358980867774, 0.10065695310718986, 0.09851411518233838, 0.09640486761422085, 0.0943289952528002, 0.09228627641994147, 0.09027648311213443, 0.08829938120374581, 0.08635473065063654, 0.08444228569399048, 0.08256179506419714, 0.08071300218463612, 0.07889564537521482, 0.07710945805551148, 0.07535416894737765, 0.07362950227686142, 0.07193517797531064, 0.07027091187952293, 0.06863641593080798, 0.06703139837283612, 0.06545556394814533, 0.06390861409318659, 0.062390247131787605, 0.06090015846692141, 0.05943804077066769, 0.0580035841722589, 0.0565964764441089, 0.05521640318572183, 0.05386304800538668, 0.05253609269956365, 0.051235217429874684]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t81acf3e1dbcb4339840b299fa6618b5a","data","plot data",["x", "y0"],[[-1.0, -0.985, -0.97, -0.955, -0.94, -0.925, -0.91, -0.895, -0.88, -0.865, -0.85, -0.835, -0.8200000000000001, -0.8049999999999999, -0.79, -0.775, -0.76, -0.745, -0.73, -0.7150000000000001, -0.7, -0.685, -0.67, -0.655, -0.64, -0.625, -0.61, -0.595, -0.5800000000000001, -0.565, -0.55, -0.535, -0.52, -0.505, -0.49, -0.475, -0.45999999999999996, -0.44500000000000006, -0.43000000000000005, -0.41500000000000004, -0.4, -0.385, -0.37, -0.355, -0.3400000000000001, -0.32500000000000007, -0.31000000000000005, -0.29500000000000004, -0.28, -0.265, -0.25, -0.235, -0.21999999999999997, -0.20500000000000007, -0.19000000000000006, -0.17500000000000004, -0.16000000000000003, -0.14500000000000002, -0.13, -0.11499999999999999, -0.10000000000000009, -0.08500000000000008, -0.07000000000000006, -0.05500000000000005, -0.040000000000000036, -0.025000000000000022, -0.010000000000000009, 0.004999999999999893, 0.020000000000000018, 0.03499999999999992, 0.050000000000000044, 0.06499999999999995, 0.08000000000000007, 0.09499999999999997, 0.10999999999999988, 0.125, 0.1399999999999999, 0.15500000000000003, 0.16999999999999993, 0.18500000000000005, 0.19999999999999996, 0.21499999999999986, 0.22999999999999998, 0.24499999999999988, 0.26, 0.2749999999999999, 0.29000000000000004, 0.30499999999999994, 0.31999999999999984, 0.33499999999999996, 0.34999999999999987, 0.365, 0.3799999999999999, 0.395, 0.4099999999999999, 0.42500000000000004, 0.43999999999999995, 0.45499999999999985, 0.47, 0.4849999999999999, 0.5, 0.5149999999999999, 0.53, 0.5449999999999999, 0.56, 0.575, 0.5899999999999999, 0.605, 0.6199999999999999, 0.635, 0.6499999999999999, 0.665, 0.6799999999999999, 0.6949999999999998, 0.71, 0.7249999999999999, 0.74, 0.7549999999999999, 0.77, 0.7849999999999999, 0.7999999999999998, 0.815, 0.8299999999999998, 0.845, 0.8599999999999999, 0.875, 0.8899999999999999, 0.905, 0.9199999999999999, 0.9349999999999998, 0.95, 0.9649999999999999, 0.98, 0.9949999999999999, 1.0099999999999998, 1.025, 1.04, 1.0549999999999997, 1.0699999999999998, 1.085, 1.1, 1.1149999999999998, 1.13, 1.145, 1.1600000000000001, 1.1749999999999998, 1.19, 1.205, 1.2199999999999998, 1.2349999999999999, 1.25, 1.2650000000000001, 1.2799999999999998, 1.295, 1.31, 1.3249999999999997, 1.3399999999999999, 1.355, 1.37, 1.3849999999999998, 1.4, 1.415, 1.4299999999999997, 1.4449999999999998, 1.46, 1.475, 1.4899999999999998, 1.505, 1.52, 1.5349999999999997, 1.5499999999999998, 1.565, 1.58, 1.5949999999999998, 1.6099999999999999, 1.625, 1.6399999999999997, 1.6549999999999998, 1.67, 1.685, 1.6999999999999997, 1.7149999999999999, 1.73, 1.745, 1.7599999999999998, 1.775, 1.79, 1.8049999999999997, 1.8199999999999998, 1.835, 1.85, 1.8649999999999998, 1.88, 1.895, 1.9099999999999997, 1.9249999999999998, 1.94, 1.955, 1.9699999999999998, 1.9849999999999999, 2.0], [0.14669839585342725, 0.14873613036784672, 0.1507805164263919, 0.15283105502154537, 0.15488723767727453, 0.1569485466140561, 0.15901445492282995, 0.16108442674784917, 0.16315791747838748, 0.165234373949254, 0.1673132346500552, 0.16939392994313685, 0.17147588229012578, 0.17355850648698357, 0.17564120990747667, 0.17772339275495197, 0.17980444832230258, 0.18188376325999778, 0.18396071785203838, 0.18603468629969377, 0.1881050370128643, 0.19017113290890253, 0.19223233171872212, 0.19428798630000788, 0.19633744495733496, 0.19838005176899653, 0.20041514692032836, 0.20244206704330947, 0.2044601455622126, 0.2064687130450683, 0.20846709756069493, 0.21045462504104562, 0.2124306196486082, 0.21439440414859212, 0.21634530028562426, 0.2182826291646749, 0.2202057116359193, 0.22211386868324234, 0.22400642181608144, 0.22588269346430134, 0.22774200737578398, 0.22958368901641468, 0.23140706597214256, 0.2332114683527785, 0.23499622919720609, 0.23676068487965973, 0.23850417551673075, 0.24022604537475944, 0.24192564327725774, 0.24360232301202034, 0.24525544373756425, 0.24688437038854572, 0.24848847407979713, 0.2500671325086271, 0.2516197303550254, 0.2531456596794138, 0.2546443203175883, 0.2561151202724887, 0.25755747610244717, 0.25897081330555516, 0.26035456669979595, 0.2617081807985969, 0.26303111018144465, 0.26432281985922756, 0.26558278563395643, 0.26681049445252925, 0.2680054447542055, 0.2691671468114618, 0.27029512306390474, 0.27138890844492297, 0.2724480507007664, 0.2734721107017456, 0.2744606627452545, 0.2754132948503209, 0.276329609043402, 0.27720922163514705, 0.2780517634878581, 0.2788568802733883, 0.27962423272122583, 0.28035349685651956, 0.28104436422781415, 0.28169654212427125, 0.28230975378216, 0.2828837385804166, 0.28341825222507705, 0.2839130669224029, 0.2843679715405251, 0.2847827717594491, 0.2851572902092704, 0.28549136659646235, 0.285784857818112, 0.2860376380639892, 0.28624959890634727, 0.2864206493773662, 0.2865507160341595, 0.2866397430112816, 0.2866876920606823, 0.28669454257906785, 0.28666029162264256, 0.286584953909215, 0.2864685618076671, 0.2863111653147979, 0.2861128320195616, 0.28587364705474105, 0.2855937130360992, 0.28527314998907455, 0.2849120952630896, 0.28451070343356044, 0.2840691461917054, 0.2835876122222597, 0.2830663070692221, 0.28250545298976365, 0.28190528879644583, 0.28126606968790346, 0.28058806706816153, 0.27987156835476396, 0.2791168767759037, 0.2783243111567555, 0.27749420569522193, 0.27662690972731097, 0.27572278748237933, 0.2747822178284778, 0.2738055940080493, 0.27279332336423767, 0.27174582705807226, 0.27066353977680485, 0.2695469094336783, 0.26839639685942096, 0.2672124754857591, 0.2659956310212555, 0.2647463611197815, 0.2634651750419402, 0.26215259330976176, 0.26080914735499905, 0.2594353791613538, 0.2580318409009723, 0.2565990945655476, 0.2551377115923758, 0.2536482724857106, 0.25213136643376866, 0.25058759092173666, 0.24901755134113446, 0.2474218605958911, 0.24580113870549136, 0.24415601240554774, 0.24248711474616003, 0.24079508468841693, 0.23908056669939998, 0.23734421034604458, 0.23558666988821464, 0.2338086038713435, 0.23201067471899345, 0.23019354832568267, 0.22835789365032538, 0.22650438231062864, 0.22463368817878526, 0.2227464869787973, 0.2208434558857627, 0.21892527312745053, 0.21699261758848598, 0.21504616841746227, 0.21308660463728923, 0.21111460475908422, 0.20913084639990198, 0.20713600590459647, 0.20513075797210073, 0.2031157752864005, 0.20109172815247373, 0.19905928413746005, 0.1970191077173133, 0.19497185992918714, 0.19291819802979154, 0.19085877515995114, 0.1887942400155888, 0.18672523652534706, 0.18465240353505252, 0.18257637449922048, 0.18049777717978294, 0.17841723335222254, 0.1763353585192754, 0.17425276163236492, 0.17217004482091475, 0.17008780312968075, 0.16800662426423055, 0.16592708834469408, 0.16384976766789194, 0.16177522647794712, 0.15970402074546575, 0.15763669795537527, 0.15557379690348588, 0.1535158475018416, 0.15146337059291298, 0.1494168777726736, 0.1473768712225966, 0.14534384355059352, 0.14331827764091323, 0.14130064651300603, 0.13929141318934965, 0.13729103057222788, 0.1352999413294389, 0.13331857778890654]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb4c8bf4d02394dfa9c107c96a4e1660c","data","plot data",["x", "y0"],[[-1.0, -0.985, -0.97, -0.955, -0.94, -0.925, -0.91, -0.895, -0.88, -0.865, -0.85, -0.835, -0.8200000000000001, -0.8049999999999999, -0.79, -0.775, -0.76, -0.745, -0.73, -0.7150000000000001, -0.7, -0.685, -0.67, -0.655, -0.64, -0.625, -0.61, -0.595, -0.5800000000000001, -0.565, -0.55, -0.535, -0.52, -0.505, -0.49, -0.475, -0.45999999999999996, -0.44500000000000006, -0.43000000000000005, -0.41500000000000004, -0.4, -0.385, -0.37, -0.355, -0.3400000000000001, -0.32500000000000007, -0.31000000000000005, -0.29500000000000004, -0.28, -0.265, -0.25, -0.235, -0.21999999999999997, -0.20500000000000007, -0.19000000000000006, -0.17500000000000004, -0.16000000000000003, -0.14500000000000002, -0.13, -0.11499999999999999, -0.10000000000000009, -0.08500000000000008, -0.07000000000000006, -0.05500000000000005, -0.040000000000000036, -0.025000000000000022, -0.010000000000000009, 0.004999999999999893, 0.020000000000000018, 0.03499999999999992, 0.050000000000000044, 0.06499999999999995, 0.08000000000000007, 0.09499999999999997, 0.10999999999999988, 0.125, 0.1399999999999999, 0.15500000000000003, 0.16999999999999993, 0.18500000000000005, 0.19999999999999996, 0.21499999999999986, 0.22999999999999998, 0.24499999999999988, 0.26, 0.2749999999999999, 0.29000000000000004, 0.30499999999999994, 0.31999999999999984, 0.33499999999999996, 0.34999999999999987, 0.365, 0.3799999999999999, 0.395, 0.4099999999999999, 0.42500000000000004, 0.43999999999999995, 0.45499999999999985, 0.47, 0.4849999999999999, 0.5, 0.5149999999999999, 0.53, 0.5449999999999999, 0.56, 0.575, 0.5899999999999999, 0.605, 0.6199999999999999, 0.635, 0.6499999999999999, 0.665, 0.6799999999999999, 0.6949999999999998, 0.71, 0.7249999999999999, 0.74, 0.7549999999999999, 0.77, 0.7849999999999999, 0.7999999999999998, 0.815, 0.8299999999999998, 0.845, 0.8599999999999999, 0.875, 0.8899999999999999, 0.905, 0.9199999999999999, 0.9349999999999998, 0.95, 0.9649999999999999, 0.98, 0.9949999999999999, 1.0099999999999998, 1.025, 1.04, 1.0549999999999997, 1.0699999999999998, 1.085, 1.1, 1.1149999999999998, 1.13, 1.145, 1.1600000000000001, 1.1749999999999998, 1.19, 1.205, 1.2199999999999998, 1.2349999999999999, 1.25, 1.2650000000000001, 1.2799999999999998, 1.295, 1.31, 1.3249999999999997, 1.3399999999999999, 1.355, 1.37, 1.3849999999999998, 1.4, 1.415, 1.4299999999999997, 1.4449999999999998, 1.46, 1.475, 1.4899999999999998, 1.505, 1.52, 1.5349999999999997, 1.5499999999999998, 1.565, 1.58, 1.5949999999999998, 1.6099999999999999, 1.625, 1.6399999999999997, 1.6549999999999998, 1.67, 1.685, 1.6999999999999997, 1.7149999999999999, 1.73, 1.745, 1.7599999999999998, 1.775, 1.79, 1.8049999999999997, 1.8199999999999998, 1.835, 1.85, 1.8649999999999998, 1.88, 1.895, 1.9099999999999997, 1.9249999999999998, 1.94, 1.955, 1.9699999999999998, 1.9849999999999999, 2.0], [0.06040969326783541, 0.06189042399952771, 0.06339933087921856, 0.06493671943524737, 0.06650289233862505, 0.06809814921185642, 0.06972278643602847, 0.07137709695627936, 0.07306137008576541, 0.07477589130824558, 0.07652094207940996, 0.07829679962707792, 0.08010373675039684, 0.08194202161817854, 0.08381191756650641, 0.08571368289575654, 0.08764757066717688, 0.08961382849916666, 0.09161269836341068, 0.0936444163810155, 0.09570921261880361, 0.09780731088592298, 0.09993892853092878, 0.1021042762395008, 0.10430355783295753, 0.10653697006773322, 0.10880470243598306, 0.1111069369674883, 0.11344384803302598, 0.11581560214937814, 0.11822235778615187, 0.12066426517458162, 0.12314146611848953, 0.12565409380757742, 0.12820227263322614, 0.1307861180069747, 0.13340573618185902, 0.13606122407678112, 0.13875266910408635, 0.14148014900052064, 0.14424373166174453, 0.1470434749805738, 0.14987942668911924, 0.15275162420499877, 0.1556600944817852, 0.15860485386386292, 0.16158590794585637, 0.16460325143679155, 0.16765686802915736, 0.1707467302730199, 0.17387279945534884, 0.17703502548470929, 0.18023334678146752, 0.18346769017365994, 0.18673797079866583, 0.19004409201082817, 0.19338594529515318, 0.1967634101872271, 0.20017635419947188, 0.203624632753868, 0.20710808912126266, 0.21062655436737443, 0.21417984730561046, 0.21776777445679274, 0.22139013001589958, 0.22504669582591252, 0.22873724135885842, 0.23246152370412854, 0.2362192875641529, 0.24001026525749958, 0.24383417672946517, 0.24769072957021465, 0.2515796190405225, 0.2555005281051621, 0.2594531274739831, 0.2634370756507085, 0.26745201898947935, 0.27149759175916444, 0.27557341621544906, 0.2796791026807093, 0.2838142496316679, 0.2879784437948254, 0.2921712602496509, 0.29639226253950857, 0.3006410027902925, 0.30491702183672964, 0.3092198493563114, 0.31354900401079777, 0.3179039935952386, 0.32228431519444645, 0.3266894553468468, 0.33111889021562724, 0.33557208576709774, 0.34004849795616954, 0.3445475729188503, 0.3490687471716496, 0.3536114478177783, 0.35817509276002346, 0.3627590909201678, 0.367362842464822, 0.3719857390375285, 0.3766271639969885, 0.3812864926612618, 0.38596309255777717, 0.3906563236789913, 0.39536553874352265, 0.4000900834625871, 0.404829296811551, 0.4095825113064151, 0.41434905328504024, 0.4191282431929131, 0.423919395873255, 0.42872182086126465, 0.43353482268228694, 0.4383577011536912, 0.443189751690242, 0.4480302656127415, 0.4528785304597158, 0.45773383030191905, 0.46259544605942315, 0.4674626558210586, 0.47233473516597135, 0.4772109574870551, 0.4820905943160203, 0.486972915649856, 0.49185719027844177, 0.49674268611306394, 0.5016286705155903, 0.5065144106280577, 0.5113991737024225, 0.5162822274302314, 0.5211628402719601, 0.526040281785777, 0.530913822955483, 0.5357827365173851, 0.5406462972858556, 0.5455037824773374, 0.5503544720325526, 0.5551976489366748, 0.5600325995372288, 0.5648586138594821, 0.5696749859190966, 0.5744810140318108, 0.5792760011199252, 0.5840592550153696, 0.5888300887591326, 0.5935878208968366, 0.5983317757702469, 0.603061283804509, 0.6077756817909088, 0.6124743131649588, 0.6171565282796164, 0.621821684673445, 0.6264691473335358, 0.6310982889530098, 0.6357084901829311, 0.6402991398784605, 0.6448696353390914, 0.6494193825428104, 0.653947796374037, 0.6584543008451956, 0.6629383293117863, 0.6673993246808234, 0.6718367396125181, 0.6762500367150904, 0.6806386887325973, 0.6850021787256767, 0.6893400002451114, 0.6936516574981205, 0.6979366655072998, 0.7021945502621352, 0.7064248488630186, 0.7106271096577105, 0.7148008923701903, 0.7189457682218527, 0.723061320045006, 0.7271471423886451, 0.7312028416164713, 0.7352280359971409, 0.7392223557867341, 0.7431854433034379, 0.7471169529944491, 0.7510165514951044, 0.754883917680258, 0.7587187427079283, 0.7625207300552466, 0.7662895955467423, 0.7700250673750113, 0.7737268861138167, 0.7773948047236781, 0.781028588550013, 0.7846280153139005, 0.7881928750955388, 0.791722970310482, 0.7952181156787388, 0.7986781381868279, 0.8021028770428851, 0.8054921836249285, 0.8088459214223854, 0.8121639659709974, 0.8154462047812188]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td282ce120ce44f72b3910741b0625523",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td064555cce574a00a91d60204ca367e2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The colors match the earlier category legend: teal is low, gold is middle, and salmon is high. A more diffuse process smooths the effect of the root's location on the final category. Species on one tree are correlated, however, so these marginal probabilities do not imply independent category draws across tips.

## From simulated categories to analysis

The [threshold fitting and ancestral reconstruction notebook](pcm-fit-discrete-threshold.md) demonstrates posterior estimation from tip categories, including uncertainty in ancestral liabilities and categories. Use the observed category column as input. The simulated liabilities and internal states are truth with which to evaluate an analysis; supplying them as observations would change the question.

Only relative liability location and scale are identified from categories alone. The current inference method fixes diffusion to one and the first cut to zero. For simulations with positive `sigma2`, subtract the first cut from every liability, cutpoint, and root value, then divide by `sqrt(sigma2)` to express the same categories in that convention. Transform any root-prior parameters consistently. The main example already uses that convention. Zero diffusion is a valid deterministic simulation boundary, but has no corresponding nondegenerate standardized model.

For different biological questions, [ordinary discrete simulation](pcm-simulate-discrete.md) models direct transitions between states, [hidden-state simulation](pcm-simulate-discrete-hidden.md) models changes among unobserved rate regimes, and [correlated-character simulation](pcm-simulate-discrete-correlated.md) models dependence between two binary traits. Choose among them according to the evolutionary process and observations you intend to study.

## Validation

The public simulation path is tested against independent Gaussian calculations for both liabilities and observed categories. A confirmation study generated **120,000 complete simulations** across six scenarios. All **1,371 statistical checks and 52 deterministic checks passed** their declared bounds.

The reference obtains liability covariance from the branch lengths shared by each pair of root-to-node paths. It evaluates category probabilities by integrating the corresponding Gaussian intervals, including joint probabilities for pairs of nodes. These calculations check shared ancestry and category assignment together; they do not rely on reproducing the output of the underlying BM simulator as their reference.

The scenarios include binary and ordered characters, unequal tip ages, multifurcations, zero and very short branches, shifted liability scales, and zero diffusion. Fixed roots, zero-length transitions, and the category assigned to every saved liability are checked directly. Further regression tests verify category ordering, output storage, repeatable seeds, unit changes, and the exact treatment of cutpoints. Deliberately altered variances, node dependence, and category assignments are rejected by the validation checks.

Statistical bounds account for Monte Carlo variation across the whole study, with a combined false-failure allowance of `1e-6`; numerical integration error is accounted for separately. This provides strong distributional evidence for the implemented BM-liability simulation framework, alongside its input and output contract tests. The [confirmation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/results-threshold-analytic.json), [independent reference](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_simulation/run_threshold_analytic.py), and [regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_threshold_analytic.py) document this evidence.

## References

- Felsenstein, J. (2005). [Using the quantitative genetic threshold model for inferences between and within species](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569509/). *Philosophical Transactions of the Royal Society B*, 360, 1427–1434. Evolutionary interpretation of continuous liabilities underlying discrete characters.
- Felsenstein, J. (2012). [A comparative method for both discrete and continuous characters using the threshold model](https://doi.org/10.1086/663681). *The American Naturalist*, 179, 145–156. Comparative inference using evolving liabilities.
- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Ordered-state ancestral reconstruction through latent liabilities.
