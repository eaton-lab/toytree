<div class="nb-md-page-hook" aria-hidden="true"></div>

<a id="ordered-traits-from-a-continuous-liability"></a>

# Fitting a Brownian threshold model

Discrete categories can reflect an underlying continuous biological propensity. Under a *threshold model*, this unobserved variable—the **liability**—evolves along a phylogeny, and thresholds divide its values into categories. For example, white, pink, and red flowers might reflect different levels of pigment production. The fitted liability is an abstract score whose biological interpretation depends on the trait being studied. The phylogenetic framework follows [Felsenstein (2005)](#references), with Bayesian ancestral estimation developed by [Revell (2014)](#references).

This tutorial shows how to fit and assess a **Brownian-motion (BM) threshold model**, using a simulated trait with low, middle, and high states. We generate data with `simulate_discrete_threshold_trait`, then use `fit_discrete_threshold_mcmc` to fit only the observed tip categories. We examine uncertainty in the liabilities and thresholds, check posterior sampling, and explore fixed thresholds, prior sensitivity, and posterior predictions. The method also supports binary traits, which have a single fixed threshold.

The resulting fit provides the starting point for ancestral state reconstruction in the [companion tutorial](pcm-asr-discrete-threshold.md). The separate [MCMC diagnostics and continuation guide](pcm-fit-discrete-threshold-optimization.md) covers sampling options, longer runs, and saved analyses for BM, OU, and regime models.

For a switch in a **measured continuous predictor**, see the Cookbook on [phylogenetic threshold regression](cookbook-pgls-threshold-switches.md). That method compares step and continuous regressions; this page models categories obtained by cutting an evolving latent liability. For uncertain expression means, shared or pathway-specific cutoffs, and sigmoid alternatives, see [nonlinear hierarchical PGLS](cookbook-pgls-nonlinear-uncertainty.md).

## Choose a tutorial

| Your question | Tutorial |
| --- | --- |
| How do categories relate to an underlying liability, and how do I fit a first model? | **Brownian motion (BM)** — this page |
| Does liability tend to return toward a preferred level, and on what timescale? | [Single-optimum OU](pcm-fit-discrete-threshold-ou.md) |
| Given an environmental history, how do preferred liabilities differ among environments? | [OU with known regimes](pcm-fit-discrete-threshold-regime.md) |
| Does my fit need more sampling, and how do I save or continue it? | [MCMC diagnostics and continuation](pcm-fit-discrete-threshold-optimization.md) |

The BM and sampling tutorials share a 30-tip example. The OU tutorial uses 100 tips, and the regime tutorial uses 36 tips with two exposed patches. Consult the sampling guide whenever a fit needs attention; the model tutorials supply the biological assumptions. Ancestral interpretation continues in the [reconstruction tutorial](pcm-asr-discrete-threshold.md).

## Why fit a threshold model?

For the single-trait method shown here, a central biological use is **ancestral state reconstruction**: for example, was a clade's ancestor likely to express a trait at a low, middle, or high level? Fitting learns a joint distribution of possible liabilities and cutpoints, so reconstruction can account for uncertainty in both. This is the application developed by [Revell (2014)](#references).

A category is modeled as an interval on a continuous score. A species near a threshold can readily cross it, while a species deep inside the same interval is less likely to do so over a short branch. Modeling the underlying quantitative character therefore allows transition probabilities to depend on both branch length and the starting liability's distance from an interval edge. In a [discrete CTMC](pcm-fit-discrete.md), transition probabilities depend on the current category and elapsed time. Under the threshold model, they also depend on the unobserved liability within that category. Use CTMC models for hypotheses stated directly in terms of category-to-category transition rates; use a threshold model when a latent continuous mechanism is scientifically meaningful.

**Cutpoints** locate category boundaries, and **gaps** measure the distances between neighboring cutpoints. Their fitted values describe boundaries on a normalized liability scale, rather than pigment concentrations or other measured physiological quantities. For a binary trait, the sole cut is fixed at zero and inference focuses on liabilities and ancestral category probabilities. For our low/middle/high example, the aim is to carry uncertainty about both liabilities and boundaries into estimates of ancestral categories.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## Example data (simulation)

The input consists of a phylogeny and a discrete trait observed at its tips. Here we simulate the trait so that we can compare the fitted estimates with known generating values. See [simulate threshold characters](pcm-simulate-discrete-threshold.md) for details of the simulation method.

Brownian motion adds independent Normal changes along each branch: a branch of duration $t$ has liability increment variance $\sigma^2t$. There is no attraction toward an optimum. With cuts at 0 and 0.9, our three categories are **low** ($L<0$), **middle** ($0\le L<0.9$), and **high** ($L\ge0.9$).

We first rescale the tree to height one, our [recommended convention](#recommended-normalize-the-tree-height) for threshold inference. Simulating after this step keeps the generating and fitted values in the same liability units.


```python
# an example tree
tree = toytree.rtree.birth_death_conditioned_tree(ntips=30, crown_age=1.5, seed=921)

# Save the original time scale, then use a tree of height one for analysis.
original_height = tree.treenode.height
tree = tree.mod.edges_scale_to_root_height(1.0)
```


```python
# simulate discrete trait and its liability on the tree
tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9],
    root_state=0.35,
    sigma2=1.0,
    state_labels=["low", "middle", "high"],
    name="trait",
    seed=922,
    inplace=True,
)

# store a copy of the discrete trait for only the tips
tree.set_node_data("trait_", tree.get_tip_data("trait"), inplace=True);
```


```python
# show the example data
tree.get_node_data(["name", "trait", "trait_", "trait_liability"]).head()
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
      <th>name</th>
      <th>trait</th>
      <th>trait_</th>
      <th>trait_liability</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>r10</td>
      <td>low</td>
      <td>low</td>
      <td>-0.459416</td>
    </tr>
    <tr>
      <th>1</th>
      <td>r21</td>
      <td>high</td>
      <td>high</td>
      <td>1.969484</td>
    </tr>
    <tr>
      <th>2</th>
      <td>r19</td>
      <td>middle</td>
      <td>middle</td>
      <td>0.575437</td>
    </tr>
    <tr>
      <th>3</th>
      <td>r0</td>
      <td>middle</td>
      <td>middle</td>
      <td>0.092375</td>
    </tr>
    <tr>
      <th>4</th>
      <td>r12</td>
      <td>middle</td>
      <td>middle</td>
      <td>0.034929</td>
    </tr>
  </tbody>
</table>
</div>



The simulator returns both the category and its generating liability. Below we visualize both on the tree. Species in the same category can have different liabilities, which affects their probability of changing category over a given branch. We use the categories to learn about the unobserved liabilities and their boundaries, then carry that uncertainty into ancestral reconstruction.

Although we simulate data for every node, we pass only the tip category data to the inference method below. The numeric liabilities and simulated internal categories are withheld. In an empirical analysis those liabilities would usually be unknown.


```python
# draw the tree
canvas, axes, mark = tree.draw(
    width=650, height=400, layout="d", scale_bar=True,
    label="Tip categories and simulated liability before fitting",
)

# add discrete character states at tips
t0 = tree.annotate.add_tip_markers(
    axes,
    size=10,
    color=("trait_", "Set2"),
)

# add continuous liability state at tips
t1 = tree.annotate.add_tip_tiles(
    axes,
    offset=45, depth=20,
    color=("trait_liability", "BlueRed"),
    style={"stroke": "#262626"},
)

# add legends
tree.annotate.add_legend_from_annotation_marker(axes, t0, label="Expression")
tree.annotate.add_color_scale_from_annotation_marker(axes, t1, gap=15, label="Liability");
```


<div class="toyplot" id="tb3902aad741a4e11bedcde93b77b9b7e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="400.0px" viewBox="0 0 650.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6b75292280b44cebbf0336694a2667a3"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t27d10fd2d6b446e7a046845fb92482f9-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="tf9afd43448aa4effb1a5d68afe1d23e2"><clipPath id="ta85810c7cfa34d22a645418277ae305b"><rect x="44.80946573527742" y="50.0" width="550.0" height="300.0"></rect></clipPath><g clip-path="url(#ta85810c7cfa34d22a645418277ae305b)"></g><g class="toyplot-coordinates-Axis" id="t16d1c8887e8046f8b3228c3e8095204b" transform="translate(44.80946573527742,350.0)rotate(-90.0)"><line x1="125.36042394061505" y1="0" x2="299.00329617220734" y2="0" style=""></line><g><line x1="125.36042394061505" y1="0" x2="125.36042394061505" y2="5.0" style=""></line><line x1="212.18186005641118" y1="0" x2="212.18186005641118" y2="5.0" style=""></line><line x1="299.00329617220734" y1="0" x2="299.00329617220734" y2="5.0" style=""></line></g><g><g transform="translate(125.36042394061505,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(212.18186005641118,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(299.00329617220734,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tee4bf405fc344017a383ceba61403309"><clipPath id="t602901fb86d149c5a47e93fec3c70ea9"><rect x="35.0" y="35.0" width="580.0" height="330.0"></rect></clipPath><g clip-path="url(#t602901fb86d149c5a47e93fec3c70ea9)"><g class="toytree-Annotation-TipTiles" id="t2ce294f80e9e4dcaa453ffa1da057e2d" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"><path id="TipTile-0" d="M 59.318065 269.63958 L 74.700867 269.63958 L 74.700867 289.63958 L 59.318065 289.63958 Z" style="fill:rgb(47.7%,71.2%,83.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-1" d="M 74.700867 269.63958 L 90.083669 269.63958 L 90.083669 289.63958 L 74.700867 289.63958 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-2" d="M 90.083669 269.63958 L 105.46647 269.63958 L 105.46647 289.63958 L 90.083669 289.63958 Z" style="fill:rgb(98.8%,88.0%,81.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-3" d="M 105.46647 269.63958 L 120.84927 269.63958 L 120.84927 289.63958 L 105.46647 289.63958 Z" style="fill:rgb(87.2%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-4" d="M 120.84927 269.63958 L 136.23208 269.63958 L 136.23208 289.63958 L 120.84927 289.63958 Z" style="fill:rgb(84.6%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-5" d="M 136.23208 269.63958 L 151.61488 269.63958 L 151.61488 289.63958 L 136.23208 289.63958 Z" style="fill:rgb(99.1%,85.4%,77.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-6" d="M 151.61488 269.63958 L 166.99768 269.63958 L 166.99768 289.63958 L 151.61488 289.63958 Z" style="fill:rgb(87.7%,92.5%,95.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-7" d="M 166.99768 269.63958 L 182.38048 269.63958 L 182.38048 289.63958 L 166.99768 289.63958 Z" style="fill:rgb(87.1%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-8" d="M 182.38048 269.63958 L 197.76328 269.63958 L 197.76328 289.63958 L 182.38048 289.63958 Z" style="fill:rgb(88.1%,47.2%,37.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-9" d="M 197.76328 269.63958 L 213.14609 269.63958 L 213.14609 289.63958 L 197.76328 289.63958 Z" style="fill:rgb(81.7%,33.1%,28.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-10" d="M 213.14609 269.63958 L 228.52889 269.63958 L 228.52889 289.63958 L 213.14609 289.63958 Z" style="fill:rgb(55.6%,76.2%,86.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-11" d="M 228.52889 269.63958 L 243.91169 269.63958 L 243.91169 289.63958 L 228.52889 289.63958 Z" style="fill:rgb(94.8%,95.9%,96.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-12" d="M 243.91169 269.63958 L 259.29449 269.63958 L 259.29449 289.63958 L 243.91169 289.63958 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-13" d="M 259.29449 269.63958 L 274.6773 269.63958 L 274.6773 289.63958 L 259.29449 289.63958 Z" style="fill:rgb(98.3%,80.4%,71.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-14" d="M 274.6773 269.63958 L 290.0601 269.63958 L 290.0601 289.63958 L 274.6773 289.63958 Z" style="fill:rgb(81.9%,89.8%,94.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-15" d="M 290.0601 269.63958 L 305.4429 269.63958 L 305.4429 289.63958 L 290.0601 289.63958 Z" style="fill:rgb(73.7%,85.6%,91.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-16" d="M 305.4429 269.63958 L 320.8257 269.63958 L 320.8257 289.63958 L 305.4429 289.63958 Z" style="fill:rgb(7.8%,30.1%,53.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-17" d="M 320.8257 269.63958 L 336.2085 269.63958 L 336.2085 289.63958 L 320.8257 289.63958 Z" style="fill:rgb(33.4%,62.2%,78.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-18" d="M 336.2085 269.63958 L 351.59131 269.63958 L 351.59131 289.63958 L 336.2085 289.63958 Z" style="fill:rgb(99.1%,86.3%,78.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-19" d="M 351.59131 269.63958 L 366.97411 269.63958 L 366.97411 289.63958 L 351.59131 289.63958 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-20" d="M 366.97411 269.63958 L 382.35691 269.63958 L 382.35691 289.63958 L 366.97411 289.63958 Z" style="fill:rgb(14.1%,41.5%,68.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-21" d="M 382.35691 269.63958 L 397.73971 269.63958 L 397.73971 289.63958 L 382.35691 289.63958 Z" style="fill:rgb(8.9%,32.2%,56.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-22" d="M 397.73971 269.63958 L 413.12251 269.63958 L 413.12251 289.63958 L 397.73971 289.63958 Z" style="fill:rgb(26.4%,57.7%,76.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-23" d="M 413.12251 269.63958 L 428.50532 269.63958 L 428.50532 289.63958 L 413.12251 289.63958 Z" style="fill:rgb(90.8%,94.0%,95.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-24" d="M 428.50532 269.63958 L 443.88812 269.63958 L 443.88812 289.63958 L 428.50532 289.63958 Z" style="fill:rgb(74.9%,86.2%,92.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-25" d="M 443.88812 269.63958 L 459.27092 269.63958 L 459.27092 289.63958 L 443.88812 289.63958 Z" style="fill:rgb(96.9%,96.5%,96.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-26" d="M 459.27092 269.63958 L 474.65372 269.63958 L 474.65372 289.63958 L 459.27092 289.63958 Z" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-27" d="M 474.65372 269.63958 L 490.03653 269.63958 L 490.03653 289.63958 L 474.65372 289.63958 Z" style="fill:rgb(97.0%,96.4%,96.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-28" d="M 490.03653 269.63958 L 505.41933 269.63958 L 505.41933 289.63958 L 490.03653 289.63958 Z" style="fill:rgb(65.4%,81.4%,89.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-29" d="M 505.41933 269.63958 L 520.80213 269.63958 L 520.80213 289.63958 L 505.41933 289.63958 Z" style="fill:rgb(70.5%,10.8%,17.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path></g><g class="toytree-mark-Toytree" id="t16096778f72049b0833c01e1d029df2f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 78.5 131.1 L 67.0 131.1 L 67.0 224.6" id="31,0" style=""></path><path d="M 90.1 144.5 L 82.4 144.5 L 82.4 224.6" id="30,1" style=""></path><path d="M 90.1 144.5 L 97.8 144.5 L 97.8 224.6" id="30,2" style=""></path><path d="M 130.5 135.5 L 113.2 135.5 L 113.2 224.6" id="34,3" style=""></path><path d="M 136.2 172.6 L 128.5 172.6 L 128.5 224.6" id="32,4" style=""></path><path d="M 136.2 172.6 L 143.9 172.6 L 143.9 224.6" id="32,5" style=""></path><path d="M 147.8 138.6 L 159.3 138.6 L 159.3 224.6" id="33,6" style=""></path><path d="M 186.2 160.6 L 174.7 160.6 L 174.7 224.6" id="37,7" style=""></path><path d="M 197.8 215.1 L 190.1 215.1 L 190.1 224.6" id="36,8" style=""></path><path d="M 197.8 215.1 L 205.5 215.1 L 205.5 224.6" id="36,9" style=""></path><path d="M 228.5 186.8 L 220.8 186.8 L 220.8 224.6" id="38,10" style=""></path><path d="M 228.5 186.8 L 236.2 186.8 L 236.2 224.6" id="38,11" style=""></path><path d="M 259.3 194.6 L 251.6 194.6 L 251.6 224.6" id="39,12" style=""></path><path d="M 259.3 194.6 L 267.0 194.6 L 267.0 224.6" id="39,13" style=""></path><path d="M 248.7 120.7 L 282.4 120.7 L 282.4 224.6" id="42,14" style=""></path><path d="M 273.2 104.3 L 297.8 104.3 L 297.8 224.6" id="43,15" style=""></path><path d="M 324.7 168.4 L 313.1 168.4 L 313.1 224.6" id="46,16" style=""></path><path d="M 336.2 190.4 L 328.5 190.4 L 328.5 224.6" id="45,17" style=""></path><path d="M 336.2 190.4 L 343.9 190.4 L 343.9 224.6" id="45,18" style=""></path><path d="M 367.0 205.8 L 359.3 205.8 L 359.3 224.6" id="47,19" style=""></path><path d="M 367.0 205.8 L 374.7 205.8 L 374.7 224.6" id="47,20" style=""></path><path d="M 378.5 167.2 L 390.0 167.2 L 390.0 224.6" id="48,21" style=""></path><path d="M 439.6 108.0 L 405.4 108.0 L 405.4 224.6" id="56,22" style=""></path><path d="M 428.5 197.5 L 420.8 197.5 L 420.8 224.6" id="51,23" style=""></path><path d="M 428.5 197.5 L 436.2 197.5 L 436.2 224.6" id="51,24" style=""></path><path d="M 459.3 222.1 L 451.6 222.1 L 451.6 224.6" id="52,25" style=""></path><path d="M 459.3 222.1 L 467.0 222.1 L 467.0 224.6" id="52,26" style=""></path><path d="M 470.8 220.9 L 482.3 220.9 L 482.3 224.6" id="53,27" style=""></path><path d="M 473.7 143.5 L 497.7 143.5 L 497.7 224.6" id="55,28" style=""></path><path d="M 476.3 80.5 L 513.1 80.5 L 513.1 224.6" id="57,29" style=""></path><path d="M 78.5 131.1 L 90.1 131.1 L 90.1 144.5" id="31,30" style=""></path><path d="M 104.5 103.3 L 78.5 103.3 L 78.5 131.1" id="35,31" style=""></path><path d="M 147.8 138.6 L 136.2 138.6 L 136.2 172.6" id="33,32" style=""></path><path d="M 130.5 135.5 L 147.8 135.5 L 147.8 138.6" id="34,33" style=""></path><path d="M 104.5 103.3 L 130.5 103.3 L 130.5 135.5" id="35,34" style=""></path><path d="M 188.9 83.9 L 104.5 83.9 L 104.5 103.3" id="44,35" style=""></path><path d="M 186.2 160.6 L 197.8 160.6 L 197.8 215.1" id="37,36" style=""></path><path d="M 215.1 129.8 L 186.2 129.8 L 186.2 160.6" id="41,37" style=""></path><path d="M 243.9 181.4 L 228.5 181.4 L 228.5 186.8" id="40,38" style=""></path><path d="M 243.9 181.4 L 259.3 181.4 L 259.3 194.6" id="40,39" style=""></path><path d="M 215.1 129.8 L 243.9 129.8 L 243.9 181.4" id="41,40" style=""></path><path d="M 248.7 120.7 L 215.1 120.7 L 215.1 129.8" id="42,41" style=""></path><path d="M 273.2 104.3 L 248.7 104.3 L 248.7 120.7" id="43,42" style=""></path><path d="M 188.9 83.9 L 273.2 83.9 L 273.2 104.3" id="44,43" style=""></path><path d="M 270.2 67.5 L 188.9 67.5 L 188.9 83.9" id="50,44" style=""></path><path d="M 324.7 168.4 L 336.2 168.4 L 336.2 190.4" id="46,45" style=""></path><path d="M 351.6 159.4 L 324.7 159.4 L 324.7 168.4" id="49,46" style=""></path><path d="M 378.5 167.2 L 367.0 167.2 L 367.0 205.8" id="48,47" style=""></path><path d="M 351.6 159.4 L 378.5 159.4 L 378.5 167.2" id="49,48" style=""></path><path d="M 270.2 67.5 L 351.6 67.5 L 351.6 159.4" id="50,49" style=""></path><path d="M 373.3 51.0 L 270.2 51.0 L 270.2 67.5" id="58,50" style=""></path><path d="M 449.7 196.7 L 428.5 196.7 L 428.5 197.5" id="54,51" style=""></path><path d="M 470.8 220.9 L 459.3 220.9 L 459.3 222.1" id="53,52" style=""></path><path d="M 449.7 196.7 L 470.8 196.7 L 470.8 220.9" id="54,53" style=""></path><path d="M 473.7 143.5 L 449.7 143.5 L 449.7 196.7" id="55,54" style=""></path><path d="M 439.6 108.0 L 473.7 108.0 L 473.7 143.5" id="56,55" style=""></path><path d="M 476.3 80.5 L 439.6 80.5 L 439.6 108.0" id="57,56" style=""></path><path d="M 373.3 51.0 L 476.3 51.0 L 476.3 80.5" id="58,57" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(67.0095,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(82.3923,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(97.7751,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(113.158,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(128.541,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(143.923,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(159.306,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(174.689,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(190.072,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(205.455,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(220.837,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(236.22,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(251.603,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(266.986,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(282.369,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(297.751,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(313.134,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(328.517,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(343.9,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(359.283,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(374.666,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(390.048,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(405.431,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(420.814,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(436.197,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(451.58,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(466.962,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(482.345,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(497.728,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(513.111,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toytree-Annotation-Markers" id="t7e09cafa6fe94e5a84c35b3ad21ceff2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(67.0095,224.64)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(82.3923,224.64)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(97.7751,224.64)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(113.158,224.64)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(128.541,224.64)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(143.923,224.64)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(159.306,224.64)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(174.689,224.64)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(190.072,224.64)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(205.455,224.64)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(220.837,224.64)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(236.22,224.64)"><circle r="5.0"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(251.603,224.64)"><circle r="5.0"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(266.986,224.64)"><circle r="5.0"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(282.369,224.64)"><circle r="5.0"></circle></g><g id="Mark-15" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(297.751,224.64)"><circle r="5.0"></circle></g><g id="Mark-16" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(313.134,224.64)"><circle r="5.0"></circle></g><g id="Mark-17" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(328.517,224.64)"><circle r="5.0"></circle></g><g id="Mark-18" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(343.9,224.64)"><circle r="5.0"></circle></g><g id="Mark-19" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(359.283,224.64)"><circle r="5.0"></circle></g><g id="Mark-20" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(374.666,224.64)"><circle r="5.0"></circle></g><g id="Mark-21" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(390.048,224.64)"><circle r="5.0"></circle></g><g id="Mark-22" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(405.431,224.64)"><circle r="5.0"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(420.814,224.64)"><circle r="5.0"></circle></g><g id="Mark-24" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(436.197,224.64)"><circle r="5.0"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(451.58,224.64)"><circle r="5.0"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(466.962,224.64)"><circle r="5.0"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(482.345,224.64)"><circle r="5.0"></circle></g><g id="Mark-28" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(497.728,224.64)"><circle r="5.0"></circle></g><g id="Mark-29" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(513.111,224.64)"><circle r="5.0"></circle></g></g><g id="t5889f621622943a28c18936818df4545" class="toytree-Annotation-Legend" transform="translate(541.3617291787345,119.41813994358881)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.294999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="t27d10fd2d6b446e7a046845fb92482f9" class="toytree-Annotation-ColorScale" transform="translate(67.00946573527742,328.41457605938496)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t27d10fd2d6b446e7a046845fb92482f9-gradient-0)" x="0.0" y="0" width="446.1012634434571" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-17.01" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.354</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="111.52531586086428" y1="12.0" x2="111.52531586086428" y2="17.0"></line><g transform="translate(111.52531586086428,17.0)"><text x="-20.346" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5232</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="223.0506317217286" y1="12.0" x2="223.0506317217286" y2="17.0"></line><g transform="translate(223.0506317217286,17.0)"><text x="-18.348000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3077</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="334.5759475825929" y1="12.0" x2="334.5759475825929" y2="17.0"></line><g transform="translate(334.5759475825929,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.139</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="446.1012634434571" y1="12.0" x2="446.1012634434571" y2="17.0"></line><g transform="translate(446.1012634434571,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.969</text></g><g transform="translate(223.0506317217286,-15.575)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-167.26500000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip categories and simulated liability before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6b75292280b44cebbf0336694a2667a3";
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
        })(modules["toyplot.coordinates.Axis"],"t16d1c8887e8046f8b3228c3e8095204b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0057399639558098, "min": -0.721943966541963}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### State order and missing observations

You must provide the order of states by increasing liability. Provide this order to `fit_discrete_threshold_mcmc` using `state_labels`, store it in feature metadata, or use an ordered pandas categorical dtype. Without a declaration, the method uses integer labels `0, ..., nstates-1`; other labels require an explicit order. It never sorts category names alphabetically. The simulated data above store `state_labels` metadata automatically, as shown in the cell below. For your own data, the preferred approach is to store the state order in metadata during `set_node_data` or `set_node_data_from_dataframe`.

Note that an absent category should still be included in `nstates`. Do not remove a rare category simply to make a fit easier. Both tips and internal nodes can contain missing values. Leave internal categories missing unless they are independently known. An observed internal-node category constrains that node's liability to the corresponding interval, leaving its exact value uncertain. Liability does not change along zero-length edges and conflicting categories between nodes separated by such branches raise an error. In this example, `trait_` contains only tip categories; the simulated liabilities and internal categories remain withheld from fitting.


```python
# note: ordered 'state_labels' are stored in feature metadata
tree.feature_metadata['trait_']
```




    {'state_labels': ('low', 'middle', 'high'), 'type': 'categorical'}



### Other liability models

This page demonstrates the BM threshold model. For liability attracted toward a
preferred level, see [single-optimum OU threshold fitting](pcm-fit-discrete-threshold-ou.md).
For different preferred levels on branches assigned to known environments, see
[supplied-regime OU threshold fitting](pcm-fit-discrete-threshold-regime.md).
Both use the same ordered-category, cutpoint, and reconstruction conventions,
with their own explicit root assumptions and process-parameter diagnostics.

## The model

We fit a **Bayesian model** for the unobserved liabilities and any unknown cutpoints, conditional on the supplied tree and observed categories. The posterior combines the evolutionary model and category observations with explicit prior distributions. Markov chain Monte Carlo (MCMC) samples this joint posterior, allowing later summaries and ancestral reconstructions to include uncertainty in the estimated quantities.

### Liability evolution and category observations

Let $L_i$ denote the liability at node $i$. Under Brownian motion, a child inherits its parent's liability plus a Normal increment:

$$
L_{\mathrm{child}}\mid L_{\mathrm{parent}}
\sim \operatorname{Normal}(L_{\mathrm{parent}},\sigma^2 t),
$$

where $t$ is the branch length and the second Normal argument is the **variance**. Branches have independent increments conditional on their starting liabilities. The same cutpoints apply throughout the tree. In the three-state example, liabilities below the first cut give **low**, those between the cuts give **middle**, and those at or above the second cut give **high**. An observed category tells us which interval contains the liability.

| Quantity | Role in this BM model | How it is treated |
| --- | --- | --- |
| Node liabilities $L_i$ | Continuous propensities underlying tip and ancestral categories | Sampled jointly with the model parameters |
| Root liability $L_{\mathrm{root}}$ | Starting level for evolution on the tree | Estimated under its prior, or fixed with `root_state` |
| Diffusion $\sigma^2$ | Liability increment variance per branch-time unit | Fixed at **1** to define the scale |
| First cut $c_0$ | Boundary between the first two categories | Fixed at **0** to define the origin |
| Remaining cuts | Boundaries between higher categories | Estimated through positive gaps, or fixed with `thresholds` |

### The normalized liability scale

Categories alone cannot identify an arbitrary liability origin and diffusion scale. Shifting every liability and cut together leaves the categories unchanged; multiplying them by a positive factor while scaling diffusion accordingly does too. Fixing **the first cut at zero and diffusion at one** removes these ambiguities. A branch of length $t$ then has Brownian liability increment variance $t$.

Tree height is a separate choice, discussed below. Fitted cuts describe boundaries relative to evolutionary variation, rather than measured physiological values.

### What is a log gap?

A **cutpoint** locates a boundary on the liability axis. A **gap** measures the positive distance between two neighboring finite cutpoints. In our simulated example data, `threshold[0] = 0` and `threshold[1] = 0.9`, so the gap is `0.9`: it is the width of the middle category.

The sampler represents each gap by its natural logarithm:

$$\mathrm{gap}[j] = \mathrm{threshold}[j+1] - \mathrm{threshold}[j],\qquad
\mathrm{log\_gap}[j] = \log(\mathrm{gap}[j]).$$

A log gap can be any real number. Converting back with `exp(log_gap)` always gives a positive width, so cutpoints remain ordered. Here `log_gap[0] = log(0.9)`, approximately **−0.105**; a negative log gap means a width below one, not a negative interval. With $K$ categories there are $K-1$ finite cuts and $K-2$ gaps. The two outer categories extend without bounds and do not have finite widths. Binary traits have one anchored cut and no gap parameter.

The cuts and `log_gap` are two ways of describing the same category boundaries. Interpret a gap as the width of a liability interval rather than a transition rate.

The log transformation also changes how averages should be interpreted. A Normal prior with `log_gap_mean=0` has **median gap** `exp(0)=1`; that is not its mean gap. Likewise, exponentiating the posterior mean of `log_gap` generally does not equal the posterior mean gap. To summarize widths in liability units, compute them for each draw—for example, `np.diff(fit.threshold_draws, axis=-1)`—and then summarize those widths.

### Priors

With no supplied root or cuts, the default priors are:

$$
L_{\mathrm{root}}\sim\operatorname{Normal}(0,2^2),\qquad
\log g_j\sim\operatorname{Normal}(0,1),
$$

independently for each positive gap $g_j=c_{j+1}-c_j$. Thus the root prior has standard deviation two, and each gap has a lognormal prior with **median one** and a substantial right tail. The root prior and Brownian process together determine the joint distribution of the other node liabilities.

Use `priors` to change `root_mean`, `root_sd`, `log_gap_mean`, or `log_gap_sd`. These describe prior beliefs in the identified liability units and can matter when categories are rare or absent. A supplied `root_state` fixes a liability value; supplied `thresholds` fix the cuts, so the corresponding priors are inactive and those values have no estimated uncertainty. The fit retains the resolved priors in `fit.priors`. A [smaller example below](#examine-prior-sensitivity) shows how to assess their influence.

The root prior is a distribution over a continuous liability, not a uniform prior over categories. For example, the default centered Normal prior puts half its mass below the first cut at zero. The other half is divided between the middle and upper categories according to the second cut.

#### Recommended: normalize the tree height

**We recommend rescaling the analysis tree to height one before fitting.** Height is the longest root-to-tip distance. The call `tree.mod.edges_scale_to_root_height(1.0)`, shown above, returns a copy with all branch lengths multiplied by the same factor, preserving their relative lengths and the topology.

With diffusion fixed at one, a height-one tree gives **one standard deviation of Brownian change over its full height**. The default gap prior (median one) and root prior (SD two) then have consistent meanings relative to evolutionary variation, whether the original branches were measured in years or millions of years.

The fitter uses the branch lengths you supply and does not normalize automatically. Use the same normalized tree for fitting, ancestral reconstruction, and posterior prediction. If fixed liability values or informative priors are already specified in another scale, convert them as described below.

<details markdown="1">
<summary>Technical detail: retaining or converting other units</summary>

If every branch length is multiplied by $b$ while diffusion stays fixed at one, an equivalent categorical model multiplies liabilities, fixed cuts, root values, and root-prior means/SDs by $\sqrt b$. Add $\log(b)/2$ to `log_gap_mean`; **`log_gap_sd` stays unchanged**. For example, a height-one tree expressed at height one million uses root SD 2,000 instead of 2 and log-gap mean $\log(1{,}000)$ instead of zero. The defaults do not perform these conversions for you.

For OU, also multiply optima and their Normal prior means/SDs by $\sqrt b$, divide alpha by $b$, and subtract $\log(b)$ from a supplied log-alpha prior mean. Its log SD stays unchanged.

For simulation with an arbitrary first cut $c_0$ and diffusion variance $\sigma^2>0$, first identify the liability scale using $L^*=(L-c_0)/\sqrt{\sigma^2}$, applying the same transformation to cuts, roots and optima. If you also rescale the branches, apply the $\sqrt b$ factor as well. After conversion, the priors describe the same assumptions in the new units.

</details>

For this example, we estimate the root and other node liabilities and one positive gap, with diffusion fixed at one and the first cut fixed at zero. The height-one tree and default priors define the scale on which we interpret those estimates.

## Fit a threshold model

We now use MCMC to sample the posterior for the low/middle/high observations in `trait_`. The fit estimates the root and other node liabilities and the positive gap defining the middle category, using the default priors described above.

Here, `nsteps` includes the initial `burnin` sweeps. The example retains 9,000 draws from each of four independent chains, with `thin=1` saving every post-burnin sweep. For choosing a sampling budget and continuing an analysis, see the [threshold sampling guide](pcm-fit-discrete-threshold-optimization.md).


```python
# The simulated Series carries the full low/middle/high order.
fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    nchains=4,
    nsteps=12000,
    burnin=3000,
    thin=1,
    seed=923,
)
```

The returned `fit` contains posterior draws and their summaries. Before using them to interpret the trait's history, we check whether sampling was adequate.

## Interpreting results

Before interpreting the estimated cut and liabilities, check whether the chains have explored their posterior distributions adequately. A posterior mean summarizes an estimated quantity, and a **95% credible interval** describes its uncertainty under the model and priors. **Monte Carlo error** instead measures how precisely a finite run estimates a posterior summary. More sampling can reduce Monte Carlo error without narrowing the underlying posterior distribution.

### Check the chains before interpreting estimates

**`complete`** means all requested sweeps finished.

**`converged`** requires the run to be complete and the sampling checks to pass for every nonfixed unique liability and parameter. This means that each rank-normalized split/folded R-hat is at most 1.01 and bulk/tail effective sample sizes are at least 400. These are generally useful checks, but not proof that the chains have explored the whole posterior. Trace plots can reveal drift or separation that a rounded summary hides. See the [shared diagnostic explanation](pcm-fit-discrete-threshold-optimization.md#read-the-diagnostics) for R-hat, ESS, and MCSE [Vehtari et al. (2021)](#references). Ancestral category probabilities have separate precision diagnostics, described in the [reconstruction tutorial](pcm-asr-discrete-threshold.md).


```python
# quick check of the fit object for 'complete' and 'converged'
fit
```




    PCMDiscreteThresholdMCMCFitResult(model='threshold-BM', nstates=3, nobs=30, complete=True, converged=True)



### Posterior summary

In this realization the posterior mean of the second cut is about 1.07, compared with its generating value 0.9, and its 95% interval is approximately 0.62–1.64. Only four tips have the high category. This limited representation may contribute to uncertainty about the boundary, alongside the tips' positions on the tree, branch lengths, and priors.


```python
# show summary
fit.parameter_summary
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
      <th>sd</th>
      <th>median</th>
      <th>lower</th>
      <th>upper</th>
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>ess_tail</th>
      <th>ess_mean</th>
      <th>mcse_mean</th>
      <th>fixed</th>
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
      <td>0.142582</td>
      <td>0.426433</td>
      <td>0.142890</td>
      <td>-0.692210</td>
      <td>0.975308</td>
      <td>1.000545</td>
      <td>3825.874924</td>
      <td>10705.720051</td>
      <td>3825.269750</td>
      <td>0.006895</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.000000</td>
      <td>True</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.073556</td>
      <td>0.259844</td>
      <td>1.050945</td>
      <td>0.622003</td>
      <td>1.640771</td>
      <td>1.002965</td>
      <td>1579.333263</td>
      <td>3965.708200</td>
      <td>1599.378334</td>
      <td>0.006497</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.041344</td>
      <td>0.245966</td>
      <td>0.049690</td>
      <td>-0.474810</td>
      <td>0.495166</td>
      <td>1.002965</td>
      <td>1579.333263</td>
      <td>3965.708200</td>
      <td>1582.550465</td>
      <td>0.006183</td>
      <td>False</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



<a id="visualize-mcmc-trace"></a>

### Visualize MCMC traces

The fit result stores posterior draws in arrays that retain each chain separately. You can use any plotting library to visualize the MCMC chains. The chains should overlap and fluctuate around similar values. Sustained drift or chains occupying different regions suggest that the numerical summaries need further investigation. Visualization should be used alongside statistical diagnostics to assess adequate convergence.


```python
# Plot a subset only for legibility; all retained draws remain in the fit.
chain_colors = ["darkcyan", "salmon", "steelblue", "goldenrod"]

# setup Canvas
canvas = toyplot.Canvas(width=600, height=500)

# plot upper graph
ax0 = canvas.cartesian(grid=(2, 1, 0), xlabel="MCMC sweep", label="Root liability")
for chain, color in enumerate(chain_colors):
    ax0.plot(fit.sample_steps[::30], fit.root_draws[chain, ::30], color=color, opacity=0.7)
    ax0.hlines(0, style={"stroke-dasharray": "4,4"})

# plot lower graph
ax1 = canvas.cartesian(grid=(2, 1, 1), xlabel="MCMC sweep", label="Second cut (positive gap)")
for chain, color in enumerate(chain_colors):
    ax1.plot(fit.sample_steps[::30], fit.threshold_draws[:, :, 1][chain, ::30], color=color, opacity=0.7)
    ax1.hlines(fit.parameter_summary.loc["threshold[1]", "mean"], style={"stroke-dasharray": "4,4"})
```


<div class="toyplot" id="t1da48b4e9f4544bba31ffc0e5ab4b2f0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="500.0px" viewBox="0 0 600.0 500.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t056074e448f745d590bde52388e0af6b"><g class="toyplot-coordinates-Cartesian" id="t8a07be95d99548cab5d4ea2760dbeff7"><clipPath id="t451a263f86fe48fe8ffcfd46ed18142e"><rect x="40.0" y="40.0" width="520.0" height="170.0"></rect></clipPath><g clip-path="url(#t451a263f86fe48fe8ffcfd46ed18142e)"><g class="toyplot-mark-Plot" style="fill:none" id="t062c6f924bef4521a9c14792cbd5d360"><g class="toyplot-Series"><path d="M 50.05555555555556 147.1250521515156 L 51.72222222222222 132.06878055899136 L 53.388888888888886 139.78292137417992 L 55.05555555555556 153.8920565108458 L 56.72222222222222 140.04455053126446 L 58.388888888888886 128.5396743796934 L 60.05555555555556 150.9657297313068 L 61.72222222222222 128.217498703827 L 63.388888888888886 109.26700500807087 L 65.05555555555556 133.087250462521 L 66.72222222222223 121.00975732372467 L 68.38888888888889 132.97986061589899 L 70.05555555555556 115.67134976299604 L 71.72222222222223 138.87560615201804 L 73.38888888888889 123.53060292170018 L 75.05555555555556 138.4572440087397 L 76.72222222222223 135.36512122914857 L 78.38888888888889 122.96489725671537 L 80.05555555555556 111.6041305476569 L 81.72222222222223 94.1992702529914 L 83.38888888888889 137.35243273369696 L 85.05555555555556 126.35911597266322 L 86.72222222222223 143.94641639686367 L 88.38888888888889 128.28904672246338 L 90.05555555555554 147.83413883992714 L 91.72222222222223 150.9312221667391 L 93.38888888888889 80.57605960620262 L 95.05555555555554 159.94309661979543 L 96.72222222222223 125.86865867186411 L 98.38888888888889 117.83954661790463 L 100.05555555555554 152.76652562947254 L 101.72222222222223 155.06209239774273 L 103.38888888888889 104.6600666412135 L 105.05555555555556 118.4891320926686 L 106.72222222222223 139.84301474279613 L 108.38888888888889 145.16525600079913 L 110.05555555555557 145.69474833896282 L 111.72222222222223 136.36101244253513 L 113.38888888888889 125.30381761171301 L 115.05555555555557 143.69241440559892 L 116.72222222222223 157.39388675834027 L 118.38888888888889 145.98700326960088 L 120.05555555555554 152.16167762533755 L 121.72222222222223 107.95564891560633 L 123.3888888888889 147.15277018687325 L 125.05555555555557 135.19453843041632 L 126.72222222222223 140.4404960747842 L 128.38888888888889 118.810913705845 L 130.05555555555557 119.37252920786017 L 131.72222222222223 121.78442110855647 L 133.38888888888889 168.25780783749738 L 135.05555555555554 115.63729208621592 L 136.72222222222223 112.46649513601712 L 138.38888888888889 116.61153383385529 L 140.05555555555557 112.27641785802652 L 141.72222222222223 153.15208269846983 L 143.38888888888889 103.99038307628302 L 145.05555555555557 120.96984337172569 L 146.72222222222223 148.3917658992821 L 148.38888888888889 117.5193471567159 L 150.05555555555554 121.98725872960543 L 151.72222222222223 134.53253268372723 L 153.38888888888889 133.63450955273325 L 155.05555555555554 125.77426457227686 L 156.72222222222223 123.28885647446384 L 158.3888888888889 134.9686407290912 L 160.05555555555554 141.7349187523236 L 161.72222222222223 119.14630580099973 L 163.38888888888889 153.85876776611187 L 165.05555555555554 124.61129598267601 L 166.72222222222223 133.5039820438834 L 168.3888888888889 140.05176793623153 L 170.05555555555554 127.91568968245619 L 171.72222222222223 120.56799870525126 L 173.3888888888889 145.36592362882178 L 175.05555555555554 122.44951495906633 L 176.72222222222223 114.96794322330625 L 178.38888888888886 110.91591576196201 L 180.05555555555557 117.55685010927613 L 181.72222222222223 129.1879083029004 L 183.3888888888889 148.70347710324722 L 185.05555555555557 149.6246664816456 L 186.72222222222223 153.77709346630888 L 188.3888888888889 119.60134776725837 L 190.05555555555554 127.58293880776856 L 191.72222222222223 105.7638213432333 L 193.3888888888889 133.33355722441573 L 195.05555555555554 126.01829899456799 L 196.72222222222223 147.98797070224532 L 198.38888888888886 125.78577765041001 L 200.05555555555554 149.59993301497423 L 201.72222222222223 193.87533881234916 L 203.38888888888886 97.24326633473794 L 205.05555555555554 110.98972682029985 L 206.72222222222223 131.48560757189964 L 208.38888888888886 130.48620399630488 L 210.05555555555557 168.20091957050315 L 211.72222222222223 130.52593167278238 L 213.3888888888889 136.54585167224727 L 215.05555555555557 135.10838755727187 L 216.72222222222223 144.7204296702374 L 218.3888888888889 152.39700167181564 L 220.05555555555554 145.31641663746976 L 221.72222222222223 160.0119989356209 L 223.38888888888889 96.47884435940219 L 225.05555555555554 115.06686702629099 L 226.72222222222223 112.4388135760349 L 228.38888888888889 139.38022214549363 L 230.05555555555554 115.6030412681061 L 231.72222222222223 144.0697826570821 L 233.38888888888886 129.23784889355937 L 235.05555555555554 150.0964619881359 L 236.72222222222223 133.6158823717886 L 238.38888888888886 114.94953639252387 L 240.05555555555554 123.36690670693815 L 241.72222222222223 147.34348079148424 L 243.3888888888889 128.75791664524476 L 245.05555555555557 149.08121099745654 L 246.72222222222223 132.33115043853843 L 248.3888888888889 128.17949765867706 L 250.05555555555554 116.3688850171942 L 251.72222222222223 143.388431622165 L 253.3888888888889 133.1226357229101 L 255.05555555555554 138.54873778204308 L 256.72222222222223 124.5093578756275 L 258.3888888888889 110.50404285179297 L 260.05555555555554 146.66588502303875 L 261.72222222222223 154.819686912145 L 263.38888888888886 147.57573953969657 L 265.05555555555554 127.48171438938391 L 266.72222222222223 121.79470679984267 L 268.38888888888886 116.4569611272895 L 270.05555555555554 130.42140996428546 L 271.7222222222222 111.51415400424938 L 273.3888888888889 162.67491048716658 L 275.0555555555556 129.7262495218834 L 276.72222222222223 120.37642104412333 L 278.3888888888889 166.79696769573917 L 280.0555555555556 125.8575906262789 L 281.72222222222223 135.03558359840963 L 283.38888888888886 112.5627304839417 L 285.05555555555554 130.77594062649985 L 286.72222222222223 107.4264791588017 L 288.3888888888889 118.54454735780703 L 290.0555555555556 82.13416579525467 L 291.72222222222223 101.67989979235423 L 293.38888888888886 118.65873346305591 L 295.05555555555554 143.68837675860755 L 296.72222222222223 97.42723039800171 L 298.38888888888886 147.74979705830145 L 300.05555555555554 122.85960676300581 L 301.72222222222223 140.44511862167928 L 303.38888888888886 132.07679942909448 L 305.05555555555554 117.34651381659805 L 306.72222222222223 122.56410880916138 L 308.38888888888886 137.21118622516207 L 310.05555555555554 129.2420558258577 L 311.72222222222223 157.02718602672516 L 313.38888888888886 113.55045655810035 L 315.05555555555554 161.59970051476216 L 316.7222222222223 102.44009837552557 L 318.3888888888889 129.75974539886118 L 320.0555555555556 170.528963364168 L 321.72222222222223 140.6526172834927 L 323.3888888888889 167.21474160493852 L 325.0555555555556 94.17135229487232 L 326.72222222222223 136.0071690725082 L 328.3888888888889 133.32527805505956 L 330.0555555555556 112.24381884498206 L 331.72222222222223 139.14969765502036 L 333.3888888888889 131.16749408685234 L 335.0555555555556 119.42679085187962 L 336.72222222222223 138.82930004205645 L 338.38888888888886 161.62914955686335 L 340.0555555555556 112.62332298227398 L 341.72222222222223 149.1465339085138 L 343.38888888888886 136.20648602551336 L 345.0555555555556 166.49423247272466 L 346.72222222222223 119.70299410705886 L 348.38888888888886 113.8132024250709 L 350.0555555555556 125.02492932903566 L 351.72222222222223 148.31870882630682 L 353.38888888888886 120.77610847707909 L 355.0555555555556 133.42859626208104 L 356.72222222222223 142.20173669557565 L 358.38888888888886 107.50829542284777 L 360.05555555555554 138.07787507081795 L 361.72222222222223 108.49016220803344 L 363.38888888888886 170.35641727473123 L 365.05555555555554 151.2741891833081 L 366.72222222222223 153.04889077392562 L 368.38888888888886 112.11471033835376 L 370.05555555555554 99.31227215518055 L 371.72222222222223 129.74552262173668 L 373.38888888888886 150.62013326402024 L 375.05555555555554 130.44479933884656 L 376.72222222222223 124.7981692239116 L 378.38888888888886 97.97000237469014 L 380.05555555555554 141.4872957304282 L 381.7222222222222 113.09192056786651 L 383.3888888888889 135.5421682305004 L 385.0555555555556 112.0251310996981 L 386.72222222222223 123.60515967279134 L 388.3888888888889 124.07397362201796 L 390.0555555555556 103.6867372321525 L 391.72222222222223 130.33454862026372 L 393.3888888888889 132.27139213438946 L 395.0555555555556 93.59918524883173 L 396.72222222222223 122.79967547563656 L 398.3888888888889 137.6389581520468 L 400.0555555555556 127.66184479091626 L 401.72222222222223 114.55545210269979 L 403.38888888888886 126.16105865379632 L 405.0555555555556 124.60367150205407 L 406.72222222222223 134.32949269982657 L 408.38888888888886 119.92649733694886 L 410.0555555555556 125.71915236243714 L 411.72222222222223 121.63325706754308 L 413.38888888888886 145.26429132472276 L 415.0555555555556 122.49339709957218 L 416.72222222222223 166.49558146272332 L 418.38888888888886 145.30980276676328 L 420.0555555555556 128.626626623925 L 421.72222222222223 119.1631811939569 L 423.38888888888886 137.2867794901162 L 425.05555555555554 136.10229894401897 L 426.72222222222223 130.9713791589251 L 428.38888888888886 130.2002837134883 L 430.05555555555554 143.52831668420066 L 431.72222222222223 171.6314841133871 L 433.38888888888886 89.58727974940197 L 435.05555555555554 125.50567599319044 L 436.72222222222223 139.44491580055995 L 438.38888888888886 155.55096072975826 L 440.05555555555554 112.83170359960504 L 441.7222222222223 126.65545763896772 L 443.3888888888889 118.41534323584875 L 445.0555555555556 115.2225209080521 L 446.72222222222223 135.52734181604043 L 448.3888888888889 139.78849581268648 L 450.0555555555556 157.80370827910878 L 451.72222222222223 103.44935999543299 L 453.3888888888889 153.38425473419832 L 455.0555555555556 113.48039437220433 L 456.72222222222223 156.1484006018903 L 458.3888888888889 144.22889134421254 L 460.0555555555556 125.6996930890753 L 461.72222222222223 149.45836022573354 L 463.38888888888886 145.21119320128037 L 465.0555555555556 154.59217595811776 L 466.72222222222223 131.66561635194785 L 468.38888888888886 117.13661562847734 L 470.0555555555556 128.89128778360828 L 471.72222222222223 138.6748519429347 L 473.38888888888886 132.8799777444266 L 475.0555555555556 140.57736019002954 L 476.72222222222223 124.16699112305052 L 478.38888888888886 136.94736102088592 L 480.0555555555556 142.03446196871684 L 481.72222222222223 140.014128029204 L 483.38888888888886 142.61216087687302 L 485.05555555555554 151.4753510745146 L 486.72222222222223 151.1160083616349 L 488.38888888888886 146.00056468862365 L 490.05555555555554 137.13229228997716 L 491.72222222222223 135.79330688518974 L 493.38888888888886 153.71831746579946 L 495.05555555555554 124.69236190005016 L 496.72222222222223 148.84822797084468 L 498.38888888888886 141.5174246853654 L 500.05555555555554 145.21848394796746 L 501.72222222222223 135.558946902106 L 503.38888888888886 145.30482187590016 L 505.05555555555554 121.27965765871176 L 506.7222222222222 116.83884126410217 L 508.3888888888889 117.74871013955902 L 510.0555555555556 104.83551740716557 L 511.72222222222223 137.36987870185453 L 513.3888888888889 138.523755678841 L 515.0555555555555 145.2038972148378 L 516.7222222222222 135.4423383671589 L 518.3888888888889 96.06976075111783 L 520.0555555555555 137.50636708246515 L 521.7222222222222 105.2416805593733 L 523.3888888888889 128.06906870326583 L 525.0555555555555 147.1226302101641 L 526.7222222222222 123.86755031307477 L 528.3888888888889 106.38812677739055 L 530.0555555555555 163.22544088127466 L 531.7222222222222 137.26277731715362 L 533.3888888888889 99.91660444004648 L 535.0555555555555 130.71523197533588 L 536.7222222222222 140.5613181373992 L 538.3888888888889 122.62384361159994 L 540.0555555555555 136.99113181326015 L 541.7222222222223 136.9699412611984 L 543.3888888888889 111.60516062152723 L 545.0555555555555 154.21704364685596 L 546.7222222222223 151.6186591326369 L 548.3888888888889 130.59008291868636" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="teed6f9dd7cd743619bb0444c308197db"><g class="toyplot-Series"><line class="toyplot-Datum" y1="135.92812146491647" y2="135.92812146491647" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2c85ad8867fc4e84b02c5b13102772d3"><g class="toyplot-Series"><path d="M 50.05555555555556 165.7077026221333 L 51.72222222222222 145.3984637848451 L 53.388888888888886 151.72589311643185 L 55.05555555555556 142.03650147278674 L 56.72222222222222 144.75754321988668 L 58.388888888888886 148.9959074259454 L 60.05555555555556 162.9382908865702 L 61.72222222222222 111.235380043608 L 63.388888888888886 109.24949566290756 L 65.05555555555556 128.2786339378243 L 66.72222222222223 124.64166886152428 L 68.38888888888889 100.32492972780892 L 70.05555555555556 139.55850854662646 L 71.72222222222223 148.47592164034685 L 73.38888888888889 122.57106605603484 L 75.05555555555556 140.1000877803693 L 76.72222222222223 124.68584928818606 L 78.38888888888889 143.59028357558293 L 80.05555555555556 126.47704383485708 L 81.72222222222223 124.32696367089306 L 83.38888888888889 105.33038948246119 L 85.05555555555556 104.31778102217747 L 86.72222222222223 114.52021820238117 L 88.38888888888889 135.0990088717041 L 90.05555555555554 118.88592446729439 L 91.72222222222223 121.22540831883876 L 93.38888888888889 138.23723790795918 L 95.05555555555554 135.45015393414832 L 96.72222222222223 105.10997299525037 L 98.38888888888889 130.10362348215716 L 100.05555555555554 132.84478415342127 L 101.72222222222223 166.6190034205771 L 103.38888888888889 81.39982249145879 L 105.05555555555556 146.63904849058014 L 106.72222222222223 126.41100035591924 L 108.38888888888889 142.39274653444403 L 110.05555555555557 125.32283435058031 L 111.72222222222223 138.5639582432577 L 113.38888888888889 139.37927238370895 L 115.05555555555557 104.1542022482685 L 116.72222222222223 125.50372135169621 L 118.38888888888889 134.42149653890573 L 120.05555555555554 103.47823446184569 L 121.72222222222223 163.22464637377365 L 123.3888888888889 118.66334933296872 L 125.05555555555557 110.64606653317375 L 126.72222222222223 108.32085927424089 L 128.38888888888889 117.25941041062379 L 130.05555555555557 130.4865336605832 L 131.72222222222223 133.18832858722334 L 133.38888888888889 126.30606929034224 L 135.05555555555554 131.11838574440984 L 136.72222222222223 112.47623244867242 L 138.38888888888889 141.28376917855215 L 140.05555555555557 124.71968387997174 L 141.72222222222223 152.47017825718848 L 143.38888888888889 150.4052453617245 L 145.05555555555557 154.4753218354762 L 146.72222222222223 119.77509243497826 L 148.38888888888889 130.74228778581164 L 150.05555555555554 144.88665683576613 L 151.72222222222223 105.1709608614529 L 153.38888888888889 107.6949752233755 L 155.05555555555554 132.51518902430172 L 156.72222222222223 100.45241155068467 L 158.3888888888889 118.26204663453687 L 160.05555555555554 145.8188419935773 L 161.72222222222223 137.84964144880752 L 163.38888888888889 143.48854123657705 L 165.05555555555554 140.87523342691168 L 166.72222222222223 129.74772710646408 L 168.3888888888889 106.53003914386173 L 170.05555555555554 148.35209965325328 L 171.72222222222223 134.02640213022585 L 173.3888888888889 123.25739403059269 L 175.05555555555554 122.37434197977267 L 176.72222222222223 163.40745567710542 L 178.38888888888886 127.1684633057759 L 180.05555555555557 133.70541282049362 L 181.72222222222223 145.00010107764868 L 183.3888888888889 112.39896932817462 L 185.05555555555557 128.35467107919277 L 186.72222222222223 143.15959220926555 L 188.3888888888889 127.73475047275284 L 190.05555555555554 131.819836100183 L 191.72222222222223 141.91276301917696 L 193.3888888888889 118.44300840921423 L 195.05555555555554 134.96784651212354 L 196.72222222222223 132.56818934542088 L 198.38888888888886 140.02480149833264 L 200.05555555555554 89.48640568987852 L 201.72222222222223 120.21147671516434 L 203.38888888888886 131.86451654147672 L 205.05555555555554 158.22440623523306 L 206.72222222222223 134.63399174011656 L 208.38888888888886 143.44737029019058 L 210.05555555555557 119.09131535619709 L 211.72222222222223 109.62522964150219 L 213.3888888888889 113.41587641132539 L 215.05555555555557 111.31619938104143 L 216.72222222222223 121.06936130001482 L 218.3888888888889 152.53614774698408 L 220.05555555555554 126.92485803749024 L 221.72222222222223 144.4886146896042 L 223.38888888888889 123.63395720752447 L 225.05555555555554 163.74614779420108 L 226.72222222222223 127.32251594197281 L 228.38888888888889 134.28161124926402 L 230.05555555555554 125.47797469552565 L 231.72222222222223 117.4688863504165 L 233.38888888888886 114.09915398939543 L 235.05555555555554 109.14426120194909 L 236.72222222222223 129.03962361294114 L 238.38888888888886 129.37659537226338 L 240.05555555555554 142.21772057066548 L 241.72222222222223 141.19833062709347 L 243.3888888888889 126.03975244083496 L 245.05555555555557 129.29609576084087 L 246.72222222222223 150.51471342336004 L 248.3888888888889 98.46529009417574 L 250.05555555555554 144.56818054222185 L 251.72222222222223 156.42528993107967 L 253.3888888888889 143.69090473961137 L 255.05555555555554 134.29865370785618 L 256.72222222222223 152.21178472528595 L 258.3888888888889 119.3357245941798 L 260.05555555555554 119.03900126193581 L 261.72222222222223 127.42183683590629 L 263.38888888888886 117.99089300886004 L 265.05555555555554 118.34051487984719 L 266.72222222222223 130.33520565341811 L 268.38888888888886 137.56318308871886 L 270.05555555555554 144.20322388094152 L 271.7222222222222 167.75959638969601 L 273.3888888888889 117.90922756504735 L 275.0555555555556 172.91766543166335 L 276.72222222222223 161.2996589153056 L 278.3888888888889 86.09170612933185 L 280.0555555555556 115.51828008870413 L 281.72222222222223 124.08204386906186 L 283.38888888888886 122.66399213531228 L 285.05555555555554 150.2864299658339 L 286.72222222222223 109.00831515069254 L 288.3888888888889 125.90699325937055 L 290.0555555555556 88.69463074992942 L 291.72222222222223 156.4702305945439 L 293.38888888888886 121.79823350284389 L 295.05555555555554 115.6099780346947 L 296.72222222222223 157.57985926439386 L 298.38888888888886 113.64332914504698 L 300.05555555555554 116.11522409759709 L 301.72222222222223 116.15905911925752 L 303.38888888888886 112.85281113398783 L 305.05555555555554 132.71138131073963 L 306.72222222222223 127.9152275904467 L 308.38888888888886 153.5794727355087 L 310.05555555555554 125.10580629874525 L 311.72222222222223 103.5313468236136 L 313.38888888888886 124.08921692740793 L 315.05555555555554 144.30014117669023 L 316.7222222222223 115.42840594036971 L 318.3888888888889 101.21264476004296 L 320.0555555555556 107.38410293247748 L 321.72222222222223 130.7658755673313 L 323.3888888888889 148.61004063270153 L 325.0555555555556 123.89872833270104 L 326.72222222222223 135.9858799554674 L 328.3888888888889 123.17506168223224 L 330.0555555555556 131.3462949507702 L 331.72222222222223 138.48383412978177 L 333.3888888888889 134.19247144296628 L 335.0555555555556 123.15827079510046 L 336.72222222222223 160.3698927544335 L 338.38888888888886 112.4861151577966 L 340.0555555555556 146.79601960661986 L 341.72222222222223 134.0830017020145 L 343.38888888888886 170.01883167838625 L 345.0555555555556 120.5425675462821 L 346.72222222222223 119.70094801138256 L 348.38888888888886 148.87251714622084 L 350.0555555555556 112.16728271806033 L 351.72222222222223 134.35198836794407 L 353.38888888888886 139.14204020685636 L 355.0555555555556 93.75155148837375 L 356.72222222222223 120.117175420725 L 358.38888888888886 117.009715779417 L 360.05555555555554 128.14593466483842 L 361.72222222222223 108.97661936171664 L 363.38888888888886 121.65027475111225 L 365.05555555555554 171.32160377045017 L 366.72222222222223 126.511963021164 L 368.38888888888886 149.8418046445889 L 370.05555555555554 135.08727311432 L 371.72222222222223 122.20421948658085 L 373.38888888888886 133.44209258626267 L 375.05555555555554 144.1852814366255 L 376.72222222222223 138.5647295214828 L 378.38888888888886 133.35627194310462 L 380.05555555555554 141.42034141140192 L 381.7222222222222 127.0908260561873 L 383.3888888888889 135.5571272741268 L 385.0555555555556 141.89644359486414 L 386.72222222222223 129.88975710904504 L 388.3888888888889 116.88481182064754 L 390.0555555555556 152.6022733238145 L 391.72222222222223 68.46954621058188 L 393.3888888888889 111.34610698274692 L 395.0555555555556 137.8957351826748 L 396.72222222222223 136.0734419053218 L 398.3888888888889 139.32937000821806 L 400.0555555555556 153.55826486660965 L 401.72222222222223 94.28384764905567 L 403.38888888888886 127.77846419944116 L 405.0555555555556 136.2744852899172 L 406.72222222222223 113.36281047671295 L 408.38888888888886 110.92477916741927 L 410.0555555555556 131.9626396896938 L 411.72222222222223 119.20141154834111 L 413.38888888888886 131.87136346134517 L 415.0555555555556 116.31683569813744 L 416.72222222222223 123.51928414389877 L 418.38888888888886 103.32584415833671 L 420.0555555555556 162.45173387885637 L 421.72222222222223 129.9632959945901 L 423.38888888888886 149.95325670065318 L 425.05555555555554 112.77841266035121 L 426.72222222222223 98.49194399141626 L 428.38888888888886 141.47950711318788 L 430.05555555555554 97.27688711591591 L 431.72222222222223 127.11697397418617 L 433.38888888888886 106.09368862915088 L 435.05555555555554 124.10377161570501 L 436.72222222222223 133.90427236957234 L 438.38888888888886 148.4011859499978 L 440.05555555555554 156.79956213881135 L 441.7222222222223 141.5685625237673 L 443.3888888888889 119.01401813555863 L 445.0555555555556 148.02602258569274 L 446.72222222222223 135.420495347794 L 448.3888888888889 131.22791187394324 L 450.0555555555556 135.76740948280803 L 451.72222222222223 98.62927744851362 L 453.3888888888889 125.27594229309136 L 455.0555555555556 137.0514884610851 L 456.72222222222223 124.06485493910264 L 458.3888888888889 150.89282136999327 L 460.0555555555556 124.46579397329614 L 461.72222222222223 151.04001120038168 L 463.38888888888886 104.27184109069842 L 465.0555555555556 160.15080081674583 L 466.72222222222223 142.41665704225076 L 468.38888888888886 92.39152683578345 L 470.0555555555556 110.88271625400343 L 471.72222222222223 124.15636080812892 L 473.38888888888886 151.38632233760282 L 475.0555555555556 167.6686731586726 L 476.72222222222223 126.76146026530782 L 478.38888888888886 123.42456003175953 L 480.0555555555556 145.43881528377392 L 481.72222222222223 137.6429062974737 L 483.38888888888886 116.07263457960828 L 485.05555555555554 128.7330469046458 L 486.72222222222223 101.41091300039307 L 488.38888888888886 145.595884391533 L 490.05555555555554 105.30862172252048 L 491.72222222222223 163.7333765944486 L 493.38888888888886 128.28546727370355 L 495.05555555555554 156.53303131358712 L 496.72222222222223 125.89550582629136 L 498.38888888888886 151.81375564394838 L 500.05555555555554 148.37012564587266 L 501.72222222222223 143.90089267687182 L 503.38888888888886 132.85066877737387 L 505.05555555555554 139.1468490109502 L 506.7222222222222 109.19215910332711 L 508.3888888888889 161.39903491266017 L 510.0555555555556 103.82228042042681 L 511.72222222222223 148.49654851821572 L 513.3888888888889 157.00991143639368 L 515.0555555555555 140.49661185374583 L 516.7222222222222 128.4683039492119 L 518.3888888888889 159.1424772684672 L 520.0555555555555 118.70372279320586 L 521.7222222222222 135.67611097969086 L 523.3888888888889 142.19006339168428 L 525.0555555555555 129.53758733340752 L 526.7222222222222 125.09570770168115 L 528.3888888888889 120.02705444391385 L 530.0555555555555 158.19375602167796 L 531.7222222222222 100.67333079578228 L 533.3888888888889 123.82301045842115 L 535.0555555555555 130.68390481472886 L 536.7222222222222 118.35900344434806 L 538.3888888888889 135.94560968565344 L 540.0555555555555 124.80693298396145 L 541.7222222222223 120.93734695378915 L 543.3888888888889 98.3347752427008 L 545.0555555555555 122.95007635478385 L 546.7222222222223 124.19582838551551 L 548.3888888888889 136.63695453282685" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t246d1374c63e48ab8165beb120499380"><g class="toyplot-Series"><line class="toyplot-Datum" y1="135.92812146491647" y2="135.92812146491647" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t97886735b12849988bcf18e061d1df1e"><g class="toyplot-Series"><path d="M 50.05555555555556 148.05733344395773 L 51.72222222222222 128.74791659831723 L 53.388888888888886 109.50734502427082 L 55.05555555555556 125.07272163989066 L 56.72222222222222 110.12250485484121 L 58.388888888888886 111.89344104489483 L 60.05555555555556 128.1350633250133 L 61.72222222222222 107.55251084282091 L 63.388888888888886 108.99464424570587 L 65.05555555555556 77.95071112045628 L 66.72222222222223 135.4447953034507 L 68.38888888888889 112.19812237426865 L 70.05555555555556 116.57388262007287 L 71.72222222222223 133.7065836822123 L 73.38888888888889 116.46840301833673 L 75.05555555555556 141.38969610099824 L 76.72222222222223 86.79717841082572 L 78.38888888888889 111.51674185922974 L 80.05555555555556 112.55195218134993 L 81.72222222222223 129.86856090794672 L 83.38888888888889 126.3956380234698 L 85.05555555555556 131.2443716773373 L 86.72222222222223 118.66470462132345 L 88.38888888888889 129.52104726544113 L 90.05555555555554 134.89243978115218 L 91.72222222222223 145.25970946614206 L 93.38888888888889 140.69874041510172 L 95.05555555555554 123.60786505060113 L 96.72222222222223 134.56446637800713 L 98.38888888888889 96.114672174996 L 100.05555555555554 125.25347700311083 L 101.72222222222223 145.87947225737963 L 103.38888888888889 130.7384522038641 L 105.05555555555556 122.87901587323297 L 106.72222222222223 134.36943846788648 L 108.38888888888889 152.95763993619389 L 110.05555555555557 127.00641413017108 L 111.72222222222223 125.8858730035886 L 113.38888888888889 143.9609628470691 L 115.05555555555557 115.89289022818494 L 116.72222222222223 155.33403254116737 L 118.38888888888889 108.44515645672082 L 120.05555555555554 130.5787926239422 L 121.72222222222223 118.33417820111929 L 123.3888888888889 127.55941649575672 L 125.05555555555557 153.8177477026049 L 126.72222222222223 113.23183729520906 L 128.38888888888889 97.63755598331716 L 130.05555555555557 163.46286844596264 L 131.72222222222223 163.08453452218632 L 133.38888888888889 107.43243230368677 L 135.05555555555554 167.255423549736 L 136.72222222222223 135.29830394009093 L 138.38888888888889 146.89668474880224 L 140.05555555555557 119.46258555886722 L 141.72222222222223 102.07256705557128 L 143.38888888888889 160.2946129674458 L 145.05555555555557 118.3221962203671 L 146.72222222222223 114.76763145909712 L 148.38888888888889 129.9692433046732 L 150.05555555555554 129.24458605463005 L 151.72222222222223 142.23827773014253 L 153.38888888888889 111.76698437275289 L 155.05555555555554 149.3003754360886 L 156.72222222222223 117.14671795623431 L 158.3888888888889 136.86529989377854 L 160.05555555555554 115.87198846140204 L 161.72222222222223 93.46576011801332 L 163.38888888888889 104.13848803725278 L 165.05555555555554 141.6648166158667 L 166.72222222222223 142.79441648847595 L 168.3888888888889 132.60025659558727 L 170.05555555555554 130.72656625353983 L 171.72222222222223 100.97962650649448 L 173.3888888888889 137.5610285086918 L 175.05555555555554 136.9464743750366 L 176.72222222222223 125.26333173812154 L 178.38888888888886 171.69856018674136 L 180.05555555555557 142.8322110680262 L 181.72222222222223 126.58041619890082 L 183.3888888888889 128.6760258715828 L 185.05555555555557 132.9777963649335 L 186.72222222222223 135.90954363427673 L 188.3888888888889 156.06958644224028 L 190.05555555555554 142.0674530497995 L 191.72222222222223 154.4656566721572 L 193.3888888888889 133.56988289562906 L 195.05555555555554 126.25295461881709 L 196.72222222222223 122.76860898120958 L 198.38888888888886 115.60870559377427 L 200.05555555555554 132.6538611243627 L 201.72222222222223 151.722915749449 L 203.38888888888886 139.7399874108852 L 205.05555555555554 145.83616645504335 L 206.72222222222223 132.3787356109149 L 208.38888888888886 156.0846801832133 L 210.05555555555557 160.07389905377352 L 211.72222222222223 143.38177653901977 L 213.3888888888889 109.17454026232075 L 215.05555555555557 140.85448684237747 L 216.72222222222223 124.88335685348683 L 218.3888888888889 163.0857061055928 L 220.05555555555554 173.40635200645394 L 221.72222222222223 159.3893802900627 L 223.38888888888889 116.88282177138906 L 225.05555555555554 127.29105957000255 L 226.72222222222223 140.06840561431682 L 228.38888888888889 145.4725187067583 L 230.05555555555554 164.72588509032215 L 231.72222222222223 116.1604374925029 L 233.38888888888886 113.1832372781558 L 235.05555555555554 134.20628184949948 L 236.72222222222223 163.52708644779395 L 238.38888888888886 120.66984042757967 L 240.05555555555554 138.90068793490082 L 241.72222222222223 102.40652517292534 L 243.3888888888889 138.46733447929637 L 245.05555555555557 115.4130012602122 L 246.72222222222223 157.88956405935303 L 248.3888888888889 137.82566463767716 L 250.05555555555554 138.58519374873083 L 251.72222222222223 108.3735597140496 L 253.3888888888889 126.66648781246636 L 255.05555555555554 149.7143282614714 L 256.72222222222223 142.29423379940255 L 258.3888888888889 165.92434982254977 L 260.05555555555554 140.73102528944773 L 261.72222222222223 100.18891949421275 L 263.38888888888886 129.70724212216663 L 265.05555555555554 124.33040834770038 L 266.72222222222223 147.0267561971202 L 268.38888888888886 119.94572326678957 L 270.05555555555554 138.4856921445064 L 271.7222222222222 123.2118728239542 L 273.3888888888889 152.12849545527877 L 275.0555555555556 114.82278264577461 L 276.72222222222223 151.12805084338234 L 278.3888888888889 147.63380196718464 L 280.0555555555556 140.849572218907 L 281.72222222222223 138.96320796260645 L 283.38888888888886 128.8069681448728 L 285.05555555555554 125.26056596741375 L 286.72222222222223 129.65831697036728 L 288.3888888888889 125.61737240354678 L 290.0555555555556 153.7961305423056 L 291.72222222222223 141.45847414112222 L 293.38888888888886 103.45101595620334 L 295.05555555555554 138.65709430072258 L 296.72222222222223 142.82558410496162 L 298.38888888888886 125.53896028816987 L 300.05555555555554 146.21461366291442 L 301.72222222222223 153.88949941180724 L 303.38888888888886 137.4605813870446 L 305.05555555555554 140.51067864636897 L 306.72222222222223 83.4990632323026 L 308.38888888888886 166.94845157287486 L 310.05555555555554 161.3355991376189 L 311.72222222222223 136.79068903966882 L 313.38888888888886 119.1089043390318 L 315.05555555555554 120.36728715560719 L 316.7222222222223 140.45576791354458 L 318.3888888888889 127.35599659532957 L 320.0555555555556 110.41908087849193 L 321.72222222222223 136.9256587607544 L 323.3888888888889 148.09143105796582 L 325.0555555555556 125.77801958218522 L 326.72222222222223 128.75317414472943 L 328.3888888888889 122.61595406237339 L 330.0555555555556 113.64673447933778 L 331.72222222222223 142.36830191505453 L 333.3888888888889 122.68368219624708 L 335.0555555555556 161.29902173031002 L 336.72222222222223 115.54701890402666 L 338.38888888888886 122.6823174625085 L 340.0555555555556 152.14176588201272 L 341.72222222222223 158.06888818572025 L 343.38888888888886 120.62104824966872 L 345.0555555555556 138.13493197577444 L 346.72222222222223 120.14872650863582 L 348.38888888888886 145.04732993143682 L 350.0555555555556 90.74524280064796 L 351.72222222222223 146.7824751955547 L 353.38888888888886 128.87890400481788 L 355.0555555555556 128.48879265334804 L 356.72222222222223 143.17004011714326 L 358.38888888888886 152.97960351418246 L 360.05555555555554 134.79395004972977 L 361.72222222222223 101.76287152072874 L 363.38888888888886 121.69450072157603 L 365.05555555555554 144.39491029875236 L 366.72222222222223 127.26712942940826 L 368.38888888888886 149.94373363457333 L 370.05555555555554 116.59693352999757 L 371.72222222222223 134.1766131351762 L 373.38888888888886 136.2023743155203 L 375.05555555555554 142.06549094875243 L 376.72222222222223 90.27333987930817 L 378.38888888888886 145.39824635727348 L 380.05555555555554 115.1317542238699 L 381.7222222222222 123.17927792469024 L 383.3888888888889 129.42153050339775 L 385.0555555555556 149.64065786526277 L 386.72222222222223 146.4029034802044 L 388.3888888888889 113.19743347128161 L 390.0555555555556 167.79948028176153 L 391.72222222222223 93.91732241127777 L 393.3888888888889 98.40609273972814 L 395.0555555555556 147.57190206572812 L 396.72222222222223 123.75764881263973 L 398.3888888888889 159.51322391759106 L 400.0555555555556 115.79369864657309 L 401.72222222222223 142.52534025893394 L 403.38888888888886 115.97546354008144 L 405.0555555555556 108.25152382179019 L 406.72222222222223 136.36717963528832 L 408.38888888888886 99.49361932871292 L 410.0555555555556 125.77669063492338 L 411.72222222222223 122.63241821509148 L 413.38888888888886 139.38376588479227 L 415.0555555555556 142.02239259536503 L 416.72222222222223 161.31398817766586 L 418.38888888888886 127.91867031388323 L 420.0555555555556 123.06352915141728 L 421.72222222222223 139.4716756635417 L 423.38888888888886 113.96788755567319 L 425.05555555555554 126.15487360138522 L 426.72222222222223 132.34233698624794 L 428.38888888888886 148.53883496370378 L 430.05555555555554 137.6847134962767 L 431.72222222222223 94.51643452104253 L 433.38888888888886 110.0602354888127 L 435.05555555555554 116.82218354827486 L 436.72222222222223 133.75991346430163 L 438.38888888888886 135.52201335514104 L 440.05555555555554 142.39890205602393 L 441.7222222222223 147.41762198618952 L 443.3888888888889 124.68219682413809 L 445.0555555555556 99.8464955045995 L 446.72222222222223 148.05011798173902 L 448.3888888888889 112.53922601652248 L 450.0555555555556 125.58267167258705 L 451.72222222222223 129.80359928572835 L 453.3888888888889 148.06686251868797 L 455.0555555555556 148.18212350864323 L 456.72222222222223 114.2136158514608 L 458.3888888888889 136.9549657909208 L 460.0555555555556 141.63197042134564 L 461.72222222222223 140.7406990582185 L 463.38888888888886 152.28230241893547 L 465.0555555555556 147.78057844104302 L 466.72222222222223 107.05299220271299 L 468.38888888888886 152.13589852431895 L 470.0555555555556 104.19369858791612 L 471.72222222222223 139.82220472929848 L 473.38888888888886 156.6925402611283 L 475.0555555555556 132.03134161697648 L 476.72222222222223 126.49695159789009 L 478.38888888888886 105.14075818045717 L 480.0555555555556 114.41822565281534 L 481.72222222222223 97.42631866182788 L 483.38888888888886 112.19784113825858 L 485.05555555555554 121.38167305925415 L 486.72222222222223 161.27552668559278 L 488.38888888888886 123.95880691014443 L 490.05555555555554 127.34740588984592 L 491.72222222222223 157.74545769913826 L 493.38888888888886 108.31460618869812 L 495.05555555555554 105.04666435285394 L 496.72222222222223 117.10561889664785 L 498.38888888888886 146.9281059483512 L 500.05555555555554 129.75350941969194 L 501.72222222222223 136.04856251959197 L 503.38888888888886 141.970832955103 L 505.05555555555554 147.91371987199915 L 506.7222222222222 131.58878814756315 L 508.3888888888889 135.47274227006523 L 510.0555555555556 137.35648976623398 L 511.72222222222223 130.6462397421738 L 513.3888888888889 155.24375678510847 L 515.0555555555555 142.17955217225935 L 516.7222222222222 154.67144871972454 L 518.3888888888889 119.63416192023733 L 520.0555555555555 142.76453107709432 L 521.7222222222222 160.3905059771792 L 523.3888888888889 131.22197513297712 L 525.0555555555555 144.85537497324674 L 526.7222222222222 127.45062318897942 L 528.3888888888889 165.61378508325387 L 530.0555555555555 143.89608070039287 L 531.7222222222222 139.87493074650848 L 533.3888888888889 136.69369190329618 L 535.0555555555555 168.5813125202819 L 536.7222222222222 165.67966638813544 L 538.3888888888889 128.2721467712284 L 540.0555555555555 125.72466535808094 L 541.7222222222223 136.3083447027001 L 543.3888888888889 94.91092097960527 L 545.0555555555555 105.72110058472701 L 546.7222222222223 143.07306283943993 L 548.3888888888889 126.09647278228331" style="stroke:rgb(27.5%,51%,70.6%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="tfca10ef7e4a34baa9bde18ed4fbfe583"><g class="toyplot-Series"><line class="toyplot-Datum" y1="135.92812146491647" y2="135.92812146491647" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t02a97dbf8fee4b9785e3e6481b423301"><g class="toyplot-Series"><path d="M 50.05555555555556 154.0105456758298 L 51.72222222222222 80.15111131912315 L 53.388888888888886 124.6742141251134 L 55.05555555555556 116.07743772074964 L 56.72222222222222 154.25087279781079 L 58.388888888888886 130.29703817981232 L 60.05555555555556 108.97017839508376 L 61.72222222222222 112.1027356327545 L 63.388888888888886 84.97917123712452 L 65.05555555555556 106.63377060212049 L 66.72222222222223 116.7547155888988 L 68.38888888888889 120.71807414473689 L 70.05555555555556 157.66644505852284 L 71.72222222222223 150.76117329184785 L 73.38888888888889 110.27724476104659 L 75.05555555555556 132.17798653391623 L 76.72222222222223 135.4022869617814 L 78.38888888888889 113.7619028065321 L 80.05555555555556 134.6885782673605 L 81.72222222222223 133.58749339212727 L 83.38888888888889 131.15102263723318 L 85.05555555555556 123.99732940572031 L 86.72222222222223 141.58440665825157 L 88.38888888888889 153.69045511442818 L 90.05555555555554 114.6550330274135 L 91.72222222222223 94.43028463280221 L 93.38888888888889 133.45986008595048 L 95.05555555555554 141.31606227253206 L 96.72222222222223 113.4987608468841 L 98.38888888888889 140.47535795152882 L 100.05555555555554 158.7964514088709 L 101.72222222222223 141.13485350853045 L 103.38888888888889 133.14838126044668 L 105.05555555555556 134.60194258393742 L 106.72222222222223 110.57430541753209 L 108.38888888888889 124.23246975886616 L 110.05555555555557 110.3674440791097 L 111.72222222222223 132.0896162960285 L 113.38888888888889 102.45371146872898 L 115.05555555555557 145.89341850303234 L 116.72222222222223 144.59362874352314 L 118.38888888888889 115.5773265699795 L 120.05555555555554 132.51755897105826 L 121.72222222222223 132.33556928683225 L 123.3888888888889 106.90826675349919 L 125.05555555555557 170.31172457283137 L 126.72222222222223 104.51849016148417 L 128.38888888888889 85.18798273330171 L 130.05555555555557 128.06585800998485 L 131.72222222222223 107.0971874360857 L 133.38888888888889 140.85326422811474 L 135.05555555555554 104.79506958213085 L 136.72222222222223 140.19416079625893 L 138.38888888888889 120.30334566479884 L 140.05555555555557 130.73097557757322 L 141.72222222222223 145.58400866521865 L 143.38888888888889 148.06100746679462 L 145.05555555555557 127.50160334900555 L 146.72222222222223 108.16159166522839 L 148.38888888888889 147.05117191473272 L 150.05555555555554 99.79734741773822 L 151.72222222222223 70.13339344856442 L 153.38888888888889 111.1557205397342 L 155.05555555555554 126.40772021805684 L 156.72222222222223 105.75774504425215 L 158.3888888888889 153.1329294800146 L 160.05555555555554 139.26860515180672 L 161.72222222222223 149.08558279276664 L 163.38888888888889 151.93801764979594 L 165.05555555555554 200.0 L 166.72222222222223 131.78473401976674 L 168.3888888888889 135.62583360849456 L 170.05555555555554 144.91205815695307 L 171.72222222222223 102.87218075016622 L 173.3888888888889 109.1471668293274 L 175.05555555555554 107.4448687831646 L 176.72222222222223 134.12247954129543 L 178.38888888888886 123.96493675808985 L 180.05555555555557 130.31699943565408 L 181.72222222222223 145.29907868657256 L 183.3888888888889 113.26385544372965 L 185.05555555555557 125.4257800115519 L 186.72222222222223 117.21943772445601 L 188.3888888888889 116.14499296054404 L 190.05555555555554 115.12978548812221 L 191.72222222222223 109.6157249173116 L 193.3888888888889 125.0031390542346 L 195.05555555555554 164.01437698212345 L 196.72222222222223 115.55333611861685 L 198.38888888888886 159.4328598831145 L 200.05555555555554 94.54124227126853 L 201.72222222222223 153.4518392893545 L 203.38888888888886 144.428435484171 L 205.05555555555554 128.67042825678584 L 206.72222222222223 145.4198778563574 L 208.38888888888886 130.82672808801934 L 210.05555555555557 137.37987786768434 L 211.72222222222223 139.73647044560508 L 213.3888888888889 131.00510816299655 L 215.05555555555557 122.54525495569973 L 216.72222222222223 124.57841596061726 L 218.3888888888889 114.46240507615177 L 220.05555555555554 115.08488005607958 L 221.72222222222223 128.04054820395783 L 223.38888888888889 122.58600869639166 L 225.05555555555554 119.03496222527937 L 226.72222222222223 149.30624350551716 L 228.38888888888889 120.97542033624654 L 230.05555555555554 118.38577540547132 L 231.72222222222223 120.92558606547611 L 233.38888888888886 107.62546715216459 L 235.05555555555554 136.8843272707198 L 236.72222222222223 144.2845828689911 L 238.38888888888886 157.28638151712335 L 240.05555555555554 155.0895936070957 L 241.72222222222223 116.42745728726456 L 243.3888888888889 118.62587126932486 L 245.05555555555557 105.29427109679806 L 246.72222222222223 116.90305796842259 L 248.3888888888889 150.8300738038511 L 250.05555555555554 118.60982837893192 L 251.72222222222223 132.82760676970543 L 253.3888888888889 139.12896440378364 L 255.05555555555554 121.36268510335105 L 256.72222222222223 156.1629254423056 L 258.3888888888889 123.29030013396483 L 260.05555555555554 117.00394891765718 L 261.72222222222223 128.78740852501923 L 263.38888888888886 150.13328901771422 L 265.05555555555554 103.43112551462094 L 266.72222222222223 102.58425958933722 L 268.38888888888886 127.4298938847835 L 270.05555555555554 131.598785906503 L 271.7222222222222 120.08063027628461 L 273.3888888888889 112.76262475894869 L 275.0555555555556 107.92525332001463 L 276.72222222222223 128.2605894237968 L 278.3888888888889 133.30064387753833 L 280.0555555555556 136.1803215365341 L 281.72222222222223 169.42710649206558 L 283.38888888888886 141.18173929233055 L 285.05555555555554 150.8160650403059 L 286.72222222222223 116.33688267194016 L 288.3888888888889 161.8462717858173 L 290.0555555555556 142.42084615826985 L 291.72222222222223 166.16931003965203 L 293.38888888888886 105.57696023992148 L 295.05555555555554 121.54847925631469 L 296.72222222222223 114.64194636305353 L 298.38888888888886 89.58212565949998 L 300.05555555555554 120.7978338452846 L 301.72222222222223 130.9238335321639 L 303.38888888888886 148.91652141253633 L 305.05555555555554 141.45309786304003 L 306.72222222222223 153.5586012653998 L 308.38888888888886 163.48522967710508 L 310.05555555555554 165.71409253481897 L 311.72222222222223 123.37924615945492 L 313.38888888888886 93.3316586099635 L 315.05555555555554 145.7770421712452 L 316.7222222222223 141.71302591028763 L 318.3888888888889 120.18323541602165 L 320.0555555555556 93.58537207294118 L 321.72222222222223 174.1806852045164 L 323.3888888888889 140.44113601936706 L 325.0555555555556 110.36099681621668 L 326.72222222222223 120.33268621026933 L 328.3888888888889 145.73581680225374 L 330.0555555555556 144.15687866102763 L 331.72222222222223 113.8198821640886 L 333.3888888888889 98.27408098226874 L 335.0555555555556 115.10927702730041 L 336.72222222222223 114.12831679539644 L 338.38888888888886 141.54362149942182 L 340.0555555555556 124.87316462813197 L 341.72222222222223 134.7584471575904 L 343.38888888888886 158.28526687317458 L 345.0555555555556 153.68350264459482 L 346.72222222222223 102.01222083644117 L 348.38888888888886 110.62783178219729 L 350.0555555555556 129.97382493765673 L 351.72222222222223 167.8313870403382 L 353.38888888888886 109.79617819325372 L 355.0555555555556 113.62858425753744 L 356.72222222222223 89.03244858557235 L 358.38888888888886 162.7765302175629 L 360.05555555555554 113.6621699559239 L 361.72222222222223 104.74305950767027 L 363.38888888888886 132.04937193008732 L 365.05555555555554 135.8502075876713 L 366.72222222222223 125.24989716146409 L 368.38888888888886 120.5915623738631 L 370.05555555555554 139.2684334455916 L 371.72222222222223 124.73285662975233 L 373.38888888888886 123.11666449008852 L 375.05555555555554 149.66225693350987 L 376.72222222222223 130.96254916753313 L 378.38888888888886 102.85256444863745 L 380.05555555555554 161.90437206601905 L 381.7222222222222 98.19547902057047 L 383.3888888888889 126.39732253023338 L 385.0555555555556 123.33763673003247 L 386.72222222222223 137.20021291602174 L 388.3888888888889 113.07264593576102 L 390.0555555555556 132.0573249171009 L 391.72222222222223 123.5418937096789 L 393.3888888888889 124.00390421769538 L 395.0555555555556 92.86749465561319 L 396.72222222222223 127.99784336443068 L 398.3888888888889 175.0678782825322 L 400.0555555555556 150.75373998125508 L 401.72222222222223 93.58954914704532 L 403.38888888888886 107.10861731513418 L 405.0555555555556 121.05403697055426 L 406.72222222222223 123.48275281494784 L 408.38888888888886 110.68874641698136 L 410.0555555555556 151.20602940389915 L 411.72222222222223 154.25063994775692 L 413.38888888888886 146.0540511480692 L 415.0555555555556 127.0586022381309 L 416.72222222222223 160.2783111534612 L 418.38888888888886 118.1316382723003 L 420.0555555555556 135.0673260955701 L 421.72222222222223 100.58423536862873 L 423.38888888888886 162.04832409160068 L 425.05555555555554 125.05509994846446 L 426.72222222222223 145.27674747278974 L 428.38888888888886 118.7247822462744 L 430.05555555555554 130.7561097633069 L 431.72222222222223 109.292904151529 L 433.38888888888886 123.27773771078017 L 435.05555555555554 82.62680224152626 L 436.72222222222223 142.82742814033628 L 438.38888888888886 104.9799084948265 L 440.05555555555554 132.30129682748495 L 441.7222222222223 93.76987608030484 L 443.3888888888889 156.18442260520357 L 445.0555555555556 152.19038823946846 L 446.72222222222223 139.7717877183799 L 448.3888888888889 105.65601755262303 L 450.0555555555556 129.07702353846847 L 451.72222222222223 161.67159602687343 L 453.3888888888889 136.6182019154522 L 455.0555555555556 132.25560620532568 L 456.72222222222223 133.44797280862497 L 458.3888888888889 132.84909347608618 L 460.0555555555556 118.37961507349544 L 461.72222222222223 124.66873549296125 L 463.38888888888886 133.34001873754534 L 465.0555555555556 103.47824876870229 L 466.72222222222223 117.94533595937379 L 468.38888888888886 125.91682264319137 L 470.0555555555556 115.59440318034599 L 471.72222222222223 136.77656294361176 L 473.38888888888886 127.49633486481274 L 475.0555555555556 137.174845998843 L 476.72222222222223 123.54524841398484 L 478.38888888888886 138.8262766517668 L 480.0555555555556 136.3906312346217 L 481.72222222222223 118.74374832239583 L 483.38888888888886 106.5793623482074 L 485.05555555555554 118.31559107613386 L 486.72222222222223 117.34074039438889 L 488.38888888888886 135.33789810954576 L 490.05555555555554 98.05977897518841 L 491.72222222222223 113.89127663333812 L 493.38888888888886 135.17493915579325 L 495.05555555555554 142.6305727341294 L 496.72222222222223 129.1614953136423 L 498.38888888888886 135.5504914487619 L 500.05555555555554 104.26273835620617 L 501.72222222222223 139.5066661982879 L 503.38888888888886 123.23912403930066 L 505.05555555555554 121.20234414513136 L 506.7222222222222 121.83659294716236 L 508.3888888888889 152.1952599682021 L 510.0555555555556 122.1821318668286 L 511.72222222222223 97.12845263251162 L 513.3888888888889 137.1908059541401 L 515.0555555555555 115.70327531885548 L 516.7222222222222 119.61206843489082 L 518.3888888888889 146.47175970485114 L 520.0555555555555 144.35225206793467 L 521.7222222222222 120.83617847316448 L 523.3888888888889 126.94186769310205 L 525.0555555555555 141.993910597646 L 526.7222222222222 115.96654528585317 L 528.3888888888889 125.54062531458567 L 530.0555555555555 135.38087305467297 L 531.7222222222222 139.21193099810807 L 533.3888888888889 120.82863679850895 L 535.0555555555555 154.2517462718952 L 536.7222222222222 143.13150818458385 L 538.3888888888889 144.02301018280525 L 540.0555555555555 156.05140478702003 L 541.7222222222223 123.54735611844902 L 543.3888888888889 109.58892014236537 L 545.0555555555555 117.33012135984104 L 546.7222222222223 123.49248379696067 L 548.3888888888889 119.12790728948812" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t046541a7eded47d990aa6719e57455bb"><g class="toyplot-Series"><line class="toyplot-Datum" y1="135.92812146491647" y2="135.92812146491647" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g></g><g class="toyplot-coordinates-Axis" id="tb07f05e4f1f54b978d40a2e279572b14" transform="translate(50.0,200.0)translate(0,10.0)"><line x1="0.05555555555555556" y1="0" x2="498.38888888888886" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3000</text></g><g transform="translate(166.66666666666666,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6000</text></g><g transform="translate(333.3333333333333,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9000</text></g><g transform="translate(500.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12000</text></g></g><g transform="translate(250.0,22)"><text x="-38.67" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">MCMC sweep</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t75b7036f2807414e8770dd25b1734516" transform="translate(50.0,200.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="131.53045378941812" y2="0" style=""></line><g><g transform="translate(21.1078178026253,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(64.07187853508353,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(107.03593926754176,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(150.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-42.007" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root liability</text></g></g><g class="toyplot-coordinates-Cartesian" id="te6e33aa9b3d6472280c8388bf80acb1c"><clipPath id="ta08b4988046e417a80092f844379f442"><rect x="40.0" y="290.0" width="520.0" height="170.0"></rect></clipPath><g clip-path="url(#ta08b4988046e417a80092f844379f442)"><g class="toyplot-mark-Plot" style="fill:none" id="te937773b545f464b991d1a6725753621"><g class="toyplot-Series"><path d="M 50.05555555555556 397.15524285769334 L 51.72222222222222 412.84619190941737 L 53.388888888888886 378.03860459796635 L 55.05555555555556 426.61850886862175 L 56.72222222222222 381.79222903950756 L 58.388888888888886 368.39233766120026 L 60.05555555555556 406.6440833318483 L 61.72222222222222 411.91652467251487 L 63.388888888888886 355.81346559012104 L 65.05555555555556 407.0005979199596 L 66.72222222222223 371.3644685565675 L 68.38888888888889 407.6310424466762 L 70.05555555555556 392.0990765068647 L 71.72222222222223 414.5476318622173 L 73.38888888888889 376.32300696072923 L 75.05555555555556 410.74013721484476 L 76.72222222222223 399.1635330716302 L 78.38888888888889 381.89438883916375 L 80.05555555555556 414.5809656303766 L 81.72222222222223 376.7637877785546 L 83.38888888888889 345.491073265469 L 85.05555555555556 423.141780103234 L 86.72222222222223 399.22387991010385 L 88.38888888888889 401.42703531756956 L 90.05555555555554 411.7840529838247 L 91.72222222222223 430.6838412899378 L 93.38888888888889 382.33797285306423 L 95.05555555555554 407.46495464300347 L 96.72222222222223 376.28251397222147 L 98.38888888888889 362.6681605935112 L 100.05555555555554 422.22480633409515 L 101.72222222222223 403.04613837075846 L 103.38888888888889 404.9821561168329 L 105.05555555555556 351.0258795057156 L 106.72222222222223 383.3848091673261 L 108.38888888888889 386.92089765378756 L 110.05555555555557 436.8366138319209 L 111.72222222222223 368.77128449568056 L 113.38888888888889 399.025823369205 L 115.05555555555557 411.5272208042895 L 116.72222222222223 429.44592089032966 L 118.38888888888889 420.2524551928144 L 120.05555555555554 394.1304057199641 L 121.72222222222223 369.6822975469927 L 123.3888888888889 405.06338780574265 L 125.05555555555557 396.4754566353672 L 126.72222222222223 403.61196282599224 L 128.38888888888889 412.11442067993255 L 130.05555555555557 365.43233319691063 L 131.72222222222223 318.6063607543537 L 133.38888888888889 424.2561102140186 L 135.05555555555554 386.1315075857473 L 136.72222222222223 375.49302356599185 L 138.38888888888889 408.10096597940947 L 140.05555555555557 385.6589732137073 L 141.72222222222223 386.11501543266013 L 143.38888888888889 303.45276700672605 L 145.05555555555557 407.6893761591202 L 146.72222222222223 326.7389749558712 L 148.38888888888889 378.97715765445776 L 150.05555555555554 402.36564546720257 L 151.72222222222223 379.2928848103551 L 153.38888888888889 380.46003653271043 L 155.05555555555554 382.0330993908223 L 156.72222222222223 360.10625538263685 L 158.3888888888889 419.2378871891746 L 160.05555555555554 410.3225929590877 L 161.72222222222223 360.7019402840272 L 163.38888888888889 438.0848934703551 L 165.05555555555554 407.0326284784144 L 166.72222222222223 399.1241268215103 L 168.3888888888889 419.2061636757368 L 170.05555555555554 334.90692227304623 L 171.72222222222223 330.23726155434326 L 173.3888888888889 390.0326922843704 L 175.05555555555554 396.75897413734583 L 176.72222222222223 398.69763121417895 L 178.38888888888886 392.37738420027694 L 180.05555555555557 416.6886920726061 L 181.72222222222223 395.2132629922884 L 183.3888888888889 419.052968813256 L 185.05555555555557 386.395248955891 L 186.72222222222223 408.67450097273604 L 188.3888888888889 380.3258638525283 L 190.05555555555554 341.527446177789 L 191.72222222222223 358.54306687486337 L 193.3888888888889 406.23329532112643 L 195.05555555555554 394.01563266350524 L 196.72222222222223 375.0118289683011 L 198.38888888888886 388.06413939059667 L 200.05555555555554 377.70000586750916 L 201.72222222222223 358.5985330384026 L 203.38888888888886 410.84730849082814 L 205.05555555555554 350.87934639240626 L 206.72222222222223 341.8023932472058 L 208.38888888888886 381.3203119187609 L 210.05555555555557 375.53941353963967 L 211.72222222222223 413.70367751016573 L 213.3888888888889 355.6988831050827 L 215.05555555555557 386.1488000733028 L 216.72222222222223 356.6341462158787 L 218.3888888888889 378.1639265788966 L 220.05555555555554 369.33679697164257 L 221.72222222222223 389.83084019814873 L 223.38888888888889 391.6834032707237 L 225.05555555555554 344.38108600269265 L 226.72222222222223 390.761217164851 L 228.38888888888889 387.25879585087534 L 230.05555555555554 403.73264936253 L 231.72222222222223 396.76949278054065 L 233.38888888888886 344.97042461372416 L 235.05555555555554 386.86214620525686 L 236.72222222222223 374.4179709824482 L 238.38888888888886 363.7138787556707 L 240.05555555555554 398.6674765782193 L 241.72222222222223 397.1545582305828 L 243.3888888888889 378.7713866369862 L 245.05555555555557 430.55966348092915 L 246.72222222222223 409.39690026934994 L 248.3888888888889 362.90272937752195 L 250.05555555555554 401.6251714080456 L 251.72222222222223 418.90081111439747 L 253.3888888888889 407.9606562972493 L 255.05555555555554 422.7892761647824 L 256.72222222222223 397.73274886531715 L 258.3888888888889 380.37551935314497 L 260.05555555555554 360.85504437144766 L 261.72222222222223 390.5294011307486 L 263.38888888888886 384.9621442940379 L 265.05555555555554 380.5271247708106 L 266.72222222222223 395.09893279462 L 268.38888888888886 365.5828013489733 L 270.05555555555554 414.9251722132776 L 271.7222222222222 407.94092111590896 L 273.3888888888889 410.39617754872893 L 275.0555555555556 414.8009700194547 L 276.72222222222223 371.6083258814156 L 278.3888888888889 379.69232537854487 L 280.0555555555556 404.08869073558685 L 281.72222222222223 358.09404360994455 L 283.38888888888886 334.068903039156 L 285.05555555555554 420.4215978268273 L 286.72222222222223 394.1396773221042 L 288.3888888888889 398.2704792118427 L 290.0555555555556 382.1384677174473 L 291.72222222222223 357.54080430280305 L 293.38888888888886 381.078110839131 L 295.05555555555554 407.2484138995056 L 296.72222222222223 385.7627576795637 L 298.38888888888886 378.7684918978127 L 300.05555555555554 405.6588375684797 L 301.72222222222223 322.5662521587223 L 303.38888888888886 375.9494841519518 L 305.05555555555554 405.1181116502964 L 306.72222222222223 389.6449907768864 L 308.38888888888886 393.2132197591653 L 310.05555555555554 412.1338841841076 L 311.72222222222223 402.0236443511587 L 313.38888888888886 401.49568546261696 L 315.05555555555554 395.4596835557156 L 316.7222222222223 396.55823967096126 L 318.3888888888889 383.15021326122957 L 320.0555555555556 382.95874313132407 L 321.72222222222223 395.90413211865905 L 323.3888888888889 397.2237900133314 L 325.0555555555556 382.76319955534177 L 326.72222222222223 422.2327961353703 L 328.3888888888889 398.8011703971099 L 330.0555555555556 396.96681515442907 L 331.72222222222223 397.4215971272072 L 333.3888888888889 373.67470189687117 L 335.0555555555556 394.33059681731925 L 336.72222222222223 354.21702907494455 L 338.38888888888886 354.95610472243663 L 340.0555555555556 373.39691595651607 L 341.72222222222223 407.4522880700212 L 343.38888888888886 375.21968958903517 L 345.0555555555556 415.85009121364135 L 346.72222222222223 418.9370056489769 L 348.38888888888886 371.6156704374881 L 350.0555555555556 403.7120466562427 L 351.72222222222223 377.71706798660557 L 353.38888888888886 370.0157661600166 L 355.0555555555556 386.9783148591159 L 356.72222222222223 372.68920526864986 L 358.38888888888886 326.73414519554166 L 360.05555555555554 381.2291016674096 L 361.72222222222223 389.5433828719274 L 363.38888888888886 392.53238755803136 L 365.05555555555554 370.74444543716015 L 366.72222222222223 387.79029307438947 L 368.38888888888886 395.4584565049722 L 370.05555555555554 400.7272840231506 L 371.72222222222223 381.95158330252036 L 373.38888888888886 385.4067426987743 L 375.05555555555554 380.91333753119034 L 376.72222222222223 397.11947697154903 L 378.38888888888886 386.1887045708221 L 380.05555555555554 389.89640370253534 L 381.7222222222222 378.6290138336708 L 383.3888888888889 411.51277440535137 L 385.0555555555556 370.8728093732832 L 386.72222222222223 385.10182304966133 L 388.3888888888889 382.154537211777 L 390.0555555555556 369.76665616450197 L 391.72222222222223 401.6982786533807 L 393.3888888888889 386.6390279878055 L 395.0555555555556 412.56021193355804 L 396.72222222222223 391.58985148203277 L 398.3888888888889 390.4357848975196 L 400.0555555555556 382.0629008653854 L 401.72222222222223 402.5311153306528 L 403.38888888888886 376.1145452495706 L 405.0555555555556 373.71226554302353 L 406.72222222222223 417.69745706635007 L 408.38888888888886 382.4947756670191 L 410.0555555555556 360.5951934577024 L 411.72222222222223 359.51078997933735 L 413.38888888888886 400.58051263821534 L 415.0555555555556 395.1354156846251 L 416.72222222222223 385.3987782119584 L 418.38888888888886 390.62266321994156 L 420.0555555555556 388.8945963967091 L 421.72222222222223 391.786651999444 L 423.38888888888886 392.4902850370049 L 425.05555555555554 401.8660862835455 L 426.72222222222223 384.3815980486103 L 428.38888888888886 366.57223679847823 L 430.05555555555554 396.29099215626593 L 431.72222222222223 361.9686742794929 L 433.38888888888886 378.95662028993297 L 435.05555555555554 387.08478952290534 L 436.72222222222223 417.1128084226046 L 438.38888888888886 390.1092502415138 L 440.05555555555554 377.45098031574827 L 441.7222222222223 431.2862025772371 L 443.3888888888889 398.18098915472615 L 445.0555555555556 390.5377686598295 L 446.72222222222223 414.17128319261894 L 448.3888888888889 366.9602472244468 L 450.0555555555556 403.02643548752144 L 451.72222222222223 395.98925735885825 L 453.3888888888889 316.78221511060195 L 455.0555555555556 308.8817464418751 L 456.72222222222223 417.7951100647093 L 458.3888888888889 423.0776153603489 L 460.0555555555556 392.18179659337267 L 461.72222222222223 409.76164639294575 L 463.38888888888886 396.66450067231915 L 465.0555555555556 431.4176043260364 L 466.72222222222223 360.00864393151426 L 468.38888888888886 411.51879752813824 L 470.0555555555556 328.4487766373603 L 471.72222222222223 417.1802516370049 L 473.38888888888886 386.988903873472 L 475.0555555555556 350.394990277465 L 476.72222222222223 409.7457516759532 L 478.38888888888886 386.1729950408028 L 480.0555555555556 380.4617923955861 L 481.72222222222223 366.4047222870446 L 483.38888888888886 426.1621599409712 L 485.05555555555554 396.4941311666278 L 486.72222222222223 404.4858280028484 L 488.38888888888886 404.45649274557593 L 490.05555555555554 407.12368277351067 L 491.72222222222223 380.9641066177415 L 493.38888888888886 413.4364834519367 L 495.05555555555554 386.87674612603803 L 496.72222222222223 357.38280678778005 L 498.38888888888886 399.65284773490964 L 500.05555555555554 353.05065284917396 L 501.72222222222223 430.245443841625 L 503.38888888888886 401.91696294535825 L 505.05555555555554 388.01233704224626 L 506.7222222222222 375.96337908172904 L 508.3888888888889 401.87548127381734 L 510.0555555555556 349.1978151155847 L 511.72222222222223 420.88702212326797 L 513.3888888888889 402.87306565981163 L 515.0555555555555 397.4202314656598 L 516.7222222222222 365.58214698036824 L 518.3888888888889 375.8552736351781 L 520.0555555555555 422.31103115326476 L 521.7222222222222 406.33547122047094 L 523.3888888888889 372.1565954175206 L 525.0555555555555 381.1489510192541 L 526.7222222222222 380.5601511974911 L 528.3888888888889 370.20739381957264 L 530.0555555555555 370.06984636339575 L 531.7222222222222 388.99604072467173 L 533.3888888888889 393.8503866396412 L 535.0555555555555 362.1821605615827 L 536.7222222222222 402.34685719622337 L 538.3888888888889 402.56799579300946 L 540.0555555555555 421.87712852378763 L 541.7222222222223 357.0657004342138 L 543.3888888888889 399.21586478414577 L 545.0555555555555 420.4591495199172 L 546.7222222222223 356.163961082892 L 548.3888888888889 398.7388757390991" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t04631344f34e49fd8ad4813b4ed6d769"><g class="toyplot-Series"><line class="toyplot-Datum" y1="389.20153340618435" y2="389.20153340618435" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9d5d087a7eb347b3995b39dae6b81d62"><g class="toyplot-Series"><path d="M 50.05555555555556 416.3184865917391 L 51.72222222222222 409.3267505816399 L 53.388888888888886 368.73108138089447 L 55.05555555555556 409.4829988219459 L 56.72222222222222 370.7482568589834 L 58.388888888888886 389.1589139658333 L 60.05555555555556 387.2010835067149 L 61.72222222222222 392.0885345925457 L 63.388888888888886 344.18414401170446 L 65.05555555555556 404.23385688375413 L 66.72222222222223 353.49244450676036 L 68.38888888888889 402.93216163006934 L 70.05555555555556 379.9995505685039 L 71.72222222222223 397.5418194941288 L 73.38888888888889 374.34948965677205 L 75.05555555555556 418.38627125090306 L 76.72222222222223 404.4843860968487 L 78.38888888888889 423.3636659512041 L 80.05555555555556 377.99342215947115 L 81.72222222222223 356.49803390525466 L 83.38888888888889 374.54076905925604 L 85.05555555555556 383.89738514677276 L 86.72222222222223 392.39861342037784 L 88.38888888888889 393.5571665758205 L 90.05555555555554 345.949875438735 L 91.72222222222223 411.2979842179034 L 93.38888888888889 390.0004326581808 L 95.05555555555554 415.74149942849584 L 96.72222222222223 387.9082845598813 L 98.38888888888889 396.62099295401157 L 100.05555555555554 436.50714112776353 L 101.72222222222223 363.36148588366086 L 103.38888888888889 371.47528575077604 L 105.05555555555556 421.19480811198144 L 106.72222222222223 339.57689945945344 L 108.38888888888889 398.22935436369266 L 110.05555555555557 400.9789241651681 L 111.72222222222223 380.77702877650086 L 113.38888888888889 389.8905636569799 L 115.05555555555557 381.55378780868364 L 116.72222222222223 417.6704638741452 L 118.38888888888889 376.32748571650654 L 120.05555555555554 388.7684075630686 L 121.72222222222223 352.85960851147775 L 123.3888888888889 304.83113851272134 L 125.05555555555557 387.114345464249 L 126.72222222222223 394.52092377507654 L 128.38888888888889 373.58404979932385 L 130.05555555555557 410.0174621542886 L 131.72222222222223 394.8100616828269 L 133.38888888888889 402.2644812163216 L 135.05555555555554 418.90180904861097 L 136.72222222222223 319.55744572797977 L 138.38888888888889 379.8661789985322 L 140.05555555555557 379.0760352384211 L 141.72222222222223 351.0151774584634 L 143.38888888888889 335.3385281091454 L 145.05555555555557 406.33511139768575 L 146.72222222222223 415.7060681430413 L 148.38888888888889 411.83166125272123 L 150.05555555555554 409.9380784934467 L 151.72222222222223 386.0998401679079 L 153.38888888888889 408.5716461168172 L 155.05555555555554 421.2486247244075 L 156.72222222222223 385.53876768267156 L 158.3888888888889 349.7601685052915 L 160.05555555555554 377.51684429384414 L 161.72222222222223 365.85144713320983 L 163.38888888888889 406.5854401484086 L 165.05555555555554 348.244871778213 L 166.72222222222223 393.68093858078055 L 168.3888888888889 371.81015547308516 L 170.05555555555554 330.89744429678603 L 171.72222222222223 330.27970996544957 L 173.3888888888889 396.7548059173385 L 175.05555555555554 379.5667292589843 L 176.72222222222223 391.46409159273685 L 178.38888888888886 418.2044662290365 L 180.05555555555557 426.19936819889773 L 181.72222222222223 392.914471141574 L 183.3888888888889 423.658107277377 L 185.05555555555557 396.48195875168943 L 186.72222222222223 387.59134335905355 L 188.3888888888889 364.9179044685017 L 190.05555555555554 341.0321161711203 L 191.72222222222223 390.1829190934937 L 193.3888888888889 378.2213854278912 L 195.05555555555554 433.05299275195483 L 196.72222222222223 392.99877767668687 L 198.38888888888886 366.96436347344854 L 200.05555555555554 378.2241748456839 L 201.72222222222223 400.46658321576854 L 203.38888888888886 369.93274655211246 L 205.05555555555554 403.21773920823097 L 206.72222222222223 391.629537253781 L 208.38888888888886 418.1735855917151 L 210.05555555555557 417.99767629562706 L 211.72222222222223 373.8117956450583 L 213.3888888888889 372.48695835012524 L 215.05555555555557 421.6683539561474 L 216.72222222222223 374.66911810797285 L 218.3888888888889 416.1361118806625 L 220.05555555555554 378.48352954250447 L 221.72222222222223 401.9606233347112 L 223.38888888888889 370.0104207075668 L 225.05555555555554 410.15453522016423 L 226.72222222222223 403.201718239349 L 228.38888888888889 413.98552214279994 L 230.05555555555554 395.2355833922631 L 231.72222222222223 383.9919117376438 L 233.38888888888886 372.0873828653323 L 235.05555555555554 386.8608803555782 L 236.72222222222223 400.72012294982443 L 238.38888888888886 354.4164846333142 L 240.05555555555554 401.59206271982725 L 241.72222222222223 369.3259536502898 L 243.3888888888889 374.7549235704111 L 245.05555555555557 381.61204240617167 L 246.72222222222223 417.5309213561919 L 248.3888888888889 370.6999982779587 L 250.05555555555554 397.61614906401724 L 251.72222222222223 394.3832887161757 L 253.3888888888889 419.0672443967024 L 255.05555555555554 369.39065357555654 L 256.72222222222223 399.29390430560034 L 258.3888888888889 396.4766821566545 L 260.05555555555554 388.95761815487407 L 261.72222222222223 364.7385942903162 L 263.38888888888886 399.77579232109497 L 265.05555555555554 411.84239439514295 L 266.72222222222223 389.70902802046925 L 268.38888888888886 394.18163686570176 L 270.05555555555554 424.67958337751634 L 271.7222222222222 395.498702551013 L 273.3888888888889 364.7130092084517 L 275.0555555555556 421.83136768648774 L 276.72222222222223 388.77799364860175 L 278.3888888888889 314.7893537339487 L 280.0555555555556 450.0 L 281.72222222222223 364.80421415741324 L 283.38888888888886 378.5718402469721 L 285.05555555555554 418.2991413131691 L 286.72222222222223 392.87169000575636 L 288.3888888888889 364.5375954258842 L 290.0555555555556 363.58401264375954 L 291.72222222222223 409.06553337125666 L 293.38888888888886 410.26642486828405 L 295.05555555555554 359.71503054232056 L 296.72222222222223 384.41303457848204 L 298.38888888888886 431.2142857227266 L 300.05555555555554 375.82209220090306 L 301.72222222222223 398.17889566582477 L 303.38888888888886 355.73007802992674 L 305.05555555555554 364.0594384469676 L 306.72222222222223 362.22597381309333 L 308.38888888888886 367.7999487339946 L 310.05555555555554 414.8623312869457 L 311.72222222222223 367.1854353681978 L 313.38888888888886 359.451383343917 L 315.05555555555554 360.8829005215547 L 316.7222222222223 370.774444539029 L 318.3888888888889 364.3458290082666 L 320.0555555555556 360.3092507776114 L 321.72222222222223 411.13588208915525 L 323.3888888888889 395.28520225959767 L 325.0555555555556 390.6034930166449 L 326.72222222222223 387.74235534868933 L 328.3888888888889 416.3509680643747 L 330.0555555555556 404.18623563632246 L 331.72222222222223 371.03030104491074 L 333.3888888888889 320.5490541585135 L 335.0555555555556 386.4153129225393 L 336.72222222222223 383.7946347768768 L 338.38888888888886 376.962024015357 L 340.0555555555556 370.3407332684159 L 341.72222222222223 406.64250953260074 L 343.38888888888886 411.3922769781416 L 345.0555555555556 386.4721040177336 L 346.72222222222223 339.0211075512823 L 348.38888888888886 413.16433517023484 L 350.0555555555556 413.15638525087877 L 351.72222222222223 435.54118036239066 L 353.38888888888886 422.6389539929524 L 355.0555555555556 408.49671777209767 L 356.72222222222223 402.92306595804877 L 358.38888888888886 368.03757240203976 L 360.05555555555554 393.36921810115126 L 361.72222222222223 392.6763678075171 L 363.38888888888886 371.2590239017321 L 365.05555555555554 422.57438212308557 L 366.72222222222223 366.3792612812119 L 368.38888888888886 416.51297453160396 L 370.05555555555554 413.80238007577447 L 371.72222222222223 388.1024506376738 L 373.38888888888886 372.5500273767064 L 375.05555555555554 378.47349906837485 L 376.72222222222223 404.38558961427594 L 378.38888888888886 384.20715875173534 L 380.05555555555554 380.9479278856887 L 381.7222222222222 404.4805952684593 L 383.3888888888889 400.86149544922387 L 385.0555555555556 392.5990075508086 L 386.72222222222223 414.10076949713994 L 388.3888888888889 375.39563252115516 L 390.0555555555556 415.6458471585871 L 391.72222222222223 331.0201895082175 L 393.3888888888889 391.3676448800731 L 395.0555555555556 362.20916317091155 L 396.72222222222223 374.37230122918737 L 398.3888888888889 380.8053442667493 L 400.0555555555556 434.59067987941876 L 401.72222222222223 384.19122383194906 L 403.38888888888886 397.2457210310837 L 405.0555555555556 398.4392650301251 L 406.72222222222223 395.0654788643774 L 408.38888888888886 415.8622368924918 L 410.0555555555556 413.81156403418413 L 411.72222222222223 408.0835331370981 L 413.38888888888886 334.165721263905 L 415.0555555555556 349.77992527226456 L 416.72222222222223 399.71959386615214 L 418.38888888888886 382.24729268291475 L 420.0555555555556 401.24248346308093 L 421.72222222222223 393.37522436265454 L 423.38888888888886 395.72524331575494 L 425.05555555555554 391.13061870018356 L 426.72222222222223 354.75974025568706 L 428.38888888888886 357.6125680226917 L 430.05555555555554 398.20960106854665 L 431.72222222222223 372.5996305456912 L 433.38888888888886 353.2621947222443 L 435.05555555555554 368.17976411384024 L 436.72222222222223 371.91581563984033 L 438.38888888888886 400.3576355347157 L 440.05555555555554 403.65425695338683 L 441.7222222222223 403.6681892066314 L 443.3888888888889 347.06485470612677 L 445.0555555555556 384.6969689880765 L 446.72222222222223 366.87150491827674 L 448.3888888888889 373.38529053502145 L 450.0555555555556 380.3328536553313 L 451.72222222222223 384.9769492277024 L 453.3888888888889 396.71198986778404 L 455.0555555555556 391.77154996000957 L 456.72222222222223 382.4451147019803 L 458.3888888888889 389.35049951117173 L 460.0555555555556 408.472891272214 L 461.72222222222223 427.8853290823283 L 463.38888888888886 386.4531345571161 L 465.0555555555556 427.20050096501495 L 466.72222222222223 401.5839003150227 L 468.38888888888886 349.33650757108285 L 470.0555555555556 364.96051082796197 L 471.72222222222223 401.28491224406673 L 473.38888888888886 372.4242217902682 L 475.0555555555556 417.0314017372 L 476.72222222222223 419.7694817346445 L 478.38888888888886 390.8786480126796 L 480.0555555555556 387.61081856436596 L 481.72222222222223 359.25798562544924 L 483.38888888888886 385.9715368518907 L 485.05555555555554 378.05524312991747 L 486.72222222222223 400.2245052600533 L 488.38888888888886 380.0735902607711 L 490.05555555555554 419.56802238661675 L 491.72222222222223 446.0495440660301 L 493.38888888888886 365.59200601115566 L 495.05555555555554 386.1810265118335 L 496.72222222222223 399.00721959035513 L 498.38888888888886 408.86388833357245 L 500.05555555555554 440.25524418224387 L 501.72222222222223 388.0170362941935 L 503.38888888888886 380.41841874466263 L 505.05555555555554 408.4013862268128 L 506.7222222222222 365.76024796155235 L 508.3888888888889 407.820538003828 L 510.0555555555556 413.06043753290044 L 511.72222222222223 378.7370101871568 L 513.3888888888889 429.78312342692954 L 515.0555555555555 378.09308341122596 L 516.7222222222222 353.4651171104966 L 518.3888888888889 408.73248754719225 L 520.0555555555555 405.6182605937701 L 521.7222222222222 420.83113229114963 L 523.3888888888889 418.90404300518617 L 525.0555555555555 365.2371486949369 L 526.7222222222222 371.02421798780426 L 528.3888888888889 388.28766150569527 L 530.0555555555555 400.20774309596817 L 531.7222222222222 418.55546707324055 L 533.3888888888889 404.07815010137625 L 535.0555555555555 390.5191986957566 L 536.7222222222222 375.1034241175228 L 538.3888888888889 397.56502590922287 L 540.0555555555555 381.4658392261762 L 541.7222222222223 397.05366589146297 L 543.3888888888889 399.9399196251135 L 545.0555555555555 382.63755958908905 L 546.7222222222223 370.0306063800813 L 548.3888888888889 358.1717660178877" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t4fcb11dd3cbd462485e060a7233b4a73"><g class="toyplot-Series"><line class="toyplot-Datum" y1="389.20153340618435" y2="389.20153340618435" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7ce22e8ef87343219a80e1f671dddb96"><g class="toyplot-Series"><path d="M 50.05555555555556 385.43619876456165 L 51.72222222222222 404.1708465864789 L 53.388888888888886 405.1715294070076 L 55.05555555555556 382.11837207364147 L 56.72222222222222 380.168104014861 L 58.388888888888886 379.70742591414364 L 60.05555555555556 403.51965686193535 L 61.72222222222222 384.353976374303 L 63.388888888888886 392.7395439845293 L 65.05555555555556 373.47802058890835 L 66.72222222222223 400.62352341744315 L 68.38888888888889 362.6173518176685 L 70.05555555555556 391.0544596946984 L 71.72222222222223 351.31448447698085 L 73.38888888888889 401.90167631079345 L 75.05555555555556 378.92626531153286 L 76.72222222222223 351.51353313475005 L 78.38888888888889 383.78700522221175 L 80.05555555555556 341.0400385484446 L 81.72222222222223 381.1196356946931 L 83.38888888888889 365.6557661999701 L 85.05555555555556 362.03889901140917 L 86.72222222222223 386.06846081895276 L 88.38888888888889 344.3322488844974 L 90.05555555555554 389.5967611512855 L 91.72222222222223 402.49622304875055 L 93.38888888888889 424.0065138283537 L 95.05555555555554 397.0587105606448 L 96.72222222222223 391.0568859699732 L 98.38888888888889 394.94575220613746 L 100.05555555555554 361.4620765955238 L 101.72222222222223 394.38533412262564 L 103.38888888888889 390.000182218286 L 105.05555555555556 308.1492739068269 L 106.72222222222223 386.3211689583758 L 108.38888888888889 412.28193941319256 L 110.05555555555557 416.043777768588 L 111.72222222222223 396.54083790820164 L 113.38888888888889 371.5360745545949 L 115.05555555555557 403.95144412996024 L 116.72222222222223 380.1487098134627 L 118.38888888888889 410.22572580924145 L 120.05555555555554 408.83048181387153 L 121.72222222222223 372.096230453538 L 123.3888888888889 404.14647600750857 L 125.05555555555557 377.235291249278 L 126.72222222222223 435.8530101942491 L 128.38888888888889 384.85799480200455 L 130.05555555555557 406.4155038973569 L 131.72222222222223 372.19236614924694 L 133.38888888888889 385.8574510509212 L 135.05555555555554 388.59148360967123 L 136.72222222222223 414.3816561315794 L 138.38888888888889 407.60508208341787 L 140.05555555555557 392.4092742600439 L 141.72222222222223 356.32482685588764 L 143.38888888888889 385.51721953496747 L 145.05555555555557 373.36097882614104 L 146.72222222222223 394.8289204189863 L 148.38888888888889 390.14889934239886 L 150.05555555555554 389.31632635484823 L 151.72222222222223 356.4454554797362 L 153.38888888888889 417.6006323697614 L 155.05555555555554 370.5770069800998 L 156.72222222222223 417.952331357843 L 158.3888888888889 395.869060752647 L 160.05555555555554 389.94403868664165 L 161.72222222222223 368.1283851174568 L 163.38888888888889 383.8869705863344 L 165.05555555555554 398.8951218497242 L 166.72222222222223 381.9735223131214 L 168.3888888888889 357.6129553306431 L 170.05555555555554 376.48792806378714 L 171.72222222222223 396.7312738350344 L 173.3888888888889 339.5963876836934 L 175.05555555555554 415.37180228601943 L 176.72222222222223 332.9738904359672 L 178.38888888888886 398.7511098450342 L 180.05555555555557 323.98096293213104 L 181.72222222222223 351.07260945358814 L 183.3888888888889 399.0869437346476 L 185.05555555555557 398.2756208674686 L 186.72222222222223 381.46012014384354 L 188.3888888888889 400.075772155272 L 190.05555555555554 379.4485698895059 L 191.72222222222223 395.3031717325611 L 193.3888888888889 347.139177505644 L 195.05555555555554 391.2230214100163 L 196.72222222222223 383.2254253508327 L 198.38888888888886 400.7466633702443 L 200.05555555555554 363.2105150790802 L 201.72222222222223 381.01343150865637 L 203.38888888888886 410.36466710884963 L 205.05555555555554 392.1365793005921 L 206.72222222222223 390.05297474599007 L 208.38888888888886 390.975472078823 L 210.05555555555557 382.092614990825 L 211.72222222222223 414.6780679327884 L 213.3888888888889 361.3922053564315 L 215.05555555555557 413.9824097911609 L 216.72222222222223 325.33700153914174 L 218.3888888888889 397.7378854422543 L 220.05555555555554 379.0137327928601 L 221.72222222222223 386.58380206764343 L 223.38888888888889 369.6779746559131 L 225.05555555555554 384.89654453548894 L 226.72222222222223 353.46160459142357 L 228.38888888888889 408.6772138001043 L 230.05555555555554 413.3003376354379 L 231.72222222222223 396.56016154595767 L 233.38888888888886 387.05968933303933 L 235.05555555555554 411.5064061696248 L 236.72222222222223 416.04047542947075 L 238.38888888888886 338.8699935608015 L 240.05555555555554 405.53175073326844 L 241.72222222222223 376.9411416714339 L 243.3888888888889 375.2128459255172 L 245.05555555555557 393.51810494779295 L 246.72222222222223 421.1591020635413 L 248.3888888888889 356.203911562803 L 250.05555555555554 369.13293153424615 L 251.72222222222223 371.0580991878802 L 253.3888888888889 395.88637206286546 L 255.05555555555554 381.0905702313879 L 256.72222222222223 392.35998272996153 L 258.3888888888889 385.1687426667903 L 260.05555555555554 379.48829215988417 L 261.72222222222223 392.4431473730239 L 263.38888888888886 393.9258061349344 L 265.05555555555554 397.06090586716334 L 266.72222222222223 398.80749461260456 L 268.38888888888886 403.0645318345215 L 270.05555555555554 418.3251097079574 L 271.7222222222222 389.8890969347202 L 273.3888888888889 395.9583182189026 L 275.0555555555556 396.3682325957877 L 276.72222222222223 406.41380894605504 L 278.3888888888889 396.62538000037665 L 280.0555555555556 394.46861750014074 L 281.72222222222223 420.9091515208712 L 283.38888888888886 397.278783232315 L 285.05555555555554 399.56684416244025 L 286.72222222222223 388.472525476673 L 288.3888888888889 349.6261764012072 L 290.0555555555556 414.1026415404372 L 291.72222222222223 425.5352351561462 L 293.38888888888886 399.9220929071976 L 295.05555555555554 388.5873307435875 L 296.72222222222223 398.3089947934986 L 298.38888888888886 401.4941022782942 L 300.05555555555554 416.40499133041067 L 301.72222222222223 410.7029271705618 L 303.38888888888886 375.94528306748487 L 305.05555555555554 388.30680028005236 L 306.72222222222223 402.39423014666085 L 308.38888888888886 361.2658050529634 L 310.05555555555554 404.5458883322151 L 311.72222222222223 381.29684795569574 L 313.38888888888886 401.3245894173914 L 315.05555555555554 374.7539733678245 L 316.7222222222223 399.937656800504 L 318.3888888888889 398.03945375283536 L 320.0555555555556 410.5918872531277 L 321.72222222222223 366.57476012122055 L 323.3888888888889 393.12573911013214 L 325.0555555555556 382.33404318687457 L 326.72222222222223 400.1166527695281 L 328.3888888888889 347.38971915525224 L 330.0555555555556 397.3715613923397 L 331.72222222222223 404.5999306137721 L 333.3888888888889 370.5813979188322 L 335.0555555555556 330.21704309198344 L 336.72222222222223 365.8757496166518 L 338.38888888888886 379.41866666321414 L 340.0555555555556 398.7877001266833 L 341.72222222222223 393.53965864696045 L 343.38888888888886 372.5850882728193 L 345.0555555555556 394.57675440041163 L 346.72222222222223 388.08909981343675 L 348.38888888888886 363.3292597600069 L 350.0555555555556 365.12260243378125 L 351.72222222222223 411.0185751564141 L 353.38888888888886 366.1860389453243 L 355.0555555555556 332.6436740999971 L 356.72222222222223 379.9000849802422 L 358.38888888888886 410.2764250560577 L 360.05555555555554 386.25792714963 L 361.72222222222223 385.1478413189918 L 363.38888888888886 372.75098020337606 L 365.05555555555554 369.2150271586272 L 366.72222222222223 400.25879466648894 L 368.38888888888886 390.2186854094049 L 370.05555555555554 373.7205124719507 L 371.72222222222223 416.9758774757722 L 373.38888888888886 374.04375862263225 L 375.05555555555554 383.8852214994864 L 376.72222222222223 362.7198849871096 L 378.38888888888886 412.81833121282614 L 380.05555555555554 383.07620541482095 L 381.7222222222222 404.21792639152534 L 383.3888888888889 364.34294653548443 L 385.0555555555556 366.58527835342557 L 386.72222222222223 406.7859501753896 L 388.3888888888889 367.56024400872184 L 390.0555555555556 412.9578141278328 L 391.72222222222223 400.3705005121681 L 393.3888888888889 420.8314246956363 L 395.0555555555556 398.37743317897446 L 396.72222222222223 349.9881707914693 L 398.3888888888889 349.3393685016421 L 400.0555555555556 392.2960833259653 L 401.72222222222223 410.02032822593924 L 403.38888888888886 389.67725629714363 L 405.0555555555556 368.7345796551117 L 406.72222222222223 391.06547871656477 L 408.38888888888886 389.65374545480483 L 410.0555555555556 358.35387956122133 L 411.72222222222223 377.4455091233024 L 413.38888888888886 374.8768347561374 L 415.0555555555556 413.3896805031222 L 416.72222222222223 376.0079130874991 L 418.38888888888886 397.2010752594073 L 420.0555555555556 389.083673509812 L 421.72222222222223 409.39877226912614 L 423.38888888888886 382.25665381165015 L 425.05555555555554 409.63538007684707 L 426.72222222222223 421.7575023922151 L 428.38888888888886 386.3826392658457 L 430.05555555555554 409.99400478148215 L 431.72222222222223 383.2911129854022 L 433.38888888888886 408.67323312216075 L 435.05555555555554 398.38799849578334 L 436.72222222222223 395.07477858363023 L 438.38888888888886 392.09486152317993 L 440.05555555555554 386.19664691594085 L 441.7222222222223 414.5607177857546 L 443.3888888888889 411.947245735087 L 445.0555555555556 402.4607902315761 L 446.72222222222223 368.88472401205536 L 448.3888888888889 373.10842979078876 L 450.0555555555556 399.01165842317243 L 451.72222222222223 416.57140629693015 L 453.3888888888889 358.3403079343939 L 455.0555555555556 384.6662545105065 L 456.72222222222223 357.1497398625638 L 458.3888888888889 380.418624190566 L 460.0555555555556 421.5620076329822 L 461.72222222222223 377.2804387456521 L 463.38888888888886 394.0122951285053 L 465.0555555555556 382.0871497024725 L 466.72222222222223 372.9526520683326 L 468.38888888888886 414.15741130810113 L 470.0555555555556 399.31560558072505 L 471.72222222222223 362.57947131668425 L 473.38888888888886 388.36735703876496 L 475.0555555555556 382.14492048210565 L 476.72222222222223 369.68833153869434 L 478.38888888888886 384.5044027374551 L 480.0555555555556 386.6035240445183 L 481.72222222222223 397.4192763432441 L 483.38888888888886 352.940102943066 L 485.05555555555554 352.1064472099224 L 486.72222222222223 369.22228488811965 L 488.38888888888886 404.8417324223684 L 490.05555555555554 406.05916206530594 L 491.72222222222223 358.9705436647113 L 493.38888888888886 383.8099430078631 L 495.05555555555554 406.1397683721172 L 496.72222222222223 393.0059424087135 L 498.38888888888886 398.6795428839579 L 500.05555555555554 387.6842167393716 L 501.72222222222223 410.53903936704927 L 503.38888888888886 345.01487411092774 L 505.05555555555554 376.1488747840817 L 506.7222222222222 417.18099810378607 L 508.3888888888889 387.7878642397845 L 510.0555555555556 387.3890084466671 L 511.72222222222223 410.3422531438211 L 513.3888888888889 396.48428979468906 L 515.0555555555555 412.2215672420142 L 516.7222222222222 390.5420589192985 L 518.3888888888889 399.1370811815927 L 520.0555555555555 356.72544404618407 L 521.7222222222222 377.24361441566197 L 523.3888888888889 384.06056401307814 L 525.0555555555555 397.01484879398527 L 526.7222222222222 370.2876409041371 L 528.3888888888889 364.47125794857067 L 530.0555555555555 367.02809481607954 L 531.7222222222222 415.01813593586155 L 533.3888888888889 355.01270827158123 L 535.0555555555555 391.86117103183085 L 536.7222222222222 399.69981872164067 L 538.3888888888889 405.8220497809635 L 540.0555555555555 407.82442684443447 L 541.7222222222223 377.2543368042574 L 543.3888888888889 363.27401383444214 L 545.0555555555555 379.66941964825685 L 546.7222222222223 360.97864313751893 L 548.3888888888889 346.85035691861367" style="stroke:rgb(27.5%,51%,70.6%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t3c18b4a9c8524ac1a74884cbd66cb59b"><g class="toyplot-Series"><line class="toyplot-Datum" y1="389.20153340618435" y2="389.20153340618435" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tfcfcc99697064c19b6c41f4aea79c2c0"><g class="toyplot-Series"><path d="M 50.05555555555556 379.9501717004734 L 51.72222222222222 382.77106932463744 L 53.388888888888886 390.57557110735405 L 55.05555555555556 397.3280930189566 L 56.72222222222222 395.7528592913315 L 58.388888888888886 384.51532800942766 L 60.05555555555556 395.97887545246755 L 61.72222222222222 427.64738405258174 L 63.388888888888886 376.22834793142806 L 65.05555555555556 393.63973151476824 L 66.72222222222223 355.78834884557284 L 68.38888888888889 439.11587918182505 L 70.05555555555556 373.55861126095033 L 71.72222222222223 393.24524964792363 L 73.38888888888889 411.2274260744364 L 75.05555555555556 386.61597293182075 L 76.72222222222223 399.4222063237579 L 78.38888888888889 398.84579272726006 L 80.05555555555556 376.94701588100475 L 81.72222222222223 388.79009769143937 L 83.38888888888889 391.65863974068634 L 85.05555555555556 387.0757227580585 L 86.72222222222223 368.39969101205475 L 88.38888888888889 423.6691103467436 L 90.05555555555554 333.950861715751 L 91.72222222222223 407.33869313437856 L 93.38888888888889 405.6950351474551 L 95.05555555555554 397.10671356813623 L 96.72222222222223 382.51446437144256 L 98.38888888888889 412.07042070039654 L 100.05555555555554 399.1146452520295 L 101.72222222222223 425.6364724050994 L 103.38888888888889 399.03412057452067 L 105.05555555555556 388.3081282497284 L 106.72222222222223 378.0595638388735 L 108.38888888888889 364.93976792330477 L 110.05555555555557 365.8526181760937 L 111.72222222222223 313.1860171083141 L 113.38888888888889 358.3834613618683 L 115.05555555555557 405.1771358426806 L 116.72222222222223 408.51075202930156 L 118.38888888888889 364.71644410972436 L 120.05555555555554 373.33882125899027 L 121.72222222222223 354.0566075449034 L 123.3888888888889 356.99906888790406 L 125.05555555555557 417.6483148655003 L 126.72222222222223 354.04215167618474 L 128.38888888888889 366.68619098907084 L 130.05555555555557 372.48932987858257 L 131.72222222222223 391.7318471151309 L 133.38888888888889 409.62015365995455 L 135.05555555555554 411.3838557392051 L 136.72222222222223 391.20270143207244 L 138.38888888888889 374.3313283953679 L 140.05555555555557 381.0765042554657 L 141.72222222222223 354.4604515421708 L 143.38888888888889 400.4312784126472 L 145.05555555555557 388.74981267558104 L 146.72222222222223 403.8691087963521 L 148.38888888888889 403.8080540741251 L 150.05555555555554 416.2953410345633 L 151.72222222222223 393.50133180653114 L 153.38888888888889 367.44910226909025 L 155.05555555555554 365.42043865341935 L 156.72222222222223 384.63606929899237 L 158.3888888888889 435.1655562281457 L 160.05555555555554 402.9262858916511 L 161.72222222222223 399.0757113559172 L 163.38888888888889 406.0735960000478 L 165.05555555555554 405.6682511661196 L 166.72222222222223 424.8709462491674 L 168.3888888888889 401.6171433094878 L 170.05555555555554 402.7517124192447 L 171.72222222222223 396.5024190998197 L 173.3888888888889 378.73405630875135 L 175.05555555555554 375.8551066018552 L 176.72222222222223 399.87253635546483 L 178.38888888888886 378.50060953654423 L 180.05555555555557 385.54431175416937 L 181.72222222222223 411.44246051810967 L 183.3888888888889 397.85168966850637 L 185.05555555555557 389.8074370719422 L 186.72222222222223 390.21175005882094 L 188.3888888888889 387.24422456213233 L 190.05555555555554 429.9468572418556 L 191.72222222222223 403.16075729573765 L 193.3888888888889 424.5309773176324 L 195.05555555555554 376.11120796502325 L 196.72222222222223 382.2074465750024 L 198.38888888888886 374.66398218110135 L 200.05555555555554 357.36870757479437 L 201.72222222222223 358.44855398737616 L 203.38888888888886 387.6702367376312 L 205.05555555555554 419.2625532221469 L 206.72222222222223 396.38904978147804 L 208.38888888888886 400.26924396909226 L 210.05555555555557 403.9681912801684 L 211.72222222222223 418.16982653332565 L 213.3888888888889 403.48283108882475 L 215.05555555555557 360.85762316922745 L 216.72222222222223 427.34281343202804 L 218.3888888888889 376.3240505041435 L 220.05555555555554 363.10408303946247 L 221.72222222222223 402.11703984942613 L 223.38888888888889 398.233233504759 L 225.05555555555554 413.160215939488 L 226.72222222222223 402.97401445252956 L 228.38888888888889 380.31596361796653 L 230.05555555555554 327.3688511643261 L 231.72222222222223 410.75357014287243 L 233.38888888888886 420.4856374722499 L 235.05555555555554 435.2564696690676 L 236.72222222222223 381.2095722909046 L 238.38888888888886 400.8825597238343 L 240.05555555555554 429.65825085076216 L 241.72222222222223 437.03730305460545 L 243.3888888888889 398.55284917408056 L 245.05555555555557 381.1995677690678 L 246.72222222222223 370.08773708341096 L 248.3888888888889 366.71523415951674 L 250.05555555555554 359.0870289921181 L 251.72222222222223 394.1061515527625 L 253.3888888888889 401.71525293112114 L 255.05555555555554 403.06963254022196 L 256.72222222222223 345.9297345899971 L 258.3888888888889 412.8634536532743 L 260.05555555555554 368.377945799312 L 261.72222222222223 371.7119501828545 L 263.38888888888886 390.76101131881546 L 265.05555555555554 340.77648717672673 L 266.72222222222223 379.20560201399246 L 268.38888888888886 300.0 L 270.05555555555554 388.9632617117766 L 271.7222222222222 404.44313036772655 L 273.3888888888889 411.6508308064786 L 275.0555555555556 401.161354782835 L 276.72222222222223 399.1126854099352 L 278.3888888888889 441.73474145240374 L 280.0555555555556 392.4073302637418 L 281.72222222222223 383.2598608515618 L 283.38888888888886 418.8524115897645 L 285.05555555555554 379.2625328183861 L 286.72222222222223 422.88451418777845 L 288.3888888888889 390.53088387445126 L 290.0555555555556 368.17462770288284 L 291.72222222222223 423.0098818190215 L 293.38888888888886 430.3545897616982 L 295.05555555555554 388.60442922799916 L 296.72222222222223 380.5276336212795 L 298.38888888888886 425.552360056982 L 300.05555555555554 398.62817405235506 L 301.72222222222223 420.4607350054246 L 303.38888888888886 378.4839608244974 L 305.05555555555554 346.7948651261105 L 306.72222222222223 365.14909806395394 L 308.38888888888886 417.60897546111613 L 310.05555555555554 398.4499726928991 L 311.72222222222223 394.23835757892476 L 313.38888888888886 371.0159842020671 L 315.05555555555554 350.17439642077767 L 316.7222222222223 382.22649847220237 L 318.3888888888889 404.75631986505266 L 320.0555555555556 420.45804921064126 L 321.72222222222223 391.2294346602289 L 323.3888888888889 402.5905644006185 L 325.0555555555556 393.2854053264224 L 326.72222222222223 422.91259502354694 L 328.3888888888889 404.65980636601785 L 330.0555555555556 403.3043518481121 L 331.72222222222223 407.9773506522302 L 333.3888888888889 373.7195518261427 L 335.0555555555556 434.0351682487351 L 336.72222222222223 396.4024504726546 L 338.38888888888886 406.5946190893372 L 340.0555555555556 393.99774836827396 L 341.72222222222223 388.15471295015533 L 343.38888888888886 392.0740234507757 L 345.0555555555556 364.62665878292 L 346.72222222222223 355.53467236003837 L 348.38888888888886 358.5173653344964 L 350.0555555555556 391.7984199998663 L 351.72222222222223 385.08039706867737 L 353.38888888888886 414.6527403923064 L 355.0555555555556 363.74946854939014 L 356.72222222222223 402.310574623843 L 358.38888888888886 383.2200467453689 L 360.05555555555554 382.23388600332373 L 361.72222222222223 352.04035672949567 L 363.38888888888886 403.75982590116155 L 365.05555555555554 408.0441101981458 L 366.72222222222223 416.5747814263103 L 368.38888888888886 391.1911904863074 L 370.05555555555554 407.30240600925475 L 371.72222222222223 390.5212918952161 L 373.38888888888886 409.93939981003103 L 375.05555555555554 418.3975614623981 L 376.72222222222223 366.26851602931305 L 378.38888888888886 394.4946014521139 L 380.05555555555554 397.4098619797699 L 381.7222222222222 368.82446220228155 L 383.3888888888889 401.41670000828407 L 385.0555555555556 409.1243180796234 L 386.72222222222223 397.0545332169211 L 388.3888888888889 415.89841473795275 L 390.0555555555556 329.13367805113444 L 391.72222222222223 385.9607372688164 L 393.3888888888889 408.9663272164722 L 395.0555555555556 387.77545219126955 L 396.72222222222223 351.45811754423494 L 398.3888888888889 421.67091667591313 L 400.0555555555556 377.41688636653987 L 401.72222222222223 345.0553055108895 L 403.38888888888886 402.4905095951388 L 405.0555555555556 401.7369566727582 L 406.72222222222223 398.239260345131 L 408.38888888888886 377.6239312152477 L 410.0555555555556 400.43714460023676 L 411.72222222222223 382.60990857060364 L 413.38888888888886 394.61508451240775 L 415.0555555555556 350.24298002802516 L 416.72222222222223 419.70566666530635 L 418.38888888888886 392.53376365470535 L 420.0555555555556 408.2969331986108 L 421.72222222222223 391.81447307662336 L 423.38888888888886 387.5418590390539 L 425.05555555555554 359.5452074521153 L 426.72222222222223 410.8862893845314 L 428.38888888888886 424.52400090324693 L 430.05555555555554 360.4194497853723 L 431.72222222222223 406.63600219207103 L 433.38888888888886 371.0464423015976 L 435.05555555555554 374.1845750674744 L 436.72222222222223 372.45069731269507 L 438.38888888888886 403.68253527625006 L 440.05555555555554 371.91013642038325 L 441.7222222222223 411.8279998692833 L 443.3888888888889 365.5395224983072 L 445.0555555555556 399.27660860609035 L 446.72222222222223 395.30073862929873 L 448.3888888888889 390.94148627271875 L 450.0555555555556 401.5951170304681 L 451.72222222222223 373.98239040082257 L 453.3888888888889 371.3628062658684 L 455.0555555555556 402.03280751916884 L 456.72222222222223 390.54926986937323 L 458.3888888888889 372.4942327917463 L 460.0555555555556 375.1715060971982 L 461.72222222222223 394.86242336300944 L 463.38888888888886 409.0888501499869 L 465.0555555555556 362.1623924190323 L 466.72222222222223 397.83228439757033 L 468.38888888888886 418.3664233469311 L 470.0555555555556 386.9136853705834 L 471.72222222222223 364.7547762980109 L 473.38888888888886 394.3540183454727 L 475.0555555555556 412.92262702928423 L 476.72222222222223 363.10826782028823 L 478.38888888888886 389.58933646322237 L 480.0555555555556 373.8393047457218 L 481.72222222222223 376.21611969262716 L 483.38888888888886 383.73778536884913 L 485.05555555555554 416.0526590685294 L 486.72222222222223 391.018502760963 L 488.38888888888886 414.23798460617354 L 490.05555555555554 377.1491039114617 L 491.72222222222223 411.1638239614991 L 493.38888888888886 371.4194626382616 L 495.05555555555554 366.60452980130407 L 496.72222222222223 407.0761954679018 L 498.38888888888886 395.8499594076825 L 500.05555555555554 358.6626101943018 L 501.72222222222223 395.5663759391373 L 503.38888888888886 416.0546802678109 L 505.05555555555554 389.5385026817075 L 506.7222222222222 393.4265231671754 L 508.3888888888889 429.75385806923094 L 510.0555555555556 386.11410079442385 L 511.72222222222223 382.8144427346284 L 513.3888888888889 355.85138561493244 L 515.0555555555555 390.58919490300923 L 516.7222222222222 357.6174476300743 L 518.3888888888889 421.8245785920849 L 520.0555555555555 388.5541336280208 L 521.7222222222222 399.40428939243117 L 523.3888888888889 386.9216081163246 L 525.0555555555555 401.27945820481324 L 526.7222222222222 437.07280175811746 L 528.3888888888889 385.0247410007556 L 530.0555555555555 417.131914318257 L 531.7222222222222 394.2487265309006 L 533.3888888888889 410.1189089425824 L 535.0555555555555 394.0979963413232 L 536.7222222222222 389.38424679409854 L 538.3888888888889 358.9954327894619 L 540.0555555555555 407.14116318005415 L 541.7222222222223 393.0303093611011 L 543.3888888888889 362.4925539714134 L 545.0555555555555 405.6547869046771 L 546.7222222222223 385.4817530251762 L 548.3888888888889 409.03685905966734" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t79f13fac7cf2422da7fbd56f05a0bd69"><g class="toyplot-Series"><line class="toyplot-Datum" y1="389.20153340618435" y2="389.20153340618435" x1="50.0" x2="550.0" style="opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g></g><g class="toyplot-coordinates-Axis" id="tf14b511b86f242febddb8da79b9509bd" transform="translate(50.0,450.0)translate(0,10.0)"><line x1="0.05555555555555556" y1="0" x2="498.38888888888886" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3000</text></g><g transform="translate(166.66666666666666,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6000</text></g><g transform="translate(333.3333333333333,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9000</text></g><g transform="translate(500.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12000</text></g></g><g transform="translate(250.0,22)"><text x="-38.67" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">MCMC sweep</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="te8b7e8151758446c8e0c1f91e6227ca5" transform="translate(50.0,450.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="150.0" y2="0" style=""></line><g><g transform="translate(9.856498378623124,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(54.26539618816924,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(98.67429399771535,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(143.08319180726144,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,292.0)"><text x="-85.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second cut (positive gap)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t1da48b4e9f4544bba31ffc0e5ab4b2f0";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t056074e448f745d590bde52388e0af6b";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t062c6f924bef4521a9c14792cbd5d360","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [-0.2606115552327234, 0.08982719138113174, -0.0897214984697957, -0.4181153908563878, -0.09581098704755736, 0.17196808121168347, -0.3500043527084442, 0.17946680620121874, 0.6205446133890183, 0.06612203208830397, 0.34722891381450255, 0.06862155947913298, 0.4714817770150146, -0.06860349410303405, 0.28855555857294196, -0.058866003369010225, 0.013103981005747278, 0.3017225091670094, 0.5661473916240751, 0.971250168176026, -0.03315122557082868, 0.2227211611081285, -0.18662795823416203, 0.1778015069390762, -0.2771157374800002, -0.34920117991752603, 1.2883340381486978, -0.5589549671392271, 0.23413668590810569, 0.42101641554906294, -0.3919183586814714, -0.4453482889332911, 0.7277723355437105, 0.405897139957098, -0.09112018769031442, -0.2149967758728226, -0.22732085160348825, -0.010075653237582353, 0.24728351259351666, -0.18071599397998098, -0.49962142608198545, -0.23412316324851382, -0.3778403596789693, 0.6510667770324992, -0.26125669991609635, 0.017074341251593114, -0.10502672542911548, 0.39840758688202516, 0.3853358359245819, 0.32919840711599213, -0.752482093671296, 0.47227447854739996, 0.5460756252766096, 0.4495987414073271, 0.5504997247390467, -0.4008923025411589, 0.743359399557531, 0.34815792171828386, -0.29009465636821635, 0.42846914361363464, 0.32447730725739016, 0.03248270199317781, 0.053384430453763794, 0.23633373381228434, 0.29418227176333894, 0.022332170643740115, -0.13515475931306117, 0.39060124620014125, -0.41734058642295163, 0.2634021386551785, 0.05642249311880544, -0.09597897407774009, 0.1864914918623391, 0.3575109637637447, -0.21966736856358854, 0.3137181699323733, 0.4878537522822034, 0.5821657747555128, 0.42759625236637155, 0.15688026334354352, -0.29734981797657006, -0.31879074703899535, -0.41543959525939245, 0.3800100227798916, 0.19423635743172074, 0.7020821497651132, 0.06038917635503274, 0.2306537673907967, -0.2806962152024414, 0.23606576384071082, -0.3182150689897213, -1.3487369759640775, 0.900400345560286, 0.5804478026392951, 0.10340069856713094, 0.1266620839798869, -0.7511580040479141, 0.1257374116886691, -0.014377835725944942, 0.019079525856485924, -0.20464332410457078, -0.3833175897746871, -0.2185150801041643, -0.5605586869611164, 0.9181924714046261, 0.4855512743204308, 0.5467199209858671, -0.08034856626038542, 0.4730716754958709, -0.18949934092274523, 0.15571788274432724, -0.32977191358720076, 0.053817983070232334, 0.48828217618973396, 0.2923656317357509, -0.265695540224943, 0.16688843413385235, -0.30614167535153963, 0.08372046229002303, 0.1803512906866715, 0.45524645748733356, -0.17364071342568596, 0.06529843069248976, -0.0609955454035288, 0.2657747753499093, 0.5917522268540193, -0.24992431755898148, -0.4397062364488387, -0.2711014246840179, 0.19659238283199598, 0.32895900490142393, 0.45319646247769585, 0.1281701823978394, 0.5682416197271358, -0.6225386652533894, 0.14435022754605947, 0.3619699850448316, -0.7184806488159092, 0.23439429762814595, 0.020774057463161386, 0.5438357218251211, 0.11991838645094077, 0.6633833445957893, 0.40460733484571654, 1.2520687000384452, 0.7971365156992385, 0.4019496227183662, -0.18062201666679042, 0.8961185328049853, -0.27515265996386656, 0.3041731735575386, -0.10513431644393748, 0.08964055003563509, 0.4324918858119131, 0.31105096743471716, -0.029863675322389968, 0.15561996527035937, -0.4910863685161142, 0.5208461333802736, -0.5975128656880305, 0.7794426904366508, 0.14357060205427127, -0.8053438457485352, -0.10996390327246279, -0.728204448244479, 0.9718999661151208, -0.0018398542000944863, 0.060581876235234824, 0.5512584754830105, -0.07498304711384213, 0.11080487497932397, 0.38407288165316533, -0.06752570701372784, -0.598198300016144, 0.5424254152270181, -0.3076620835704942, -0.006479009568724735, -0.7114344055639109, 0.37764417704586156, 0.5147306530813627, 0.2537747119336819, -0.28839423346289056, 0.3526671531862541, 0.05817711734466203, -0.14602007174614284, 0.661479049176519, -0.05003608991450367, 0.6386258372490001, -0.8013277893866556, -0.3571838289204835, -0.3984904829090062, 0.5542635104919743, 0.8522436819402777, 0.14390164099430638, -0.3419605025370511, 0.12762578845177436, 0.25905261400481316, 0.8834853699373425, -0.129391267276371, 0.5315186811426741, 0.008983164715724204, 0.5563484912207166, 0.2868202302585297, 0.2759084602527572, 0.7504268377594584, 0.13019190340234674, 0.08511135279548741, 0.9852173070807136, 0.30556809029370235, -0.03982018128556095, 0.19239979957842415, 0.4974545933939192, 0.2273309981554277, 0.2635796004800604, 0.03720851190125454, 0.3724420796165291, 0.23761648523056678, 0.33271679058432163, -0.21730184951426335, 0.3126968013801983, -0.7114658036667834, -0.2183611404952512, 0.16994424448048942, 0.3902084669174225, -0.03162312877407584, -0.004054027392502345, 0.11536950235820476, 0.13331695500329965, -0.17689657564287112, -0.8310053109457991, 1.078595480163847, 0.2425852047977426, -0.08185432837791873, -0.4567268300600187, 0.5375753006480295, 0.2158237295978756, 0.40761459532704863, 0.4819283886083379, 0.009328253476125786, -0.08985124501636284, -0.5091601315437548, 0.7559518564069669, -0.40629616874398944, 0.5224768494881454, -0.47063240280958674, -0.1932026381534524, 0.23806940502050478, -0.3149199244706247, -0.21606597649534517, -0.434410858168746, 0.09921094608611786, 0.43737732225675363, 0.16378418523163546, -0.06393088621493281, 0.07094636001636237, -0.108212274302105, 0.2737434530479728, -0.02372307315913097, -0.14212670775756509, -0.095102895178636, -0.15557280429284367, -0.36186592571899523, -0.3535021280063595, -0.23443880890191807, -0.028027397888649, 0.0031378453858501715, -0.4140715681337578, 0.26151530775530196, -0.3007189331190798, -0.13009252675751778, -0.2162356705736697, 0.00859263664832239, -0.2182452089287694, 0.34094691135975813, 0.444308100197634, 0.42313065886771184, 0.7236886720593714, -0.0335572851438802, -0.06041408027252886, -0.21589616046031074, 0.011306731474535786, 0.9277140017560467, -0.03673408869279365, 0.7142351161039199, 0.18292155414707664, -0.26055518390026133, 0.2807130179557319, 0.6875512738768945, -0.6353524073606898, -0.031064471781384585, 0.8381776864416407, 0.1213313965372548, -0.10783889123828769, 0.3096606239378459, -0.02474185005377314, -0.024248634289236744, 0.5661234163793525, -0.4256795533324133, -0.3652014590852366, 0.12424427428940281]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2c85ad8867fc4e84b02c5b13102772d3","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [-0.6931277130124512, -0.22042474939465037, -0.36769735872709514, -0.14217417776005403, -0.2055071518949749, -0.3041562119186879, -0.6286689144643227, 0.5747301581913495, 0.6209521480788217, 0.17804386728541152, 0.26269520177978806, 0.8286738062031053, -0.08449822991166522, -0.292053403740556, 0.3108890356537163, -0.09710363136836908, 0.2616668905375874, -0.17833887160665665, 0.21997635858752385, 0.2700200492282382, 0.7121703922026973, 0.735739124836917, 0.4982746718436273, 0.01929781727047043, 0.39666169135514534, 0.3422095792488765, -0.0537453025546593, 0.011124822063363848, 0.7173006448709301, 0.13556674772966829, 0.07176550025602758, -0.7143384827327194, 1.2691607367611544, -0.24929969009125508, 0.22151353821654182, -0.1504658768123311, 0.24684089291225098, -0.06134980570749253, -0.08032646030092867, 0.7395464645324733, 0.24263069960109485, 0.03506709794943853, 0.7552797954816157, -0.6353339149861914, 0.40184218711209174, 0.5884465876998164, 0.6425664082962016, 0.4345192408730802, 0.12665441095567348, 0.06376941171259587, 0.22395583682119283, 0.11194788477880063, 0.5458489867212846, -0.12465413236858294, 0.26087938136808914, -0.38502079436301795, -0.3369589291607844, -0.4316910472232854, 0.37596606918803205, 0.12070166531505398, -0.208512305823125, 0.7158811359799455, 0.6571340269103468, 0.07943691500362186, 0.8257066326933762, 0.4111826147064661, -0.23020916459110816, -0.0447238913438967, -0.17597079146545544, -0.1151453535270191, 0.14385033102290679, 0.6842482256069722, -0.2891714138871141, 0.04426302594004889, 0.29491456855593173, 0.3154678411229474, -0.6395888503953501, 0.20388338555072558, 0.05173413794063561, -0.21115275088228755, 0.5476473065071841, 0.1762740824915128, -0.16831441491017848, 0.19070290034232645, 0.09562144021525754, -0.13929413217078074, 0.4069706810206763, 0.02235065625599606, 0.0782033183599251, -0.09535132302615965, 1.08094335086796, 0.36580910839925795, 0.09458149099881932, -0.5189519889462476, 0.030121215330612915, -0.17501252668124828, 0.39188116350463137, 0.6122068392744617, 0.5239785222764958, 0.5728490665055169, 0.3458416153312119, -0.3865562518749697, 0.20955336329800126, -0.19924776845454198, 0.28614995993858805, -0.6474719999701706, 0.200297769257233, 0.038322965464215084, 0.2432299599068388, 0.42964363237096204, 0.5080750539724894, 0.623401508292089, 0.1603316291462934, 0.15248852135858718, -0.14639210071215186, -0.1226655272413647, 0.23015443269334843, 0.15436217133603558, -0.33950682756166434, 0.8719574158510237, -0.20109968494616812, -0.4770770759728989, -0.18068085610051143, 0.037926297684177546, -0.3790066158264136, 0.38619247314771493, 0.3930987880347485, 0.1979860488974659, 0.41749378783708235, 0.4093562453183641, 0.13017661078001969, -0.03805649642812177, -0.19260522108361677, -0.7408860890267683, 0.4193945728750986, -0.8609415249895648, -0.5905293172444839, 1.1599558907134326, 0.47504451460737346, 0.2757206230952281, 0.3087261563147237, -0.3341934690561062, 0.6265656889802946, 0.233244438135132, 1.099372124276497, -0.47812308192992553, 0.32887691994620544, 0.4729102203989745, -0.5039499858801773, 0.5186844990895821, 0.4611504832072644, 0.4601302113588143, 0.5370840171421654, 0.07487048708472452, 0.1865022471774001, -0.4108399199160677, 0.25189227884121385, 0.7540435910618647, 0.2755536682445044, -0.19486099705303112, 0.4771363594377326, 0.8080120014970296, 0.6643696625927804, 0.12015265339398426, -0.29517505914435627, 0.27998734121347935, -0.001344344309319817, 0.29683087597559454, 0.10664323706918186, -0.05948489554514002, 0.04039771828734385, 0.29722168836263413, -0.5688887612769786, 0.5456189640242741, -0.2529532347833452, 0.04294565577475809, -0.793470394378135, 0.3581028807877784, 0.37769180046975154, -0.30128427016967774, 0.5530398742990661, 0.03668491921159734, -0.07480481796060487, 0.9816709421202221, 0.3680039962388077, 0.44033095017033863, 0.18113247834134102, 0.6273034169425861, 0.33232069944956744, -0.8237927631173572, 0.21916360519057793, -0.32384469583344144, 0.019570970161142724, 0.3194274876342762, 0.05786298679108885, -0.1921876058952447, -0.061367757414382995, 0.059860485204762656, -0.12783288760078043, 0.20569041329123797, 0.008634988976016625, -0.13891429320689797, 0.14054454474107905, 0.44323812320380107, -0.3880953423543862, 1.570116374111057, 0.5721529590800168, -0.04579673532282891, -0.0033823721018892625, -0.07916496916996657, -0.41034630109751385, 0.9692816066708431, 0.18968545166677978, -0.008061710627344426, 0.5252136460917902, 0.5819594766238613, 0.0922976484908199, 0.3893186451982353, 0.09442212710835621, 0.4564579193037777, 0.2888190061523475, 0.7588267205373717, -0.617344170028649, 0.13883290751937896, -0.3264387722350716, 0.5388156615065075, 0.8713370392668249, -0.129209985127814, 0.8996178128898451, 0.205081813509162, 0.694404400495283, 0.2752149039831903, 0.047105628770679905, -0.29031391056707667, -0.48578836166961875, -0.1312827736180356, 0.39368027698042213, -0.28158188296286046, 0.011815133589990395, 0.1093986348320733, 0.003740614349961535, 0.868140566336751, 0.2479323180869087, -0.026146667168263707, 0.2761207000354935, -0.3483073911068034, 0.2667887368234918, -0.35173327376033126, 0.7368083890241444, -0.5637893378530152, -0.15102240027401265, 1.0133258795121811, 0.5829385021791452, 0.2739908764697905, -0.35979375806551916, -0.7387698265163511, 0.2133564901299813, 0.2910237351869025, -0.22136394132020118, -0.03991207542590919, 0.46214176562477227, 0.16746728399522484, 0.8033972551958184, -0.22501976679575714, 0.7126770426349325, -0.6471747468815484, 0.1778848195659287, -0.4795847854554435, 0.23351181121121856, -0.36974238254510966, -0.28959097368458425, -0.18556838148057386, 0.07162853406027439, -0.07491674416152339, 0.6222866718319999, -0.5928423201511097, 0.7472720338148701, -0.2925334998375547, -0.49068429780778317, -0.10633283518701468, 0.1736292470620416, -0.5403203376912855, 0.40090248403121737, 0.005865611418690242, -0.14574837247721018, 0.1487413904217172, 0.25212732638774316, 0.37010158606795196, -0.5182385970314107, 0.8205646782009153, 0.28174969498053526, 0.12206054457570706, 0.4089259190366842, -0.000407043013133406, 0.2588486351466596, 0.348914284533682, 0.8749951839122798, 0.302067469621838, 0.2730722580544508, -0.01649827916230598]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t97886735b12849988bcf18e061d1df1e","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [-0.2823106515599436, 0.16712118789960528, 0.6149506352570026, 0.2526623331212459, 0.6006326257373474, 0.5594136124536309, 0.18138551168222639, 0.6604499234556408, 0.626883882948779, 1.3494397260419977, 0.011249545625481583, 0.5523220730558275, 0.4504750834741737, 0.05170688582110305, 0.4529301494045793, -0.1271196098081035, 1.1435358347534779, 0.5681813867106036, 0.5440865896995262, 0.1410378919884525, 0.22187110061142612, 0.10901552850754401, 0.4018106424132985, 0.14912636492562623, 0.024105768079362384, -0.21719520553083604, -0.11103743149169275, 0.28675726186672307, 0.03173943672133263, 0.9266686763582013, 0.2484552037173062, -0.23162035019062296, 0.12079093951032653, 0.3037214213279711, 0.03627876347014887, -0.3963665952648666, 0.20765512343681422, 0.23373601773496228, -0.18696653075169042, 0.46632536345884606, -0.45167776847476293, 0.6396733581430997, 0.12450705891803623, 0.4095037332098687, 0.1947838455324916, -0.4163858334781026, 0.5282620819070057, 0.8912231485761719, -0.6408785974051185, -0.6320727741815596, 0.6632447835570149, -0.7291513313859693, 0.014659171272182477, -0.25529624288049013, 0.38323975027830565, 0.7879970801681742, -0.5671366041087708, 0.4097826170152612, 0.4925160621475692, 0.13869448228718073, 0.15556107351922577, -0.14687057409494167, 0.5623569253059559, -0.3112427862543662, 0.4371421878773502, -0.021813078486644318, 0.4668118576688105, 0.9883228126717534, 0.7399122169950626, -0.13352311334520395, -0.1598148523789829, 0.07745694453911521, 0.12106758818183538, 0.8134355636458566, -0.03800634800196454, -0.023702436239942486, 0.24822583212526655, -0.8325665244859232, -0.1606945313224058, 0.21757033917777924, 0.16879446378435292, 0.06866960547223265, 0.00043240397492759486, -0.4687979821727478, -0.1428945839899381, -0.43146608796305186, 0.05488863317581672, 0.22519209500116072, 0.30629117125712524, 0.472939836801585, 0.07620928480068374, -0.3676280597145688, -0.08872219899570574, -0.23061239606342937, 0.08261290468105337, -0.46914929302920994, -0.5619994287601298, -0.17348581458624207, 0.6226967550668243, -0.11466247122538034, 0.2570698491515167, -0.6321000430985677, -0.8723158356682902, -0.5460670715285033, 0.44328444213233226, 0.20102992472470912, -0.0963662204832629, -0.22214839750078164, -0.6702756474703917, 0.4600981293530195, 0.5293932602971465, 0.040076277383068785, -0.6423732885664409, 0.3551405704491418, -0.06918727930525057, 0.7802241157029749, -0.05910086176890561, 0.47749490748684353, -0.5111584477825039, -0.044165824654632466, -0.06184406777469695, 0.6413397914701785, 0.21556699936077522, -0.32087764893553916, -0.14817296656683665, -0.698170234522826, -0.11178887057346487, 0.831839480752425, 0.14479262985610009, 0.26993987345461323, -0.2583236906147235, 0.3719945909594295, -0.059528141334595566, 0.29597408681054843, -0.37706803579958986, 0.4912324035329676, -0.3537824199885916, -0.2724528432068069, -0.11454808205018029, -0.07064244966484416, 0.16574674736607964, 0.24829020617791997, 0.1459313758443812, 0.23998544098463634, -0.4158826882927835, -0.12872043707981543, 0.7559133134773157, -0.06351757234493571, -0.16054028698535755, 0.24181050393353176, -0.23942085600458163, -0.41805587369262404, -0.03566841439106343, -0.10666024354607845, 1.2203003472854947, -0.7220064765554932, -0.5913658355274541, -0.020076490910010514, 0.3914717752267347, 0.3621825787419922, -0.10538218155919343, 0.19951849809929373, 0.5937297394972058, -0.023217947252465607, -0.2831042826419871, 0.23624633495276443, 0.1669988171012561, 0.3098442553053669, 0.5186052390235469, -0.1498969217607654, 0.3082678648823236, -0.5905144865933611, 0.4743756109974123, 0.3082996294249512, -0.3773769085296739, -0.5153322647660493, 0.3562762214346198, -0.051364104631543644, 0.36726963623249215, -0.21225201508085156, 1.0516435805643947, -0.2526379849947013, 0.16407242099378855, 0.1731523669956126, -0.16855759275928361, -0.39687780341451906, 0.026398142909472705, 0.7952053265388104, 0.331291328163199, -0.1970667737055739, 0.20158690514477032, -0.3262171203260693, 0.44993856738301014, 0.04076682464087981, -0.006383308419370497, -0.14284891556349877, 1.0626272472219391, -0.22041968870979164, 0.4840410074491737, 0.29673274180517106, 0.15144264416801628, -0.3191629507679853, -0.24380335184133384, 0.5290628401067872, -0.7418143972775615, 0.9778125795707349, 0.8733352501022182, -0.2710121064514522, 0.2832710047605498, -0.5489495650688502, 0.4686340740397552, -0.15355203119879793, 0.4644034475484602, 0.6441802094888418, -0.010219196297713286, 0.848022777993101, 0.23627726655557782, 0.30946104774915795, -0.08043104773998189, -0.14184578986605215, -0.5908628346568515, 0.18642211686900184, 0.29942682544856175, -0.08247717134307475, 0.5111303153114873, 0.22747495690387148, 0.08346009240135799, -0.29351772816158017, -0.040885149155214025, 0.9638680850431923, 0.6020819618793909, 0.4446958129869592, 0.05046562088524394, 0.00945227482812419, -0.15060914822278287, -0.2674211963533749, 0.26175190261479103, 0.8398094906578102, -0.28214270974774797, 0.5443827945882286, 0.24079310977497265, 0.1425498911130903, -0.2825324433218903, -0.28521517367815263, 0.5054109235315112, -0.023900076214829844, -0.1327586093862885, -0.11201403012788957, -0.3806479339990284, -0.2758691048765862, 0.6720763533505826, -0.37724034421071134, 0.7386271766678195, -0.09063582906259511, -0.4832973988542213, 0.09069859276583839, 0.2195130000805849, 0.7165841114548153, 0.5006485757025047, 0.8961397537081843, 0.552328618899151, 0.3385724756382916, -0.5899676331461609, 0.27858899626146216, 0.19971844906615246, -0.5078043337216345, 0.6427119505339737, 0.7187741704482882, 0.4380987794770688, -0.25602757970045714, 0.14371574613662533, -0.0028032977475179396, -0.14064572545447046, -0.27896800727748416, 0.10099914308321133, 0.010599072505900052, -0.03324565408777633, 0.1229372092091925, -0.449576576117246, -0.1455037210349181, -0.43625595288873537, 0.3792462645964343, -0.15911926143920424, -0.5693685395473347, 0.10953681406524876, -0.20778421210977327, 0.19731603883365056, -0.6909417571861561, -0.18545638144154278, -0.09186304120947086, -0.01781885662872988, -0.7600117516521623, -0.6924751621706569, 0.17819485782227715, 0.237488168783056, -0.008849797512189422, 0.9546863072540944, 0.7030764868407521, -0.16630042069383866, 0.22883425158194137]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t02a97dbf8fee4b9785e3e6481b423301","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [-0.4208732578494964, 1.2982248231405005, 0.2619377020687677, 0.46202997123058587, -0.4264669358651187, 0.13106496893227843, 0.62745333216296, 0.5545422249662378, 1.185850437766031, 0.6818338481833686, 0.4462661477790121, 0.3540179177870118, -0.5059652933872624, -0.3452432468918232, 0.5970310130506661, 0.0872853931185125, 0.01223893864245014, 0.5159246654178186, 0.02885069931528833, 0.05447874416164959, 0.11118825237285601, 0.2776923748779348, -0.13165155008408996, -0.4134230644565853, 0.4951368207482237, 0.9658732467241793, 0.05744944348571014, -0.12540576276453236, 0.5220493648796929, -0.105838144930678, -0.532266493299084, -0.12118808033618785, 0.06469919642325112, 0.030867168009031942, 0.5901168468517272, 0.2722194202936349, 0.5949315998079374, 0.08934223403115352, 0.779125842052877, -0.23194495278672222, -0.20169199863503842, 0.47367019196959814, 0.07938175385925815, 0.08361761241460376, 0.6754448768734168, -0.8002875548013314, 0.7310675659599172, 1.1809902943667028, 0.1829962838915708, 0.6710476974782256, -0.11463401455154962, 0.7246301060007905, -0.09929320596364358, 0.3636708340353294, 0.12096495998612483, -0.2247433560908132, -0.28239616542372337, 0.1961294619794837, 0.6462734044762014, -0.2588919729697028, 0.840953425519259, 1.5313898848170517, 0.5765842544409996, 0.22158988430223522, 0.7022235772483995, -0.4004465062609955, -0.07775065089149308, -0.3062434300561837, -0.3726346139526892, -1.4912901025363017, 0.09643845052149541, 0.007035830674951296, -0.20910352836480095, 0.7693858576495621, 0.6233338790380384, 0.662955321172273, 0.04202679851108507, 0.27844632241171574, 0.13060036536591418, -0.21811153466172614, 0.5275168509401286, 0.24444480513058917, 0.4354496158303428, 0.4604576049634618, 0.48408683030004296, 0.6124280642710883, 0.2542818864053125, -0.6537151060302022, 0.47422857613891695, -0.5470790706810638, 0.9632906780243241, -0.40786921733399606, -0.19784708135915982, 0.16892474976527605, -0.2209231676341561, 0.11873629470603432, -0.03379001840184771, -0.08864034068854895, 0.11458445077098317, 0.31148979591461956, 0.2641674299590772, 0.4996202878129698, 0.4851320162363134, 0.18358537639343206, 0.31054124170449243, 0.3931927976927643, -0.31137936713914643, 0.3480281163780579, 0.4083027944840505, 0.34918802235344404, 0.6587518458507801, -0.02225594577192616, -0.19449887328181575, -0.4971192128511088, -0.445988386933437, 0.45388317224213526, 0.4027144990631719, 0.7130110572852656, 0.44281343923622507, -0.3468469247292674, 0.4030879016261376, 0.07216530845439104, -0.07450047514826742, 0.33901442538837123, -0.47097047235347245, 0.29414867020249025, 0.44046517541956987, 0.166202002747441, -0.3306290725463504, 0.7563762688228601, 0.7760872996436491, 0.1977985189307953, 0.10076644257098287, 0.36885459424601086, 0.5391831291325505, 0.6517742426461656, 0.17846385817360677, 0.061155243302994905, -0.005870024092650986, -0.7796978324686501, -0.1222793594890607, -0.3465208670125073, 0.4559913206289559, -0.6032518779427278, -0.151119903069318, -0.7038717490660544, 0.706431391902057, 0.33469001680603083, 0.49544141635992467, 1.078715442984263, 0.3521614894329884, 0.11647613953240572, -0.30230848123272125, -0.12859530277010264, -0.410354130869291, -0.64139906103824, -0.6932764399385549, 0.292078427679467, 0.9914440611236834, -0.22923626255113522, -0.13464519756161747, 0.36646643218712255, 0.985538812442522, -0.890338647871362, -0.10504162031037126, 0.5950816615754495, 0.36298792499530147, -0.22827673106624716, -0.19152652369971573, 0.5145751803698958, 0.8764078590504609, 0.4845641702086128, 0.5073962818661328, -0.13070226460840526, 0.2573070759215445, 0.027224482215722934, -0.5203685365654429, -0.4132612438624697, 0.7894016545520038, 0.5888710064038585, 0.13858784355458795, -0.7425570356137138, 0.6082279660293082, 0.5190276902884157, 1.0915093238362277, -0.6249038916464232, 0.5182459741793266, 0.7258406543887667, 0.0902789324077754, 0.0018134663231754652, 0.2485385254887059, 0.3569625130770514, -0.0777466543834302, 0.26057278209520846, 0.29819008623524323, -0.319665674855953, 0.11557502276855208, 0.769842432312067, -0.6046041774975474, 0.8782373407232423, 0.2218318932661506, 0.2930468982735657, -0.029608268618432382, 0.5319673033580069, 0.09009382450880148, 0.28829276246414237, 0.2775393443714376, 1.0022476012555324, 0.1845793429505762, -0.9109883039534639, -0.3450702346004792, 0.9854415899260065, 0.6707816639875916, 0.3461982931963693, 0.2896692826003402, 0.5874532019937172, -0.3555973918322068, -0.4264615162178625, -0.23568372054513115, 0.20644043127154582, -0.5667571750299849, 0.41421790420222987, 0.02003524235538673, 0.8226383980875986, -0.6079546993785686, 0.2530724827003539, -0.21759176969067623, 0.4004123196307974, 0.1203799550935421, 0.6199418039008875, 0.29444106396068004, 1.240602455045001, -0.16058320740170584, 0.7203279308910712, 0.08441531306866265, 0.9812444323439418, -0.4714708245671944, -0.3785086068986562, -0.08946235965446458, 0.704591311812937, 0.15946113588076602, -0.5991862529537022, -0.016061806979394806, 0.08547877451481938, 0.057726123043528324, 0.07166519961890276, 0.40844617785775517, 0.26206521869682187, 0.06023878290945322, 0.7552794624857035, 0.41855414034356253, 0.2330156565988141, 0.47327272929788194, -0.019747702247668003, 0.196252087357602, -0.029017846839246186, 0.28821468082454066, -0.06745533679643152, -0.010765038541988653, 0.3999708791384864, 0.6831002148392558, 0.4099363535131768, 0.43262626375735647, 0.013737606392609555, 0.88139579555895, 0.5129134550107849, 0.017530519608314934, -0.15600134519289985, 0.15749503273004525, 0.00878943958547359, 0.7370202576030698, -0.0832915853940199, 0.2953398074877408, 0.34274640405812873, 0.32798409362428627, -0.37862199768738886, 0.3199415828891408, 0.9030726651750747, -0.029389319065683928, 0.47073870116708116, 0.37976049637457343, -0.2454059988787143, -0.19607389197860448, 0.3512690079676387, 0.209157459016101, -0.14118286375447253, 0.4646110222999204, 0.24177174999855897, 0.012737353055412494, -0.07643154481230784, 0.35144454246151463, -0.42648726620795635, -0.1676607517274411, -0.18841069907931907, -0.4683747992866271, 0.28816562343964114, 0.6130519525742247, 0.4328734246254595, 0.2894427913924112, 0.39102947647442016]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb07f05e4f1f54b978d40a2e279572b14",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12000.0, "min": 3000.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t75b7036f2807414e8770dd25b1734516",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.4912901025363017}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te937773b545f464b991d1a6725753621","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [0.9840050179588425, 0.8073405450077583, 1.199239342639804, 0.6522779602722742, 1.1569772664941729, 1.3078467097730246, 0.8771701161464938, 0.8178076730244174, 1.449472292612588, 0.8731561166363024, 1.2743834733275532, 0.866057938593016, 1.0409324199010468, 0.7881840241670833, 1.218555264919554, 0.8310526252265105, 0.9613936685109267, 1.1558270488047546, 0.7878087191065721, 1.2135925115123904, 1.5656921588308528, 0.6914224666310929, 0.960714223158191, 0.9359088855328995, 0.8192991724223339, 0.606506362441241, 1.1508327341991222, 0.8679279219957232, 1.219011175677365, 1.372295247679077, 0.7017466788314428, 0.9176793962520278, 0.8958817628770965, 1.5033757480072452, 1.1390463989611779, 1.0992335612093103, 0.5372322659710904, 1.303580145490057, 0.9629441427313831, 0.8221908472015268, 0.620444114340839, 0.7239533900826367, 1.0180616742476531, 1.2933230450411888, 0.8949671748900444, 0.9916587343969483, 0.9113087759130538, 0.8155795608984828, 1.3411734146710388, 1.868387269914382, 0.6788762184044024, 1.1081213078882046, 1.2279000520644283, 0.8607670672146196, 1.113441574719263, 1.108306993121352, 2.039001656839903, 0.8654011590362006, 1.7768221264109862, 1.188672169136462, 0.9253410692175928, 1.1851173955272243, 1.171976428514703, 1.1542653060178316, 1.4011397511146433, 0.7353764162517498, 0.8357537580664619, 1.3944329318647597, 0.5231778793503319, 0.8727954844202978, 0.9618373436758549, 0.7357335914463908, 1.684859167183711, 1.7374349003028873, 1.0641978500785338, 0.9884666094404303, 0.9666392598274385, 1.037798952204936, 0.7640778166726863, 1.0058697788647921, 0.7374584131604736, 1.105151842497791, 0.8543096338891383, 1.1734870793842378, 1.610318655807637, 1.4187396982522358, 0.8817951803901906, 1.0193539046577735, 1.2333178244189067, 1.0863617968422679, 1.2030516274200898, 1.418115204442717, 0.8298459833003471, 1.5050255650544702, 1.6072230253937054, 1.1622905836898678, 1.2273777471217706, 0.7976861103894322, 1.4507623773781433, 1.1079266116853208, 1.4402322453896506, 1.1978283418369056, 1.297213037727247, 1.066470503715282, 1.0456124869218906, 1.5781895109103476, 1.0559953848472978, 1.0954291637376945, 0.909949965601488, 0.9883481799846942, 1.5715541445749908, 1.0998950440587902, 1.240004074417721, 1.3605215017211811, 0.9669787710227962, 0.9840127261788657, 1.1909889460395267, 0.6079044810068174, 0.8461761366369431, 1.369654236580167, 0.9336780703106236, 0.7391715574442056, 0.8623468146197676, 0.6953913102169361, 0.9775028749637552, 1.1729280078572926, 1.3927091321875298, 1.05860540272138, 1.121287174971017, 1.1712210817102422, 1.0071570231256008, 1.3394792930030348, 0.783933295487896, 0.8625690131240514, 0.8349252688078816, 0.7853316886022165, 1.2716378825014316, 1.1806200921950984, 0.9059412940219346, 1.4237952534119753, 1.6942944298813374, 0.7220490123300269, 1.0179572852333179, 0.9714485663336265, 1.1530789635074081, 1.4300241775063556, 1.1650175268428884, 0.8703659552973657, 1.112273064905064, 1.1910215379221936, 0.8882630030674206, 1.8238028330144709, 1.2227607600703156, 0.8943510388536532, 1.0685629832681336, 1.0283882755149514, 0.8153604212087457, 0.9291916614740204, 0.9351359532103969, 1.0030953285228348, 0.9907266797899063, 1.1416877154277858, 1.1438434785670404, 0.9980912799552543, 0.9832332451946091, 1.1460451046558136, 0.7016567216193836, 0.9654735116549108, 0.9861265264015019, 0.9810061339215024, 1.2483725447270348, 1.0158077216927655, 1.4674465792299134, 1.4591253228607313, 1.251500138002896, 0.8680705350035548, 1.230977520662376, 0.7735196278899021, 0.7387640430004262, 1.2715551901082995, 0.9101819315734391, 1.202859524936827, 1.289568520278448, 1.098587100610642, 1.259468256136578, 1.776876504706415, 1.1633175203607855, 1.0697069871724283, 1.0360537686336262, 1.2813643166944202, 1.08944503387037, 1.0031091438932218, 0.9437873888164069, 1.1551830960590475, 1.1162814393339484, 1.1668727103316492, 0.984407706247772, 1.107477326750459, 1.0657323238952399, 1.1925919221359615, 0.8223534992785962, 1.2799190665029665, 1.119714531170866, 1.1528980369913004, 1.2923732509495736, 0.9328549554739455, 1.102407133172196, 0.8105603949698736, 1.0466657869732923, 1.0596594283541547, 1.1539297710683833, 0.9234780432069059, 1.2209023363561458, 1.2479496154492864, 0.7527201266206816, 1.1490672905415542, 1.3956347949101184, 1.4078440990344365, 0.9454398885650463, 1.0067462620866587, 1.1163711115303854, 1.0575553643980593, 1.07701167730458, 1.0444500089747566, 1.036527801126022, 0.9309656085362618, 1.1278235480185692, 1.328339234385184, 0.9937356208791611, 1.3801707675469432, 1.1889033994251843, 1.0973883018446147, 0.7593026885911766, 1.0633358836605453, 1.2058554073385743, 0.5997243737293996, 0.9724561353291514, 1.0585111926700888, 0.7924213356987995, 1.3239706230808395, 0.9179012311118064, 0.9971328544549835, 1.888925334736153, 1.9778767505381072, 0.751620651029348, 0.6921448977884739, 1.0400010740380763, 0.8420694582280341, 0.9895302866502519, 0.5982449207900041, 1.4022387589254341, 0.82228568490936, 1.757571460825658, 0.7585433451067974, 1.0984678788456532, 1.510478932947302, 0.8422484169252379, 1.1076542004266163, 1.171956659245905, 1.3302252810976252, 0.6574159951049298, 0.9914484777571555, 0.9014699235663476, 0.9018002093730157, 0.8717703036616269, 1.1663011009351623, 0.8006944496120696, 1.0997306634785318, 1.4318030723091553, 0.9558844722978392, 1.4805788149225525, 0.611442281479278, 0.9303927879493714, 1.0869450397384615, 1.2226043169872554, 0.9308598302943406, 1.523957934013874, 0.7168087978752942, 0.9196280227602678, 0.9810215099116161, 1.3394866605423945, 1.2238214767444577, 0.7007758731661072, 0.880644781434303, 1.265464913083723, 1.1642199369046407, 1.1708492370089607, 1.2874109835120788, 1.288959631001224, 1.075869515114498, 1.021214410457452, 1.3777671244413954, 0.925552606453439, 0.9230628058988913, 0.7056611850166518, 1.4353733743117656, 0.9608044655009808, 0.7216262176318672, 1.445526062126594, 0.9661748875174453]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9d5d087a7eb347b3995b39dae6b81d62","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [0.7682459620121029, 0.8469659523176982, 1.3040327925582023, 0.8452067526075845, 1.281321403877269, 1.074035724486996, 1.0960789473059325, 1.0410511113664844, 1.580406881760585, 0.9043068676420025, 1.475604680465522, 0.9189626609389593, 1.177161042262397, 0.9796525496979401, 1.2407751060020877, 0.7449647643112287, 0.9014861579931278, 0.6889242527717697, 1.199748051938208, 1.4417647345679203, 1.2386214902638146, 1.1332753034743577, 1.0375599323108604, 1.0245157766057216, 1.5605265028936843, 0.8247718230610176, 1.0645610613692977, 0.7747422633357451, 1.0881165671518553, 0.9900201402657843, 0.5409418007761463, 1.364489094809407, 1.273135781990067, 0.7133434339066417, 1.6322798709530875, 0.9719115912022748, 0.9409541712132973, 1.1684074112746237, 1.065798076997023, 1.1596618774908978, 0.7530240431051733, 1.218504838586114, 1.0784324380064294, 1.4827297840652174, 2.0234825652390867, 1.0970555313548982, 1.0136648295343789, 1.2493931971415133, 0.839189227306295, 1.010409424401489, 0.9264800780184285, 0.7391603216979615, 1.8576789994940608, 1.178662673428111, 1.187558905929756, 1.5034962424101688, 1.679999714941165, 0.8806488326808201, 0.7751411843538542, 0.8187631506874481, 0.8400830083361945, 1.1084778515022244, 0.8554676772204534, 0.7127375124012624, 1.114794969387503, 1.5176263944188297, 1.2051138444835543, 1.336454608790102, 0.8778303800387797, 1.5346871277607952, 1.0231222269899343, 1.2693654821309572, 1.7300018995417101, 1.7369569734323713, 0.9885135394501008, 1.1820341795261924, 1.0480817181886457, 0.7470117079512879, 0.6569970671449737, 1.0317518876774578, 0.6856091364246399, 0.9915855270371287, 1.091685009698966, 1.3469653702675852, 1.6158955788016838, 1.0625064456918771, 1.1971814123719926, 0.5798320744170541, 1.0308026799818002, 1.3239242782129774, 1.1971500063032736, 0.9467226204956547, 1.2905032384542987, 0.9157473415745113, 1.0462189646729687, 0.7473593931995667, 0.7493399568339364, 1.2468290055383902, 1.2617453551921773, 0.7080117789059155, 1.2371764076897407, 0.7702993197857951, 1.1942299304894928, 0.929901215409785, 1.2896287047540083, 0.8376459209798968, 0.9159277217423627, 0.794512820277134, 1.0056184733711222, 1.1322110281203908, 1.2662441775510047, 1.0999092962665815, 0.9438680153763924, 1.4652009081120994, 0.9340508411949667, 1.2973351227359682, 1.2362103235639175, 1.1590059886897626, 0.7545951530047221, 1.2818647474796214, 0.9788156727030728, 1.0152144633430262, 0.7372976842958703, 1.296606665957507, 0.9599258181430882, 0.9916449362467157, 1.076302115017814, 1.3489842244503047, 0.9545002385941277, 0.8186423061838557, 1.0678419876260277, 1.0174848625245005, 0.6741083319628846, 1.0026560134618683, 1.3492722870135128, 0.7061764065100568, 1.0783245082220172, 1.911362970828811, 0.38902563602350454, 1.3482454100422274, 1.193235639831275, 0.7459457607109555, 1.0322335606971424, 1.3512472716587047, 1.3619836649172605, 0.8499069981808887, 0.8363861548785217, 1.4055445535260218, 1.127469603973317, 0.6005340859498977, 1.224195066677013, 0.972479705931042, 1.450411153565093, 1.3566308434483856, 1.3772738308260204, 1.3145164196332668, 0.7846408217881592, 1.3214352286569933, 1.408512958636347, 1.3923954996557508, 1.2810265566581607, 1.3534063707027746, 1.3988542249589944, 0.8265969317300438, 1.005059814298481, 1.0577712018117562, 1.0899847649610366, 0.7678802529511075, 0.9048430355022801, 1.2781458669934562, 1.8465144752720635, 1.1049259421980995, 1.1344321703970253, 1.2113605687421314, 1.285909713998309, 0.8771878355600027, 0.8237101804073024, 1.1042865309765244, 1.6385375347950806, 0.8037585684612806, 0.8038480766426155, 0.5518175578092928, 0.697083788292779, 0.8563112958241048, 0.9190650691552092, 1.3118410135799101, 1.0266318894112594, 1.0344326942928115, 1.2755706752176745, 0.6978108032948594, 1.3305119466881776, 0.7660562213355959, 0.7965748177152475, 1.0859304503220115, 1.2610352607100803, 1.19434286364731, 0.9025985080788743, 1.1297875609245307, 1.166483257359334, 0.9015288389487063, 0.9422763017066923, 1.03530369380557, 0.7932152497448248, 1.2289965783197565, 0.7758192127155628, 1.7286199105993374, 1.0491676122033695, 1.3774631019294588, 1.2405182703954811, 1.168088607029922, 0.5625192474464484, 1.1299669722651877, 0.9829863237573069, 0.9695482059710906, 1.0075336810916031, 0.7733828796316757, 0.7964714154821066, 0.8609633436723941, 1.6932043530102083, 1.5174039528818002, 0.9551329772761802, 1.151853702683168, 0.9379867557750311, 1.0265642648832987, 1.0001053898715968, 1.0518362911346288, 1.461336191362711, 1.4292161894293223, 0.9721339936499858, 1.2604767783852375, 1.4781970639277677, 1.3102400763937372, 1.2681758537910657, 0.9479492629752778, 0.9108325861236117, 0.9106757228154493, 1.5479729458095446, 1.1242727850518917, 1.3249697731447594, 1.2516310286809806, 1.1734083811599203, 1.1211204861496915, 0.9889956055637216, 1.0446200429114152, 1.1496264235924558, 1.071878661884811, 0.8565795585040953, 0.6380148252228579, 1.104500108227406, 0.6457253083815527, 0.9341427417510175, 1.5223963949717099, 1.346485665055772, 0.9375090499201396, 1.2624517064297844, 0.7602192468646314, 0.7293911906360437, 1.0546732303510058, 1.091465738266065, 1.4106904245047547, 1.1099224191716082, 1.1990520093263033, 0.9494481773959117, 1.1763274290011, 0.7316594224315248, 0.4335038389155462, 1.3393756576660145, 1.1075637740545727, 0.9631536027694337, 0.8521773206571291, 0.4987418899547311, 1.0868921308375539, 1.172445003396096, 0.8573846341637956, 1.3374814207146921, 0.8639244071781571, 0.8049283524737096, 1.1913759906581176, 0.6166475493140957, 1.1986259654119649, 1.4759123597551655, 0.8536567627606434, 0.8887198594262931, 0.7174380617714393, 0.7391351695698368, 1.343370997943774, 1.278214356163494, 1.0838451602432548, 0.9496369026842203, 0.7430597877110088, 0.9060599710746261, 1.0587202719873972, 1.232286554180963, 0.9793912685556598, 1.160652091016177, 0.9851486735238383, 0.9526523284667205, 1.147459685657031, 1.2894014341673683, 1.4229201764366757]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7ce22e8ef87343219a80e1f671dddb96","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [1.115949793343614, 0.9050163008905543, 0.8937496080667392, 1.1533052204603726, 1.175263298176516, 1.1804500751901335, 0.9123480492187408, 1.1281345405861596, 1.0337213934034821, 1.2505869805458012, 0.9449556299890708, 1.3728673039374932, 1.0526937657539244, 1.500126343208876, 0.9305649002435163, 1.1892451662770698, 1.4978852533869347, 1.1345180715907204, 1.6158063807162204, 1.164549998288812, 1.3386577813849156, 1.3793801069430998, 1.1088311517472533, 1.5787393682655628, 1.069106000861227, 0.9238708955813543, 0.681686425344634, 0.9850918755685778, 1.0526664483086092, 1.0088816841286672, 1.3858745533754246, 1.0151914341016932, 1.0645638810733118, 1.9861236624316374, 1.1059859095560742, 0.8136934666524782, 0.7713389100101519, 0.9909226063228531, 1.2724513605473242, 0.9074865542332464, 1.1754816575859455, 0.8368443857855026, 0.8525534448276075, 1.2661445625116536, 0.9052906893596717, 1.2082838516043524, 0.5483066641906787, 1.1224597946167463, 0.8797436931295534, 1.2650621702383615, 1.1112069117687757, 1.080424425672461, 0.7900527457389375, 0.866350226451292, 1.0374399018643514, 1.443714873593098, 1.115037580089039, 1.2519047543314648, 1.0101970937978315, 1.062889474237652, 1.0722634176208135, 1.4423567153207861, 0.7538102763582848, 1.2832495071102965, 0.7498504957126367, 0.9984861486385804, 1.0651960013736745, 1.3108185527680418, 1.133392561061824, 0.9644157117854201, 1.1549360846302208, 1.429211828727182, 1.2166984174048379, 0.9887784872811071, 1.6320604529400178, 0.7789046852907094, 1.7066231821944988, 0.9660371436582348, 1.8078745974221815, 1.5028496152931103, 0.9622559882346793, 0.9713906764075146, 1.1607164821924358, 0.9511227641579967, 1.183364536451342, 1.0048574959135435, 1.5471361450423198, 1.0507959285677728, 1.1408409021390873, 0.9435691966516664, 1.3661888758445973, 1.1657457517444838, 0.8352800450062727, 1.0405101757610524, 1.0639694897428795, 1.053583087711589, 1.1535952195831494, 0.7867154438036335, 1.386661234001816, 0.7945478622596264, 1.7926069520414483, 0.9774450422186234, 1.1882603694723586, 1.1030289220803433, 1.2933717164932261, 1.122025762976852, 1.4759519072247744, 0.8542790901523858, 0.8022273160331487, 0.9907050413898201, 1.0976709050064135, 0.8224251992761267, 0.7713760910626002, 1.6402389279610272, 0.8896938743733951, 1.2115956831556065, 1.231054573503761, 1.024955571668808, 0.7137454484825642, 1.4450762594757558, 1.299508359694826, 1.2778328875643263, 0.9982912405112415, 1.1648772464838677, 1.0379948754452515, 1.1189610828707532, 1.1829173032127611, 1.0370585243178376, 1.0203652619870647, 0.9850671586016323, 0.9654023072813882, 0.9174723041525801, 0.7456533824256428, 1.0658145908301964, 0.9974811983847108, 0.9928659703887007, 0.8797627765946413, 0.9899707464890697, 1.0142537461424888, 0.7165596428782689, 0.9826140762701804, 0.9568527869454841, 1.0817637758800303, 1.5191350121811857, 0.7931941724000855, 0.6644745443568576, 0.9528530395718723, 1.08047118281223, 0.9710149192093392, 0.9351537782905142, 0.7672720047317121, 0.8314715732990623, 1.222808060101099, 1.0836296766881452, 0.9250192341702459, 1.3880843756435, 0.9007937040210637, 1.1625547645660272, 0.9370623244295091, 1.2362210218995375, 0.952677805620187, 0.9740496831188055, 0.8327217722784461, 1.3283108242819532, 1.0293732205749297, 1.1508769783301802, 0.9506624891199693, 1.5443152953706762, 0.9815694865077583, 0.900185241705823, 1.2832000695094001, 1.7376625400705583, 1.3361809870088754, 1.1837012170240055, 0.9656251734962418, 1.0247128984633178, 1.2606405099074003, 1.0130362322476993, 1.0860807673181048, 1.3648519288949572, 1.344660674864454, 0.8279176910657535, 1.3326874379232478, 1.7103410895538111, 1.1782809258124032, 0.8362735627149364, 1.106697949393417, 1.119196411248955, 1.2587727318410742, 1.2985840446540298, 0.949062112799322, 1.0621037525642008, 1.2478567632357216, 0.7608443947985638, 1.2442173332270345, 1.1334122540392937, 1.3717128824758213, 0.8076542287284254, 1.1425209701364039, 0.9044862291327679, 1.35343882447808, 1.3281923994535532, 0.8755728366536576, 1.3172152563202388, 0.8060837898987468, 0.9478044161305345, 0.717434769587878, 0.970244371088899, 1.5150593155514864, 1.522364183740398, 1.0387143191507706, 0.83915695819141, 1.0681997056160337, 1.3039934054714948, 1.0525697025322518, 1.0684644143061668, 1.420869759151893, 1.205917007521373, 1.2348377249210833, 0.8012214042441703, 1.2221029083961095, 0.9834889907213447, 1.074882857153337, 0.8461550597822072, 1.1517483056884534, 0.8434910913052635, 0.707008056223471, 1.1052938150603542, 0.8394533339826982, 1.1401013247367027, 0.8543239086250334, 0.9701254161347121, 1.007428975506556, 1.0409798764231932, 1.1073879038474996, 0.7880366896892798, 0.8174617844290295, 0.9242698338451059, 1.302302929414337, 1.2547482051691259, 0.9631036259287971, 0.7653983378008955, 1.4210225621654433, 1.124618599506707, 1.4344271739724732, 1.1724426902796543, 0.7092091326842205, 1.2077755357194633, 1.0193914819808392, 1.1536567532917312, 1.2565021073164413, 0.7925775193151691, 0.9596814833791651, 1.373293800685361, 1.0829478678424, 1.1530063117982168, 1.2932551082987869, 1.1264408894197053, 1.1028068722452016, 0.9810322636396165, 1.481823496861992, 1.4912096308831386, 1.2985023298417917, 0.897462793947343, 0.8837557475784079, 1.4139267349618467, 1.1342598149486651, 0.8828482007714934, 1.03072201222849, 0.9668429164268282, 1.090639347850789, 0.8333167868890891, 1.5710536874662124, 1.220515819957357, 0.7585349406336184, 1.0894723801311958, 1.0939630994778895, 0.8355324039493469, 0.9915592818124713, 0.8143731972262619, 1.0584628886175158, 0.96169149047164, 1.4392043226668565, 1.2081901410328852, 1.1314380718118517, 0.9855857154162548, 1.286507481190218, 1.351994165643757, 1.3232067267112007, 0.7828866164757003, 1.4584880232210577, 1.0436109988206836, 0.9553556257260057, 0.8864253959601274, 0.8638806227025423, 1.208069417606677, 1.3654739430440324, 1.1808779879256597, 1.3913175330692478, 1.5503879774596545]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tfcfcc99697064c19b6c41f4aea79c2c0","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [1.1777169991816865, 1.1459564988844049, 1.0580855747265103, 0.98205889713859, 0.9997944614660444, 1.1263178817285513, 0.9972497443903654, 0.6406938494892013, 1.2196210313984597, 1.0235861775498982, 1.4497550821636365, 0.5115700061275893, 1.2496796097708318, 1.0280276508390622, 0.8255662375471599, 1.1026667101615146, 0.9584812650863128, 0.9649711086191325, 1.2115295454010058, 1.078188228743864, 1.0458912996290153, 1.0974903845948523, 1.307763918359398, 0.6854852528122414, 1.695623457725163, 0.8693495009455808, 0.8878554543467718, 0.9845514094699002, 1.148845615321108, 0.8160749568856195, 0.9619440967135178, 0.6633347136703657, 0.9628507244557124, 1.083614725070997, 1.1990033624428063, 1.346719209521862, 1.336441424012483, 1.9294149458238983, 1.4205366975121534, 0.8936864851797768, 0.8561532840528591, 1.3492336134431007, 1.2521542264895646, 1.4692527660297878, 1.4361235792211013, 0.7532734189030134, 1.4694155247271619, 1.3270562235899006, 1.2617186541415517, 1.0450670574382, 0.8436625256083365, 0.8238049951781247, 1.0510247112999074, 1.2409795837340287, 1.1650356153763195, 1.464705884467906, 0.9471201174485478, 1.0786417979365868, 0.9084135681614148, 0.9091009835808302, 0.7685065579547792, 1.0251444205492024, 1.3184666017162476, 1.3413073353950151, 1.1249584549523843, 0.556046711793882, 0.9190288159068607, 0.9623824536423399, 0.8835932358357856, 0.8881570153250518, 0.6719537764448468, 0.9337684587119776, 0.9209943394957941, 0.9913551638763729, 1.1914092483896888, 1.2238233573734665, 0.953410997032845, 1.1940376267521544, 1.1147325486590987, 0.8231451636826895, 0.9761637198725918, 1.0667339996289484, 1.0621818377107148, 1.0955932219496933, 0.6148040694823259, 0.9163889012089989, 0.6757814883258425, 1.2209399108593644, 1.152302330209157, 1.2372342331157797, 1.4319618154178695, 1.4198038193197355, 1.0907967487595016, 0.7350987012645637, 0.9926315895920911, 0.9489444640496492, 0.9072979979862531, 0.7474017164565588, 0.9127626707802639, 1.3926800974905775, 0.6441230116118437, 1.2185435156590934, 1.3673871947048641, 0.9281401210972704, 0.9718679159338289, 0.8038049469006252, 0.9184914398039549, 1.173598546174116, 1.7697303470658174, 0.8309013838234324, 0.7213279896455944, 0.5550231169130572, 1.1635374017074105, 0.9420391389347103, 0.6180534902665478, 0.534972705020656, 0.9682693615327246, 1.1636500426682335, 1.2887581992961186, 1.3267292263902575, 1.4126152260846578, 1.0183347520360904, 0.9326638419969441, 0.9174148752818806, 1.560753268809203, 0.8071461949483296, 1.3080087478171791, 1.270471175979202, 1.0559977024688303, 1.618773706913418, 1.1861001129630064, 2.0778763776394795, 1.0762385741827463, 0.9019506564512861, 0.8207991215757385, 0.9389001839870283, 0.961966162585347, 0.4820842228752099, 1.0374617893283282, 1.1404531926661252, 0.7397164879313405, 1.1854591287548668, 0.6943190248451562, 1.058588708502701, 1.3102979072701018, 0.6929075100651606, 0.6102134070255452, 1.0802786708917023, 1.1712153525602964, 0.6642817350136797, 0.9674212783558173, 0.7216083666427004, 1.1942250746834024, 1.5510127598258043, 1.3443623604333426, 0.7537163414514734, 0.9694276483429783, 1.0168462437338888, 1.2783070603978175, 1.5129626002703842, 1.1520878248043875, 0.8984244543524498, 0.7216386060194457, 1.050723721751922, 0.9228087058342394, 1.0275755378563107, 0.6940028625764048, 0.8995111003152562, 0.914772169433868, 0.8621588527944984, 1.247867579151623, 0.5687737556428248, 0.9924807111438795, 0.8777270342974836, 1.019555264026204, 1.0853420286873912, 1.0412144923834181, 1.3502445068814994, 1.4526112269684726, 1.419029072022298, 1.0443175129998195, 1.1199557663966968, 0.7870006067071427, 1.360120796057734, 0.9259611121152537, 1.1409014598845966, 1.1520046485549669, 1.4919537439290216, 0.9096439848186715, 0.861407206736969, 0.7653603372025164, 1.051154313095187, 0.8697580578667575, 1.0586967046443336, 0.8400681316262388, 0.7448376477641867, 1.331758828026843, 1.0139611926987564, 0.9811382600045181, 1.3029814174285204, 0.9360252508312434, 0.8492451408587492, 0.9851389083022168, 0.7729755530907643, 1.74986015242175, 1.1100440117308354, 0.8510239607680916, 1.0896121274467925, 1.4985091777945247, 0.7079829252314036, 1.2062392712812755, 1.5705984701341458, 0.9239352233838168, 0.9324194794625464, 0.9718000597082844, 1.2039081523060224, 0.9470540700134739, 1.1477710086108672, 1.0126046733272265, 1.5121904170972995, 0.7301096848172309, 1.03603827515437, 0.8585606713247484, 1.0441367713292442, 1.0922421539024973, 1.4074565925382663, 0.8294070972254165, 0.6758600358099004, 1.397613493785778, 0.8772611017392004, 1.2779641325046145, 1.2426318801783451, 1.2621536183918827, 0.910514200346683, 1.268239796151012, 0.8188043742216777, 1.3399665697966594, 0.9601205505093819, 1.0048848902352039, 1.0539657340705457, 0.9340164526963611, 1.2449082783398009, 1.2744021890667527, 0.9290884933200911, 1.058381700494973, 1.2616634522180008, 1.2315200188351936, 1.0098198839854322, 0.8496444744538836, 1.3779896940561063, 0.9763822039140018, 0.7451882319601794, 1.0993147643415642, 1.3488020311456645, 1.0155440185914872, 0.8064799616152742, 1.3673400782368572, 1.0691895954608381, 1.2465192804380114, 1.2197587091995772, 1.1350722381630785, 0.771238915410201, 1.0530986050486257, 0.7916703441538095, 1.2092542352669464, 0.8262823340511766, 1.2737642946898624, 1.3279756473067084, 0.8723049634702595, 0.9987012107759746, 1.4173937594276431, 1.0018940784503922, 0.7712161587174972, 1.0697619332582415, 1.0259866913895712, 0.6169770481211153, 1.1083172910377763, 1.145468157446873, 1.4490453508657566, 1.0579321843438712, 1.4291612499056754, 0.7062528449575047, 1.0808449493005254, 0.9586829919047041, 1.0992255621080933, 0.9375704569750596, 0.5345730249423054, 1.1205823983405971, 0.759087575217565, 1.016729499652328, 0.8380470374153312, 1.0184265716020062, 1.071498701059489, 1.4136465081832255, 0.8715734916779283, 1.0304476645910845, 1.3742724035054945, 0.8883086095112016, 1.1154368976981295, 0.8502298423968411]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf14b511b86f242febddb8da79b9509bd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12000.0, "min": 3000.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te8b7e8151758446c8e0c1f91e6227ca5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0778763776394795, "min": 0.38902563602350454}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Check fit diagnostics

Inspect which quantities have the largest R-hat or smallest effective sample sizes. Rare categories, short branches and uncertain cuts can couple liabilities strongly. The [threshold sampling guide](pcm-fit-discrete-threshold-optimization.md) explains how to respond to sampling warnings. Weakly informed gaps can remain scientifically uncertain even when their posterior is sampled accurately.


```python
# Inspect all latent quantities, not only the root and cut shown above.
fit.diagnostics.sort_values("rhat", ascending=False).head(8)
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
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>ess_tail</th>
      <th>ess_mean</th>
      <th>mcse_mean</th>
      <th>fixed</th>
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
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>log_gap[0]</th>
      <td>1.002965</td>
      <td>1579.333263</td>
      <td>3965.708200</td>
      <td>1582.550465</td>
      <td>0.006183</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.002965</td>
      <td>1579.333263</td>
      <td>3965.708200</td>
      <td>1599.378334</td>
      <td>0.006497</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[8]</th>
      <td>1.002188</td>
      <td>2090.220091</td>
      <td>4856.976824</td>
      <td>2169.406064</td>
      <td>0.008855</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[9]</th>
      <td>1.002051</td>
      <td>2150.576081</td>
      <td>5077.953377</td>
      <td>2212.481660</td>
      <td>0.008770</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[36]</th>
      <td>1.001853</td>
      <td>2042.929807</td>
      <td>4488.878786</td>
      <td>2056.623060</td>
      <td>0.008913</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[41]</th>
      <td>1.001507</td>
      <td>3309.571796</td>
      <td>7694.683533</td>
      <td>3310.787388</td>
      <td>0.006229</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[1]</th>
      <td>1.001291</td>
      <td>3699.702913</td>
      <td>7179.647680</td>
      <td>4187.421377</td>
      <td>0.006453</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[37]</th>
      <td>1.001177</td>
      <td>4011.993316</td>
      <td>10084.346964</td>
      <td>4002.275771</td>
      <td>0.006307</td>
      <td>False</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



The fit passes the reported sampling checks, with the largest displayed R-hat about 1.003. The second cut nevertheless remains uncertain: its 95% credible interval of 0.62–1.64 contains the generating value 0.9. The width of this interval reflects posterior uncertainty about the boundary.

## Ancestral state reconstruction

We can now use the fitted posterior to ask whether a particular ancestor was likely to be low, middle, or high. To estimate ancestral category probabilities, we average over uncertainty in both liabilities and estimated cutpoints. Thresholding the posterior mean liability would discard that uncertainty.

Continue with the [threshold reconstruction tutorial](pcm-asr-discrete-threshold.md) for posterior probability drawings, questions about particular ancestors, and interpretation of liability credible intervals. It reuses this fit without running new chains.

## Examine prior sensitivity

A positive gap and an uncertain root can explain similar patterns in a small categorical sample. The prior therefore deserves the same attention as the likelihood assumptions. Here we refit the **same observations**, changing only the gap prior. The root prior and evolutionary assumptions are unchanged.

`log_gap_mean` and `log_gap_sd` describe a Normal distribution for the **natural logarithm** of each positive gap. Setting `log_gap_mean=np.log(2)` gives a prior median gap of two. Setting `log_gap_sd=0.4` concentrates that prior more closely around its median than the default log SD of one. For several gaps these arguments may be vectors of length `nstates-2`.

We compare the posterior gap estimates to see whether this assumption matters for the observed trait. The comparison shows how prior assumptions affect inference. The fit does not report an observed-category log likelihood or AIC for ranking these choices.


```python
# change only the prior for the positive gap
alternative_priors = {
    "log_gap_mean": np.log(2.0),
    "log_gap_sd": 0.4,
}

alternative_fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    priors=alternative_priors,
    nchains=4,
    nsteps=12000,
    burnin=3000,
    seed=926,
)

# the second cut equals the positive gap in this three-category model
table = pd.DataFrame({
    "default gap prior": fit.parameter_summary.loc["threshold[1]"],
    "alternative gap prior": alternative_fit.parameter_summary.loc["threshold[1]"],
})

table.loc[["mean", "lower", "upper", "rhat", "ess_bulk", "status"]]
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
      <th>default gap prior</th>
      <th>alternative gap prior</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>mean</th>
      <td>1.073556</td>
      <td>1.265071</td>
    </tr>
    <tr>
      <th>lower</th>
      <td>0.622003</td>
      <td>0.814635</td>
    </tr>
    <tr>
      <th>upper</th>
      <td>1.640771</td>
      <td>1.790288</td>
    </tr>
    <tr>
      <th>rhat</th>
      <td>1.002965</td>
      <td>1.00496</td>
    </tr>
    <tr>
      <th>ess_bulk</th>
      <td>1579.333263</td>
      <td>1968.82977</td>
    </tr>
    <tr>
      <th>status</th>
      <td>passed</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>




```python
# compare the posterior gap distributions using the same histogram bins
default_gaps = fit.threshold_draws[:, :, 1].ravel()
alternative_gaps = alternative_fit.threshold_draws[:, :, 1].ravel()
bins = np.histogram_bin_edges(
    np.concatenate([default_gaps, alternative_gaps]), bins=40,
)

canvas = toyplot.Canvas(width=600, height=350)
axes = canvas.cartesian(
    xlabel="Positive gap in liability units",
    ylabel="Posterior density",
    label="Same observations, different gap priors",
)

# teal: default prior; salmon: alternative prior
for gaps, color in [(default_gaps, "darkcyan"), (alternative_gaps, "salmon")]:
    density, edges = np.histogram(gaps, bins=bins, density=True)
    centers = (edges[:-1] + edges[1:]) / 2
    axes.plot(centers, density, color=color, style={"stroke-width": 2});

```


<div class="toyplot" id="t20dfe4097f0745a39ae6413cd388ad2e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="350.0px" viewBox="0 0 600.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tdf510dd04d7b4016a9df3841fdaa8919"><g class="toyplot-coordinates-Cartesian" id="t8469415b9a0d478a8c44e4a9be587373"><clipPath id="t7eeb4e69402b4bf89f789377329e4ece"><rect x="40.0" y="40.0" width="520.0" height="270.0"></rect></clipPath><g clip-path="url(#t7eeb4e69402b4bf89f789377329e4ece)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="tf239db0fa631459797c01b5c3b102b8a"><g class="toyplot-Series"><path d="M 105.64694412528516 299.778891509434 L 115.4622621806308 299.0418632075472 L 125.27758023597644 294.98820754716985 L 135.0928982913221 285.5542452830189 L 144.90821634666776 271.77181603773585 L 154.72353440201337 249.36615566037736 L 164.538852457359 216.4209905660379 L 174.35417051270466 179.79068396226432 L 184.16948856805033 127.16686320754715 L 193.9848066233959 98.12794811320754 L 203.80012467874158 71.00530660377441 L 213.61544273408725 50.0 L 223.4307607894329 52.57959905660376 L 233.2460788447785 64.44575471698111 L 243.06139690012418 100.26533018868 L 252.87671495546985 122.15507075471697 L 262.69203301081546 147.43514150943395 L 272.5073510661611 176.76886792452828 L 282.32266912150675 197.47936320754755 L 292.1379871768524 224.0123820754717 L 301.95330523219803 246.5654481132075 L 311.76862328754373 260.9375000000001 L 321.5839413428893 270.0029481132076 L 331.399259398235 278.11025943396226 L 341.2145774535806 286.73349056603774 L 351.0298955089263 291.966391509434 L 360.8452135642719 294.47228773584914 L 370.6605316196176 295.4304245283019 L 380.4758496749632 297.64150943396226 L 390.29116773030887 298.5996462264151 L 400.10648578565446 298.8944575471698 L 409.9218038410001 299.5577830188679 L 419.73712189634574 299.778891509434 L 429.5524399516914 299.92629716981133 L 439.367758007037 300.0 L 449.18307606238267 300.0 L 458.99839411772837 300.0 L 468.81371217307395 300.0 L 478.62903022841965 299.92629716981133 L 488.4443482837653 300.0" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="ta4802d493f5b49e5811535ddf4edce02"><g class="toyplot-Series"><path d="M 105.64694412528516 300.0 L 115.4622621806308 300.0 L 125.27758023597644 300.0 L 135.0928982913221 299.6314858490566 L 144.90821634666776 298.67334905660374 L 154.72353440201337 295.872641509434 L 164.538852457359 288.87087264150944 L 174.35417051270466 276.4150943396227 L 184.16948856805033 254.89386792452828 L 193.9848066233959 228.80306603773582 L 203.80012467874158 193.13089622641553 L 213.61544273408725 154.87912735849054 L 223.4307607894329 109.62558962264151 L 233.2460788447785 73.06898584905656 L 243.06139690012418 60.09728773584992 L 252.87671495546985 55.30660377358489 L 262.69203301081546 58.475825471698094 L 272.5073510661611 81.02889150943392 L 282.32266912150675 96.58018867924605 L 292.1379871768524 131.2205188679245 L 301.95330523219803 157.97464622641508 L 311.76862328754373 189.5931603773589 L 321.5839413428893 219.0005896226415 L 331.399259398235 238.67924528301884 L 341.2145774535806 258.43160377358487 L 351.0298955089263 273.6880896226415 L 360.8452135642719 281.2794811320755 L 370.6605316196176 289.2393867924528 L 380.4758496749632 292.9245283018868 L 390.29116773030887 295.7989386792453 L 400.10648578565446 297.64150943396226 L 409.9218038410001 298.0100235849057 L 419.73712189634574 299.1892688679245 L 429.5524399516914 299.41037735849056 L 439.367758007037 299.778891509434 L 449.18307606238267 300.0 L 458.99839411772837 299.92629716981133 L 468.81371217307395 299.85259433962267 L 478.62903022841965 299.85259433962267 L 488.4443482837653 299.85259433962267" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t4f603694a31240f5bc4b79f197980c0a" transform="translate(50.0,300.0)translate(0,10.0)"><line x1="55.64694412528517" y1="0" x2="438.4443482837653" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(166.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(333.3333333333333,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(500.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(250.0,22)"><text x="-80.694" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Positive gap in liability units</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t635665e57232414db2ad341e8e64c85f" transform="translate(50.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="250.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(78.1290057471498,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(156.2580114942996,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(234.38701724144943,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g><g transform="translate(125.0,-22)"><text x="-49.014" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Posterior density</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-132.258" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Same observations, different gap priors</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t20dfe4097f0745a39ae6413cd388ad2e";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tdf510dd04d7b4016a9df3841fdaa8919";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf239db0fa631459797c01b5c3b102b8a","data","plot data",["x", "y0"],[[0.333881664751711, 0.3927735730837848, 0.4516654814158587, 0.5105573897479325, 0.5694492980800064, 0.6283412064120802, 0.6872331147441542, 0.746125023076228, 0.8050169314083019, 0.8639088397403757, 0.9228007480724496, 0.9816926564045235, 1.0405845647365974, 1.099476473068671, 1.158368381400745, 1.217260289732819, 1.2761521980648927, 1.3350441063969667, 1.3939360147290405, 1.4528279230611143, 1.5117198313931883, 1.5706117397252621, 1.629503648057336, 1.68839555638941, 1.7472874647214836, 1.8061793730535576, 1.8650712813856314, 1.9239631897177052, 1.9828550980497792, 2.0417470063818532, 2.100638914713927, 2.1595308230460004, 2.2184227313780744, 2.2773146397101485, 2.336206548042222, 2.395098456374296, 2.45399036470637, 2.5128822730384437, 2.5717741813705177, 2.6306660897025917], [0.0014150217864131959, 0.006131761074457182, 0.03207382715869911, 0.09244809004566204, 0.18065111473208487, 0.32403998908862214, 0.5348782352641875, 0.7693001778799735, 1.1060753630463158, 1.2919148909952491, 1.4654908967952625, 1.5999179665045216, 1.5834093789963677, 1.5074698764588594, 1.2782363470599167, 1.138149190205015, 0.9763650326251061, 0.7886388089609552, 0.6560984349669167, 0.4862958205973355, 0.34196359838318935, 0.24998718226633057, 0.19197128902339042, 0.14008715685490652, 0.08490130718479184, 0.0514124582396795, 0.03537554466032979, 0.029243783585872745, 0.015093565721740773, 0.00896180464728355, 0.007075108932066013, 0.002830043572826384, 0.0014150217864132026, 0.00047167392880439736, 0.0, 0.0, 0.0, 0.0, 0.0004716739288044009, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta4802d493f5b49e5811535ddf4edce02","data","plot data",["x", "y0"],[[0.333881664751711, 0.3927735730837848, 0.4516654814158587, 0.5105573897479325, 0.5694492980800064, 0.6283412064120802, 0.6872331147441542, 0.746125023076228, 0.8050169314083019, 0.8639088397403757, 0.9228007480724496, 0.9816926564045235, 1.0405845647365974, 1.099476473068671, 1.158368381400745, 1.217260289732819, 1.2761521980648927, 1.3350441063969667, 1.3939360147290405, 1.4528279230611143, 1.5117198313931883, 1.5706117397252621, 1.629503648057336, 1.68839555638941, 1.7472874647214836, 1.8061793730535576, 1.8650712813856314, 1.9239631897177052, 1.9828550980497792, 2.0417470063818532, 2.100638914713927, 2.1595308230460004, 2.2184227313780744, 2.2773146397101485, 2.336206548042222, 2.395098456374296, 2.45399036470637, 2.5128822730384437, 2.5717741813705177, 2.6306660897025917], [0.0, 0.0, 0.0, 0.002358369644021991, 0.008490130718479184, 0.02641374001304635, 0.07122276324946412, 0.15093565721740743, 0.2886644444282922, 0.45563701522504957, 0.683927196766376, 0.9287259658158619, 1.2183337581017628, 1.452284026788745, 1.5352986382583134, 1.565957443630605, 1.5456754646920159, 1.4013432424778698, 1.3018200435001366, 1.080133296962074, 0.908915660806077, 0.7065675453489871, 0.5183696477560346, 0.39243270876526004, 0.2660240958456811, 0.16838759258317046, 0.11980517791631691, 0.06886439360544226, 0.04528069716522232, 0.02688541394185065, 0.015093565721740828, 0.012735196077718728, 0.005188413216848409, 0.003773391430435179, 0.001415021786413192, 0.0, 0.00047167392880439736, 0.0009433478576087947, 0.0009433478576088018, 0.0009433478576087947]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4f603694a31240f5bc4b79f197980c0a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t635665e57232414db2ad341e8e64c85f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5999179665045216, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The teal curve uses the default gap prior; the salmon curve uses the alternative. Changing the prior raises the posterior mean gap from about **1.07 to 1.27**, while the 95% intervals overlap substantially. The displayed gap diagnostics pass for both fits, supporting interpretation of this shift as prior sensitivity. Check the full diagnostics for both fits before comparing downstream results.

If the biological question concerns ancestors, also compare ancestral category probabilities under the two fits to see whether that sensitivity affects the conclusion.

## Simulate new data from posterior draws

**Can the fitted model reproduce the relative abundance of low, middle, and high states?** A posterior predictive check answers this by comparing the observed category counts with counts in new datasets simulated from the fitted model. It checks a biological pattern in the data, complementing the MCMC diagnostics that assess whether sampling worked.

1. **Choose a feature of the data to check.** Here it is the number of tips in each category: does the model tend to produce too many or too few of any state?
2. **Simulate replicate datasets.** For each replicate, select the root and cuts from the **same posterior draw**, then simulate a new trait on the same tree. This preserves their fitted dependence and includes both parameter uncertainty and new evolutionary variation.
3. **Compare observed and simulated counts.** We generate 1,000 replicates and summarize each category by its predictive median and the 2.5th and 97.5th percentiles. These endpoints give a **central 95% posterior predictive interval** for the count in a new dataset.

This follows the general approach of [posterior predictive checks](#references).


```python
# select paired root and cut draws from the fitted posterior
rng = np.random.default_rng(927)
state_labels = fit.state_labels
replicate_counts = []

for replicate in range(1000):
    chain = int(rng.integers(fit.root_draws.shape[0]))
    draw = int(rng.integers(fit.root_draws.shape[1]))

    # simulate one new trait with those parameters
    simulated = tree.pcm.simulate_discrete_threshold_trait(
        thresholds=fit.threshold_draws[chain, draw],
        root_state=fit.root_draws[chain, draw],
        sigma2=1.0,
        state_labels=state_labels,
        name="expression",
        tips_only=True,
        seed=rng,
    )

    # keep absent categories as zero counts
    counts = simulated.expression.value_counts()
    replicate_counts.append(counts.reindex(state_labels, fill_value=0))

```


```python
# Summarize the predicted count in each category across the 1,000 datasets.
replicate_counts = pd.DataFrame(replicate_counts)
predictive_summary = replicate_counts.quantile([0.5, 0.025, 0.975]).T
predictive_summary.columns = ["predictive_median", "predictive_2.5%", "predictive_97.5%"]

# Put the observed counts beside their predictive summaries.
observed_counts = tree.get_tip_data("trait_").value_counts()
predictive_summary.insert(
    0, "observed_count", observed_counts.reindex(state_labels, fill_value=0),
)
predictive_summary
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
      <th>observed_count</th>
      <th>predictive_median</th>
      <th>predictive_2.5%</th>
      <th>predictive_97.5%</th>
    </tr>
    <tr>
      <th>expression</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>low</th>
      <td>12</td>
      <td>13.0</td>
      <td>1.0</td>
      <td>27.0</td>
    </tr>
    <tr>
      <th>middle</th>
      <td>14</td>
      <td>10.0</td>
      <td>2.0</td>
      <td>20.0</td>
    </tr>
    <tr>
      <th>high</th>
      <td>4</td>
      <td>5.0</td>
      <td>0.0</td>
      <td>20.0</td>
    </tr>
  </tbody>
</table>
</div>



**This check reveals no obvious discrepancy in category abundance.** All three observed counts fall inside their 95% predictive intervals. The low and high counts (12 and 4) are each one tip from their predictive medians (13 and 5). The middle count is above its median—14 versus 10—but remains within its predictive interval of 2–20.

The broad intervals make this a limited assessment: for example, the high-state interval spans 0–20 tips. This comparison assesses category abundance. To examine how well the model captures phylogenetic clustering, we would need another statistic, such as category agreement among close relatives.

For your own data, a count **below** its predictive interval indicates that the model tends to produce too many tips in that category; a count **above** the interval indicates that it tends to produce too few. Either pattern suggests a mismatch to investigate in the evolutionary assumptions or priors.

We now have a fitted model with adequate sampling for the reported quantities and an estimate of how the gap prior affects the upper threshold. The next step is to use this posterior in ancestral reconstruction and examine whether the prior choice changes our conclusions about particular ancestors.

<a id="fixed-cut-thresholds"></a>

## Treating thresholds as known

**Optional example.** How does treating category boundaries as known affect inference? The main fit estimated the second cut and its uncertainty. Here we fix both cuts at their generating values, 0 and 0.9, and compare the resulting root estimate with the original fit.

Supply `thresholds` when the cut locations are externally justified in the identified scale. This conditions inference on those values and excludes uncertainty in them. Knowing the generating cuts makes this comparison possible in our simulation. In an empirical analysis, fixing a convenient cut merely to obtain narrower intervals would be an additional assumption.


```python
# fit with the externally specified cut locations
fixed_cut_fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    thresholds=[0.0, 0.9],
    nchains=4,
    nsteps=10000,
    burnin=2000,
    seed=924,
)

# compare the root estimate when cuts are estimated or fixed
table = pd.DataFrame({
    "estimated cuts": fit.parameter_summary.loc["root_liability"],
    "fixed cuts": fixed_cut_fit.parameter_summary.loc["root_liability"],
})

table.loc[["mean", "lower", "upper", "rhat", "ess_bulk", "status"]]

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
      <th>estimated cuts</th>
      <th>fixed cuts</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>mean</th>
      <td>0.142582</td>
      <td>0.06274</td>
    </tr>
    <tr>
      <th>lower</th>
      <td>-0.69221</td>
      <td>-0.75667</td>
    </tr>
    <tr>
      <th>upper</th>
      <td>0.975308</td>
      <td>0.882146</td>
    </tr>
    <tr>
      <th>rhat</th>
      <td>1.000545</td>
      <td>1.000738</td>
    </tr>
    <tr>
      <th>ess_bulk</th>
      <td>3825.874924</td>
      <td>4196.143853</td>
    </tr>
    <tr>
      <th>status</th>
      <td>passed</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



Fixing the cuts shifts the root posterior mean from about **0.14 to 0.06**. Its 95% interval remains broad and similar: approximately −0.69–0.98 with estimated cuts and −0.76–0.88 with fixed cuts. In this example, knowing the cuts has only a modest effect on the root summary. The fixed-cut result is conditional on those supplied boundaries.

The root can also be fixed with `root_state` when its liability is externally justified. A known **root category** instead belongs in the observed data, leaving the liability uncertain within that category's interval.

<a id="validation-and-current-limitations"></a>

## Validation and practical scope

The BM threshold implementation is tested against independent mathematical targets, stored R references, and complete simulation–fitting studies. These checks provide evidence that the implementation reproduces independent reference calculations and yields reliable summaries in tested cases involving binary and ordered traits, missing observations, exact zero branches, internal category observations, and several tree shapes. The [validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold.md) links the reproducible evidence.

**Independent targets.** Gaussian densities and conditional distributions test the liability updates. Small-tree numerical integrals test posterior locations, spreads and ancestral probabilities, including four- and five-category models with several estimated gaps. Stored R `posterior` fixtures check 13 diagnostic cases, and six R `mvtnorm` references check category probabilities under matched Gaussian assumptions. These establish agreement for the mathematical quantities being compared; they are not a speed or accuracy comparison with an entire R threshold fitter.

**Root probabilities.** A further 56-fit experiment checks conditional averaging when a root is tied to an estimated OU optimum or when its liability is fixed but the cuts are estimated. All 352 comparisons with independent posterior integrals passed. Across seven BM, OU and regime cases, root-probability RMSE was 35–75% lower than indicator counting. The [root-probability record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold-root.md#completed-root-calibration) gives the separate Monte Carlo error checks and complete outcomes. This improves numerical precision without changing the scientific model or its posterior uncertainty.

**Complete analyses and calibration.** The original confirmation study completed all 448 fits across 384 prespecified datasets at 10,000 sweeps per chain, including paired prior-sensitivity fits. Of the 384 primary fits, 300 passed the full mixing checks at that budget. Prior-generative studies also check whether known generating parameters agree with their fitted posterior distributions, following [Talts et al. (2018/2020)](#references). The reports retain every dataset, including rare-category cases and fits requiring more sampling. Comparisons of samplers and larger-tree execution are summarized in the [sampling guide](pcm-fit-discrete-threshold-optimization.md#validation-of-the-sampling-workflow).

In a prespecified cohort of 64 ordered-trait datasets, root 95% credible intervals covered the generating value in 58 datasets (90.6%; a binomial 95% interval for that coverage fraction is approximately 80.7–96.5%). These are finite-study results, not universal coverage guarantees. The reports also retain calibration ranks, bias, RMSE, other tree shapes, additional gaps and separate rare/absent-category stress cases.

Independent archive audits recomputed posterior summaries and checked hundreds of millions of observation-interval constraints. In the original confirmation audit, recomputed category probabilities and interval endpoints agreed exactly; mean differences were below $3\times10^{-15}$. This checks the integrity of the saved calculations separately from their mixing diagnostics.

These studies support the reliability of the implementation in the tested settings. For an individual analysis, sampling diagnostics assess whether posterior summaries are estimated precisely, while predictive checks assess selected aspects of the model's description of the data. Rare or absent categories can leave gaps sensitive to their priors even when their posterior is sampled accurately. Each of these checks matters when deciding how much confidence to place in a biological conclusion. The [detailed validation notes](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold.md) retain the evidence supporting these conclusions.

## References

- Felsenstein, J. (2005). [Using the quantitative genetic threshold model for inferences between and within species](https://doi.org/10.1098/rstb.2005.1669). *Philosophical Transactions of the Royal Society B*, 360, 1427–1434. Phylogenetic use of continuous liabilities for discrete traits.

- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Phylogenetic ancestral estimation with a latent liability.
- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P.-C. (2021). [Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC](https://doi.org/10.1214/20-BA1221). *Bayesian Analysis*, 16, 667–718. Sampling diagnostics; the [R posterior documentation](https://mc-stan.org/posterior/reference/index.html) describes the reference implementation.
- Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A. (2018; revised 2020). [Validating Bayesian inference algorithms with simulation-based calibration](https://arxiv.org/abs/1804.06788). Motivation and interpretation of prior-generative calibration.
- Robert, C. P. and Roberts, G. O. (2021). [Rao–Blackwellization in the MCMC era](https://arxiv.org/abs/2101.01011). Conditional expectation estimators and their relationship to Monte Carlo variance reduction.
- Stan Development Team. [Posterior predictive checks](https://mc-stan.org/docs/stan-users-guide/posterior-predictive-checks.html). *Stan User’s Guide*. Model adequacy through comparisons with replicated data.
