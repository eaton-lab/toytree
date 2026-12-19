<div class="nb-md-page-hook" aria-hidden="true"></div>

<a id="ordered-traits-with-an-ou-liability"></a>

# Fitting an OU threshold model

An Ornstein–Uhlenbeck (OU) threshold model lets us ask whether an underlying **liability** tends to return toward a preferred level over the timespan represented by a phylogeny. The process combines attraction toward an **optimum** with random change along branches. Applying thresholds to the liability produces the observed categories.

Using a simulated low/middle/high trait, we estimate the timescale of attraction, examine its sensitivity to the prior, and compare predictions and ancestral reconstructions with a Brownian-motion (BM) baseline. A conditional example shows how estimates change when attraction and cutpoints are treated as known.

Begin with the [BM tutorial](pcm-fit-discrete-threshold.md#the-model) for the threshold interpretation, cutpoints, and liability units. This page develops the additional OU assumptions, following [Butler and King (2004)](#references) and [Revell (2014)](#references). Interpreting attraction as a particular adaptive mechanism requires biological evidence beyond the fitted model. For optima that differ among known environments, continue to [supplied-regime OU](pcm-fit-discrete-threshold-regime.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## Attraction acts on liability

Alpha describes how quickly the effect of an ancestral displacement decays, while the optimum describes the level toward which the expected liability moves. For a parent liability $L_p$ and a branch of duration $t$, the child liability has conditional mean and variance

$$
E[L_c\mid L_p] = \theta + e^{-\alpha t}(L_p-\theta),
$$

$$
\operatorname{Var}(L_c\mid L_p) = \frac{\sigma^2}{2\alpha}(1-e^{-2\alpha t}).
$$

The optimum $\theta$ is a location on the liability axis; it can lie inside a category or on a boundary. Attraction $\alpha$ controls how quickly the expected liability returns toward that optimum. **Larger alpha means a faster return** and, at the same diffusion rate, less accumulated variation along a branch. As alpha approaches zero with the optimum held fixed, the transition distribution approaches Brownian motion.

The **half-life**, $\log(2)/\alpha$, is the time needed to halve the displacement of the expected liability from the optimum. For example, alpha values 0.5 and 2 give half-lives of about 1.39 and 0.35 time units. On a height-one tree, the former is longer than the tree's history; the latter permits appreciable return within that history. Half-life is often easier to interpret than an alpha measured in inverse time units.

Random changes still occur under OU. A high optimum does not force every tip into a high category: categories arise by applying cutpoints to liabilities, rather than through a fixed category-to-category rate as in a [CTMC](pcm-fit-discrete.md). The long-time variance $\sigma^2/(2\alpha)$ describes the spread around a constant optimum. The root distribution is a separate assumption, specified below. Comparing half-life with tree height will help us interpret how much ancestral influence persists in our example.

## Simulate and visualize an ordered trait

We use the same tree style and three-category scale as the BM example, with **100 tips** and **alpha = 4**. We [normalize tree height to one](pcm-fit-discrete-threshold.md#recommended-normalize-the-tree-height) before simulating. The generating half-life is about **0.17 tree heights**: the expected displacement from the optimum is halved in roughly one-sixth of the tree's history. Simulation gives us known values against which to compare what the tip categories reveal.

The root starts at the optimum, 0.35. Cuts at zero and 0.9 define low, middle, and high expression. The fit will estimate the attraction, optimum, and second cut from the tip categories; it will not be given their generating values.


```python
# Generate one evolutionary realization, including its unobserved liabilities.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=100, crown_age=1.5, seed=921,
)

# Save the original time scale, then use a tree of height one for analysis.
original_height = tree.treenode.height
tree = tree.mod.edges_scale_to_root_height(1.0)

truth = tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9],
    model="OU",
    alpha=4.0,
    optimum=0.35,
    root_state=0.35,
    state_labels=["low", "middle", "high"],
    name="trait",
    seed=922,
    inplace=True,
)

# Only tip categories will be observations in the fit.
tree.set_node_data("trait_", tree.get_tip_data("trait"), inplace=True);
```


```python
# Draw the larger tree with compact markers and no crowded tip labels.
canvas, axes, mark = tree.draw(
    width=850, height=450, layout="d", scale_bar=True,
    tip_labels=False, edge_style={"stroke-width": 1},
    label="Tip categories and simulated liability before fitting",
)

# add discrete character states at tips
t0 = tree.annotate.add_tip_markers(
    axes,
    size=5,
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


<div class="toyplot" id="t3773d8b3aa994acbb7c1c220d71fc4cc" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="450.0px" viewBox="0 0 850.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t56dd99d5af424134a1dd1d58279e9d6b"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t124f5a1324e04d71a182c61dfeee611c-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="tb3b29e2a83b347f59730270c2bb81b5a"><clipPath id="t3103051929e644d48ffa9464c512d868"><rect x="54.845156369227965" y="50.0" width="750.0" height="350.0"></rect></clipPath><g clip-path="url(#t3103051929e644d48ffa9464c512d868)"></g><g class="toyplot-coordinates-Axis" id="t67ffeb613c4b484bb2d22171b16ccd0e" transform="translate(54.845156369227965,400.0)rotate(-90.0)"><line x1="125.28245452632765" y1="0" x2="349.501958042034" y2="0" style=""></line><g><line x1="125.28245452632765" y1="0" x2="125.28245452632765" y2="5.0" style=""></line><line x1="237.39220628418082" y1="0" x2="237.39220628418082" y2="5.0" style=""></line><line x1="349.501958042034" y1="0" x2="349.501958042034" y2="5.0" style=""></line></g><g><g transform="translate(125.28245452632765,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(237.39220628418082,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(349.501958042034,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8bd7f8a4756d4cc389e1d49622c1ce5f"><clipPath id="t809c01c9f5594f4ca7e7dcc181bb7519"><rect x="35.0" y="35.0" width="780.0" height="380.0"></rect></clipPath><g clip-path="url(#t809c01c9f5594f4ca7e7dcc181bb7519)"><g class="toytree-Annotation-TipTiles" id="td76607d3e2ea412d9de8a30e2542a224" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"><path id="TipTile-0" d="M 67.0827 319.71755 L 73.607612 319.71755 L 73.607612 339.71755 L 67.0827 339.71755 Z" style="fill:rgb(35.2%,63.3%,79.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-1" d="M 73.607612 319.71755 L 80.132525 319.71755 L 80.132525 339.71755 L 73.607612 339.71755 Z" style="fill:rgb(47.2%,2.2%,13.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-2" d="M 80.132525 319.71755 L 86.657437 319.71755 L 86.657437 339.71755 L 80.132525 339.71755 Z" style="fill:rgb(69.3%,83.4%,90.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-3" d="M 86.657437 319.71755 L 93.182349 319.71755 L 93.182349 339.71755 L 86.657437 339.71755 Z" style="fill:rgb(27.1%,58.2%,76.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-4" d="M 93.182349 319.71755 L 99.707262 319.71755 L 99.707262 339.71755 L 93.182349 339.71755 Z" style="fill:rgb(72.5%,85.0%,91.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-5" d="M 99.707262 319.71755 L 106.23217 319.71755 L 106.23217 339.71755 L 99.707262 339.71755 Z" style="fill:rgb(97.2%,95.3%,94.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-6" d="M 106.23217 319.71755 L 112.75709 319.71755 L 112.75709 339.71755 L 106.23217 339.71755 Z" style="fill:rgb(89.5%,93.4%,95.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-7" d="M 112.75709 319.71755 L 119.282 319.71755 L 119.282 339.71755 L 112.75709 339.71755 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-8" d="M 119.282 319.71755 L 125.80691 319.71755 L 125.80691 339.71755 L 119.282 339.71755 Z" style="fill:rgb(86.8%,92.1%,95.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-9" d="M 125.80691 319.71755 L 132.33182 319.71755 L 132.33182 339.71755 L 125.80691 339.71755 Z" style="fill:rgb(97.4%,94.4%,92.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-10" d="M 132.33182 319.71755 L 138.85674 319.71755 L 138.85674 339.71755 L 132.33182 339.71755 Z" style="fill:rgb(26.3%,57.7%,76.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-11" d="M 138.85674 319.71755 L 145.38165 319.71755 L 145.38165 339.71755 L 138.85674 339.71755 Z" style="fill:rgb(85.9%,91.7%,94.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-12" d="M 145.38165 319.71755 L 151.90656 319.71755 L 151.90656 339.71755 L 145.38165 339.71755 Z" style="fill:rgb(63.9%,80.6%,88.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-13" d="M 151.90656 319.71755 L 158.43147 319.71755 L 158.43147 339.71755 L 151.90656 339.71755 Z" style="fill:rgb(51.9%,73.9%,85.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-14" d="M 158.43147 319.71755 L 164.95638 319.71755 L 164.95638 339.71755 L 158.43147 339.71755 Z" style="fill:rgb(23.8%,54.3%,74.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-15" d="M 164.95638 319.71755 L 171.4813 319.71755 L 171.4813 339.71755 L 164.95638 339.71755 Z" style="fill:rgb(88.4%,92.9%,95.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-16" d="M 171.4813 319.71755 L 178.00621 319.71755 L 178.00621 339.71755 L 171.4813 339.71755 Z" style="fill:rgb(80.1%,88.9%,93.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-17" d="M 178.00621 319.71755 L 184.53112 319.71755 L 184.53112 339.71755 L 178.00621 339.71755 Z" style="fill:rgb(97.5%,93.8%,91.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-18" d="M 184.53112 319.71755 L 191.05603 319.71755 L 191.05603 339.71755 L 184.53112 339.71755 Z" style="fill:rgb(44.5%,69.2%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-19" d="M 191.05603 319.71755 L 197.58095 319.71755 L 197.58095 339.71755 L 191.05603 339.71755 Z" style="fill:rgb(39.6%,66.1%,81.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-20" d="M 197.58095 319.71755 L 204.10586 319.71755 L 204.10586 339.71755 L 197.58095 339.71755 Z" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-21" d="M 204.10586 319.71755 L 210.63077 319.71755 L 210.63077 339.71755 L 204.10586 339.71755 Z" style="fill:rgb(77.9%,87.7%,92.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-22" d="M 210.63077 319.71755 L 217.15568 319.71755 L 217.15568 339.71755 L 210.63077 339.71755 Z" style="fill:rgb(81.8%,33.5%,28.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-23" d="M 217.15568 319.71755 L 223.68059 319.71755 L 223.68059 339.71755 L 217.15568 339.71755 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-24" d="M 223.68059 319.71755 L 230.20551 319.71755 L 230.20551 339.71755 L 223.68059 339.71755 Z" style="fill:rgb(98.3%,90.0%,85.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-25" d="M 230.20551 319.71755 L 236.73042 319.71755 L 236.73042 339.71755 L 230.20551 339.71755 Z" style="fill:rgb(97.8%,92.4%,89.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-26" d="M 236.73042 319.71755 L 243.25533 319.71755 L 243.25533 339.71755 L 236.73042 339.71755 Z" style="fill:rgb(44.3%,69.1%,82.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-27" d="M 243.25533 319.71755 L 249.78024 319.71755 L 249.78024 339.71755 L 243.25533 339.71755 Z" style="fill:rgb(84.9%,91.2%,94.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-28" d="M 249.78024 319.71755 L 256.30516 319.71755 L 256.30516 339.71755 L 249.78024 339.71755 Z" style="fill:rgb(56.4%,76.7%,86.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-29" d="M 256.30516 319.71755 L 262.83007 319.71755 L 262.83007 339.71755 L 256.30516 339.71755 Z" style="fill:rgb(86.1%,91.8%,94.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-30" d="M 262.83007 319.71755 L 269.35498 319.71755 L 269.35498 339.71755 L 262.83007 339.71755 Z" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-31" d="M 269.35498 319.71755 L 275.87989 319.71755 L 275.87989 339.71755 L 269.35498 339.71755 Z" style="fill:rgb(73.9%,17.6%,20.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-32" d="M 275.87989 319.71755 L 282.4048 319.71755 L 282.4048 339.71755 L 275.87989 339.71755 Z" style="fill:rgb(87.7%,46.3%,36.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-33" d="M 282.4048 319.71755 L 288.92972 319.71755 L 288.92972 339.71755 L 282.4048 339.71755 Z" style="fill:rgb(99.2%,85.7%,77.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-34" d="M 288.92972 319.71755 L 295.45463 319.71755 L 295.45463 339.71755 L 288.92972 339.71755 Z" style="fill:rgb(97.7%,93.2%,90.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-35" d="M 295.45463 319.71755 L 301.97954 319.71755 L 301.97954 339.71755 L 295.45463 339.71755 Z" style="fill:rgb(98.5%,89.4%,84.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-36" d="M 301.97954 319.71755 L 308.50445 319.71755 L 308.50445 339.71755 L 301.97954 339.71755 Z" style="fill:rgb(42.5%,67.9%,82.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-37" d="M 308.50445 319.71755 L 315.02937 319.71755 L 315.02937 339.71755 L 308.50445 339.71755 Z" style="fill:rgb(65.0%,81.2%,89.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-38" d="M 315.02937 319.71755 L 321.55428 319.71755 L 321.55428 339.71755 L 315.02937 339.71755 Z" style="fill:rgb(12.3%,38.7%,65.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-39" d="M 321.55428 319.71755 L 328.07919 319.71755 L 328.07919 339.71755 L 321.55428 339.71755 Z" style="fill:rgb(28.6%,59.1%,77.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-40" d="M 328.07919 319.71755 L 334.6041 319.71755 L 334.6041 339.71755 L 328.07919 339.71755 Z" style="fill:rgb(95.3%,96.1%,96.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-41" d="M 334.6041 319.71755 L 341.12902 319.71755 L 341.12902 339.71755 L 334.6041 339.71755 Z" style="fill:rgb(84.3%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-42" d="M 341.12902 319.71755 L 347.65393 319.71755 L 347.65393 339.71755 L 341.12902 339.71755 Z" style="fill:rgb(24.0%,54.6%,74.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-43" d="M 347.65393 319.71755 L 354.17884 319.71755 L 354.17884 339.71755 L 347.65393 339.71755 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-44" d="M 354.17884 319.71755 L 360.70375 319.71755 L 360.70375 339.71755 L 354.17884 339.71755 Z" style="fill:rgb(88.2%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-45" d="M 360.70375 319.71755 L 367.22866 319.71755 L 367.22866 339.71755 L 360.70375 339.71755 Z" style="fill:rgb(39.2%,65.8%,80.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-46" d="M 367.22866 319.71755 L 373.75358 319.71755 L 373.75358 339.71755 L 367.22866 339.71755 Z" style="fill:rgb(49.0%,72.0%,84.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-47" d="M 373.75358 319.71755 L 380.27849 319.71755 L 380.27849 339.71755 L 373.75358 339.71755 Z" style="fill:rgb(97.9%,91.9%,88.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-48" d="M 380.27849 319.71755 L 386.8034 319.71755 L 386.8034 339.71755 L 380.27849 339.71755 Z" style="fill:rgb(60.8%,79.1%,88.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-49" d="M 386.8034 319.71755 L 393.32831 319.71755 L 393.32831 339.71755 L 386.8034 339.71755 Z" style="fill:rgb(98.2%,90.6%,86.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-50" d="M 393.32831 319.71755 L 399.85323 319.71755 L 399.85323 339.71755 L 393.32831 339.71755 Z" style="fill:rgb(74.3%,85.9%,91.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-51" d="M 399.85323 319.71755 L 406.37814 319.71755 L 406.37814 339.71755 L 399.85323 339.71755 Z" style="fill:rgb(6.8%,28.1%,50.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-52" d="M 406.37814 319.71755 L 412.90305 319.71755 L 412.90305 339.71755 L 406.37814 339.71755 Z" style="fill:rgb(75.3%,86.4%,92.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-53" d="M 412.90305 319.71755 L 419.42796 319.71755 L 419.42796 339.71755 L 412.90305 339.71755 Z" style="fill:rgb(58.8%,78.0%,87.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-54" d="M 419.42796 319.71755 L 425.95287 319.71755 L 425.95287 339.71755 L 419.42796 339.71755 Z" style="fill:rgb(50.2%,72.8%,84.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-55" d="M 425.95287 319.71755 L 432.47779 319.71755 L 432.47779 339.71755 L 425.95287 339.71755 Z" style="fill:rgb(99.1%,86.4%,78.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-56" d="M 432.47779 319.71755 L 439.0027 319.71755 L 439.0027 339.71755 L 432.47779 339.71755 Z" style="fill:rgb(24.4%,55.1%,75.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-57" d="M 439.0027 319.71755 L 445.52761 319.71755 L 445.52761 339.71755 L 439.0027 339.71755 Z" style="fill:rgb(97.9%,92.1%,88.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-58" d="M 445.52761 319.71755 L 452.05252 319.71755 L 452.05252 339.71755 L 445.52761 339.71755 Z" style="fill:rgb(97.6%,93.4%,91.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-59" d="M 452.05252 319.71755 L 458.57744 319.71755 L 458.57744 339.71755 L 452.05252 339.71755 Z" style="fill:rgb(11.8%,37.9%,64.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-60" d="M 458.57744 319.71755 L 465.10235 319.71755 L 465.10235 339.71755 L 458.57744 339.71755 Z" style="fill:rgb(88.3%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-61" d="M 465.10235 319.71755 L 471.62726 319.71755 L 471.62726 339.71755 L 465.10235 339.71755 Z" style="fill:rgb(10.0%,34.3%,59.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-62" d="M 471.62726 319.71755 L 478.15217 319.71755 L 478.15217 339.71755 L 471.62726 339.71755 Z" style="fill:rgb(95.4%,64.1%,50.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-63" d="M 478.15217 319.71755 L 484.67708 319.71755 L 484.67708 339.71755 L 478.15217 339.71755 Z" style="fill:rgb(61.4%,79.4%,88.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-64" d="M 484.67708 319.71755 L 491.202 319.71755 L 491.202 339.71755 L 484.67708 339.71755 Z" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-65" d="M 491.202 319.71755 L 497.72691 319.71755 L 497.72691 339.71755 L 491.202 339.71755 Z" style="fill:rgb(78.1%,87.8%,93.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-66" d="M 497.72691 319.71755 L 504.25182 319.71755 L 504.25182 339.71755 L 497.72691 339.71755 Z" style="fill:rgb(27.7%,58.6%,77.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-67" d="M 504.25182 319.71755 L 510.77673 319.71755 L 510.77673 339.71755 L 504.25182 339.71755 Z" style="fill:rgb(68.9%,83.2%,90.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-68" d="M 510.77673 319.71755 L 517.30165 319.71755 L 517.30165 339.71755 L 510.77673 339.71755 Z" style="fill:rgb(76.5%,87.0%,92.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-69" d="M 517.30165 319.71755 L 523.82656 319.71755 L 523.82656 339.71755 L 517.30165 339.71755 Z" style="fill:rgb(69.1%,83.3%,90.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-70" d="M 523.82656 319.71755 L 530.35147 319.71755 L 530.35147 339.71755 L 523.82656 339.71755 Z" style="fill:rgb(96.9%,72.0%,60.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-71" d="M 530.35147 319.71755 L 536.87638 319.71755 L 536.87638 339.71755 L 530.35147 339.71755 Z" style="fill:rgb(63.4%,80.4%,88.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-72" d="M 536.87638 319.71755 L 543.4013 319.71755 L 543.4013 339.71755 L 536.87638 339.71755 Z" style="fill:rgb(58.5%,77.9%,87.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-73" d="M 543.4013 319.71755 L 549.92621 319.71755 L 549.92621 339.71755 L 543.4013 339.71755 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-74" d="M 549.92621 319.71755 L 556.45112 319.71755 L 556.45112 339.71755 L 549.92621 339.71755 Z" style="fill:rgb(47.9%,71.3%,83.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-75" d="M 556.45112 319.71755 L 562.97603 319.71755 L 562.97603 339.71755 L 556.45112 339.71755 Z" style="fill:rgb(16.4%,44.5%,69.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-76" d="M 562.97603 319.71755 L 569.50094 319.71755 L 569.50094 339.71755 L 562.97603 339.71755 Z" style="fill:rgb(89.1%,93.2%,95.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-77" d="M 569.50094 319.71755 L 576.02586 319.71755 L 576.02586 339.71755 L 569.50094 339.71755 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-78" d="M 576.02586 319.71755 L 582.55077 319.71755 L 582.55077 339.71755 L 576.02586 339.71755 Z" style="fill:rgb(98.3%,80.1%,70.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-79" d="M 582.55077 319.71755 L 589.07568 319.71755 L 589.07568 339.71755 L 582.55077 339.71755 Z" style="fill:rgb(93.0%,95.0%,96.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-80" d="M 589.07568 319.71755 L 595.60059 319.71755 L 595.60059 339.71755 L 589.07568 339.71755 Z" style="fill:rgb(6.0%,26.6%,48.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-81" d="M 595.60059 319.71755 L 602.12551 319.71755 L 602.12551 339.71755 L 595.60059 339.71755 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-82" d="M 602.12551 319.71755 L 608.65042 319.71755 L 608.65042 339.71755 L 602.12551 339.71755 Z" style="fill:rgb(6.0%,26.6%,48.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-83" d="M 608.65042 319.71755 L 615.17533 319.71755 L 615.17533 339.71755 L 608.65042 339.71755 Z" style="fill:rgb(21.5%,51.4%,73.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-84" d="M 615.17533 319.71755 L 621.70024 319.71755 L 621.70024 339.71755 L 615.17533 339.71755 Z" style="fill:rgb(54.7%,75.6%,86.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-85" d="M 621.70024 319.71755 L 628.22515 319.71755 L 628.22515 339.71755 L 621.70024 339.71755 Z" style="fill:rgb(98.3%,90.3%,85.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-86" d="M 628.22515 319.71755 L 634.75007 319.71755 L 634.75007 339.71755 L 628.22515 339.71755 Z" style="fill:rgb(77.4%,87.5%,92.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-87" d="M 634.75007 319.71755 L 641.27498 319.71755 L 641.27498 339.71755 L 634.75007 339.71755 Z" style="fill:rgb(99.0%,87.0%,79.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-88" d="M 641.27498 319.71755 L 647.79989 319.71755 L 647.79989 339.71755 L 641.27498 339.71755 Z" style="fill:rgb(67.7%,82.6%,90.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-89" d="M 647.79989 319.71755 L 654.3248 319.71755 L 654.3248 339.71755 L 647.79989 339.71755 Z" style="fill:rgb(7.0%,28.5%,51.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-90" d="M 654.3248 319.71755 L 660.84972 319.71755 L 660.84972 339.71755 L 654.3248 339.71755 Z" style="fill:rgb(24.4%,55.1%,75.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-91" d="M 660.84972 319.71755 L 667.37463 319.71755 L 667.37463 339.71755 L 660.84972 339.71755 Z" style="fill:rgb(33.5%,62.2%,78.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-92" d="M 667.37463 319.71755 L 673.89954 319.71755 L 673.89954 339.71755 L 667.37463 339.71755 Z" style="fill:rgb(53.7%,75.0%,85.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-93" d="M 673.89954 319.71755 L 680.42445 319.71755 L 680.42445 339.71755 L 673.89954 339.71755 Z" style="fill:rgb(69.4%,83.4%,90.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-94" d="M 680.42445 319.71755 L 686.94937 319.71755 L 686.94937 339.71755 L 680.42445 339.71755 Z" style="fill:rgb(83.8%,90.7%,94.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-95" d="M 686.94937 319.71755 L 693.47428 319.71755 L 693.47428 339.71755 L 686.94937 339.71755 Z" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-96" d="M 693.47428 319.71755 L 699.99919 319.71755 L 699.99919 339.71755 L 693.47428 339.71755 Z" style="fill:rgb(87.4%,92.4%,95.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-97" d="M 699.99919 319.71755 L 706.5241 319.71755 L 706.5241 339.71755 L 699.99919 339.71755 Z" style="fill:rgb(66.9%,82.2%,89.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-98" d="M 706.5241 319.71755 L 713.04901 319.71755 L 713.04901 339.71755 L 706.5241 339.71755 Z" style="fill:rgb(96.2%,67.6%,54.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-99" d="M 713.04901 319.71755 L 719.57393 319.71755 L 719.57393 339.71755 L 713.04901 339.71755 Z" style="fill:rgb(33.6%,62.3%,79.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path></g><g class="toytree-mark-Toytree" id="t317840ac023e422088ef3a4f19620e64"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:1;fill:none"><path d="M 73.6 152.3 L 70.3 152.3 L 70.3 274.7" id="100,0" style=""></path><path d="M 73.6 152.3 L 76.9 152.3 L 76.9 274.7" id="100,1" style=""></path><path d="M 78.5 134.4 L 83.4 134.4 L 83.4 274.7" id="101,2" style=""></path><path d="M 99.8 162.2 L 89.9 162.2 L 89.9 274.7" id="108,3" style=""></path><path d="M 109.6 172.1 L 96.4 172.1 L 96.4 274.7" id="107,4" style=""></path><path d="M 109.9 215.8 L 103.0 215.8 L 103.0 274.7" id="105,5" style=""></path><path d="M 116.8 238.7 L 109.5 238.7 L 109.5 274.7" id="104,6" style=""></path><path d="M 119.3 270.6 L 116.0 270.6 L 116.0 274.7" id="102,7" style=""></path><path d="M 119.3 270.6 L 122.5 270.6 L 122.5 274.7" id="102,8" style=""></path><path d="M 124.2 261.1 L 129.1 261.1 L 129.1 274.7" id="103,9" style=""></path><path d="M 122.7 197.3 L 135.6 197.3 L 135.6 274.7" id="106,10" style=""></path><path d="M 120.9 160.8 L 142.1 160.8 L 142.1 274.7" id="109,11" style=""></path><path d="M 151.9 183.0 L 148.6 183.0 L 148.6 274.7" id="110,12" style=""></path><path d="M 151.9 183.0 L 155.2 183.0 L 155.2 274.7" id="110,13" style=""></path><path d="M 166.6 154.6 L 161.7 154.6 L 161.7 274.7" id="113,14" style=""></path><path d="M 171.5 257.4 L 168.2 257.4 L 168.2 274.7" id="112,15" style=""></path><path d="M 171.5 257.4 L 174.7 257.4 L 174.7 274.7" id="112,16" style=""></path><path d="M 148.1 113.8 L 181.3 113.8 L 181.3 274.7" id="116,17" style=""></path><path d="M 191.1 250.0 L 187.8 250.0 L 187.8 274.7" id="117,18" style=""></path><path d="M 191.1 250.0 L 194.3 250.0 L 194.3 274.7" id="117,19" style=""></path><path d="M 204.1 250.4 L 200.8 250.4 L 200.8 274.7" id="118,20" style=""></path><path d="M 204.1 250.4 L 207.4 250.4 L 207.4 274.7" id="118,21" style=""></path><path d="M 217.2 262.6 L 213.9 262.6 L 213.9 274.7" id="120,22" style=""></path><path d="M 217.2 262.6 L 220.4 262.6 L 220.4 274.7" id="120,23" style=""></path><path d="M 222.0 239.7 L 226.9 239.7 L 226.9 274.7" id="121,24" style=""></path><path d="M 236.7 252.6 L 233.5 252.6 L 233.5 274.7" id="122,25" style=""></path><path d="M 236.7 252.6 L 240.0 252.6 L 240.0 274.7" id="122,26" style=""></path><path d="M 238.0 225.8 L 246.5 225.8 L 246.5 274.7" id="124,27" style=""></path><path d="M 256.3 189.9 L 253.0 189.9 L 253.0 274.7" id="126,28" style=""></path><path d="M 256.3 189.9 L 259.6 189.9 L 259.6 274.7" id="126,29" style=""></path><path d="M 261.2 154.6 L 266.1 154.6 L 266.1 274.7" id="127,30" style=""></path><path d="M 275.9 260.7 L 272.6 260.7 L 272.6 274.7" id="128,31" style=""></path><path d="M 275.9 260.7 L 279.1 260.7 L 279.1 274.7" id="128,32" style=""></path><path d="M 280.8 259.4 L 285.7 259.4 L 285.7 274.7" id="129,33" style=""></path><path d="M 295.5 235.9 L 292.2 235.9 L 292.2 274.7" id="130,34" style=""></path><path d="M 295.5 235.9 L 298.7 235.9 L 298.7 274.7" id="130,35" style=""></path><path d="M 296.7 118.0 L 305.2 118.0 L 305.2 274.7" id="132,36" style=""></path><path d="M 315.0 225.5 L 311.8 225.5 L 311.8 274.7" id="134,37" style=""></path><path d="M 315.0 225.5 L 318.3 225.5 L 318.3 274.7" id="134,38" style=""></path><path d="M 329.7 231.5 L 324.8 231.5 L 324.8 274.7" id="136,39" style=""></path><path d="M 334.6 242.3 L 331.3 242.3 L 331.3 274.7" id="135,40" style=""></path><path d="M 334.6 242.3 L 337.9 242.3 L 337.9 274.7" id="135,41" style=""></path><path d="M 337.1 162.6 L 344.4 162.6 L 344.4 274.7" id="137,42" style=""></path><path d="M 354.2 202.1 L 350.9 202.1 L 350.9 274.7" id="139,43" style=""></path><path d="M 354.2 202.1 L 357.4 202.1 L 357.4 274.7" id="139,44" style=""></path><path d="M 367.2 213.1 L 364.0 213.1 L 364.0 274.7" id="144,45" style=""></path><path d="M 367.2 213.1 L 370.5 213.1 L 370.5 274.7" id="144,46" style=""></path><path d="M 384.4 218.9 L 377.0 218.9 L 377.0 274.7" id="147,47" style=""></path><path d="M 386.8 252.0 L 383.5 252.0 L 383.5 274.7" id="145,48" style=""></path><path d="M 386.8 252.0 L 390.1 252.0 L 390.1 274.7" id="145,49" style=""></path><path d="M 391.7 239.4 L 396.6 239.4 L 396.6 274.7" id="146,50" style=""></path><path d="M 408.8 238.3 L 403.1 238.3 L 403.1 274.7" id="151,51" style=""></path><path d="M 414.5 248.9 L 409.6 248.9 L 409.6 274.7" id="150,52" style=""></path><path d="M 419.4 270.7 L 416.2 270.7 L 416.2 274.7" id="149,53" style=""></path><path d="M 419.4 270.7 L 422.7 270.7 L 422.7 274.7" id="149,54" style=""></path><path d="M 419.0 200.5 L 429.2 200.5 L 429.2 274.7" id="152,55" style=""></path><path d="M 440.6 235.2 L 435.7 235.2 L 435.7 274.7" id="154,56" style=""></path><path d="M 445.5 269.8 L 442.3 269.8 L 442.3 274.7" id="153,57" style=""></path><path d="M 445.5 269.8 L 448.8 269.8 L 448.8 274.7" id="153,58" style=""></path><path d="M 458.6 233.9 L 455.3 233.9 L 455.3 274.7" id="156,59" style=""></path><path d="M 458.6 233.9 L 461.8 233.9 L 461.8 274.7" id="156,60" style=""></path><path d="M 471.6 242.5 L 468.4 242.5 L 468.4 274.7" id="159,61" style=""></path><path d="M 471.6 242.5 L 474.9 242.5 L 474.9 274.7" id="159,62" style=""></path><path d="M 484.7 271.4 L 481.4 271.4 L 481.4 274.7" id="160,63" style=""></path><path d="M 484.7 271.4 L 487.9 271.4 L 487.9 274.7" id="160,64" style=""></path><path d="M 497.7 235.2 L 494.5 235.2 L 494.5 274.7" id="162,65" style=""></path><path d="M 497.7 235.2 L 501.0 235.2 L 501.0 274.7" id="162,66" style=""></path><path d="M 510.8 220.7 L 507.5 220.7 L 507.5 274.7" id="164,67" style=""></path><path d="M 510.8 220.7 L 514.0 220.7 L 514.0 274.7" id="164,68" style=""></path><path d="M 487.6 101.2 L 520.6 101.2 L 520.6 274.7" id="167,69" style=""></path><path d="M 507.4 93.0 L 527.1 93.0 L 527.1 274.7" id="168,70" style=""></path><path d="M 541.0 157.4 L 533.6 157.4 L 533.6 274.7" id="172,71" style=""></path><path d="M 543.4 258.7 L 540.1 258.7 L 540.1 274.7" id="170,72" style=""></path><path d="M 543.4 258.7 L 546.7 258.7 L 546.7 274.7" id="170,73" style=""></path><path d="M 548.3 244.7 L 553.2 244.7 L 553.2 274.7" id="171,74" style=""></path><path d="M 570.7 170.1 L 559.7 170.1 L 559.7 274.7" id="177,75" style=""></path><path d="M 569.5 270.4 L 566.2 270.4 L 566.2 274.7" id="173,76" style=""></path><path d="M 569.5 270.4 L 572.8 270.4 L 572.8 274.7" id="173,77" style=""></path><path d="M 574.4 235.9 L 579.3 235.9 L 579.3 274.7" id="174,78" style=""></path><path d="M 589.1 207.5 L 585.8 207.5 L 585.8 274.7" id="175,79" style=""></path><path d="M 589.1 207.5 L 592.3 207.5 L 592.3 274.7" id="175,80" style=""></path><path d="M 602.1 272.6 L 598.9 272.6 L 598.9 274.7" id="178,81" style=""></path><path d="M 602.1 272.6 L 605.4 272.6 L 605.4 274.7" id="178,82" style=""></path><path d="M 615.2 212.6 L 611.9 212.6 L 611.9 274.7" id="179,83" style=""></path><path d="M 615.2 212.6 L 618.4 212.6 L 618.4 274.7" id="179,84" style=""></path><path d="M 628.2 262.4 L 625.0 262.4 L 625.0 274.7" id="181,85" style=""></path><path d="M 628.2 262.4 L 631.5 262.4 L 631.5 274.7" id="181,86" style=""></path><path d="M 633.1 175.9 L 638.0 175.9 L 638.0 274.7" id="182,87" style=""></path><path d="M 632.7 156.1 L 644.5 156.1 L 644.5 274.7" id="184,88" style=""></path><path d="M 656.0 233.0 L 651.1 233.0 L 651.1 274.7" id="188,89" style=""></path><path d="M 660.8 255.3 L 657.6 255.3 L 657.6 274.7" id="187,90" style=""></path><path d="M 660.8 255.3 L 664.1 255.3 L 664.1 274.7" id="187,91" style=""></path><path d="M 675.5 71.8 L 670.6 71.8 L 670.6 274.7" id="192,92" style=""></path><path d="M 680.4 272.6 L 677.2 272.6 L 677.2 274.7" id="191,93" style=""></path><path d="M 680.4 272.6 L 683.7 272.6 L 683.7 274.7" id="191,94" style=""></path><path d="M 695.9 218.4 L 690.2 218.4 L 690.2 274.7" id="196,95" style=""></path><path d="M 701.6 230.6 L 696.7 230.6 L 696.7 274.7" id="195,96" style=""></path><path d="M 706.5 248.6 L 703.3 248.6 L 703.3 274.7" id="194,97" style=""></path><path d="M 706.5 248.6 L 709.8 248.6 L 709.8 274.7" id="194,98" style=""></path><path d="M 706.1 170.0 L 716.3 170.0 L 716.3 274.7" id="197,99" style=""></path><path d="M 78.5 134.4 L 73.6 134.4 L 73.6 152.3" id="101,100" style=""></path><path d="M 115.0 124.1 L 78.5 124.1 L 78.5 134.4" id="115,101" style=""></path><path d="M 124.2 261.1 L 119.3 261.1 L 119.3 270.6" id="103,102" style=""></path><path d="M 116.8 238.7 L 124.2 238.7 L 124.2 261.1" id="104,103" style=""></path><path d="M 109.9 215.8 L 116.8 215.8 L 116.8 238.7" id="105,104" style=""></path><path d="M 122.7 197.3 L 109.9 197.3 L 109.9 215.8" id="106,105" style=""></path><path d="M 109.6 172.1 L 122.7 172.1 L 122.7 197.3" id="107,106" style=""></path><path d="M 99.8 162.2 L 109.6 162.2 L 109.6 172.1" id="108,107" style=""></path><path d="M 120.9 160.8 L 99.8 160.8 L 99.8 162.2" id="109,108" style=""></path><path d="M 136.4 134.0 L 120.9 134.0 L 120.9 160.8" id="111,109" style=""></path><path d="M 136.4 134.0 L 151.9 134.0 L 151.9 183.0" id="111,110" style=""></path><path d="M 151.5 127.1 L 136.4 127.1 L 136.4 134.0" id="114,111" style=""></path><path d="M 166.6 154.6 L 171.5 154.6 L 171.5 257.4" id="113,112" style=""></path><path d="M 151.5 127.1 L 166.6 127.1 L 166.6 154.6" id="114,113" style=""></path><path d="M 115.0 124.1 L 151.5 124.1 L 151.5 127.1" id="115,114" style=""></path><path d="M 148.1 113.8 L 115.0 113.8 L 115.0 124.1" id="116,115" style=""></path><path d="M 205.9 60.6 L 148.1 60.6 L 148.1 113.8" id="143,116" style=""></path><path d="M 197.6 190.5 L 191.1 190.5 L 191.1 250.0" id="119,117" style=""></path><path d="M 197.6 190.5 L 204.1 190.5 L 204.1 250.4" id="119,118" style=""></path><path d="M 217.8 153.9 L 197.6 153.9 L 197.6 190.5" id="125,119" style=""></path><path d="M 222.0 239.7 L 217.2 239.7 L 217.2 262.6" id="121,120" style=""></path><path d="M 229.4 231.7 L 222.0 231.7 L 222.0 239.7" id="123,121" style=""></path><path d="M 229.4 231.7 L 236.7 231.7 L 236.7 252.6" id="123,122" style=""></path><path d="M 238.0 225.8 L 229.4 225.8 L 229.4 231.7" id="124,123" style=""></path><path d="M 217.8 153.9 L 238.0 153.9 L 238.0 225.8" id="125,124" style=""></path><path d="M 263.6 83.5 L 217.8 83.5 L 217.8 153.9" id="142,125" style=""></path><path d="M 261.2 154.6 L 256.3 154.6 L 256.3 189.9" id="127,126" style=""></path><path d="M 278.9 99.7 L 261.2 99.7 L 261.2 154.6" id="133,127" style=""></path><path d="M 280.8 259.4 L 275.9 259.4 L 275.9 260.7" id="129,128" style=""></path><path d="M 288.1 192.1 L 280.8 192.1 L 280.8 259.4" id="131,129" style=""></path><path d="M 288.1 192.1 L 295.5 192.1 L 295.5 235.9" id="131,130" style=""></path><path d="M 296.7 118.0 L 288.1 118.0 L 288.1 192.1" id="132,131" style=""></path><path d="M 278.9 99.7 L 296.7 99.7 L 296.7 118.0" id="133,132" style=""></path><path d="M 309.5 83.6 L 278.9 83.6 L 278.9 99.7" id="141,133" style=""></path><path d="M 326.0 148.6 L 315.0 148.6 L 315.0 225.5" id="138,134" style=""></path><path d="M 329.7 231.5 L 334.6 231.5 L 334.6 242.3" id="136,135" style=""></path><path d="M 337.1 162.6 L 329.7 162.6 L 329.7 231.5" id="137,136" style=""></path><path d="M 326.0 148.6 L 337.1 148.6 L 337.1 162.6" id="138,137" style=""></path><path d="M 340.1 119.4 L 326.0 119.4 L 326.0 148.6" id="140,138" style=""></path><path d="M 340.1 119.4 L 354.2 119.4 L 354.2 202.1" id="140,139" style=""></path><path d="M 309.5 83.6 L 340.1 83.6 L 340.1 119.4" id="141,140" style=""></path><path d="M 263.6 83.5 L 309.5 83.5 L 309.5 83.6" id="142,141" style=""></path><path d="M 205.9 60.6 L 263.6 60.6 L 263.6 83.5" id="143,142" style=""></path><path d="M 356.6 58.3 L 205.9 58.3 L 205.9 60.6" id="169,143" style=""></path><path d="M 375.8 171.2 L 367.2 171.2 L 367.2 213.1" id="148,144" style=""></path><path d="M 391.7 239.4 L 386.8 239.4 L 386.8 252.0" id="146,145" style=""></path><path d="M 384.4 218.9 L 391.7 218.9 L 391.7 239.4" id="147,146" style=""></path><path d="M 375.8 171.2 L 384.4 171.2 L 384.4 218.9" id="148,147" style=""></path><path d="M 410.0 159.7 L 375.8 159.7 L 375.8 171.2" id="158,148" style=""></path><path d="M 414.5 248.9 L 419.4 248.9 L 419.4 270.7" id="150,149" style=""></path><path d="M 408.8 238.3 L 414.5 238.3 L 414.5 248.9" id="151,150" style=""></path><path d="M 419.0 200.5 L 408.8 200.5 L 408.8 238.3" id="152,151" style=""></path><path d="M 429.8 194.3 L 419.0 194.3 L 419.0 200.5" id="155,152" style=""></path><path d="M 440.6 235.2 L 445.5 235.2 L 445.5 269.8" id="154,153" style=""></path><path d="M 429.8 194.3 L 440.6 194.3 L 440.6 235.2" id="155,154" style=""></path><path d="M 444.2 192.7 L 429.8 192.7 L 429.8 194.3" id="157,155" style=""></path><path d="M 444.2 192.7 L 458.6 192.7 L 458.6 233.9" id="157,156" style=""></path><path d="M 410.0 159.7 L 444.2 159.7 L 444.2 192.7" id="158,157" style=""></path><path d="M 454.7 140.5 L 410.0 140.5 L 410.0 159.7" id="166,158" style=""></path><path d="M 478.2 208.4 L 471.6 208.4 L 471.6 242.5" id="161,159" style=""></path><path d="M 478.2 208.4 L 484.7 208.4 L 484.7 271.4" id="161,160" style=""></path><path d="M 487.9 176.4 L 478.2 176.4 L 478.2 208.4" id="163,161" style=""></path><path d="M 487.9 176.4 L 497.7 176.4 L 497.7 235.2" id="163,162" style=""></path><path d="M 499.4 154.2 L 487.9 154.2 L 487.9 176.4" id="165,163" style=""></path><path d="M 499.4 154.2 L 510.8 154.2 L 510.8 220.7" id="165,164" style=""></path><path d="M 454.7 140.5 L 499.4 140.5 L 499.4 154.2" id="166,165" style=""></path><path d="M 487.6 101.2 L 454.7 101.2 L 454.7 140.5" id="167,166" style=""></path><path d="M 507.4 93.0 L 487.6 93.0 L 487.6 101.2" id="168,167" style=""></path><path d="M 356.6 58.3 L 507.4 58.3 L 507.4 93.0" id="169,168" style=""></path><path d="M 485.1 55.3 L 356.6 55.3 L 356.6 58.3" id="190,169" style=""></path><path d="M 548.3 244.7 L 543.4 244.7 L 543.4 258.7" id="171,170" style=""></path><path d="M 541.0 157.4 L 548.3 157.4 L 548.3 244.7" id="172,171" style=""></path><path d="M 571.3 86.5 L 541.0 86.5 L 541.0 157.4" id="186,172" style=""></path><path d="M 574.4 235.9 L 569.5 235.9 L 569.5 270.4" id="174,173" style=""></path><path d="M 581.7 203.0 L 574.4 203.0 L 574.4 235.9" id="176,174" style=""></path><path d="M 581.7 203.0 L 589.1 203.0 L 589.1 207.5" id="176,175" style=""></path><path d="M 570.7 170.1 L 581.7 170.1 L 581.7 203.0" id="177,176" style=""></path><path d="M 601.7 88.5 L 570.7 88.5 L 570.7 170.1" id="185,177" style=""></path><path d="M 608.7 171.0 L 602.1 171.0 L 602.1 272.6" id="180,178" style=""></path><path d="M 608.7 171.0 L 615.2 171.0 L 615.2 212.6" id="180,179" style=""></path><path d="M 620.9 163.6 L 608.7 163.6 L 608.7 171.0" id="183,180" style=""></path><path d="M 633.1 175.9 L 628.2 175.9 L 628.2 262.4" id="182,181" style=""></path><path d="M 620.9 163.6 L 633.1 163.6 L 633.1 175.9" id="183,182" style=""></path><path d="M 632.7 156.1 L 620.9 156.1 L 620.9 163.6" id="184,183" style=""></path><path d="M 601.7 88.5 L 632.7 88.5 L 632.7 156.1" id="185,184" style=""></path><path d="M 571.3 86.5 L 601.7 86.5 L 601.7 88.5" id="186,185" style=""></path><path d="M 613.6 83.4 L 571.3 83.4 L 571.3 86.5" id="189,186" style=""></path><path d="M 656.0 233.0 L 660.8 233.0 L 660.8 255.3" id="188,187" style=""></path><path d="M 613.6 83.4 L 656.0 83.4 L 656.0 233.0" id="189,188" style=""></path><path d="M 485.1 55.3 L 613.6 55.3 L 613.6 83.4" id="190,189" style=""></path><path d="M 580.3 52.0 L 485.1 52.0 L 485.1 55.3" id="193,190" style=""></path><path d="M 675.5 71.8 L 680.4 71.8 L 680.4 272.6" id="192,191" style=""></path><path d="M 580.3 52.0 L 675.5 52.0 L 675.5 71.8" id="193,192" style=""></path><path d="M 643.2 50.5 L 580.3 50.5 L 580.3 52.0" id="198,193" style=""></path><path d="M 701.6 230.6 L 706.5 230.6 L 706.5 248.6" id="195,194" style=""></path><path d="M 695.9 218.4 L 701.6 218.4 L 701.6 230.6" id="196,195" style=""></path><path d="M 706.1 170.0 L 695.9 170.0 L 695.9 218.4" id="197,196" style=""></path><path d="M 643.2 50.5 L 706.1 50.5 L 706.1 170.0" id="198,197" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-Annotation-Markers" id="t4c1cb31f0a54492480228b358be8fc99" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(70.3452,274.718)"><circle r="2.5"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(76.8701,274.718)"><circle r="2.5"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(83.395,274.718)"><circle r="2.5"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(89.9199,274.718)"><circle r="2.5"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(96.4448,274.718)"><circle r="2.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(102.97,274.718)"><circle r="2.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(109.495,274.718)"><circle r="2.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(116.02,274.718)"><circle r="2.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(122.544,274.718)"><circle r="2.5"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(129.069,274.718)"><circle r="2.5"></circle></g><g id="Mark-10" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(135.594,274.718)"><circle r="2.5"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(142.119,274.718)"><circle r="2.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(148.644,274.718)"><circle r="2.5"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(155.169,274.718)"><circle r="2.5"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(161.694,274.718)"><circle r="2.5"></circle></g><g id="Mark-15" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(168.219,274.718)"><circle r="2.5"></circle></g><g id="Mark-16" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(174.744,274.718)"><circle r="2.5"></circle></g><g id="Mark-17" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(181.269,274.718)"><circle r="2.5"></circle></g><g id="Mark-18" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(187.794,274.718)"><circle r="2.5"></circle></g><g id="Mark-19" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(194.318,274.718)"><circle r="2.5"></circle></g><g id="Mark-20" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(200.843,274.718)"><circle r="2.5"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(207.368,274.718)"><circle r="2.5"></circle></g><g id="Mark-22" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(213.893,274.718)"><circle r="2.5"></circle></g><g id="Mark-23" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(220.418,274.718)"><circle r="2.5"></circle></g><g id="Mark-24" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(226.943,274.718)"><circle r="2.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(233.468,274.718)"><circle r="2.5"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(239.993,274.718)"><circle r="2.5"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(246.518,274.718)"><circle r="2.5"></circle></g><g id="Mark-28" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(253.043,274.718)"><circle r="2.5"></circle></g><g id="Mark-29" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(259.568,274.718)"><circle r="2.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(266.093,274.718)"><circle r="2.5"></circle></g><g id="Mark-31" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(272.617,274.718)"><circle r="2.5"></circle></g><g id="Mark-32" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(279.142,274.718)"><circle r="2.5"></circle></g><g id="Mark-33" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(285.667,274.718)"><circle r="2.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(292.192,274.718)"><circle r="2.5"></circle></g><g id="Mark-35" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(298.717,274.718)"><circle r="2.5"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(305.242,274.718)"><circle r="2.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(311.767,274.718)"><circle r="2.5"></circle></g><g id="Mark-38" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(318.292,274.718)"><circle r="2.5"></circle></g><g id="Mark-39" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(324.817,274.718)"><circle r="2.5"></circle></g><g id="Mark-40" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(331.342,274.718)"><circle r="2.5"></circle></g><g id="Mark-41" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(337.867,274.718)"><circle r="2.5"></circle></g><g id="Mark-42" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(344.391,274.718)"><circle r="2.5"></circle></g><g id="Mark-43" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(350.916,274.718)"><circle r="2.5"></circle></g><g id="Mark-44" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(357.441,274.718)"><circle r="2.5"></circle></g><g id="Mark-45" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(363.966,274.718)"><circle r="2.5"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(370.491,274.718)"><circle r="2.5"></circle></g><g id="Mark-47" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(377.016,274.718)"><circle r="2.5"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(383.541,274.718)"><circle r="2.5"></circle></g><g id="Mark-49" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(390.066,274.718)"><circle r="2.5"></circle></g><g id="Mark-50" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(396.591,274.718)"><circle r="2.5"></circle></g><g id="Mark-51" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(403.116,274.718)"><circle r="2.5"></circle></g><g id="Mark-52" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(409.641,274.718)"><circle r="2.5"></circle></g><g id="Mark-53" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(416.166,274.718)"><circle r="2.5"></circle></g><g id="Mark-54" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(422.69,274.718)"><circle r="2.5"></circle></g><g id="Mark-55" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(429.215,274.718)"><circle r="2.5"></circle></g><g id="Mark-56" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(435.74,274.718)"><circle r="2.5"></circle></g><g id="Mark-57" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(442.265,274.718)"><circle r="2.5"></circle></g><g id="Mark-58" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(448.79,274.718)"><circle r="2.5"></circle></g><g id="Mark-59" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(455.315,274.718)"><circle r="2.5"></circle></g><g id="Mark-60" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(461.84,274.718)"><circle r="2.5"></circle></g><g id="Mark-61" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(468.365,274.718)"><circle r="2.5"></circle></g><g id="Mark-62" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(474.89,274.718)"><circle r="2.5"></circle></g><g id="Mark-63" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(481.415,274.718)"><circle r="2.5"></circle></g><g id="Mark-64" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.94,274.718)"><circle r="2.5"></circle></g><g id="Mark-65" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(494.464,274.718)"><circle r="2.5"></circle></g><g id="Mark-66" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(500.989,274.718)"><circle r="2.5"></circle></g><g id="Mark-67" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(507.514,274.718)"><circle r="2.5"></circle></g><g id="Mark-68" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(514.039,274.718)"><circle r="2.5"></circle></g><g id="Mark-69" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(520.564,274.718)"><circle r="2.5"></circle></g><g id="Mark-70" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(527.089,274.718)"><circle r="2.5"></circle></g><g id="Mark-71" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(533.614,274.718)"><circle r="2.5"></circle></g><g id="Mark-72" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(540.139,274.718)"><circle r="2.5"></circle></g><g id="Mark-73" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(546.664,274.718)"><circle r="2.5"></circle></g><g id="Mark-74" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(553.189,274.718)"><circle r="2.5"></circle></g><g id="Mark-75" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(559.714,274.718)"><circle r="2.5"></circle></g><g id="Mark-76" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(566.238,274.718)"><circle r="2.5"></circle></g><g id="Mark-77" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(572.763,274.718)"><circle r="2.5"></circle></g><g id="Mark-78" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(579.288,274.718)"><circle r="2.5"></circle></g><g id="Mark-79" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(585.813,274.718)"><circle r="2.5"></circle></g><g id="Mark-80" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(592.338,274.718)"><circle r="2.5"></circle></g><g id="Mark-81" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(598.863,274.718)"><circle r="2.5"></circle></g><g id="Mark-82" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(605.388,274.718)"><circle r="2.5"></circle></g><g id="Mark-83" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(611.913,274.718)"><circle r="2.5"></circle></g><g id="Mark-84" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(618.438,274.718)"><circle r="2.5"></circle></g><g id="Mark-85" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(624.963,274.718)"><circle r="2.5"></circle></g><g id="Mark-86" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(631.488,274.718)"><circle r="2.5"></circle></g><g id="Mark-87" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(638.013,274.718)"><circle r="2.5"></circle></g><g id="Mark-88" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(644.537,274.718)"><circle r="2.5"></circle></g><g id="Mark-89" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(651.062,274.718)"><circle r="2.5"></circle></g><g id="Mark-90" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(657.587,274.718)"><circle r="2.5"></circle></g><g id="Mark-91" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(664.112,274.718)"><circle r="2.5"></circle></g><g id="Mark-92" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(670.637,274.718)"><circle r="2.5"></circle></g><g id="Mark-93" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(677.162,274.718)"><circle r="2.5"></circle></g><g id="Mark-94" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(683.687,274.718)"><circle r="2.5"></circle></g><g id="Mark-95" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(690.212,274.718)"><circle r="2.5"></circle></g><g id="Mark-96" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(696.737,274.718)"><circle r="2.5"></circle></g><g id="Mark-97" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(703.262,274.718)"><circle r="2.5"></circle></g><g id="Mark-98" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(709.787,274.718)"><circle r="2.5"></circle></g><g id="Mark-99" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(716.311,274.718)"><circle r="2.5"></circle></g></g><g id="tad4b07cafdf645dd84dbd08a22b1cffe" class="toytree-Annotation-Legend" transform="translate(741.3624702224797,144.20779371581918)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.294999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="t124f5a1324e04d71a182c61dfeee611c" class="toytree-Annotation-ColorScale" transform="translate(70.34515636922794,378.4925454736723)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t124f5a1324e04d71a182c61dfeee611c-gradient-0)" x="0.0" y="0" width="645.9663138532517" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-20.346" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.3472</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="161.49157846331295" y1="12.0" x2="161.49157846331295" y2="17.0"></line><g transform="translate(161.49157846331295,17.0)"><text x="-18.348000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1083</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="322.98315692662595" y1="12.0" x2="322.98315692662595" y2="17.0"></line><g transform="translate(322.98315692662595,17.0)"><text x="-18.348000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5639</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="484.4747353899388" y1="12.0" x2="484.4747353899388" y2="17.0"></line><g transform="translate(484.4747353899388,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.019</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="645.9663138532517" y1="12.0" x2="645.9663138532517" y2="17.0"></line><g transform="translate(645.9663138532517,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.475</text></g><g transform="translate(322.98315692662595,-15.575)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(425.0,42.0)"><text x="-167.26500000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip categories and simulated liability before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t56dd99d5af424134a1dd1d58279e9d6b";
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
        })(modules["toyplot.coordinates.Axis"],"t67ffeb613c4b484bb2d22171b16ccd0e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0022212249610618, "min": -0.5587491389550407}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 350.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The circles are the categorical observations. The tiles show the simulated liabilities that produced them. We fit only `trait_`, which contains the tip categories, and withhold the simulated liabilities and ancestral categories.

## Choose the root and the identified scale

As in BM, fitting fixes the first cut at zero and diffusion variance to one. Optima and remaining cuts are expressed in these liability units. See the [BM scale explanation](pcm-fit-discrete-threshold.md#the-normalized-liability-scale) and [unit conversions](pcm-fit-discrete-threshold.md#recommended-normalize-the-tree-height) when comparing a fit with values specified on another scale.

The default OU root equals the optimum. Estimating the optimum therefore also estimates the root, with the same posterior uncertainty. This conditions the process on a root at the optimum rather than drawing a root from the stationary distribution. Our simulation uses this same root assumption.

| Root choice | Meaning and use |
| --- | --- |
| `root_model=None` or `"optimum"` under OU | Root equals the optimum, so there is no separate ancestral starting level to estimate. |
| `root_state=0.35` | Fix the root liability at an externally justified value. |
| `root_model="prior"` | Estimate a separate root under its Normal prior, for example in a root-sensitivity analysis. |

Estimating a separate root and optimum can lead to confounding, especially with tip-only observations on an ultrametric tree [Ho and Ané (2014)](#references). The [mean-design check below](#understanding-the-mean-design-check) helps identify some of these structural limitations.

### Priors and branch units

On our height-one tree, the default prior for log alpha is Normal(0, 1), giving a median alpha of **one**. A free optimum has a Normal(0, 2²) prior. The [BM priors](pcm-fit-discrete-threshold.md#priors) apply to log gaps and to a separately estimated root. The fitted settings are recorded in `fit.priors`.

With diffusion fixed at one, stationary variance is $1/(2\alpha)$. Normalizing tree height leaves this dependence on attraction intact. Our fit estimates alpha, the global optimum, and the second cut, with the root tied to that optimum.

## Fit attraction, optimum, and cutpoints

Set `model="OU"` and omit `alpha` and `optimum` to estimate both. Supplying a finite positive alpha or a finite optimum fixes that parameter. An exact Brownian model is fitted with `model="BM"`.

Here the categorical feature metadata supply the low/middle/high order. See [state order and missing observations](pcm-fit-discrete-threshold.md#state-order-and-missing-observations) for preparing your own data.


```python
# Four independent chains; every post-burnin sweep is retained.
fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    model="OU",
    nchains=4,
    njobs=4,
    nsteps=80000,
    burnin=20000,
    seed=923,
)

fit
```




    PCMDiscreteThresholdMCMCFitResult(model='threshold-OU', nstates=3, nobs=100, complete=True, converged=True)



The returned fit is complete and passes its reported sampling checks. The [sampling diagnostic guide](pcm-fit-discrete-threshold-optimization.md#read-the-diagnostics) explains R-hat, effective sample size, and Monte Carlo error. For sampler choice, longer chains, or saved analyses, use the [sampling guide](pcm-fit-discrete-threshold-optimization.md).

## Interpret the fitted attraction

The parameter table describes the preferred liability, its attraction strength, and the category boundary. We first inspect these estimates and their chains, then express attraction as a half-life that can be compared with tree height.


```python
# Inspect process parameters and cuts before interpreting posterior averages.
columns = ["mean", "sd", "lower", "upper", "rhat", "ess_bulk", "mcse_mean", "status"]
fit.parameter_summary[columns]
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
      <th>lower</th>
      <th>upper</th>
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>mcse_mean</th>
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
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root_liability</th>
      <td>0.443187</td>
      <td>0.126985</td>
      <td>0.245373</td>
      <td>0.740176</td>
      <td>1.005266</td>
      <td>787.962789</td>
      <td>0.004512</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.000000</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.098718</td>
      <td>0.234990</td>
      <td>0.687290</td>
      <td>1.600704</td>
      <td>1.008114</td>
      <td>469.713347</td>
      <td>0.010859</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.070949</td>
      <td>0.217278</td>
      <td>-0.374999</td>
      <td>0.470444</td>
      <td>1.008114</td>
      <td>469.713347</td>
      <td>0.009996</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>alpha</th>
      <td>2.989965</td>
      <td>1.519518</td>
      <td>0.878909</td>
      <td>6.691156</td>
      <td>1.007487</td>
      <td>539.818842</td>
      <td>0.063138</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_alpha</th>
      <td>0.971197</td>
      <td>0.512972</td>
      <td>-0.129074</td>
      <td>1.900787</td>
      <td>1.007487</td>
      <td>539.818842</td>
      <td>0.021910</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>optimum['global']</th>
      <td>0.443187</td>
      <td>0.126985</td>
      <td>0.245373</td>
      <td>0.740176</td>
      <td>1.005266</td>
      <td>787.962789</td>
      <td>0.004512</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



The posterior mean alpha is about **2.99**, with a 95% interval of **0.88–6.69**. The optimum has mean **0.44** and interval **0.25–0.74**, within the middle category for the mean cut locations. The identical root and optimum rows reflect the assumption that these are the same quantity.

`threshold[1]` is the upper boundary of the middle category. Its relation to `log_gap[0]` is explained in the [BM log-gap section](pcm-fit-discrete-threshold.md#what-is-a-log-gap). Below, we plot the alpha and optimum chains and transform each alpha draw into a half-life.


```python
# Show chains separately; plotting fewer points does not discard saved draws.
chain_colors = ["darkcyan", "salmon", "steelblue", "goldenrod"]
canvas = toyplot.Canvas(width=600, height=500)

for panel, (draws, label) in enumerate([
    (fit.alpha_draws, "Attraction strength (alpha)"),
    (fit.optimum_draws[:, :, 0], "Preferred liability (optimum)"),
]):
    axes = canvas.cartesian(grid=(2, 1, panel), xlabel="MCMC sweep", label=label)
    for chain, color in enumerate(chain_colors):
        axes.plot(fit.sample_steps[::200], draws[chain, ::200], color=color, opacity=0.7)
```


<div class="toyplot" id="tad0b5a1e3c734cf889e8d3f30a6b5ffe" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="500.0px" viewBox="0 0 600.0 500.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t341bfdc59f1e426ead2f5b280edfea82"><g class="toyplot-coordinates-Cartesian" id="t99090298b469492fb5118209cb9f3393"><clipPath id="t562688371105443db4146966d87c5838"><rect x="40.0" y="40.0" width="520.0" height="170.0"></rect></clipPath><g clip-path="url(#t562688371105443db4146966d87c5838)"><g class="toyplot-mark-Plot" style="fill:none" id="te2c4cb4bc2114761861397836b40a87f"><g class="toyplot-Series"><path d="M 50.00833333333333 115.87889527529946 L 51.675000000000004 126.86402310790085 L 53.34166666666667 155.3310567714551 L 55.00833333333333 145.65010762062903 L 56.675000000000004 167.18056340460956 L 58.34166666666667 143.5003979922489 L 60.00833333333333 147.1797782638785 L 61.675000000000004 170.35694346543124 L 63.34166666666667 175.66713361679797 L 65.00833333333333 177.5154863277026 L 66.675 188.80531408452595 L 68.34166666666667 170.65616359171733 L 70.00833333333333 156.36789362575405 L 71.67500000000001 152.9511252380996 L 73.34166666666667 158.1343106318883 L 75.00833333333333 148.66258612625344 L 76.675 154.49068597394182 L 78.34166666666667 163.6787191727342 L 80.00833333333333 163.92179787701622 L 81.675 166.79291590518397 L 83.34166666666667 170.0564650820154 L 85.00833333333334 169.90164603994756 L 86.675 178.6358108039129 L 88.34166666666667 147.94004889473777 L 90.00833333333333 163.79744750016712 L 91.67499999999998 122.61576707252962 L 93.34166666666667 118.28804377425112 L 95.00833333333333 162.43687356657756 L 96.675 165.95271977904252 L 98.34166666666667 177.84711943772066 L 100.00833333333333 101.17606817735876 L 101.675 122.66432076804857 L 103.34166666666667 123.11559054628107 L 105.00833333333333 137.15634131293203 L 106.675 138.035049759694 L 108.34166666666667 143.75600020789793 L 110.00833333333333 159.823979639596 L 111.67500000000001 161.70451392398138 L 113.34166666666667 150.45841580922956 L 115.00833333333334 170.18044594392757 L 116.67500000000001 181.31168570507066 L 118.34166666666667 185.12264635169853 L 120.00833333333334 170.74273950908307 L 121.67500000000001 119.81650872323443 L 123.34166666666667 139.65658052965793 L 125.00833333333333 186.16978281154226 L 126.67499999999998 162.77628945398143 L 128.3416666666667 170.39027642387845 L 130.00833333333333 144.70516181766445 L 131.675 153.5369312540829 L 133.34166666666667 169.52337637063084 L 135.00833333333333 153.6428271323498 L 136.675 154.93413306177214 L 138.34166666666667 158.46367288927843 L 140.00833333333333 153.11241122742808 L 141.675 154.86129328660576 L 143.34166666666667 160.46756437938234 L 145.00833333333333 135.7471291437 L 146.675 166.3333084565218 L 148.34166666666667 171.4295571838375 L 150.00833333333333 165.4805672787418 L 151.675 173.1416212658128 L 153.34166666666667 174.6615855603716 L 155.00833333333333 147.9696688455978 L 156.675 157.9941301156552 L 158.34166666666667 158.571161452005 L 160.00833333333333 148.6847913594545 L 161.675 140.97070033846265 L 163.34166666666667 115.21978074747557 L 165.00833333333333 134.79218323895208 L 166.675 110.16726511968845 L 168.34166666666667 162.22311902638253 L 170.00833333333333 168.099211317389 L 171.675 158.7619252532301 L 173.34166666666667 158.13634793352009 L 175.00833333333333 165.03779278193358 L 176.675 169.12668807163968 L 178.34166666666664 181.02786342592992 L 180.00833333333333 190.3830133385144 L 181.67499999999998 182.1350234194107 L 183.34166666666667 185.21242040679368 L 185.00833333333335 169.08869745184657 L 186.675 124.3771480610309 L 188.34166666666667 149.47034045136536 L 190.00833333333335 175.09124803588847 L 191.675 140.66158891701087 L 193.34166666666667 149.36644738807271 L 195.00833333333333 157.2096473995536 L 196.675 139.27289213431018 L 198.34166666666667 175.36593032109857 L 200.00833333333333 163.25349738008407 L 201.675 117.21980296000905 L 203.34166666666664 96.380882086849 L 205.00833333333333 136.1795048079648 L 206.675 156.1558531374558 L 208.34166666666664 131.81034811503025 L 210.00833333333333 148.22790008322013 L 211.675 140.73728062689742 L 213.34166666666664 165.6060604938306 L 215.00833333333335 103.84604731370108 L 216.675 56.595627340705256 L 218.34166666666667 136.47442877853697 L 220.00833333333335 179.51896831537465 L 221.675 163.39562652068346 L 223.34166666666667 152.75867863028358 L 225.00833333333333 128.99491360328074 L 226.675 156.10416898742716 L 228.34166666666667 144.45845683502125 L 230.00833333333333 155.46066663056533 L 231.675 160.6813922414585 L 233.34166666666664 127.5772810352664 L 235.00833333333333 128.76238283065214 L 236.675 164.93897702393946 L 238.34166666666664 157.9011760065526 L 240.00833333333333 179.77564131453758 L 241.675 170.20247450586766 L 243.34166666666664 174.06749919612616 L 245.00833333333335 178.75412186059125 L 246.675 180.82449404719708 L 248.34166666666667 174.70906359616748 L 250.00833333333335 150.93057478211102 L 251.675 160.41814351125367 L 253.34166666666667 147.92764166995605 L 255.00833333333333 120.22159676774396 L 256.675 171.76349747120676 L 258.3416666666667 142.3861144306683 L 260.0083333333333 162.9243863793123 L 261.675 81.1941746582975 L 263.3416666666667 163.04429378339162 L 265.0083333333333 137.67820797737542 L 266.675 147.84120111357788 L 268.34166666666664 99.62404347121927 L 270.0083333333333 114.5148985604039 L 271.675 127.15315506382566 L 273.34166666666664 157.60287772787183 L 275.0083333333333 135.48355480812637 L 276.67499999999995 118.36185040144812 L 278.3416666666667 76.47135233109941 L 280.0083333333333 67.39665254308295 L 281.675 174.3150593725028 L 283.3416666666667 168.50573346972953 L 285.0083333333333 177.24710314165407 L 286.67499999999995 177.74657702369922 L 288.3416666666667 162.92951267777954 L 290.0083333333333 168.34826370024683 L 291.67499999999995 176.47167656294928 L 293.3416666666667 152.10119697736914 L 295.0083333333333 170.3520204496668 L 296.675 148.43379337670225 L 298.3416666666667 144.25378412828115 L 300.0083333333333 145.70481054788934 L 301.67499999999995 144.34223024303657 L 303.3416666666667 174.53135793256908 L 305.0083333333333 121.05726637495519 L 306.67499999999995 132.98885126091702 L 308.3416666666667 150.71162840784785 L 310.0083333333333 117.32042336353133 L 311.67499999999995 158.88575365719598 L 313.34166666666664 146.9750006219384 L 315.0083333333333 146.78628150308356 L 316.67499999999995 123.00912173209764 L 318.34166666666664 110.9867801266409 L 320.0083333333333 136.12307815888047 L 321.67499999999995 154.3149042312203 L 323.34166666666664 120.71196794286527 L 325.0083333333334 146.58416071706975 L 326.675 175.12338165578203 L 328.3416666666667 157.28432330053494 L 330.0083333333334 165.49440025716177 L 331.675 156.25864594946736 L 333.3416666666667 182.67789993044994 L 335.0083333333333 159.13471526567352 L 336.675 155.21133319386016 L 338.3416666666667 163.61166036133272 L 340.0083333333333 142.3836656249665 L 341.675 154.36146184139164 L 343.3416666666667 177.06571636339484 L 345.0083333333333 168.2666378707044 L 346.675 188.3842252168405 L 348.3416666666667 164.9687167314166 L 350.0083333333333 180.39207707686558 L 351.675 152.39101572008485 L 353.3416666666667 181.7846208523475 L 355.0083333333333 184.14689208914288 L 356.67499999999995 161.60550200977644 L 358.3416666666667 175.00794569305776 L 360.0083333333333 183.0225691752619 L 361.67499999999995 172.5041942015041 L 363.3416666666667 177.05630950737304 L 365.0083333333333 182.79937855327907 L 366.67499999999995 123.49435361802352 L 368.3416666666667 137.25841085850627 L 370.0083333333333 167.64079855734346 L 371.67499999999995 178.77329701466513 L 373.3416666666667 166.18518431921856 L 375.0083333333333 165.49651020365252 L 376.67499999999995 155.02316873549984 L 378.34166666666664 184.73881783055324 L 380.0083333333333 160.82669421762094 L 381.67499999999995 170.92455668134784 L 383.34166666666664 169.8089582338672 L 385.0083333333334 138.08279158156597 L 386.675 157.24321946288833 L 388.3416666666667 149.02991205255586 L 390.0083333333334 163.20010907072614 L 391.675 169.2279860002633 L 393.3416666666667 155.01440608972038 L 395.0083333333333 173.83592765460673 L 396.675 159.0578965757045 L 398.3416666666667 173.56357623016314 L 400.0083333333333 170.57639339613192 L 401.675 177.07129091901106 L 403.3416666666667 163.5879143542965 L 405.0083333333333 125.86799175552996 L 406.675 152.72598753141315 L 408.3416666666667 163.14046873301686 L 410.0083333333333 147.9927561109084 L 411.675 155.4968796620795 L 413.3416666666667 175.5267921297 L 415.0083333333333 142.41567484772122 L 416.67499999999995 172.27345389056424 L 418.3416666666667 158.2742728395864 L 420.0083333333333 192.12597571651722 L 421.67499999999995 152.36333833833422 L 423.3416666666667 127.01758835367303 L 425.0083333333333 170.11204436029087 L 426.67499999999995 138.7598994991646 L 428.3416666666667 131.81134063417795 L 430.0083333333333 169.55290275917173 L 431.67499999999995 177.11801423984159 L 433.3416666666667 182.04013065248003 L 435.0083333333333 169.04970822045163 L 436.67499999999995 176.056406740331 L 438.34166666666664 186.08806652690433 L 440.0083333333333 157.92869482594566 L 441.67499999999995 134.4879615395229 L 443.34166666666664 123.70188151809357 L 445.0083333333333 104.01017693659706 L 446.67499999999995 133.67134180643345 L 448.34166666666664 118.72320333932856 L 450.0083333333334 181.3895000645118 L 451.675 159.0434300876532 L 453.3416666666667 175.34125290079345 L 455.0083333333334 182.67102462208976 L 456.675 111.6262298032957 L 458.3416666666667 155.81808131148546 L 460.0083333333333 163.05092376503399 L 461.675 165.47649367754337 L 463.3416666666667 158.60867000196862 L 465.0083333333333 168.10960359586 L 466.675 160.86521306997204 L 468.3416666666667 160.99149959090835 L 470.0083333333333 147.38764646864811 L 471.675 178.05107924505944 L 473.3416666666667 163.45700828221587 L 475.0083333333333 126.88581450857696 L 476.675 112.5864263682851 L 478.3416666666667 138.981758089786 L 480.0083333333333 174.9829385596081 L 481.67499999999995 177.36004765511765 L 483.3416666666667 190.9964925780774 L 485.0083333333333 165.31357868983415 L 486.67499999999995 162.55267509279676 L 488.3416666666667 130.5313043220002 L 490.0083333333333 162.5230103836079 L 491.67499999999995 86.00270911284451 L 493.3416666666667 154.07522944807337 L 495.0083333333333 164.87472860487185 L 496.67499999999995 164.61601201875777 L 498.3416666666667 186.06442166305393 L 500.0083333333333 191.62026676737995 L 501.67499999999995 183.96179343376068 L 503.34166666666664 168.48630950766278 L 505.0083333333333 164.63603206181594 L 506.67499999999995 152.14890858017634 L 508.34166666666664 147.95919696536336 L 510.0083333333334 165.5577284962009 L 511.675 161.65141545827188 L 513.3416666666667 172.2841474507662 L 515.0083333333333 173.85907652906852 L 516.675 155.37607450537388 L 518.3416666666667 90.90772553911688 L 520.0083333333333 121.28608334301563 L 521.675 163.44271914164995 L 523.3416666666667 115.61684937374451 L 525.0083333333333 152.98610411429812 L 526.675 146.17373487654226 L 528.3416666666667 147.11683397110102 L 530.0083333333333 153.94470151815023 L 531.675 150.83239896528283 L 533.3416666666667 148.10289655748377 L 535.0083333333333 166.1586386873566 L 536.675 166.7576406274351 L 538.3416666666667 175.98847064343911 L 540.0083333333333 167.20476377367854 L 541.675 165.79029886674235 L 543.3416666666667 180.06428868801206 L 545.0083333333333 171.09451969050554 L 546.675 173.11164036736076 L 548.3416666666667 176.74110407744365" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="td48e734624474efcb87167e2381ad671"><g class="toyplot-Series"><path d="M 50.00833333333333 157.61751235882417 L 51.675000000000004 160.80954863779743 L 53.34166666666667 168.36707269325933 L 55.00833333333333 160.34132621571865 L 56.675000000000004 135.49662953160328 L 58.34166666666667 168.82132470049123 L 60.00833333333333 166.82116599195237 L 61.675000000000004 169.8185785919096 L 63.34166666666667 157.60813930717632 L 65.00833333333333 152.3161317816913 L 66.675 182.28312783846545 L 68.34166666666667 176.44514799213536 L 70.00833333333333 171.861918384167 L 71.67500000000001 95.2703951450427 L 73.34166666666667 155.07842601099009 L 75.00833333333333 169.62745875519985 L 76.675 166.93148145110925 L 78.34166666666667 165.07591716507207 L 80.00833333333333 179.14007154820206 L 81.675 156.77084167070538 L 83.34166666666667 153.0834455344384 L 85.00833333333334 158.83542688058796 L 86.675 160.64025198743295 L 88.34166666666667 143.9924886653883 L 90.00833333333333 153.6526672865372 L 91.67499999999998 138.53222979084103 L 93.34166666666667 150.09070085959675 L 95.00833333333333 174.69514362702068 L 96.675 175.79955955322274 L 98.34166666666667 165.02069251800526 L 100.00833333333333 168.5552339901273 L 101.675 150.63948368815832 L 103.34166666666667 158.13383225183026 L 105.00833333333333 171.8162974335887 L 106.675 172.83281909297267 L 108.34166666666667 176.26001573679366 L 110.00833333333333 171.33364256295772 L 111.67500000000001 166.0969107164252 L 113.34166666666667 194.66778981863413 L 115.00833333333334 174.62701912670715 L 116.67500000000001 175.11930241883957 L 118.34166666666667 188.4565793644372 L 120.00833333333334 168.38347368852988 L 121.67500000000001 132.2715695804073 L 123.34166666666667 149.6379977778331 L 125.00833333333333 141.0738682562916 L 126.67499999999998 153.23893189990076 L 128.3416666666667 170.47892970787743 L 130.00833333333333 186.37818924624594 L 131.675 168.67309062871328 L 133.34166666666667 183.66196746856457 L 135.00833333333333 184.2875774951673 L 136.675 159.1364097763706 L 138.34166666666667 138.33072273539926 L 140.00833333333333 148.10049685831274 L 141.675 163.50491392017113 L 143.34166666666667 148.86007443631013 L 145.00833333333333 136.13815907115767 L 146.675 134.63459909575778 L 148.34166666666667 155.45198605615766 L 150.00833333333333 147.37332440794717 L 151.675 160.7367116637424 L 153.34166666666667 164.2707440938839 L 155.00833333333333 149.8245498508278 L 156.675 174.99462131001746 L 158.34166666666667 147.67609947656808 L 160.00833333333333 175.19419443248484 L 161.675 156.93775413576506 L 163.34166666666667 186.34099780921653 L 165.00833333333333 148.11453484649968 L 166.675 176.33766195249228 L 168.34166666666667 163.8562529590729 L 170.00833333333333 139.32637228305254 L 171.675 169.86826141287244 L 173.34166666666667 179.86669970458067 L 175.00833333333333 176.27620029597992 L 176.675 186.1721563518806 L 178.34166666666664 160.9630045855541 L 180.00833333333333 137.6177942642556 L 181.67499999999998 145.7346745493689 L 183.34166666666667 134.89740183492233 L 185.00833333333335 173.6796245067837 L 186.675 144.37588029835916 L 188.34166666666667 158.01517899835244 L 190.00833333333335 120.35397587590292 L 191.675 126.36692220293817 L 193.34166666666667 112.60564688490521 L 195.00833333333333 170.374318198418 L 196.675 169.39007516856864 L 198.34166666666667 170.50397826500898 L 200.00833333333333 177.79077629234172 L 201.675 174.44796372125364 L 203.34166666666664 119.34332782593194 L 205.00833333333333 129.07721292582465 L 206.675 175.64301386686083 L 208.34166666666664 182.00984882037852 L 210.00833333333333 172.25588876843617 L 211.675 158.05641530151593 L 213.34166666666664 174.34663196222763 L 215.00833333333335 178.80249151734702 L 216.675 178.51357868187978 L 218.34166666666667 154.94589665661616 L 220.00833333333335 169.41356798799677 L 221.675 172.3424294242102 L 223.34166666666667 184.0967199513588 L 225.00833333333333 172.91466820495364 L 226.675 157.7008295922082 L 228.34166666666667 164.9669830259523 L 230.00833333333333 170.65265896859285 L 231.675 177.86261152388596 L 233.34166666666664 167.84615046676433 L 235.00833333333333 164.90785746262046 L 236.675 165.98465955077648 L 238.34166666666664 165.94393153223626 L 240.00833333333333 153.59303093354455 L 241.675 164.02536264758558 L 243.34166666666664 172.17963320108282 L 245.00833333333335 177.03772868759827 L 246.675 157.81052217230908 L 248.34166666666667 157.6846406020111 L 250.00833333333335 126.22027156876078 L 251.675 147.96980601246963 L 253.34166666666667 53.762370396228455 L 255.00833333333333 123.91881622073754 L 256.675 170.48696968224758 L 258.3416666666667 144.3217619965015 L 260.0083333333333 159.04865517593558 L 261.675 164.53349995236124 L 263.3416666666667 178.49323455692638 L 265.0083333333333 146.8060916948046 L 266.675 125.25732342778154 L 268.34166666666664 151.8851427242863 L 270.0083333333333 134.03341326229088 L 271.675 140.96547347696847 L 273.34166666666664 110.97904282878724 L 275.0083333333333 149.5645241921955 L 276.67499999999995 68.36398470024183 L 278.3416666666667 155.4189990442414 L 280.0083333333333 148.12389745645933 L 281.675 137.91588942858274 L 283.3416666666667 117.54089155372519 L 285.0083333333333 167.42857283109458 L 286.67499999999995 142.66047101809275 L 288.3416666666667 158.9763329423602 L 290.0083333333333 160.68271287277443 L 291.67499999999995 170.60948328777621 L 293.3416666666667 175.35921737088583 L 295.0083333333333 182.43309351305953 L 296.675 182.61329684949402 L 298.3416666666667 183.58911995789282 L 300.0083333333333 178.9106404907096 L 301.67499999999995 122.97271177994286 L 303.3416666666667 111.51272635858473 L 305.0083333333333 51.84071566182395 L 306.67499999999995 112.3869192815087 L 308.3416666666667 157.15056732815054 L 310.0083333333333 159.29438525257046 L 311.67499999999995 132.39737912089637 L 313.34166666666664 130.18859971519 L 315.0083333333333 142.79702295038587 L 316.67499999999995 79.7749671432561 L 318.34166666666664 152.78683849308158 L 320.0083333333333 155.2122336976471 L 321.67499999999995 148.23160138758163 L 323.34166666666664 162.62650440034864 L 325.0083333333334 137.1157144055589 L 326.675 124.92931223867981 L 328.3416666666667 140.60006713298515 L 330.0083333333334 175.9198807794359 L 331.675 132.57749625163507 L 333.3416666666667 109.25392593588992 L 335.0083333333333 150.52250526574167 L 336.675 153.10611314084264 L 338.3416666666667 171.74988188947776 L 340.0083333333333 174.1259263819639 L 341.675 148.0528378053925 L 343.3416666666667 165.53155811059153 L 345.0083333333333 159.40586222810552 L 346.675 155.75923246428636 L 348.3416666666667 147.71275314898858 L 350.0083333333333 115.81294174817822 L 351.675 150.99168666207004 L 353.3416666666667 138.40656436939526 L 355.0083333333333 144.24345918788822 L 356.67499999999995 147.0850264576307 L 358.3416666666667 187.9565822923554 L 360.0083333333333 165.42250607910313 L 361.67499999999995 112.46524238535216 L 363.3416666666667 184.35561388162031 L 365.0083333333333 181.2413322574157 L 366.67499999999995 151.8043608055542 L 368.3416666666667 166.30734944910694 L 370.0083333333333 162.92627923659313 L 371.67499999999995 149.37491380478778 L 373.3416666666667 166.80837854923857 L 375.0083333333333 175.02383194026578 L 376.67499999999995 177.27968311613034 L 378.34166666666664 177.2905618444995 L 380.0083333333333 169.9555093879853 L 381.67499999999995 164.84334335740897 L 383.34166666666664 163.2073040231581 L 385.0083333333334 173.16070909689347 L 386.675 162.74142083531456 L 388.3416666666667 181.7232528089127 L 390.0083333333334 149.47236854954045 L 391.675 165.3361910658875 L 393.3416666666667 124.0490695154829 L 395.0083333333333 141.81829110010028 L 396.675 129.15437150396014 L 398.3416666666667 153.1634337638648 L 400.0083333333333 136.02320186640844 L 401.675 128.46415512834523 L 403.3416666666667 165.38739364950115 L 405.0083333333333 166.56880138944808 L 406.675 154.86737951569614 L 408.3416666666667 135.6957138020474 L 410.0083333333333 177.6418226772962 L 411.675 150.88200050243483 L 413.3416666666667 147.07426339664826 L 415.0083333333333 103.84748990095346 L 416.67499999999995 162.6822637387199 L 418.3416666666667 121.83478790993875 L 420.0083333333333 144.06980349099834 L 421.67499999999995 144.16782270415342 L 423.3416666666667 171.91631861053526 L 425.0083333333333 167.71327862734816 L 426.67499999999995 187.97840676094603 L 428.3416666666667 182.19278280907238 L 430.0083333333333 178.78971492875576 L 431.67499999999995 177.19793521097014 L 433.3416666666667 155.58384819939397 L 435.0083333333333 172.15196724118857 L 436.67499999999995 177.70202147715952 L 438.34166666666664 165.9893392693348 L 440.0083333333333 193.04204131290084 L 441.67499999999995 165.15120430183293 L 443.34166666666664 164.26007789377704 L 445.0083333333333 181.45189723761465 L 446.67499999999995 173.64493370437728 L 448.34166666666664 178.3326583570787 L 450.0083333333334 174.04835053757193 L 451.675 160.31905576447502 L 453.3416666666667 164.24667135008454 L 455.0083333333334 135.71975590180247 L 456.675 165.47962713853036 L 458.3416666666667 162.82322288749228 L 460.0083333333333 158.57122394728867 L 461.675 148.18344099033516 L 463.3416666666667 158.0875637941603 L 465.0083333333333 87.89216060522958 L 466.675 127.71231690248514 L 468.3416666666667 121.54773680844882 L 470.0083333333333 170.91712396752342 L 471.675 187.6547337088999 L 473.3416666666667 184.71289182125844 L 475.0083333333333 164.10400021721745 L 476.675 164.6979408344125 L 478.3416666666667 163.46683237702064 L 480.0083333333333 170.46142411370022 L 481.67499999999995 157.0708943472917 L 483.3416666666667 137.20173618324242 L 485.0083333333333 144.58297642088175 L 486.67499999999995 172.72468339196766 L 488.3416666666667 167.02309517747022 L 490.0083333333333 143.76591487746433 L 491.67499999999995 138.94316133927933 L 493.3416666666667 115.8784801019934 L 495.0083333333333 161.18868108518345 L 496.67499999999995 179.23000150334036 L 498.3416666666667 170.8091508904999 L 500.0083333333333 177.99416327979364 L 501.67499999999995 168.03010605125266 L 503.34166666666664 161.2602603493868 L 505.0083333333333 173.30880929596734 L 506.67499999999995 172.25953966533405 L 508.34166666666664 172.56098674343545 L 510.0083333333334 180.5125755628143 L 511.675 151.69047859088934 L 513.3416666666667 156.18354274030708 L 515.0083333333333 160.84900012791536 L 516.675 137.71301117223396 L 518.3416666666667 169.55383995154693 L 520.0083333333333 164.674351211805 L 521.675 153.47390492491866 L 523.3416666666667 128.29427543358796 L 525.0083333333333 157.45209644561584 L 526.675 141.84497523305927 L 528.3416666666667 131.04513076424382 L 530.0083333333333 132.90857506392152 L 531.675 168.0878867769933 L 533.3416666666667 169.97117190173324 L 535.0083333333333 185.62834941691412 L 536.675 174.89532661080625 L 538.3416666666667 132.90144686421445 L 540.0083333333333 149.75952199160668 L 541.675 109.46135122323965 L 543.3416666666667 103.1494882692815 L 545.0083333333333 158.87745495985232 L 546.675 111.44803873941412 L 548.3416666666667 152.1466750498154" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta66c81ca71ff43bf8fbca89648a3fe29"><g class="toyplot-Series"><path d="M 50.00833333333333 168.11499553311901 L 51.675000000000004 149.2128167102162 L 53.34166666666667 179.58404148896344 L 55.00833333333333 140.34484561998875 L 56.675000000000004 171.1028687087302 L 58.34166666666667 176.18274809351794 L 60.00833333333333 170.04741147881617 L 61.675000000000004 173.38129462378743 L 63.34166666666667 156.38081481278553 L 65.00833333333333 151.7456485124917 L 66.675 186.03389013695025 L 68.34166666666667 166.31981815925246 L 70.00833333333333 168.59547785867954 L 71.67500000000001 172.98622164972977 L 73.34166666666667 158.98039643461735 L 75.00833333333333 126.62008094476808 L 76.675 165.11082920015292 L 78.34166666666667 161.17267072149664 L 80.00833333333333 167.690874246796 L 81.675 174.48727655121684 L 83.34166666666667 170.20621171130907 L 85.00833333333334 160.77403904953053 L 86.675 168.11268707177823 L 88.34166666666667 142.95453123191623 L 90.00833333333333 151.4313889699211 L 91.67499999999998 173.41189311650922 L 93.34166666666667 167.41426289485054 L 95.00833333333333 127.94586160472114 L 96.675 134.14387824437082 L 98.34166666666667 154.20440828020904 L 100.00833333333333 161.85861125548908 L 101.675 170.36450911005377 L 103.34166666666667 168.3317715816159 L 105.00833333333333 127.97825844102154 L 106.675 170.54396012335872 L 108.34166666666667 184.34310929440377 L 110.00833333333333 183.6253477898186 L 111.67500000000001 79.24742106244403 L 113.34166666666667 144.59064053351614 L 115.00833333333334 154.4259926506379 L 116.67500000000001 147.3179671972973 L 118.34166666666667 183.38091781649 L 120.00833333333334 161.04698723024185 L 121.67500000000001 153.84783707936626 L 123.34166666666667 125.77786960184967 L 125.00833333333333 144.5581928806665 L 126.67499999999998 142.07318601069696 L 128.3416666666667 153.75233465357644 L 130.00833333333333 187.67770226470756 L 131.675 181.53884608009676 L 133.34166666666667 179.99600345832428 L 135.00833333333333 175.05791030666896 L 136.675 181.56984359810133 L 138.34166666666667 160.30348472851134 L 140.00833333333333 156.5327149296196 L 141.675 173.04988983436039 L 143.34166666666667 166.67811814147714 L 145.00833333333333 149.31075513940493 L 146.675 151.42022454624262 L 148.34166666666667 120.007001148889 L 150.00833333333333 155.21889988744203 L 151.675 160.1075830633917 L 153.34166666666667 163.49139438753383 L 155.00833333333333 159.81893601919802 L 156.675 156.9830507660773 L 158.34166666666667 165.62199822124614 L 160.00833333333333 148.2433179763939 L 161.675 151.53587565462982 L 163.34166666666667 181.13232760175845 L 165.00833333333333 174.34821007810822 L 166.675 190.111740700559 L 168.34166666666667 166.18948816882434 L 170.00833333333333 165.15912610649337 L 171.675 151.4734010755415 L 173.34166666666667 133.85191061922288 L 175.00833333333333 102.12165782620005 L 176.675 139.90628889845098 L 178.34166666666664 149.96762848311755 L 180.00833333333333 185.40917929963481 L 181.67499999999998 137.98634447163246 L 183.34166666666667 142.98258736303703 L 185.00833333333335 130.45898068599493 L 186.675 160.31173123871582 L 188.34166666666667 169.26874305197293 L 190.00833333333335 172.0104101741771 L 191.675 157.71929816525565 L 193.34166666666667 155.79464160017048 L 195.00833333333333 170.06770271119004 L 196.675 143.18967095753882 L 198.34166666666667 158.52966147761217 L 200.00833333333333 142.82546738201367 L 201.675 175.11925012112795 L 203.34166666666664 162.7346420767084 L 205.00833333333333 169.15512441473692 L 206.675 153.78682156969694 L 208.34166666666664 165.77722683927828 L 210.00833333333333 142.12891116198844 L 211.675 162.33175316651392 L 213.34166666666664 155.36308296570564 L 215.00833333333335 158.69937655631674 L 216.675 178.53231973935178 L 218.34166666666667 176.73418814178362 L 220.00833333333335 161.54173010264162 L 221.675 161.28101260523766 L 223.34166666666667 140.31079987703006 L 225.00833333333333 152.97094086091784 L 226.675 162.4506280967729 L 228.34166666666667 164.12820770023387 L 230.00833333333333 165.91506109485456 L 231.675 174.61224664692247 L 233.34166666666664 138.30993136500223 L 235.00833333333333 150.6135853208642 L 236.675 172.2679125657779 L 238.34166666666664 144.33646410548505 L 240.00833333333333 166.72239999398346 L 241.675 162.95521908742717 L 243.34166666666664 139.2494688938712 L 245.00833333333335 143.1446734966738 L 246.675 106.81290322045996 L 248.34166666666667 109.76772982920656 L 250.00833333333335 68.62559682546804 L 251.675 144.80807766834616 L 253.34166666666667 149.46912842878038 L 255.00833333333333 140.04325145639842 L 256.675 164.4571405529773 L 258.3416666666667 142.25236021924843 L 260.0083333333333 162.34329491153778 L 261.675 162.82922227039933 L 263.3416666666667 172.76250426717078 L 265.0083333333333 156.97876328971947 L 266.675 152.34774331897853 L 268.34166666666664 155.58855617979663 L 270.0083333333333 184.02619155093538 L 271.675 182.39804509967496 L 273.34166666666664 144.98806644782428 L 275.0083333333333 97.01305644483307 L 276.67499999999995 153.9560972864474 L 278.3416666666667 152.81008698351368 L 280.0083333333333 131.9328039809721 L 281.675 174.63034061316634 L 283.3416666666667 163.01343761007027 L 285.0083333333333 182.84979578116597 L 286.67499999999995 149.47532807550334 L 288.3416666666667 146.8616003959258 L 290.0083333333333 148.23876107863563 L 291.67499999999995 168.60721628422607 L 293.3416666666667 152.5029225451436 L 295.0083333333333 181.25957412935608 L 296.675 161.28361711168247 L 298.3416666666667 179.15769969908584 L 300.0083333333333 168.99160545647308 L 301.67499999999995 105.49337138666722 L 303.3416666666667 157.43203344181165 L 305.0083333333333 157.90031221711126 L 306.67499999999995 170.2983274134876 L 308.3416666666667 170.26682355106274 L 310.0083333333333 163.61452039700873 L 311.67499999999995 171.15265951846166 L 313.34166666666664 160.19214083822337 L 315.0083333333333 146.1534131673677 L 316.67499999999995 144.39091897062116 L 318.34166666666664 138.7735171070325 L 320.0083333333333 180.94741282485404 L 321.67499999999995 170.63302712532067 L 323.34166666666664 147.4300898618621 L 325.0083333333334 170.28793421456743 L 326.675 158.7589034492942 L 328.3416666666667 153.8738489267152 L 330.0083333333334 163.4690832351635 L 331.675 125.41641632841764 L 333.3416666666667 175.5741916736847 L 335.0083333333333 157.38304942576175 L 336.675 166.96198052392444 L 338.3416666666667 155.7912261859854 L 340.0083333333333 164.5609474277184 L 341.675 162.72617860861433 L 343.3416666666667 164.06120259281374 L 345.0083333333333 118.87758369644413 L 346.675 142.6599750940805 L 348.3416666666667 169.52863537507804 L 350.0083333333333 172.24605644436454 L 351.675 173.30112509938198 L 353.3416666666667 170.31830393974576 L 355.0083333333333 154.79514904433145 L 356.67499999999995 111.83599391942423 L 358.3416666666667 109.52568738114664 L 360.0083333333333 136.3470039612427 L 361.67499999999995 150.00051343132262 L 363.3416666666667 130.30437759153742 L 365.0083333333333 155.13488446435585 L 366.67499999999995 174.34985476791073 L 368.3416666666667 144.05939487399937 L 370.0083333333333 135.65837361993056 L 371.67499999999995 140.57270742111592 L 373.3416666666667 121.88098889888538 L 375.0083333333333 160.38209970366907 L 376.67499999999995 133.73588603490106 L 378.34166666666664 96.41853967275446 L 380.0083333333333 155.4743762515782 L 381.67499999999995 158.16562708837768 L 383.34166666666664 160.36473269081944 L 385.0083333333334 174.6804639465675 L 386.675 142.95764876674139 L 388.3416666666667 175.29949829202639 L 390.0083333333334 133.57869897380155 L 391.675 166.21540533823105 L 393.3416666666667 169.16393738725344 L 395.0083333333333 169.93702981174874 L 396.675 159.80246903045375 L 398.3416666666667 150.65552277977616 L 400.0083333333333 144.17861525244993 L 401.675 136.22172724963684 L 403.3416666666667 179.41616955449393 L 405.0083333333333 174.24076536532894 L 406.675 160.51873374898526 L 408.3416666666667 135.37977503172735 L 410.0083333333333 133.5747651313278 L 411.675 157.9791595407495 L 413.3416666666667 127.71068165878994 L 415.0083333333333 174.62321593810788 L 416.67499999999995 143.9715614362215 L 418.3416666666667 167.3478718791078 L 420.0083333333333 168.78333141878022 L 421.67499999999995 155.93401819286456 L 423.3416666666667 157.72287108303195 L 425.0083333333333 145.81906253643197 L 426.67499999999995 176.86546764525582 L 428.3416666666667 172.37089522919547 L 430.0083333333333 182.87468239372447 L 431.67499999999995 164.33698049374104 L 433.3416666666667 122.26350426869888 L 435.0083333333333 149.2868008852166 L 436.67499999999995 159.58609869647074 L 438.34166666666664 171.06844376165427 L 440.0083333333333 153.6263884873213 L 441.67499999999995 118.92626144491334 L 443.34166666666664 149.83804275129611 L 445.0083333333333 162.66170233017314 L 446.67499999999995 132.56905585015676 L 448.34166666666664 174.2680093964309 L 450.0083333333334 139.99519254909134 L 451.675 152.4637728658443 L 453.3416666666667 146.5915326949552 L 455.0083333333334 144.18730624830033 L 456.675 120.92813553034115 L 458.3416666666667 165.1493609856469 L 460.0083333333333 146.05837860846137 L 461.675 81.15554163886134 L 463.3416666666667 148.97577019620013 L 465.0083333333333 133.34348219739223 L 466.675 145.08900534670732 L 468.3416666666667 147.477034628037 L 470.0083333333333 158.7051003988378 L 471.675 166.29612139005258 L 473.3416666666667 174.78441314767187 L 475.0083333333333 165.05844721070483 L 476.675 169.31579372812246 L 478.3416666666667 176.02762063778113 L 480.0083333333333 101.88983376625305 L 481.67499999999995 172.99427224562038 L 483.3416666666667 107.82889563268773 L 485.0083333333333 68.5171289880136 L 486.67499999999995 134.11980024402465 L 488.3416666666667 120.28601315187751 L 490.0083333333333 142.6304184744439 L 491.67499999999995 161.06412451159187 L 493.3416666666667 169.77902541550029 L 495.0083333333333 164.3632702348536 L 496.67499999999995 144.74543540412952 L 498.3416666666667 157.69346203557893 L 500.0083333333333 176.87130427801304 L 501.67499999999995 167.61465302916616 L 503.34166666666664 158.16706931344342 L 505.0083333333333 110.69481341540846 L 506.67499999999995 135.08024849243992 L 508.34166666666664 136.9231208528319 L 510.0083333333334 93.23708807077338 L 511.675 63.416474002320655 L 513.3416666666667 91.25931059980668 L 515.0083333333333 141.52930765031678 L 516.675 131.4466214274198 L 518.3416666666667 160.2822135637408 L 520.0083333333333 182.00962317072515 L 521.675 179.1701101200492 L 523.3416666666667 166.51074544062408 L 525.0083333333333 147.53261955420044 L 526.675 148.88821787750294 L 528.3416666666667 137.68788094447018 L 530.0083333333333 187.8667499900271 L 531.675 180.36815962212447 L 533.3416666666667 166.38216591844906 L 535.0083333333333 144.9756251696786 L 536.675 174.32294069055857 L 538.3416666666667 187.58310849569716 L 540.0083333333333 145.70997194715383 L 541.675 131.65014235237518 L 543.3416666666667 162.12793730190612 L 545.0083333333333 162.43959922425233 L 546.675 178.16744074031237 L 548.3416666666667 151.64941161311856" style="stroke:rgb(27.5%,51%,70.6%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t98453bb11e7e4625a407241e68b80ae3"><g class="toyplot-Series"><path d="M 50.00833333333333 157.53224240256753 L 51.675000000000004 163.4931373264216 L 53.34166666666667 160.22876855857828 L 55.00833333333333 153.90425299772284 L 56.675000000000004 144.56020099729056 L 58.34166666666667 144.8855970088823 L 60.00833333333333 145.4261165688177 L 61.675000000000004 151.92214916318989 L 63.34166666666667 126.90076817135422 L 65.00833333333333 155.10159007192811 L 66.675 158.27811254391048 L 68.34166666666667 150.97485159833053 L 70.00833333333333 190.88503695103375 L 71.67500000000001 144.98975714990638 L 73.34166666666667 152.68306131230543 L 75.00833333333333 177.521766011598 L 76.675 184.2725399158557 L 78.34166666666667 177.01583199515957 L 80.00833333333333 133.1766475094029 L 81.675 158.6004812508108 L 83.34166666666667 166.544866140953 L 85.00833333333334 167.71330097658773 L 86.675 95.91048181606527 L 88.34166666666667 141.66206898074597 L 90.00833333333333 129.00359273092113 L 91.67499999999998 152.92524621261128 L 93.34166666666667 148.155684247458 L 95.00833333333333 164.8070451248219 L 96.675 86.87698878806086 L 98.34166666666667 179.68672638055287 L 100.00833333333333 160.41863481174983 L 101.675 159.94103626851944 L 103.34166666666667 178.8371035274009 L 105.00833333333333 176.54636138482218 L 106.675 175.8683297188166 L 108.34166666666667 165.4756868421385 L 110.00833333333333 163.67830725522728 L 111.67500000000001 168.88504368541618 L 113.34166666666667 155.71059675957767 L 115.00833333333334 163.80324880605767 L 116.67500000000001 118.51358736310661 L 118.34166666666667 130.36525961730607 L 120.00833333333334 154.89176458983547 L 121.67500000000001 156.12247227541437 L 123.34166666666667 179.8749894172845 L 125.00833333333333 159.96391479367216 L 126.67499999999998 150.8058648231126 L 128.3416666666667 175.0405970232632 L 130.00833333333333 169.2763226883652 L 131.675 182.27440123554146 L 133.34166666666667 149.99703366411336 L 135.00833333333333 161.16022478352323 L 136.675 91.82543791568187 L 138.34166666666667 142.86213719709642 L 140.00833333333333 173.2824487310935 L 141.675 138.66740624932416 L 143.34166666666667 137.58143012680236 L 145.00833333333333 150.34018068442174 L 146.675 129.97521103002714 L 148.34166666666667 144.74006959384465 L 150.00833333333333 144.8534354582191 L 151.675 124.39548867373065 L 153.34166666666667 152.50552918317393 L 155.00833333333333 155.26548369223715 L 156.675 148.4785542100572 L 158.34166666666667 178.97464846344528 L 160.00833333333333 179.4820408551609 L 161.675 133.74164333064317 L 163.34166666666667 146.3343112239764 L 165.00833333333333 192.87432574881893 L 166.675 167.21807522229355 L 168.34166666666667 136.69112896246497 L 170.00833333333333 183.965549210467 L 171.675 196.43853804207737 L 173.34166666666667 179.31215076388818 L 175.00833333333333 177.93309857628356 L 176.675 170.93420303255644 L 178.34166666666664 150.0503313478148 L 180.00833333333333 142.10989891218168 L 181.67499999999998 131.03898076255854 L 183.34166666666667 164.10321955735498 L 185.00833333333335 147.54565168376357 L 186.675 159.57112250385032 L 188.34166666666667 160.57879595803644 L 190.00833333333335 166.41162480089267 L 191.675 101.9158669313466 L 193.34166666666667 141.25807874500282 L 195.00833333333333 140.33910695870284 L 196.675 146.3739029267811 L 198.34166666666667 147.75810955264265 L 200.00833333333333 147.66525210560962 L 201.675 173.40803146661142 L 203.34166666666664 179.7852860083886 L 205.00833333333333 182.8619545000721 L 206.675 165.74328781219177 L 208.34166666666664 164.44005225348656 L 210.00833333333333 170.67062863643656 L 211.675 169.30040929064228 L 213.34166666666664 139.56020612951144 L 215.00833333333335 141.17980994047042 L 216.675 131.23787323150594 L 218.34166666666667 135.52029885325317 L 220.00833333333335 164.17736367099306 L 221.675 142.4975159686832 L 223.34166666666667 123.80408026884204 L 225.00833333333333 111.66521811216441 L 226.675 133.70265609412564 L 228.34166666666667 138.8193675516576 L 230.00833333333333 154.22543390224868 L 231.675 174.17098040815708 L 233.34166666666664 139.34865494427817 L 235.00833333333333 155.5682951713322 L 236.675 165.7213462868054 L 238.34166666666664 126.25820773302958 L 240.00833333333333 156.6869770034 L 241.675 148.41643655725446 L 243.34166666666664 85.06398096326399 L 245.00833333333335 117.7885749115091 L 246.675 145.96860776564478 L 248.34166666666667 125.6982014401376 L 250.00833333333335 166.85656488613296 L 251.675 169.955855646456 L 253.34166666666667 163.9029356347076 L 255.00833333333333 132.1630941359046 L 256.675 154.34059559225594 L 258.3416666666667 128.35456859652706 L 260.0083333333333 169.53486384968758 L 261.675 162.90555170980787 L 263.3416666666667 125.59348293730052 L 265.0083333333333 128.8082510360435 L 266.675 121.42077728140038 L 268.34166666666664 112.23310443925317 L 270.0083333333333 136.76825619919697 L 271.675 156.8775866246206 L 273.34166666666664 152.720656876332 L 275.0083333333333 159.0682232171258 L 276.67499999999995 160.61730066874628 L 278.3416666666667 172.8652076794166 L 280.0083333333333 174.02528593169302 L 281.675 134.5516603476058 L 283.3416666666667 184.017248984644 L 285.0083333333333 168.4774462992455 L 286.67499999999995 184.9973646347617 L 288.3416666666667 184.17172572013257 L 290.0083333333333 179.72676283690194 L 291.67499999999995 188.26376055252624 L 293.3416666666667 189.07026475169374 L 295.0083333333333 174.11553904050544 L 296.675 172.94391729895622 L 298.3416666666667 163.36938256788127 L 300.0083333333333 122.93106143744328 L 301.67499999999995 162.85485736371868 L 303.3416666666667 154.32399550381325 L 305.0083333333333 129.4005059694335 L 306.67499999999995 168.1211206520198 L 308.3416666666667 185.497159599438 L 310.0083333333333 171.98390752229292 L 311.67499999999995 185.1051398974887 L 313.34166666666664 166.71161759973393 L 315.0083333333333 177.84548424207955 L 316.67499999999995 178.56564639266296 L 318.34166666666664 194.3549696905655 L 320.0083333333333 183.10645918731433 L 321.67499999999995 179.42720216952844 L 323.34166666666664 158.36621823876206 L 325.0083333333334 175.45005321490254 L 326.675 138.6301134941565 L 328.3416666666667 163.61269991053118 L 330.0083333333334 185.61128292322178 L 331.675 165.49769969195546 L 333.3416666666667 165.57105196408014 L 335.0083333333333 153.98874664401686 L 336.675 126.28009085211224 L 338.3416666666667 101.79927902904632 L 340.0083333333333 113.10456825958309 L 341.675 155.65583399481127 L 343.3416666666667 136.54402687251746 L 345.0083333333333 166.65405088916262 L 346.675 173.85342658069527 L 348.3416666666667 152.53577210099525 L 350.0083333333333 143.4058182273182 L 351.675 149.12756698599725 L 353.3416666666667 155.43944277002433 L 355.0083333333333 133.04819738500674 L 356.67499999999995 149.04726595679898 L 358.3416666666667 150.96051054032384 L 360.0083333333333 115.40699494078072 L 361.67499999999995 161.42790976320836 L 363.3416666666667 137.216466933097 L 365.0083333333333 180.96066615500519 L 366.67499999999995 137.2167335652749 L 368.3416666666667 152.88890701308395 L 370.0083333333333 111.41987963301017 L 371.67499999999995 142.10592928586755 L 373.3416666666667 131.5950909002088 L 375.0083333333333 100.36359813543463 L 376.67499999999995 160.04212604833873 L 378.34166666666664 181.69559758083457 L 380.0083333333333 178.31856779944977 L 381.67499999999995 183.90713163764374 L 383.34166666666664 174.46548756302994 L 385.0083333333334 176.87714193190007 L 386.675 145.09877186303981 L 388.3416666666667 139.3081973660609 L 390.0083333333334 179.97908185711265 L 391.675 168.91876234681502 L 393.3416666666667 182.78809060090182 L 395.0083333333333 175.51395311766987 L 396.675 168.86196422220328 L 398.3416666666667 171.31113763555453 L 400.0083333333333 180.599657181241 L 401.675 114.3890288970079 L 403.3416666666667 132.51137229394334 L 405.0083333333333 149.19604384810577 L 406.675 151.94911957421527 L 408.3416666666667 143.89053825454263 L 410.0083333333333 145.62882039552835 L 411.675 162.18784869416484 L 413.3416666666667 175.6649802737908 L 415.0083333333333 147.3560095844572 L 416.67499999999995 144.39451887822793 L 418.3416666666667 167.83690464895338 L 420.0083333333333 161.36809983094906 L 421.67499999999995 133.79314158446857 L 423.3416666666667 154.73644167742924 L 425.0083333333333 121.81523396313389 L 426.67499999999995 156.85427715093155 L 428.3416666666667 148.04253927988432 L 430.0083333333333 123.93745986406182 L 431.67499999999995 151.3593555502165 L 433.3416666666667 172.34329115536107 L 435.0083333333333 185.1614293694843 L 436.67499999999995 182.72012938225276 L 438.34166666666664 185.77209564022627 L 440.0083333333333 155.2452678831853 L 441.67499999999995 162.85917638455888 L 443.34166666666664 176.10564496943152 L 445.0083333333333 150.41294622588853 L 446.67499999999995 181.23876116237668 L 448.34166666666664 151.02464293698623 L 450.0083333333334 136.46885935733496 L 451.675 176.79367316072702 L 453.3416666666667 188.0758293665736 L 455.0083333333334 174.3607967071989 L 456.675 139.86355400736454 L 458.3416666666667 116.02224446083349 L 460.0083333333333 154.75389202293556 L 461.675 158.53381886968964 L 463.3416666666667 183.72860961135333 L 465.0083333333333 148.09933721941724 L 466.675 168.65920342887884 L 468.3416666666667 174.48621650361306 L 470.0083333333333 155.1038880637784 L 471.675 145.46918462642543 L 473.3416666666667 186.06853371780971 L 475.0083333333333 166.40715645352697 L 476.675 170.1789348557666 L 478.3416666666667 169.28487453384557 L 480.0083333333333 171.84620559341556 L 481.67499999999995 131.34577521361052 L 483.3416666666667 155.75483178198485 L 485.0083333333333 169.78947093689706 L 486.67499999999995 175.04466358431085 L 488.3416666666667 139.80616300917737 L 490.0083333333333 161.50709359027084 L 491.67499999999995 174.573459897553 L 493.3416666666667 165.79002298250882 L 495.0083333333333 172.4031363666 L 496.67499999999995 163.34770305629647 L 498.3416666666667 148.05863623766544 L 500.0083333333333 137.75418685762963 L 501.67499999999995 167.84820662822284 L 503.34166666666664 159.67503892229584 L 505.0083333333333 161.14088376714955 L 506.67499999999995 158.59751362045984 L 508.34166666666664 167.7054814743919 L 510.0083333333334 146.17945523522036 L 511.675 128.54418107206146 L 513.3416666666667 152.5091625909094 L 515.0083333333333 110.27971671248947 L 516.675 133.9166145752577 L 518.3416666666667 54.427273983685744 L 520.0083333333333 172.6114667574726 L 521.675 157.12861130848464 L 523.3416666666667 121.35221752763394 L 525.0083333333333 173.57974007597664 L 526.675 158.8865076200907 L 528.3416666666667 145.88915402673192 L 530.0083333333333 140.53179028101 L 531.675 163.41024484129724 L 533.3416666666667 179.6806881053221 L 535.0083333333333 172.53934255308837 L 536.675 169.94897117545688 L 538.3416666666667 165.39001255968796 L 540.0083333333333 171.06522080428135 L 541.675 193.3454322599436 L 543.3416666666667 161.1377483986297 L 545.0083333333333 169.81188632182094 L 546.675 126.58746058073334 L 548.3416666666667 72.22853219645829" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="te70e880624674516bf0c4e3f56b4bc7a" transform="translate(50.0,200.0)translate(0,10.0)"><line x1="0.008333333333333333" y1="0" x2="498.3416666666667" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20000</text></g><g transform="translate(166.66666666666666,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40000</text></g><g transform="translate(333.3333333333333,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">60000</text></g><g transform="translate(500.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">80000</text></g></g><g transform="translate(250.0,22)"><text x="-38.67" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">MCMC sweep</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="td01a52f0583f4ad79dac62013b72a65d" transform="translate(50.0,200.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.561461957922632" y1="0" x2="148.15928433817606" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(75.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(150.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,42.0)"><text x="-87.89200000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Attraction strength (alpha)</text></g></g><g class="toyplot-coordinates-Cartesian" id="t20e9619e4bbd4e489f90c81e151ae4ca"><clipPath id="te71fbf1a2ab84b15b8f27af4776775a1"><rect x="40.0" y="290.0" width="520.0" height="170.0"></rect></clipPath><g clip-path="url(#te71fbf1a2ab84b15b8f27af4776775a1)"><g class="toyplot-mark-Plot" style="fill:none" id="tba43dfb6779b4eae8e6dad2336db588a"><g class="toyplot-Series"><path d="M 50.00833333333333 432.89565151835143 L 51.675000000000004 438.1457937752981 L 53.34166666666667 408.05190569273674 L 55.00833333333333 407.76649159480587 L 56.675000000000004 383.2664372543154 L 58.34166666666667 418.1271421976593 L 60.00833333333333 415.7118876187759 L 61.675000000000004 400.4696584837917 L 63.34166666666667 339.8393904535528 L 65.00833333333333 383.6733113863621 L 66.675 369.9871521349304 L 68.34166666666667 388.8785899339558 L 70.00833333333333 403.5337992390566 L 71.67500000000001 422.20230048624893 L 73.34166666666667 425.44610067762017 L 75.00833333333333 417.56664456705266 L 76.675 408.6100985600096 L 78.34166666666667 410.52736274402844 L 80.00833333333333 422.4053852834168 L 81.675 373.93776596730555 L 83.34166666666667 366.63526135503855 L 85.00833333333334 412.72769097286164 L 86.675 368.86955145506624 L 88.34166666666667 404.7051503392327 L 90.00833333333333 396.2586202013604 L 91.67499999999998 434.710470718129 L 93.34166666666667 429.85780845118 L 95.00833333333333 422.75399499395667 L 96.675 399.34300298480156 L 98.34166666666667 394.0189067084599 L 100.00833333333333 418.55773301458385 L 101.675 410.15691743696897 L 103.34166666666667 439.13103330274225 L 105.00833333333333 437.45431306834354 L 106.675 403.7723360029455 L 108.34166666666667 413.98187679419243 L 110.00833333333333 406.25273623661144 L 111.67500000000001 430.4830915295885 L 113.34166666666667 422.2592702914396 L 115.00833333333334 391.298916251791 L 116.67500000000001 374.26923190044965 L 118.34166666666667 333.86518696386634 L 120.00833333333334 384.96976980579234 L 121.67500000000001 416.78542436335147 L 123.34166666666667 421.0748368840562 L 125.00833333333333 368.71461115637015 L 126.67499999999998 413.6395746412802 L 128.3416666666667 422.9952096949868 L 130.00833333333333 390.89478310954553 L 131.675 394.65649466964965 L 133.34166666666667 411.2369338204686 L 135.00833333333333 394.99495774943455 L 136.675 433.7331623768218 L 138.34166666666667 398.1409274292615 L 140.00833333333333 427.4497641519174 L 141.675 417.1922969347546 L 143.34166666666667 399.32421071209444 L 145.00833333333333 426.7823038228575 L 146.675 393.1876240484162 L 148.34166666666667 377.1636292868196 L 150.00833333333333 423.2035579090422 L 151.675 375.9267503987813 L 153.34166666666667 366.3012141209191 L 155.00833333333333 439.6714416995146 L 156.675 393.5559894427712 L 158.34166666666667 426.75107256898474 L 160.00833333333333 421.72686394452063 L 161.675 430.96352012695496 L 163.34166666666667 402.1323123514681 L 165.00833333333333 427.41560150612764 L 166.675 428.47759011121826 L 168.34166666666667 399.28895762488366 L 170.00833333333333 386.84608946217145 L 171.675 401.2093765225806 L 173.34166666666667 401.3638595730574 L 175.00833333333333 403.78149682424765 L 176.675 401.98726049448754 L 178.34166666666664 412.62628225275057 L 180.00833333333333 346.5678512471103 L 181.67499999999998 388.3684027917442 L 183.34166666666667 377.74593925633246 L 185.00833333333335 391.3165637105691 L 186.675 413.11402584892255 L 188.34166666666667 423.8367885620584 L 190.00833333333335 409.0541867791511 L 191.675 401.3839624365045 L 193.34166666666667 399.96456597335833 L 195.00833333333333 384.5129261597816 L 196.675 406.2969976512125 L 198.34166666666667 403.30631134888256 L 200.00833333333333 401.6141479466037 L 201.675 433.6529434863103 L 203.34166666666664 439.0243436109101 L 205.00833333333333 415.69507070060257 L 206.675 400.8454902969696 L 208.34166666666664 411.09452703261775 L 210.00833333333333 408.32869314678794 L 211.675 426.49996884766745 L 213.34166666666664 434.975544730944 L 215.00833333333335 430.01941855152165 L 216.675 431.7066763017165 L 218.34166666666667 430.0080242521821 L 220.00833333333335 397.8689310459514 L 221.675 400.3011015838382 L 223.34166666666667 415.3180716931969 L 225.00833333333333 419.4442434196704 L 226.675 414.5484451589558 L 228.34166666666667 436.7366684686891 L 230.00833333333333 408.31570641445717 L 231.675 374.5062204373712 L 233.34166666666664 432.4776770025936 L 235.00833333333333 426.94745933187994 L 236.675 393.91655015844765 L 238.34166666666664 395.3236607210657 L 240.00833333333333 377.0112987837891 L 241.675 381.8233200828013 L 243.34166666666664 382.4536777669881 L 245.00833333333335 392.4402262210741 L 246.675 418.2308121820793 L 248.34166666666667 379.61524145725707 L 250.00833333333335 400.89904192389616 L 251.675 402.1830934190592 L 253.34166666666667 409.50783431213915 L 255.00833333333333 424.91186425878686 L 256.675 374.04658515840345 L 258.3416666666667 422.19049641777247 L 260.0083333333333 396.41838504661365 L 261.675 431.45467464704495 L 263.3416666666667 419.013567242341 L 265.0083333333333 418.293265474861 L 266.675 409.45016246123566 L 268.34166666666664 434.65603242929984 L 270.0083333333333 429.24879634025194 L 271.675 424.11291226526436 L 273.34166666666664 419.64039846066186 L 275.0083333333333 442.454030079296 L 276.67499999999995 424.849302225973 L 278.3416666666667 441.20221967161575 L 280.0083333333333 426.0246784097853 L 281.675 392.65124525362637 L 283.3416666666667 409.8359558741765 L 285.0083333333333 359.891607067641 L 286.67499999999995 388.14836654684984 L 288.3416666666667 409.54809618298236 L 290.0083333333333 406.0916324224391 L 291.67499999999995 400.79228290587605 L 293.3416666666667 407.1523596607082 L 295.0083333333333 412.5408218159962 L 296.675 421.9851360723965 L 298.3416666666667 426.4956176834928 L 300.0083333333333 427.61737876466793 L 301.67499999999995 414.0555494955292 L 303.3416666666667 386.26722774428896 L 305.0083333333333 430.00417433415043 L 306.67499999999995 450.0 L 308.3416666666667 413.99525159344546 L 310.0083333333333 421.0177903301317 L 311.67499999999995 401.8871115901107 L 313.34166666666664 414.6995218357685 L 315.0083333333333 429.072398979601 L 316.67499999999995 420.7964578614784 L 318.34166666666664 422.8200424694255 L 320.0083333333333 434.25651793574184 L 321.67499999999995 393.0132970262585 L 323.34166666666664 407.0245617930817 L 325.0083333333334 424.5626338351963 L 326.675 379.60909239767045 L 328.3416666666667 388.1653857241883 L 330.0083333333334 399.71371392827643 L 331.675 396.2059183321412 L 333.3416666666667 322.173734538499 L 335.0083333333333 384.1200861286111 L 336.675 403.0171049100921 L 338.3416666666667 399.05862109941137 L 340.0083333333333 398.3642044379155 L 341.675 437.8237623175676 L 343.3416666666667 402.8581306433433 L 345.0083333333333 372.5261971442012 L 346.675 402.16264805349715 L 348.3416666666667 374.32333301679785 L 350.0083333333333 389.3382654609749 L 351.675 402.3413415697141 L 353.3416666666667 326.1463920980471 L 355.0083333333333 394.2643095864029 L 356.67499999999995 416.41264869000656 L 358.3416666666667 396.2895495056156 L 360.0083333333333 403.7990632514945 L 361.67499999999995 383.6773158143774 L 363.3416666666667 357.24791105143146 L 365.0083333333333 369.5230484462751 L 366.67499999999995 414.0395216108855 L 368.3416666666667 401.1586429735272 L 370.0083333333333 389.714817486771 L 371.67499999999995 399.5344226185464 L 373.3416666666667 410.5908730560192 L 375.0083333333333 399.42345638941936 L 376.67499999999995 392.7477212776448 L 378.34166666666664 398.60090112315487 L 380.0083333333333 403.7989483811505 L 381.67499999999995 409.67809822335494 L 383.34166666666664 396.2461731032796 L 385.0083333333334 405.91627080832313 L 386.675 398.95947352839494 L 388.3416666666667 412.3842701997719 L 390.0083333333334 384.4754652539924 L 391.675 410.35607633502354 L 393.3416666666667 389.3663590368725 L 395.0083333333333 399.0055874931021 L 396.675 399.9894779888698 L 398.3416666666667 404.94241960006065 L 400.0083333333333 408.9819936828978 L 401.675 392.64512236186374 L 403.3416666666667 401.0018831974948 L 405.0083333333333 425.83907870130935 L 406.675 412.3549007815749 L 408.3416666666667 427.1395050243606 L 410.0083333333333 433.43789714003617 L 411.675 396.65396085346777 L 413.3416666666667 365.74326903893694 L 415.0083333333333 414.8562422879878 L 416.67499999999995 407.11005903504895 L 418.3416666666667 429.7044359712918 L 420.0083333333333 333.5406961068922 L 421.67499999999995 410.50273952609285 L 423.3416666666667 418.8079768651495 L 425.0083333333333 409.0571492493666 L 426.67499999999995 425.3969075930872 L 428.3416666666667 418.15555504033046 L 430.0083333333333 408.92370847765324 L 431.67499999999995 387.0968687491955 L 433.3416666666667 398.2684119549815 L 435.0083333333333 399.2455278258502 L 436.67499999999995 410.9342677798791 L 438.34166666666664 404.855962932788 L 440.0083333333333 386.0013957258856 L 441.67499999999995 392.29059049164886 L 443.34166666666664 423.66102687316254 L 445.0083333333333 443.1429553432901 L 446.67499999999995 427.2567578435303 L 448.34166666666664 435.462738981863 L 450.0083333333334 408.29326101559445 L 451.675 403.9713765940418 L 453.3416666666667 387.2172145784942 L 455.0083333333334 354.6218526045278 L 456.675 416.5264733054205 L 458.3416666666667 427.5464581599476 L 460.0083333333333 389.36443135368825 L 461.675 406.45485372343404 L 463.3416666666667 433.33021950968316 L 465.0083333333333 373.72453074717396 L 466.675 418.03095235790545 L 468.3416666666667 404.19872101762223 L 470.0083333333333 413.1294252757039 L 471.675 370.0874880999323 L 473.3416666666667 403.5893780643794 L 475.0083333333333 425.8734490781983 L 476.675 427.6196560140267 L 478.3416666666667 417.72499175045493 L 480.0083333333333 391.3653626286363 L 481.67499999999995 411.0570410115894 L 483.3416666666667 377.1775608818157 L 485.0083333333333 386.67620723381435 L 486.67499999999995 415.5447565471974 L 488.3416666666667 433.6562771851887 L 490.0083333333333 386.81485449820843 L 491.67499999999995 434.1832709328616 L 493.3416666666667 409.24080254769274 L 495.0083333333333 383.84479245792187 L 496.67499999999995 394.2061990322851 L 498.3416666666667 405.42170178060803 L 500.0083333333333 371.0467664962606 L 501.67499999999995 399.29471703121624 L 503.34166666666664 402.0510384338505 L 505.0083333333333 387.41383086574183 L 506.67499999999995 416.37410311044806 L 508.34166666666664 406.4484223242357 L 510.0083333333334 411.98958028151554 L 511.675 391.83016329671506 L 513.3416666666667 379.3845365805986 L 515.0083333333333 395.11391729527315 L 516.675 404.27663894965815 L 518.3416666666667 430.2806372877893 L 520.0083333333333 443.7816349768643 L 521.675 411.8440031217367 L 523.3416666666667 432.25124779595495 L 525.0083333333333 433.1870575316614 L 526.675 423.3418109312368 L 528.3416666666667 391.65075782374765 L 530.0083333333333 429.8356784204759 L 531.675 398.25409185264436 L 533.3416666666667 415.4341511719001 L 535.0083333333333 394.4741868491965 L 536.675 374.9082840594765 L 538.3416666666667 417.1622950961514 L 540.0083333333333 409.32093892507055 L 541.675 423.27464714219354 L 543.3416666666667 354.2386693489117 L 545.0083333333333 395.0637857236603 L 546.675 400.29501466044655 L 548.3416666666667 369.7313281572273" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tba066b0eff66415ca29e80c6a0740ded"><g class="toyplot-Series"><path d="M 50.00833333333333 424.5497286167566 L 51.675000000000004 409.8749060068954 L 53.34166666666667 376.2831514478113 L 55.00833333333333 417.0328844203754 L 56.675000000000004 406.8706930754544 L 58.34166666666667 416.8899689497607 L 60.00833333333333 428.8629674815013 L 61.675000000000004 400.4353430673714 L 63.34166666666667 402.62160722316065 L 65.00833333333333 409.5266459885254 L 66.675 371.3764338428124 L 68.34166666666667 349.54796333006715 L 70.00833333333333 378.1621962428767 L 71.67500000000001 426.97078916828957 L 73.34166666666667 418.07970962909684 L 75.00833333333333 394.4280942186271 L 76.675 389.00138815130606 L 78.34166666666667 412.8125111445231 L 80.00833333333333 370.1052445327239 L 81.675 427.91441150541306 L 83.34166666666667 413.9094890576688 L 85.00833333333334 383.34621807760993 L 86.675 429.149154711193 L 88.34166666666667 439.837981186018 L 90.00833333333333 426.69484736466245 L 91.67499999999998 414.9890741870643 L 93.34166666666667 411.4105317927755 L 95.00833333333333 406.51424176565666 L 96.675 396.2304378511386 L 98.34166666666667 390.74060399487274 L 100.00833333333333 378.1400702997705 L 101.675 431.09339381845837 L 103.34166666666667 389.51418566956585 L 105.00833333333333 399.75719718881913 L 106.675 360.7851698270772 L 108.34166666666667 352.9868607960711 L 110.00833333333333 416.5705605002864 L 111.67500000000001 395.7266223571512 L 113.34166666666667 377.856875538257 L 115.00833333333334 385.0712216927182 L 116.67500000000001 392.06665673895435 L 118.34166666666667 407.88641128744234 L 120.00833333333334 407.5702459020781 L 121.67500000000001 421.56888245745614 L 123.34166666666667 399.97641530122485 L 125.00833333333333 411.27682302469447 L 126.67499999999998 421.6454334535247 L 128.3416666666667 380.0857648989865 L 130.00833333333333 347.6794640921806 L 131.675 384.2241390813573 L 133.34166666666667 336.3933081153883 L 135.00833333333333 342.43837220822644 L 136.675 419.0630205070548 L 138.34166666666667 419.19704025837996 L 140.00833333333333 408.54236149062115 L 141.675 377.7895589132979 L 143.34166666666667 393.0438977804209 L 145.00833333333333 431.9478582750357 L 146.675 417.73410639064883 L 148.34166666666667 417.98202637123495 L 150.00833333333333 407.6945570786796 L 151.675 402.56065419856225 L 153.34166666666667 384.2490774904661 L 155.00833333333333 407.6551150847906 L 156.675 367.9792746108073 L 158.34166666666667 404.5525800297788 L 160.00833333333333 399.4372217599712 L 161.675 392.178149015145 L 163.34166666666667 379.96047762078535 L 165.00833333333333 390.848098154833 L 166.675 362.1547734689333 L 168.34166666666667 396.42962412114804 L 170.00833333333333 404.91000001547565 L 171.675 369.1018565629104 L 173.34166666666667 327.94309825255704 L 175.00833333333333 386.5322536055643 L 176.675 367.0897868814707 L 178.34166666666664 413.11425456716717 L 180.00833333333333 419.1530427414436 L 181.67499999999998 419.40348367919484 L 183.34166666666667 402.5684787361216 L 185.00833333333335 409.5017700365999 L 186.675 411.1116957492104 L 188.34166666666667 389.53260094758633 L 190.00833333333335 440.92233115232625 L 191.675 415.09777117928996 L 193.34166666666667 435.17399236897506 L 195.00833333333333 414.5543003194507 L 196.675 414.8095170775847 L 198.34166666666667 420.6812204254524 L 200.00833333333333 358.80976415378075 L 201.675 438.04291416287367 L 203.34166666666664 422.6725375640165 L 205.00833333333333 430.4876472323194 L 206.675 419.7691022364346 L 208.34166666666664 389.99386877201573 L 210.00833333333333 395.27776870632204 L 211.675 371.3655399920891 L 213.34166666666664 410.63736494831676 L 215.00833333333335 377.8267123680049 L 216.675 391.30544266181516 L 218.34166666666667 413.9274457070332 L 220.00833333333335 406.1257750238966 L 221.675 375.15746502899304 L 223.34166666666667 402.7715385291768 L 225.00833333333333 407.56144462845003 L 226.675 408.14116370067427 L 228.34166666666667 394.624973797064 L 230.00833333333333 412.70733663868975 L 231.675 392.60944772085014 L 233.34166666666664 430.8142336328668 L 235.00833333333333 408.783376957516 L 236.675 398.42139928520805 L 238.34166666666664 380.8185171743487 L 240.00833333333333 413.62027237872564 L 241.675 406.758421559727 L 243.34166666666664 359.9820311873459 L 245.00833333333335 400.350997844931 L 246.675 404.9617970029549 L 248.34166666666667 400.9732896755489 L 250.00833333333335 433.257388589899 L 251.675 431.0765878032605 L 253.34166666666667 434.4973623439133 L 255.00833333333333 415.3855829861818 L 256.675 402.4565748228383 L 258.3416666666667 392.4412318715283 L 260.0083333333333 395.4102670604787 L 261.675 393.30088424495295 L 263.3416666666667 420.342966935126 L 265.0083333333333 409.0079078641558 L 266.675 421.11347347210506 L 268.34166666666664 428.93306656048884 L 270.0083333333333 412.8346430685518 L 271.675 414.60185801768563 L 273.34166666666664 432.1596097837475 L 275.0083333333333 391.22022695860477 L 276.67499999999995 438.8711675620144 L 278.3416666666667 416.62360291919305 L 280.0083333333333 412.56262800186715 L 281.675 421.0719142700497 L 283.3416666666667 417.61670735988184 L 285.0083333333333 417.8314997038483 L 286.67499999999995 425.38779415232415 L 288.3416666666667 403.3664552432843 L 290.0083333333333 404.59098690920086 L 291.67499999999995 385.3883372556264 L 293.3416666666667 399.3648146906784 L 295.0083333333333 425.74266396376913 L 296.675 411.50643431217344 L 298.3416666666667 375.1698777585391 L 300.0083333333333 416.6558454754262 L 301.67499999999995 428.0151533400188 L 303.3416666666667 423.2949471225249 L 305.0083333333333 445.3344515714631 L 306.67499999999995 418.54889263699727 L 308.3416666666667 412.3245743369238 L 310.0083333333333 409.4227790720968 L 311.67499999999995 417.3846101619189 L 313.34166666666664 431.05985926929975 L 315.0083333333333 411.0369705846876 L 316.67499999999995 435.229671258368 L 318.34166666666664 407.4751862395729 L 320.0083333333333 403.74782284349783 L 321.67499999999995 418.9102147742107 L 323.34166666666664 412.26151694307043 L 325.0083333333334 413.02234522115907 L 326.675 420.6848373257021 L 328.3416666666667 416.06277609389787 L 330.0083333333334 408.80716094818126 L 331.675 417.0393333699157 L 333.3416666666667 418.12910972465966 L 335.0083333333333 421.8962798151792 L 336.675 391.80863375726085 L 338.3416666666667 388.57032320984047 L 340.0083333333333 388.01873179892806 L 341.675 419.84098649597524 L 343.3416666666667 414.2985748944018 L 345.0083333333333 427.10667023958433 L 346.675 415.2194631516629 L 348.3416666666667 421.0367941402548 L 350.0083333333333 431.1928153077237 L 351.675 399.9523760239985 L 353.3416666666667 423.38584284138096 L 355.0083333333333 418.86802085033446 L 356.67499999999995 427.23973378731074 L 358.3416666666667 364.13547983241267 L 360.0083333333333 395.2761289260227 L 361.67499999999995 407.03779584476933 L 363.3416666666667 343.73857489442463 L 365.0083333333333 392.22307561251176 L 366.67499999999995 398.8463981032802 L 368.3416666666667 368.79895710270523 L 370.0083333333333 405.56788784740195 L 371.67499999999995 391.74494446454236 L 373.3416666666667 397.8533021746191 L 375.0083333333333 372.2116249788347 L 376.67499999999995 358.1476808064093 L 378.34166666666664 379.15096250428195 L 380.0083333333333 401.3956441980635 L 381.67499999999995 389.0570712326678 L 383.34166666666664 411.9133767031129 L 385.0083333333334 396.8560823295288 L 386.675 403.45205900754684 L 388.3416666666667 363.7593179258538 L 390.0083333333334 405.18914104064874 L 391.675 395.950072403818 L 393.3416666666667 418.95428248557243 L 395.0083333333333 429.29071829838364 L 396.675 419.52029226554805 L 398.3416666666667 398.89445618840705 L 400.0083333333333 420.2831833437482 L 401.675 429.16581042529447 L 403.3416666666667 393.5882823633968 L 405.0083333333333 425.03802840030136 L 406.675 414.0779945345379 L 408.3416666666667 409.05671681456494 L 410.0083333333333 422.122720420938 L 411.675 422.9357550564892 L 413.3416666666667 406.4308164531055 L 415.0083333333333 422.61532616841026 L 416.67499999999995 395.55196157521164 L 418.3416666666667 425.2314169786884 L 420.0083333333333 417.02232224619155 L 421.67499999999995 430.16378344548514 L 423.3416666666667 373.3881380083112 L 425.0083333333333 414.33739689672205 L 426.67499999999995 348.97200998542723 L 428.3416666666667 366.5472754902371 L 430.0083333333333 343.66886113561986 L 431.67499999999995 406.97206285688253 L 433.3416666666667 403.6821552559909 L 435.0083333333333 393.16267382692774 L 436.67499999999995 403.4206058192714 L 438.34166666666664 375.193655729701 L 440.0083333333333 413.1719790855054 L 441.67499999999995 375.77076454602246 L 443.34166666666664 402.57290429704364 L 445.0083333333333 419.2166267663233 L 446.67499999999995 369.00951170536337 L 448.34166666666664 408.3546388445021 L 450.0083333333334 418.2641707598183 L 451.675 403.7669600177033 L 453.3416666666667 400.1552932499904 L 455.0083333333334 418.01464387110764 L 456.675 408.27619677815574 L 458.3416666666667 394.6928881650252 L 460.0083333333333 381.9163445039799 L 461.675 414.97444476039743 L 463.3416666666667 423.0234627353956 L 465.0083333333333 421.31552445920045 L 466.675 426.60166126520784 L 468.3416666666667 414.14130662043374 L 470.0083333333333 409.5601753999509 L 471.675 389.5105944748578 L 473.3416666666667 331.6527407070549 L 475.0083333333333 390.8419907888455 L 476.675 381.45419881100963 L 478.3416666666667 411.48359023889384 L 480.0083333333333 400.9624135693318 L 481.67499999999995 401.5893619039605 L 483.3416666666667 430.15553089390846 L 485.0083333333333 426.8054897579979 L 486.67499999999995 383.0941803703163 L 488.3416666666667 359.1568787456964 L 490.0083333333333 419.94927509666525 L 491.67499999999995 408.06630111138213 L 493.3416666666667 413.0227532409513 L 495.0083333333333 426.7767753070135 L 496.67499999999995 393.22137083850544 L 498.3416666666667 395.8151335253138 L 500.0083333333333 378.85452480236063 L 501.67499999999995 392.74358998790956 L 503.34166666666664 387.36481277367335 L 505.0083333333333 368.87677916934524 L 506.67499999999995 380.2312306815553 L 508.34166666666664 372.46497851829736 L 510.0083333333334 413.67154317098806 L 511.675 411.68867273402986 L 513.3416666666667 418.2810636664666 L 515.0083333333333 370.97030781543737 L 516.675 407.67942730749047 L 518.3416666666667 358.7262805574725 L 520.0083333333333 367.03870323040474 L 521.675 429.770928667322 L 523.3416666666667 416.0111499485471 L 525.0083333333333 403.1792558811693 L 526.675 414.99755948679797 L 528.3416666666667 417.3028482953869 L 530.0083333333333 403.16768344232673 L 531.675 382.62316381270375 L 533.3416666666667 381.5571176322524 L 535.0083333333333 357.76982530618994 L 536.675 356.99232235266754 L 538.3416666666667 405.8387138264633 L 540.0083333333333 398.1078435063285 L 541.675 423.06130519948283 L 543.3416666666667 434.42261776771835 L 545.0083333333333 418.44060661201394 L 546.675 434.99556171036545 L 548.3416666666667 415.2383353135782" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tc186f0d65173455e905339283f3d46d0"><g class="toyplot-Series"><path d="M 50.00833333333333 378.5755575967115 L 51.675000000000004 406.3477445925402 L 53.34166666666667 415.97102077057616 L 55.00833333333333 409.3336280705166 L 56.675000000000004 371.49052843945384 L 58.34166666666667 371.0675737210436 L 60.00833333333333 386.3856079534067 L 61.675000000000004 382.91563594690774 L 63.34166666666667 371.0495611930555 L 65.00833333333333 384.59016482270306 L 66.675 383.93604624875906 L 68.34166666666667 400.41316771900887 L 70.00833333333333 420.8402728055904 L 71.67500000000001 394.5055956457076 L 73.34166666666667 417.7663973771041 L 75.00833333333333 429.60903860958774 L 76.675 410.939672817049 L 78.34166666666667 407.2904334936675 L 80.00833333333333 410.87738860695293 L 81.675 414.8194510433099 L 83.34166666666667 386.8229066837867 L 85.00833333333334 422.7765036409943 L 86.675 402.0380341177221 L 88.34166666666667 400.94570552881294 L 90.00833333333333 412.5237098449536 L 91.67499999999998 399.03424148613385 L 93.34166666666667 391.62141900857284 L 95.00833333333333 422.94545896403145 L 96.675 422.57128837315884 L 98.34166666666667 404.9777677970564 L 100.00833333333333 398.10228578794187 L 101.675 375.55976852101867 L 103.34166666666667 402.1009177838843 L 105.00833333333333 409.11683647753847 L 106.675 391.11412398911733 L 108.34166666666667 375.4004058105629 L 110.00833333333333 384.5853364978964 L 111.67500000000001 435.07052560029615 L 113.34166666666667 426.38300065943434 L 115.00833333333334 422.1174032069096 L 116.67500000000001 416.63224254862064 L 118.34166666666667 334.6675337626935 L 120.00833333333334 413.33543505548977 L 121.67500000000001 421.50038787833716 L 123.34166666666667 435.1507700483174 L 125.00833333333333 414.6715846380732 L 126.67499999999998 415.58671934029746 L 128.3416666666667 412.31898286484113 L 130.00833333333333 372.375363180102 L 131.675 353.01162273627887 L 133.34166666666667 362.910693463341 L 135.00833333333333 398.3509423352801 L 136.675 386.86542464115905 L 138.34166666666667 398.61409088680443 L 140.00833333333333 398.4069403526398 L 141.675 388.6231432293186 L 143.34166666666667 382.9697813281415 L 145.00833333333333 386.3607065065994 L 146.675 415.49311883359997 L 148.34166666666667 427.1369350787117 L 150.00833333333333 407.81309011756656 L 151.675 420.48114472905496 L 153.34166666666667 419.69871553408814 L 155.00833333333333 415.7140712585479 L 156.675 414.5701694561111 L 158.34166666666667 422.04212290037304 L 160.00833333333333 413.73154958380246 L 161.675 418.2723407886156 L 163.34166666666667 368.9473027092979 L 165.00833333333333 403.2899924597608 L 166.675 353.1469873027223 L 168.34166666666667 375.1483243328033 L 170.00833333333333 418.5715037097096 L 171.675 403.99349567443653 L 173.34166666666667 414.24377441775266 L 175.00833333333333 426.413695130209 L 176.675 419.1370197014856 L 178.34166666666664 415.31052995798154 L 180.00833333333333 441.99797977009996 L 181.67499999999998 410.68070109248913 L 183.34166666666667 416.6065463593836 L 185.00833333333335 424.1963863884304 L 186.675 386.16709415654367 L 188.34166666666667 357.30420483386115 L 190.00833333333335 376.59850604995734 L 191.675 420.30603643648595 L 193.34166666666667 396.2660084483375 L 195.00833333333333 404.8043282232427 L 196.675 422.46231228661344 L 198.34166666666667 407.9556190970579 L 200.00833333333333 400.14767164389457 L 201.675 339.69033329277084 L 203.34166666666664 408.3472047103539 L 205.00833333333333 389.3445136036511 L 206.675 427.66684323693363 L 208.34166666666664 396.25404708122073 L 210.00833333333333 417.272218176597 L 211.675 407.21238184711507 L 213.34166666666664 392.42640318988623 L 215.00833333333335 415.499026592217 L 216.675 374.644706013636 L 218.34166666666667 422.28053377328973 L 220.00833333333335 397.99286296147733 L 221.675 417.73981409086645 L 223.34166666666667 393.12054023737926 L 225.00833333333333 404.81058832405967 L 226.675 402.86000131675127 L 228.34166666666667 383.63949219915696 L 230.00833333333333 400.4499070172883 L 231.675 361.8310949145492 L 233.34166666666664 430.8611763461843 L 235.00833333333333 418.06442151469 L 236.675 398.28187052330003 L 238.34166666666664 415.15713741153024 L 240.00833333333333 369.38448311599416 L 241.675 406.097711633443 L 243.34166666666664 432.8046171420482 L 245.00833333333335 412.7385605271906 L 246.675 426.58007733623333 L 248.34166666666667 444.48318208267574 L 250.00833333333335 434.56022040327406 L 251.675 410.5163119035975 L 253.34166666666667 423.7110228059797 L 255.00833333333333 417.69855696209595 L 256.675 414.5159396547249 L 258.3416666666667 408.92512231670923 L 260.0083333333333 403.46771187053525 L 261.675 406.544108584485 L 263.3416666666667 421.880555962223 L 265.0083333333333 423.85823318914595 L 266.675 415.865939985094 L 268.34166666666664 411.1837085009961 L 270.0083333333333 377.4887460170605 L 271.675 428.9178405839015 L 273.34166666666664 410.7179252132162 L 275.0083333333333 434.0211941456012 L 276.67499999999995 402.23597524567117 L 278.3416666666667 424.9513193321855 L 280.0083333333333 418.841102778135 L 281.675 426.3174392150661 L 283.3416666666667 398.39854710358827 L 285.0083333333333 372.96395195462617 L 286.67499999999995 419.31593220681486 L 288.3416666666667 402.83243738803185 L 290.0083333333333 404.33700372008394 L 291.67499999999995 431.40366738178443 L 293.3416666666667 410.3895071559864 L 295.0083333333333 389.292833978516 L 296.675 422.50318987134756 L 298.3416666666667 353.65596744835074 L 300.0083333333333 396.8145700109685 L 301.67499999999995 418.91442166393705 L 303.3416666666667 416.0146380926651 L 305.0083333333333 403.95913320458055 L 306.67499999999995 410.41898908019266 L 308.3416666666667 392.5002790529801 L 310.0083333333333 408.40206802269176 L 311.67499999999995 394.4452249640154 L 313.34166666666664 399.5752845503449 L 315.0083333333333 406.84875085280567 L 316.67499999999995 407.9724857060465 L 318.34166666666664 414.3121159007085 L 320.0083333333333 379.72372803706924 L 321.67499999999995 386.0625626270216 L 323.34166666666664 410.2604203567579 L 325.0083333333334 440.01460244827433 L 326.675 404.7843169481547 L 328.3416666666667 421.77778085792136 L 330.0083333333334 374.32658279640594 L 331.675 412.7968115850842 L 333.3416666666667 386.40466142951544 L 335.0083333333333 421.62352093229 L 336.675 397.93076048625414 L 338.3416666666667 406.1298764037037 L 340.0083333333333 403.52962696805696 L 341.675 406.43559563650706 L 343.3416666666667 405.7934238604472 L 345.0083333333333 433.3265547890796 L 346.675 400.9693206694027 L 348.3416666666667 396.71413745120054 L 350.0083333333333 339.8986365372009 L 351.675 382.2609634358456 L 353.3416666666667 386.7976080229918 L 355.0083333333333 402.80120040222766 L 356.67499999999995 417.111367670666 L 358.3416666666667 422.5277395538048 L 360.0083333333333 424.3006928917192 L 361.67499999999995 408.80617028033186 L 363.3416666666667 424.35202419846564 L 365.0083333333333 397.7865556569996 L 366.67499999999995 360.96642007913954 L 368.3416666666667 411.4564530907218 L 370.0083333333333 404.89555665148384 L 371.67499999999995 403.12862684723035 L 373.3416666666667 416.1118289964033 L 375.0083333333333 400.5769786343318 L 376.67499999999995 422.61651892501476 L 378.34166666666664 437.8958435926129 L 380.0083333333333 419.51688141091495 L 381.67499999999995 398.65175944293645 L 383.34166666666664 382.9159053039649 L 385.0083333333334 373.24734929736724 L 386.675 404.6843241825373 L 388.3416666666667 388.361757946732 L 390.0083333333334 426.38337288318576 L 391.675 383.34914717042045 L 393.3416666666667 391.64577382384135 L 395.0083333333333 367.47592759916995 L 396.675 406.25190008698456 L 398.3416666666667 390.8517038331181 L 400.0083333333333 404.50345520155844 L 401.675 422.7261770834247 L 403.3416666666667 400.76752675593326 L 405.0083333333333 366.11402781754225 L 406.675 422.46438965132836 L 408.3416666666667 424.38508962533245 L 410.0083333333333 416.7283969592697 L 411.675 431.865905888914 L 413.3416666666667 409.78601763728625 L 415.0083333333333 426.73842802185334 L 416.67499999999995 412.44796121330523 L 418.3416666666667 403.2912661825644 L 420.0083333333333 404.2318539670663 L 421.67499999999995 411.16400654826725 L 423.3416666666667 403.20562332658665 L 425.0083333333333 395.7688953507908 L 426.67499999999995 386.7912951826661 L 428.3416666666667 395.8951821395973 L 430.0083333333333 401.2200726402132 L 431.67499999999995 382.6934148769474 L 433.3416666666667 420.3768343877351 L 435.0083333333333 421.897145454211 L 436.67499999999995 438.6340765947905 L 438.34166666666664 387.3165687819686 L 440.0083333333333 399.18193734596764 L 441.67499999999995 408.9145687823956 L 443.34166666666664 422.796849123245 L 445.0083333333333 399.88278627384943 L 446.67499999999995 410.84188544496493 L 448.34166666666664 414.0727714101869 L 450.0083333333334 432.890102999309 L 451.675 408.42663794408645 L 453.3416666666667 401.71359829025744 L 455.0083333333334 397.5703277324977 L 456.675 418.1389719643489 L 458.3416666666667 403.08013879821976 L 460.0083333333333 400.05441351517004 L 461.675 431.2189177453991 L 463.3416666666667 388.1238684635931 L 465.0083333333333 436.17470652114025 L 466.675 416.1795067636913 L 468.3416666666667 428.5221382552184 L 470.0083333333333 422.3252963380828 L 471.675 410.23907241700385 L 473.3416666666667 389.02555898656175 L 475.0083333333333 368.17596629138075 L 476.675 383.38862141854304 L 478.3416666666667 363.4723476402097 L 480.0083333333333 423.0469209119793 L 481.67499999999995 427.88835908283755 L 483.3416666666667 432.68484598093397 L 485.0083333333333 446.25000466756455 L 486.67499999999995 428.35947592061575 L 488.3416666666667 431.4165238660911 L 490.0083333333333 394.90260624463554 L 491.67499999999995 414.4547897682918 L 493.3416666666667 383.73402724041676 L 495.0083333333333 399.6379517453163 L 496.67499999999995 395.09784324958287 L 498.3416666666667 397.39738304562377 L 500.0083333333333 391.24836795520713 L 501.67499999999995 391.4753304462495 L 503.34166666666664 423.2456558479252 L 505.0083333333333 421.50269207623353 L 506.67499999999995 430.29701995691664 L 508.34166666666664 421.9213611183704 L 510.0083333333334 427.22202918430963 L 511.675 434.2531428846708 L 513.3416666666667 428.6572463170909 L 515.0083333333333 395.9931657212407 L 516.675 425.7682256909669 L 518.3416666666667 384.2518609191549 L 520.0083333333333 331.35256767407907 L 521.675 415.61450055294165 L 523.3416666666667 401.1174861268606 L 525.0083333333333 441.8641975697126 L 526.675 418.30234164570106 L 528.3416666666667 392.50756617895104 L 530.0083333333333 361.3252660411189 L 531.675 354.2636183741612 L 533.3416666666667 396.85681956489384 L 535.0083333333333 422.1666500282548 L 536.675 360.72185611241946 L 538.3416666666667 378.8191013190057 L 540.0083333333333 412.88590483082214 L 541.675 392.333723043839 L 543.3416666666667 426.86598471160875 L 545.0083333333333 403.86753725375627 L 546.675 363.3926496759707 L 548.3416666666667 407.75451236180766" style="stroke:rgb(27.5%,51%,70.6%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t857428fe08f445c9ac6d6ef337c911e1"><g class="toyplot-Series"><path d="M 50.00833333333333 405.73796024232195 L 51.675000000000004 409.48084084825297 L 53.34166666666667 396.36715901540134 L 55.00833333333333 420.5176034565048 L 56.675000000000004 429.88331527128014 L 58.34166666666667 417.2591464809273 L 60.00833333333333 407.5829953357461 L 61.675000000000004 398.93884957385 L 63.34166666666667 420.4301484265 L 65.00833333333333 424.68518153899277 L 66.675 424.42878702066105 L 68.34166666666667 410.98301220678843 L 70.00833333333333 394.7308424202738 L 71.67500000000001 411.26098118980707 L 73.34166666666667 399.17042873275864 L 75.00833333333333 393.5044970656635 L 76.675 390.95486311590247 L 78.34166666666667 390.80429323181176 L 80.00833333333333 421.0979309436112 L 81.675 397.527387781032 L 83.34166666666667 386.53248705042694 L 85.00833333333334 413.8440861977738 L 86.675 429.78043167752196 L 88.34166666666667 430.5342743643177 L 90.00833333333333 432.37967159233114 L 91.67499999999998 411.66325878266264 L 93.34166666666667 426.6550819621573 L 95.00833333333333 403.3679166657105 L 96.675 443.32794813445224 L 98.34166666666667 404.73361075012076 L 100.00833333333333 424.1484763003703 L 101.675 407.08937729166934 L 103.34166666666667 346.0889626268325 L 105.00833333333333 379.18886936421745 L 106.675 399.0620191966623 L 108.34166666666667 403.30762072045104 L 110.00833333333333 410.57432132391835 L 111.67500000000001 422.86177950439924 L 113.34166666666667 397.9571573317285 L 115.00833333333334 377.3427242475192 L 116.67500000000001 437.6412961051544 L 118.34166666666667 425.9776373249688 L 120.00833333333334 407.50626345375713 L 121.67500000000001 395.1543419142359 L 123.34166666666667 372.2495403362851 L 125.00833333333333 379.4761091465607 L 126.67499999999998 409.91615555269965 L 128.3416666666667 369.61338306184877 L 130.00833333333333 424.28151465331024 L 131.675 365.97161405152167 L 133.34166666666667 397.23703001689523 L 135.00833333333333 412.14866520846294 L 136.675 432.7306784515047 L 138.34166666666667 420.3711189945338 L 140.00833333333333 410.83508874021453 L 141.675 409.8256071015869 L 143.34166666666667 421.79197793013884 L 145.00833333333333 412.0403538912925 L 146.675 408.0450497909461 L 148.34166666666667 423.8251725496932 L 150.00833333333333 425.0648479141055 L 151.675 413.91865440634194 L 153.34166666666667 390.63066074919203 L 155.00833333333333 402.21665112415303 L 156.675 405.89866906132875 L 158.34166666666667 371.5918416724544 L 160.00833333333333 419.33835581159485 L 161.675 411.9850220427776 L 163.34166666666667 404.46470511024773 L 165.00833333333333 432.874252375702 L 166.675 400.35856457237395 L 168.34166666666667 402.8790640350986 L 170.00833333333333 354.0277397851381 L 171.675 379.21779472191747 L 173.34166666666667 403.7856575777089 L 175.00833333333333 380.29191609369684 L 176.675 409.72607171405826 L 178.34166666666664 418.9434630391345 L 180.00833333333333 413.28793138733664 L 181.67499999999998 439.22799870468305 L 183.34166666666667 448.2578319731429 L 185.00833333333335 428.0466507788973 L 186.675 400.353978368295 L 188.34166666666667 396.32074666925837 L 190.00833333333335 396.0808643473134 L 191.675 419.6634080279323 L 193.34166666666667 417.1033216243592 L 195.00833333333333 412.9511889659646 L 196.675 404.2204702760599 L 198.34166666666667 388.5572469134259 L 200.00833333333333 401.2922471555313 L 201.675 369.3339360575919 L 203.34166666666664 405.6354548890142 L 205.00833333333333 360.66878082816754 L 206.675 385.98674666172417 L 208.34166666666664 365.99715354962075 L 210.00833333333333 415.0307489522135 L 211.675 385.97133591187685 L 213.34166666666664 405.4026661054128 L 215.00833333333335 408.57080973388275 L 216.675 426.2070380342389 L 218.34166666666667 422.4155086747428 L 220.00833333333335 422.6402444479243 L 221.675 431.0968751915217 L 223.34166666666667 421.0083701090452 L 225.00833333333333 432.7811299330115 L 226.675 423.12550060333746 L 228.34166666666667 419.14187145010715 L 230.00833333333333 416.56833214539677 L 231.675 390.9797401766026 L 233.34166666666664 402.90683609519976 L 235.00833333333333 400.5307554938817 L 236.675 398.8379884231385 L 238.34166666666664 412.21767671843986 L 240.00833333333333 431.787000313996 L 241.675 410.5077326727041 L 243.34166666666664 449.0024951622289 L 245.00833333333335 419.1932869274133 L 246.675 413.81986300595224 L 248.34166666666667 419.00240601166314 L 250.00833333333335 396.099760070965 L 251.675 403.20355663061997 L 253.34166666666667 373.6428191685527 L 255.00833333333333 423.658079490776 L 256.675 436.3373028858906 L 258.3416666666667 417.79129611315136 L 260.0083333333333 413.8695739028573 L 261.675 400.0778547758493 L 263.3416666666667 434.86741822295903 L 265.0083333333333 423.59945723515216 L 266.675 437.9468114487447 L 268.34166666666664 424.2612412322521 L 270.0083333333333 400.0616559727208 L 271.675 384.8206695767012 L 273.34166666666664 411.7588824976338 L 275.0083333333333 418.3589518017503 L 276.67499999999995 411.72572591339843 L 278.3416666666667 374.95783615286007 L 280.0083333333333 394.48907339851985 L 281.675 417.53780669162353 L 283.3416666666667 421.37367198343924 L 285.0083333333333 388.5832465337197 L 286.67499999999995 383.3371690539731 L 288.3416666666667 383.2411064685956 L 290.0083333333333 377.017151932654 L 291.67499999999995 317.6921902784062 L 293.3416666666667 423.14859255052886 L 295.0083333333333 423.5640901047942 L 296.675 381.13791926161946 L 298.3416666666667 395.18317034691427 L 300.0083333333333 444.7830146781065 L 301.67499999999995 416.0935800986542 L 303.3416666666667 435.0728247544888 L 305.0083333333333 424.85437020292466 L 306.67499999999995 388.2368109831881 L 308.3416666666667 377.6764393412951 L 310.0083333333333 420.1594064477142 L 311.67499999999995 398.43121470797604 L 313.34166666666664 355.8117003792942 L 315.0083333333333 384.0003947956104 L 316.67499999999995 361.0993452824016 L 318.34166666666664 300.0 L 320.0083333333333 385.16297543843905 L 321.67499999999995 384.39080653198573 L 323.34166666666664 390.3076201671479 L 325.0083333333334 397.1698191956586 L 326.675 427.60353626036084 L 328.3416666666667 393.2818199011102 L 330.0083333333334 411.1962227382682 L 331.675 371.9486184969681 L 333.3416666666667 405.8379166011233 L 335.0083333333333 393.15833824573355 L 336.675 423.6538296774027 L 338.3416666666667 448.59322559315444 L 340.0083333333333 422.30450163810167 L 341.675 411.7217113050809 L 343.3416666666667 426.19768237960596 L 345.0083333333333 412.6830502964136 L 346.675 411.2580884311469 L 348.3416666666667 411.21783868799633 L 350.0083333333333 420.4986210139349 L 351.675 423.57852749269 L 353.3416666666667 405.63729269576504 L 355.0083333333333 408.0817274964129 L 356.67499999999995 431.3175926099852 L 358.3416666666667 416.19928097138916 L 360.0083333333333 413.8789727643368 L 361.67499999999995 417.8437591579991 L 363.3416666666667 409.73268352371826 L 365.0083333333333 388.3334864696298 L 366.67499999999995 423.3943456810656 L 368.3416666666667 422.84249583217183 L 370.0083333333333 435.972547226649 L 371.67499999999995 397.4678220691235 L 373.3416666666667 428.4180397068647 L 375.0083333333333 423.32227975787936 L 376.67499999999995 389.133887175627 L 378.34166666666664 360.70191931641 L 380.0083333333333 406.09893805814505 L 381.67499999999995 379.7204974761936 L 383.34166666666664 384.12613145466185 L 385.0083333333334 396.6371421998147 L 386.675 410.04652933953133 L 388.3416666666667 408.784454720759 L 390.0083333333334 341.35074696517097 L 391.675 403.4468681192184 L 393.3416666666667 417.8187105865495 L 395.0083333333333 367.73136440298674 L 396.675 389.3255685903851 L 398.3416666666667 394.4468124928606 L 400.0083333333333 396.80202000475185 L 401.675 431.7044782810855 L 403.3416666666667 424.7650114491725 L 405.0083333333333 434.6227710896396 L 406.675 430.2306399569242 L 408.3416666666667 425.282792150607 L 410.0083333333333 424.8208375042211 L 411.675 431.72946221537313 L 413.3416666666667 409.56721282855875 L 415.0083333333333 419.2632294946605 L 416.67499999999995 418.67906161609704 L 418.3416666666667 401.13398065339663 L 420.0083333333333 403.4317584046438 L 421.67499999999995 431.7217231068486 L 423.3416666666667 418.87701407347026 L 425.0083333333333 399.7251598019092 L 426.67499999999995 374.8862785221304 L 428.3416666666667 393.372379140385 L 430.0083333333333 409.34031296241983 L 431.67499999999995 424.8980224965423 L 433.3416666666667 378.12508836608515 L 435.0083333333333 366.03138961682555 L 436.67499999999995 351.97374015489777 L 438.34166666666664 367.20371942883344 L 440.0083333333333 414.3412069797489 L 441.67499999999995 385.34245227163217 L 443.34166666666664 435.0113700876714 L 445.0083333333333 408.02376089536267 L 446.67499999999995 341.24095555654696 L 448.34166666666664 392.49577326080794 L 450.0083333333334 426.9164788933622 L 451.675 351.3748219767614 L 453.3416666666667 408.65297449902744 L 455.0083333333334 389.3530045311045 L 456.675 404.2629241005102 L 458.3416666666667 425.8028113719681 L 460.0083333333333 399.07571045978534 L 461.675 390.1572564559568 L 463.3416666666667 387.85641019462264 L 465.0083333333333 415.35109356891326 L 466.675 388.61608263980804 L 468.3416666666667 382.4038819780758 L 470.0083333333333 415.76957041811556 L 471.675 391.03059096451125 L 473.3416666666667 408.0494323611259 L 475.0083333333333 382.75184594851675 L 476.675 404.3525901535063 L 478.3416666666667 367.55182380549655 L 480.0083333333333 403.1814997353164 L 481.67499999999995 429.97843935093067 L 483.3416666666667 386.9796208368542 L 485.0083333333333 405.0916324113291 L 486.67499999999995 408.9670502143756 L 488.3416666666667 429.4698400081802 L 490.0083333333333 420.0490952050111 L 491.67499999999995 364.06966687709064 L 493.3416666666667 390.72048117638303 L 495.0083333333333 393.41152547339544 L 496.67499999999995 395.26845719528836 L 498.3416666666667 412.9972762923042 L 500.0083333333333 416.6463369351629 L 501.67499999999995 423.4433987281893 L 503.34166666666664 398.83894645195824 L 505.0083333333333 408.5864065561569 L 506.67499999999995 401.0633932997754 L 508.34166666666664 378.23482034193535 L 510.0083333333334 392.6835217742617 L 511.675 430.01056975229255 L 513.3416666666667 408.6120555330016 L 515.0083333333333 422.9877896994832 L 516.675 435.69179340412 L 518.3416666666667 436.614716548565 L 520.0083333333333 415.76965353789683 L 521.675 394.0404375415781 L 523.3416666666667 424.1286248061348 L 525.0083333333333 411.8388570944175 L 526.675 386.7965298325886 L 528.3416666666667 402.2791712858617 L 530.0083333333333 413.3897358825311 L 531.675 418.29413259007646 L 533.3416666666667 375.9684460377754 L 535.0083333333333 391.8644396548019 L 536.675 399.0787996120956 L 538.3416666666667 390.0623792488387 L 540.0083333333333 403.1245401632957 L 541.675 436.0817139044394 L 543.3416666666667 401.55490853891087 L 545.0083333333333 395.20727827687506 L 546.675 419.20726126083656 L 548.3416666666667 440.10551296231256" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="tf6246e42779d4ea08d7cbbb29777ff7e" transform="translate(50.0,450.0)translate(0,10.0)"><line x1="0.008333333333333333" y1="0" x2="498.3416666666667" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20000</text></g><g transform="translate(166.66666666666666,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40000</text></g><g transform="translate(333.3333333333333,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">60000</text></g><g transform="translate(500.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">80000</text></g></g><g transform="translate(250.0,22)"><text x="-38.67" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">MCMC sweep</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t57bc8fb5e25b4d4ba4a1af20783491a6" transform="translate(50.0,450.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="150.0" y2="0" style=""></line><g><g transform="translate(12.842024906696077,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(55.4298535946565,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(98.01768228261692,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(140.60551097057734,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(300.0,292.0)"><text x="-93.35199999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Preferred liability (optimum)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tad0b5a1e3c734cf889e8d3f30a6b5ffe";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t341bfdc59f1e426ead2f5b280edfea82";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te2c4cb4bc2114761861397836b40a87f","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [5.608073648313369, 4.87573179280661, 2.9779295485696604, 3.623326158624731, 2.1879624396926958, 3.766640133850073, 3.5213481157414335, 1.976203768971252, 1.6221910922134686, 1.4989675781531586, 0.7463123943649361, 1.956255760552178, 2.9088070916163966, 3.1365916507933607, 2.7910459578741125, 3.422494258249771, 3.0339542684038774, 2.421418721817722, 2.405213474865586, 2.2138056063210683, 1.996235661198973, 2.0065569306701616, 1.42427927973914, 3.470663407017481, 2.413503499988858, 5.158948861831358, 5.4474637483832575, 2.5042084288948288, 2.269818681397167, 1.4768587041519552, 6.588262121509416, 5.155711948796761, 5.125627296914596, 4.189577245804532, 4.130996682687067, 3.7495999861401383, 2.6784013573602685, 2.5530324050679067, 3.3027722793846954, 1.9879702704048279, 1.245887619661957, 0.9918235765534322, 1.9504840327277944, 5.345566085117705, 4.022894631356137, 0.9220144792305166, 2.4815807030679036, 1.9739815717414375, 3.686322545489037, 3.0975379163944714, 2.03177490862461, 3.0904781911766803, 3.0043911292151906, 2.7690884740481043, 3.125839251504795, 3.0092471142262838, 2.6354957080411774, 4.2835247237533345, 2.244446102898548, 1.9046961877441682, 2.3012955147505463, 1.790558582279146, 1.6892276293085613, 3.468688743626814, 2.8003913256229884, 2.7619225698663343, 3.4210139093696985, 3.935286644102489, 5.652014616834961, 4.347187784069861, 5.9888489920207695, 2.518458731574498, 2.1267192455074, 2.7492049831179948, 2.7909101377653283, 2.3308138145377613, 2.0582207952240212, 1.2648091049380037, 0.6411324440990421, 1.190998438705954, 0.9858386395470874, 2.060753503210228, 5.04152346259794, 3.368643969908976, 1.6605834642741009, 3.9558940721992752, 3.375570174128487, 2.8526901733630923, 4.048473857712654, 1.6422713119267613, 2.44976684132773, 5.518679802666063, 6.907941194210067, 4.254699679469013, 2.9229431241696138, 4.545976792331317, 3.4514733277853242, 3.9508479582068388, 2.2929293004112936, 6.410263512419928, 9.560291510619649, 4.235038081430869, 1.3654021123083564, 2.4402915652877675, 3.149421424647761, 4.733672426447953, 2.926388734171524, 3.7027695443319173, 2.9692888912956446, 2.6212405172361, 4.828181264315575, 4.749174477956525, 2.3374015317373713, 2.8065882662298263, 1.3482905790308286, 1.9865016996088227, 1.728833386924921, 1.4163918759605831, 1.2783670635201945, 1.6860624269221691, 3.271295014525933, 2.638790432583089, 3.471490555336264, 5.318560215483736, 1.8824335019195482, 3.840925704622114, 2.4717075747125135, 7.9203883561135004, 2.463713747773892, 4.15478613484164, 3.4772532590948084, 6.691730435252049, 5.6990067626397405, 4.856456329078289, 2.826474818141878, 4.301096346124908, 5.442543306570125, 8.235243177926705, 8.84022316379447, 1.7123293751664803, 2.0996177686846975, 1.5168597905563965, 1.483561531753386, 2.4713658214813625, 2.110115753316879, 1.5685548958033828, 3.1932535348420568, 1.9765319700222141, 3.43774710821985, 3.7164143914479215, 3.619679296807379, 3.710517983797562, 1.6979094711620617, 5.262848908336321, 4.467409915938866, 3.2858914394768086, 5.511971775764578, 2.740949756186934, 3.53499995853744, 3.547581233127764, 5.132725217860158, 5.934214658223941, 4.258461456074636, 3.0456730512519803, 5.285868803808982, 3.5610559521953515, 1.6584412229478662, 2.8477117799643383, 2.3003733161892144, 2.916090270035509, 1.154806671303338, 2.7243523156217657, 2.985911120409324, 2.4258893092444853, 3.841088958335567, 3.0425692105738906, 1.528952242440342, 2.1155574752863746, 0.7743849855439683, 2.3354188845722255, 1.3071948615422937, 3.1739322853276777, 1.214358609843499, 1.0568738607238073, 2.5596331993482373, 1.6661369537961497, 1.1318287216492062, 1.8330537198997259, 1.5295793661751302, 1.1467080964480618, 5.1003764254650985, 4.182772609432916, 2.1572800961771046, 1.4151135323556576, 2.254321045385429, 2.3002326530898305, 2.998455417633343, 1.0174121446297832, 2.61155371882527, 1.9383628879101433, 2.012736117742187, 4.127813894562269, 2.850452035807445, 3.3980058631629415, 2.4533260619515893, 2.051467599982448, 2.9990395940186394, 1.7442714896928848, 2.729473561619702, 1.7624282513224594, 1.9615737735912047, 1.5285806053992628, 2.4274723763802344, 4.94213388296467, 3.151600831239123, 2.457302084465541, 3.4671495926061064, 2.966874689194701, 1.6315471913533324, 3.8389550101519174, 1.8484364072957176, 2.7817151440275736, 0.5249349522321861, 3.175777444111051, 4.86549410975513, 1.9925303759806106, 4.08267336672236, 4.545910624388136, 2.0298064827218836, 1.5254657173438944, 1.1973246231679975, 2.0633527853032225, 1.5962395506445999, 0.9274622315397135, 2.804753678270289, 4.367469230698473, 5.086541232127095, 6.399321537560195, 4.421910546237769, 5.418453110711429, 1.2406999956992137, 2.7304379941564516, 1.6439164732804352, 1.1552650251940144, 5.891584679780286, 2.94546124590097, 2.463271748997735, 2.3015670881637744, 2.7594219998687586, 2.1260264269426665, 2.6089857953351974, 2.600566693939444, 3.507490235423459, 1.4632613836627038, 2.436199447852276, 4.874279032761536, 5.82757157544766, 4.067882794014266, 1.6678040960261258, 1.5093301563254904, 0.6002338281281726, 2.31242808734439, 2.496488327146882, 4.631246378533319, 2.4984659744261406, 7.599819392477033, 3.0616513701284416, 2.3416847596752097, 2.358932532082816, 0.9290385557964048, 0.5586488821746708, 1.0692137710826226, 2.1009126994891467, 2.357597862545605, 3.1900727613215776, 3.4693868689757763, 2.296151433586607, 2.5565723027818748, 1.8477235032822534, 1.7427282313954329, 2.974928366308409, 7.272818297392207, 5.247594443798957, 2.4371520572233383, 5.625543375083699, 3.13425972571346, 3.588417674897183, 3.525544401926599, 3.0703532321233187, 3.2778400689811447, 3.459806896167749, 2.2560907541762267, 2.2161572915043273, 1.6007686237707262, 2.186349081754765, 2.280646742217179, 1.3290474207991962, 1.9270320206329647, 1.792557308842616, 1.5505930615037564]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td48e734624474efcb87167e2381ad671","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [2.825499176078389, 2.6126967574801707, 2.1088618204493783, 2.6439115856187563, 4.300224697893116, 2.0785783533005846, 2.211922267203176, 2.01209476053936, 2.826124046188246, 3.178924547887247, 1.1811248107689714, 1.5703234671909756, 1.8758721077221991, 6.9819736569971536, 2.994771599267327, 2.0248360829866776, 2.204567903259382, 2.328272188995195, 1.3906618967865303, 2.881943888619641, 3.127770297704106, 2.744304874627468, 2.6239832008378055, 3.733834088974114, 3.08982218089752, 4.097851347277265, 3.3272866093602156, 1.6869904248652876, 1.6133626964518193, 2.331953832132984, 2.0963177339915138, 3.2907010874561107, 2.7910778498779836, 1.8789135044274208, 1.8111453938018218, 1.5826656175470901, 1.9110904958028179, 2.2602059522383193, 0.35548067875772466, 1.6915320582195237, 1.6587131720773605, 0.7695613757041864, 2.107768420764675, 4.5152286946395135, 3.357466814811127, 3.928408782913893, 3.117404540006614, 1.968071352808172, 0.9081207169169371, 2.088460624752447, 1.0892021687623625, 1.0474948336555139, 2.7242393482419587, 4.111285150973383, 3.4599668761124835, 2.4330057386552584, 3.409328370912658, 4.257456061922822, 4.357693393616149, 2.9698675962561545, 3.508445039470188, 2.6175525557505073, 2.3819503937410738, 3.345030009944815, 1.6670252459988368, 3.488260034895461, 1.653720371167677, 2.8708163909489963, 0.9106001460522304, 3.4590310102333546, 1.577489203167182, 2.4095831360618085, 4.044908514463165, 2.008782572475169, 1.3422200196946223, 1.581586646934671, 0.9218562432079596, 2.6024663609630596, 4.1588137157162945, 3.617688363375406, 4.340173211005179, 1.7546916995477533, 3.708274646776056, 2.7989880667765052, 5.3097349416064725, 4.908871853137455, 5.826290207672986, 1.9750454534388018, 2.0406616554287567, 1.9664014489994022, 1.4806149138438855, 1.703469085249757, 5.377111478271203, 4.728185804945023, 1.6237990755426124, 1.1993434119747648, 1.8496074154375899, 2.7962389798989395, 1.7102245358514925, 1.413167232176867, 1.4324280878746793, 3.003606889558923, 2.0390954674668826, 1.8438380383859867, 1.0602186699094132, 1.8056887863364228, 2.8199446938527877, 2.3355344649365137, 1.9564894020938117, 1.4758258984076038, 2.1435899688823774, 2.339476169158636, 2.267689363281568, 2.270404564517582, 3.093797937763697, 2.3983091568276285, 1.8546911199278129, 1.5308180874934496, 2.812631855179394, 2.8210239598659266, 4.918648562082614, 3.4686795991686905, 9.749175306918103, 5.072078918617497, 1.9675353545168266, 3.711882533566567, 2.73008965493763, 2.364433336509251, 1.4337843628715747, 3.5462605536796934, 4.982845104814564, 3.207657151714247, 4.397772449180607, 3.9356351015354347, 5.9347304780808505, 3.3623650538536323, 8.775734353317212, 2.9720667303839075, 3.458406836236046, 4.138940704761151, 5.497273896418321, 2.1714284779270288, 3.8226352654604834, 2.7349111371759887, 2.6211524751483726, 1.9593677808149201, 1.642718841940945, 1.1711270991293647, 1.1591135433670643, 1.0940586694738124, 1.4059573006193606, 5.13515254800381, 5.899151576094352, 9.87728562254507, 5.8408720478994205, 2.856628844789963, 2.7137076498286365, 4.506841391940242, 4.654093352320666, 3.8135318033076095, 8.015002190449593, 3.1475441004612286, 2.9858510868235264, 3.451226574161223, 2.491566373310091, 4.192285706296074, 5.004712517421346, 3.959995524467658, 1.6053412813709402, 4.494833583224329, 6.049738270940672, 3.298499648950557, 3.1262591239438255, 1.8833412073681486, 1.724938241202407, 3.463144146307167, 2.2978961259605644, 2.7062758514596323, 2.9493845023809104, 3.4858164567340952, 5.6124705501214525, 3.267220889195332, 4.106229042040316, 3.717102720807451, 3.5276649028246196, 0.8028945138429749, 2.3051662613931247, 5.83565050764319, 1.0429590745586448, 1.2505778495056183, 3.2130426129630543, 2.2461767033928712, 2.4715813842271235, 3.3750057463474814, 2.2127747633840955, 1.6650778706489489, 1.514687792257977, 1.513962543700033, 2.002966040800981, 2.3437771095060684, 2.452846398456128, 1.7892860602071008, 2.4839052776456962, 1.2184498127391536, 3.3685087633639714, 2.3109205956074996, 5.063395365634473, 3.8787805933266486, 4.723041899735992, 3.1224377490756803, 4.26511987557277, 4.769056324776985, 2.3075070900332557, 2.2287465740367933, 3.008841365620257, 4.28695241319684, 1.4905451548469193, 3.2745332998376786, 3.5283824402234485, 6.410167339936436, 2.4878490840853384, 5.211014139337417, 3.728679767266778, 3.7221451530564402, 1.8722454259643149, 2.1524480915101214, 0.8014395492702645, 1.1871478127285076, 1.414019004749616, 1.5201376526019887, 2.961076786707069, 1.8565355172540938, 1.4865319015226979, 2.267377382044348, 0.46386391247327785, 2.323253046544471, 2.3826614737481977, 1.2365401841590224, 1.7570044197081816, 1.4444894428614197, 1.73010996416187, 2.645396282368333, 2.3835552433276974, 4.285349606546503, 2.3013581907646414, 2.4784518075005146, 2.7619184035140876, 3.4544372673109893, 2.7941624137226473, 7.4738559596513605, 4.819178873167657, 5.230150879436746, 1.938858402165104, 0.8230177527400079, 1.0191405452494378, 2.393066652185504, 2.3534706110391683, 2.4355445081986233, 1.9692383924199865, 2.86194037684722, 4.186550921117171, 3.694468238607884, 1.818354440535489, 2.198460321501985, 3.7489390081690446, 4.0704559107147125, 5.608101326533773, 2.5874212609877705, 1.384666566443976, 1.9460566073000063, 1.467055781347091, 2.131326263249822, 2.5826493100408774, 1.779412713602177, 1.8493640223110654, 1.8292675504376366, 1.2991616291457124, 3.220634760607378, 2.921097150646196, 2.610066658138976, 4.152465921851069, 2.0297440032302037, 2.3550432525463334, 3.10173967167209, 4.780381637760802, 2.8365269036256104, 3.8770016511293814, 4.596991282383746, 4.472761662405232, 2.127474214867116, 2.001921873217785, 0.9581100388723905, 1.6736448926129153, 4.473236875719037, 3.3493652005595558, 6.035909918450691, 6.456700782047899, 2.7415030026765126, 5.903464084039059, 3.1902216633456404]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta66c81ca71ff43bf8fbca89648a3fe29","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [2.1256669644587323, 3.385812219318919, 1.3610639007357708, 3.977010292000751, 1.9264754194179872, 1.5878167937654715, 1.996839234745588, 1.774580358414171, 2.9079456791476295, 3.2169567658338885, 0.9310739908699847, 2.2453454560498356, 2.0936348094213626, 1.8009185566846821, 2.7346402376921777, 4.891994603682128, 2.3259447199898062, 2.5884886185668914, 2.153941716880265, 1.7008482299188763, 1.9862525525793964, 2.615064063364631, 2.1258208618814525, 3.803031251205584, 3.23790740200526, 1.7725404588993856, 2.172382473676632, 4.803609226351924, 4.390408117041945, 3.053039447986063, 2.5427592496340616, 1.9756993926630813, 2.111215227892274, 4.801449437265231, 1.9637359917760844, 1.043792713706415, 1.0916434806787603, 8.050171929170398, 3.693957297765591, 3.0382671566241397, 3.5121355201801805, 1.107938812233999, 2.5968675179838767, 3.076810861375583, 4.948142026543355, 3.6961204746222327, 3.861787599286869, 3.083177689761572, 0.8214865156861636, 1.2307435946602174, 1.3335997694450479, 1.6628059795554027, 1.2286770934599096, 2.6464343514325788, 2.8978190046920256, 1.7966740110426416, 2.2214587905681893, 3.3792829907063378, 3.2386516969171577, 5.332866590074066, 2.985406674170531, 2.659494462440552, 2.433907040831077, 2.678737598720134, 2.867796615594846, 2.2918667852502588, 3.4504454682404058, 3.2309416230246795, 1.2578448265494382, 1.710119328126118, 0.659217286629399, 2.254034122078376, 2.322724926233776, 3.2351065949639017, 4.409872625385142, 6.525222811586663, 4.006247406769934, 3.3354914344588313, 0.9727213800243463, 4.13424370189117, 3.8011608424641987, 4.636067954267005, 2.6458845840856124, 2.0487504632018054, 1.8659726550548594, 2.818713455649623, 2.9470238933219677, 1.995486485920666, 3.787355269497412, 2.7646892348258554, 3.8116355078657547, 1.6587166585914697, 2.484357194886105, 2.0563250390175405, 3.080878562020204, 2.2815182107147827, 3.8580725892007703, 2.511216455565739, 2.9757944689529583, 2.753374896245552, 1.431178684043215, 1.5510541238810933, 2.5638846598238905, 2.5812658263174884, 3.979280008197996, 3.1352706092721423, 2.503291460215141, 2.391452819984409, 2.2723292603430294, 1.69251689020517, 4.1126712423331835, 3.2924276452757204, 1.8488058289481402, 3.710902392967663, 2.2185066670677696, 2.4696520608381887, 4.050035407075253, 3.7903551002217477, 6.2124731186360025, 6.015484678052896, 8.758293544968797, 3.679461488776923, 3.3687247714146427, 3.9971165695734374, 2.3695239631348475, 3.849842652050105, 2.5104470058974813, 2.4780518486400434, 1.8158330488552825, 2.868082447352034, 3.1768171120680986, 2.9607629213468907, 1.0649205632709755, 1.1734636600216681, 3.6674622368117147, 6.8657962370111285, 3.0695935142368405, 3.1459942010990876, 4.537813067935195, 1.6913106257889112, 2.465770825995316, 1.1433469479222693, 3.3683114616331107, 3.542559973604947, 3.450749261424291, 2.0928522477182625, 3.1664718303237596, 1.2493617247095958, 2.581092192554502, 1.3894866867276108, 2.067226302901795, 6.300441907555519, 2.8378644372125557, 2.8066458521925832, 1.980111505767492, 1.9822117632624838, 2.425698640199418, 1.9231560321025556, 2.653857277451777, 3.5897724555088204, 3.7072720686252563, 4.081765526197834, 1.2701724783430635, 1.9577981916452876, 3.5046606758758614, 1.9808043856955047, 2.7494064367137194, 3.075076738218987, 2.4353944509890995, 4.972238911438825, 1.6283872217543525, 2.84113003828255, 2.2025346317383705, 2.9472515876009715, 2.3626035048187743, 2.484921426092377, 2.395919827145749, 5.408161086903725, 3.8226683270612996, 2.031424308328129, 1.8502629037090306, 1.7799249933745367, 1.9787797373502827, 3.0136567303779027, 5.877600405371718, 6.031620841256891, 4.2435330692504865, 3.3332991045784923, 4.646374827230839, 2.9910077023762764, 1.710009682139285, 3.729373675066708, 4.289441758671295, 3.9618195052589376, 5.207934073407642, 2.641193353088728, 4.417607597673263, 6.905430688483035, 2.968374916561453, 2.7889581941081545, 2.64235115394537, 1.687969070228833, 3.802823415550573, 1.646700113864907, 4.428086735079897, 2.252306310784598, 2.0557375075164375, 2.0041980125500833, 2.6798353979697493, 3.289631814681591, 3.721425649836671, 4.2518848500242115, 1.3722553630337375, 1.7172823089780707, 2.6320844167343167, 4.308014997884844, 4.428348991244813, 2.8013893639500345, 4.819287889414003, 1.6917856041261417, 3.735229237585233, 2.1768085413928135, 2.0811112387479853, 2.937732120475697, 2.818475261131203, 3.612062497571203, 1.5423021569829456, 1.8419403180536356, 1.1416878404183668, 2.3775346337505963, 5.182433048753409, 3.3808799409855608, 2.694260086901951, 1.9287704158897154, 3.091574100845247, 5.404915903672445, 3.344130483246926, 2.4892198446551235, 4.4953962766562165, 1.7154660402379414, 4.0003204967272445, 3.169081808943712, 3.560564487002986, 3.720846250113311, 5.271457631310589, 2.323375934290207, 3.5961080927692426, 7.922963890742578, 3.4016153202533252, 4.443767853507185, 3.660732976886178, 3.5015310247975338, 2.752993306744148, 2.246925240663163, 1.6810391234885433, 2.32943685261968, 2.045613751458503, 1.5981586241479258, 6.540677748916464, 1.8003818502919742, 6.144740291154152, 8.765524734132427, 4.392013317065022, 5.314265789874833, 3.824638768370407, 2.5957250325605434, 2.0147316389666474, 2.375781984343095, 3.6836376397247, 2.8204358642947382, 1.541913048132464, 2.1590231313889245, 2.7888620457704367, 5.953679105639435, 4.327983433837339, 4.205125276477874, 7.11752746194844, 9.10556839984529, 7.249379293346221, 3.898046156645547, 4.570225238172012, 2.647852429083946, 1.1993584552849899, 1.3886593253300534, 2.2326169706250614, 3.497825363053303, 3.407452141499805, 4.1541412703686555, 0.8088833339981932, 1.3087893585250352, 2.241188938770062, 3.668291655354758, 1.7118039539627634, 0.8277927669535214, 3.619335203523077, 4.55665717650832, 2.524804179872926, 2.5040267183831775, 1.455503950645843, 3.2233725591254276]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t98453bb11e7e4625a407241e68b80ae3","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [2.8311838398288316, 2.433790844905226, 2.651415429428114, 3.073049800151811, 3.6959866001806296, 3.6742935327411788, 3.6382588954121546, 3.20519005578734, 4.873282121909719, 2.9932273285381257, 2.781459163739303, 3.268343226777966, 0.6076642032644158, 3.6673495233395763, 3.1544625791796403, 1.4985489325601338, 1.0484973389429544, 1.532277866989362, 4.454890166039807, 2.759967916612613, 2.2303422572698017, 2.1524466015608175, 6.939301212262316, 3.8891954012836027, 4.733093817938592, 3.138316919159248, 3.4562877168361323, 2.3461969916785397, 7.541534080795943, 1.3542182412964736, 2.6387576792166794, 2.6705975820987047, 1.4108597648399408, 1.5635759076785218, 1.608778018745561, 2.301620877190766, 2.421446182984849, 2.074330420972255, 2.9526268826948225, 2.413116746262822, 5.432427509126226, 4.642316025512929, 3.0072156940109673, 2.925168514972375, 1.341667372181034, 2.6690723470885223, 3.279609011792491, 1.6639601984491204, 2.0482451541089857, 1.1817065842972356, 3.33353108905911, 2.5893183477651185, 7.211637472287875, 3.8091908535269057, 1.7811700845937681, 4.088839583378389, 4.16123799154651, 3.31065462103855, 4.6683192646648575, 3.6839953604103566, 3.676437636118727, 5.040300755084623, 3.1662980544550696, 2.982301087184188, 3.434763052662851, 1.4016901024369808, 1.367863942989275, 4.417223777957123, 3.577712585068239, 0.4750449500787383, 2.185461651847096, 4.220591402502336, 1.0689633859688679, 0.2374307971948421, 1.3791899490741208, 1.4711267615810957, 1.9377197978295706, 3.329977910145681, 3.8593400725212224, 4.597401282496097, 2.393118696176336, 3.496956554415762, 2.6952584997433124, 2.6280802694642365, 2.2392250132738223, 6.538942204576893, 3.916128083666479, 3.9773928694198104, 3.5750731382145933, 3.4827926964904883, 3.4889831929593584, 1.7727979022259037, 1.3476475994407613, 1.1425363666618609, 2.2837808125205483, 2.370663183100896, 1.9552914242375616, 2.0466393806238465, 4.029319591365903, 3.9213460039686403, 4.58414178456627, 4.298646743116456, 2.3881757552671306, 3.8334989354211215, 5.079727982077197, 5.88898545918904, 4.4198229270582905, 4.078708829889494, 3.0516377398500887, 1.7219346394561945, 4.043423003714789, 2.9621136552445195, 2.2852435808796403, 4.916119484464695, 2.8875348664400007, 3.4389042295163685, 7.662401269115734, 5.48076167256606, 3.6020928156236818, 4.95345323732416, 2.2095623409244696, 2.002942956902934, 2.40647095768616, 4.522460390939693, 3.043960293849603, 4.776362093564863, 2.031009076687493, 2.472963219346143, 4.960434470846632, 4.7461165975971, 5.238614847906642, 5.851126370716456, 4.215449586720203, 2.8748275583586254, 3.1519562082445356, 2.728785118858281, 2.625513288750247, 1.8089861547055588, 1.7316476045537974, 4.3632226434929455, 1.065516734357067, 2.101503580050298, 1.000175691015885, 1.0552182853244965, 1.351549144206537, 0.7824159631649182, 0.7286490165537515, 1.7256307306329701, 1.8037388467362507, 2.4420411621412486, 5.137929237503783, 2.476342842418755, 3.0450669664124486, 4.7066329353711, 2.12525862319868, 0.9668560267041335, 1.8677394985138045, 0.9929906735007533, 2.2192254933510718, 1.4769677171946967, 1.4289569071558021, 0.3763353539623012, 1.1262360541790466, 1.3715198553647716, 2.775585450749196, 1.636663119006496, 4.091325767056236, 2.4258200059645882, 0.9592478051185483, 2.300153353869636, 2.2952632023946573, 3.0674168903988748, 4.914660609859185, 6.546714731396912, 5.79302878269446, 2.9562777336792494, 4.230398208498835, 2.223063274055824, 1.7431048946203163, 3.164281859933651, 3.772945451512121, 3.391495534266848, 2.9707038153317114, 4.463453507666217, 3.396848936213402, 3.269299297311744, 5.639533670614618, 2.571472682452776, 4.1855688711268675, 1.269288922999654, 4.18555109564834, 3.1407395324610707, 5.905341357799322, 3.859604714275497, 4.560327273319414, 6.642426790971024, 2.663858263444083, 1.220293494611029, 1.4454288133700162, 1.0728578908237494, 1.702300829131337, 1.54152387120666, 3.660081875797346, 4.04612017559594, 1.3347278761924897, 2.072082510212331, 1.1474606266065457, 1.6324031254886755, 2.075869051853114, 1.912590824296364, 1.2933561879172644, 5.707398073532807, 4.4992418470704445, 3.3869304101262805, 3.203392028385647, 3.7406307830304923, 3.624745306964777, 2.520810087055676, 1.622334648413945, 3.509599361036185, 3.7070320747848045, 2.1442063567364413, 2.5754600112700614, 4.413790561035428, 3.0175705548380503, 5.212317735791074, 2.8763815232712298, 3.4638307146743785, 5.070836009062545, 3.2427096299855673, 1.8437805896425952, 0.9892380420343806, 1.1519913745164814, 0.9485269573182495, 2.983648807787646, 2.476054907696074, 1.5929570020378967, 3.305803584940765, 1.2507492558415556, 3.26502380420092, 4.235409376177667, 1.5470884559515337, 0.7949447088950937, 1.7092802195200743, 4.009096399509032, 5.598517035944433, 3.0164071984709637, 2.764412075354023, 1.0847593592431113, 3.4600441853721833, 2.089386438074745, 1.7009188997591271, 2.9930741290814398, 3.635387691571639, 0.928764418812684, 2.2395229030982025, 1.988071009615559, 2.0476750310769636, 1.876919627105629, 4.57694831909263, 2.9496778812010103, 2.0140352708735296, 1.6636890943792761, 4.012922466054842, 2.566193760648611, 1.6951026734964674, 2.2806651344994124, 1.8397909088933322, 2.4434864629135693, 3.4627575841556357, 4.149720876158024, 2.1434528914518114, 2.688330738513611, 2.5906077488566956, 2.760165758636011, 2.1529679017072083, 3.5880363176519743, 4.7637212618625675, 3.1660558272727073, 5.981352219167368, 4.405559028316154, 9.704848401087617, 1.8259022161684926, 2.858092579434357, 5.243185498157738, 1.761350661601557, 2.740899491993954, 3.607389731551206, 3.964547314599335, 2.4393170105801847, 1.3546207929785246, 1.8307104964607743, 2.0034019216362084, 2.307332496020802, 1.9289852797145774, 0.44363784933709144, 2.590816773424687, 2.0125409118786046, 4.894169294617778, 8.518097853569447]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te70e880624674516bf0c4e3f56b4bc7a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80000.0, "min": 20000.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td01a52f0583f4ad79dac62013b72a65d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 10.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tba43dfb6779b4eae8e6dad2336db588a","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [0.2750207847304358, 0.24420128524729523, 0.42085908284868406, 0.4225345269058469, 0.5663552797787014, 0.3617152099669304, 0.3758932900269627, 0.46536855564019414, 0.8212816762319645, 0.5639668383825228, 0.6443076286568393, 0.5334106988236567, 0.44738136980761894, 0.3377931269790409, 0.31875130040965616, 0.36500545537198115, 0.41758236691557865, 0.4063276009232421, 0.3366009741772632, 0.6211166492497815, 0.6639839709543714, 0.3934111862067575, 0.6508681925215336, 0.44050527905432785, 0.49008828432890844, 0.2643673935169819, 0.2928535973013087, 0.3345545578578607, 0.4719822733014367, 0.5032358992807693, 0.3591875463703693, 0.40850219703715573, 0.238417710703832, 0.24826043036139023, 0.44598110609825803, 0.38604883726828365, 0.4314206065959252, 0.2891830469488247, 0.33745870158717534, 0.5192028465311105, 0.6191708707060296, 0.85635157574163, 0.5563563399175195, 0.36959139123540136, 0.34441158838531283, 0.6517777264392604, 0.3880582268254519, 0.3331385740635382, 0.5215751977092281, 0.49949311653724554, 0.4021622613279834, 0.4975062631908075, 0.2701044102387539, 0.47903872342212467, 0.3069893514207911, 0.36720295900054656, 0.47209258811018656, 0.31090749158913833, 0.5081157128663272, 0.6021801160964372, 0.3319155238372523, 0.6094408694979601, 0.665944902307358, 0.23524539355700216, 0.5059533263012946, 0.31109082597618576, 0.34058404492658306, 0.28636282452749307, 0.4556084086750913, 0.3071898937285481, 0.3009557850770379, 0.47229953155093474, 0.5453419273835606, 0.4610262466896204, 0.46011939692035453, 0.44592733004542573, 0.45645989524677955, 0.3940064778853615, 0.7817841190610137, 0.5364056105034096, 0.5987618274242238, 0.5190992520340337, 0.39114331479863956, 0.3281983194591192, 0.41497547057440015, 0.46000138865328377, 0.4683335607014648, 0.5590381134434604, 0.431160782275429, 0.44871677417773126, 0.45865014865590287, 0.270575312917893, 0.2390440028577123, 0.37599200906648306, 0.463162339540686, 0.40299822075722735, 0.41923427910440775, 0.31256486051289073, 0.2628113502706987, 0.2919049101686202, 0.2820003329562121, 0.2919717972328974, 0.48063540251853465, 0.46635802202734233, 0.37820507685498167, 0.35398353367238733, 0.38272295530729783, 0.25247316332855185, 0.4193105141035312, 0.6177796954323498, 0.2774743878409643, 0.30993799212115297, 0.5038367549311139, 0.49557670384393626, 0.6030743299347772, 0.5748266976460445, 0.5711263582321392, 0.5125031038790169, 0.361106644165304, 0.587788608910192, 0.46284797961335233, 0.45531031254554233, 0.41231245894077156, 0.32188738667709443, 0.620477856462908, 0.3378624194790352, 0.48915042925284985, 0.2834796385608598, 0.3565116983534567, 0.3607400294850904, 0.41265100549667905, 0.26468695834633765, 0.2964286334659265, 0.3265774120795185, 0.35283206007632356, 0.21891098261432806, 0.3222546396854139, 0.22625938734782755, 0.31535492079845145, 0.5112643753557904, 0.41038631259716796, 0.7035707173039449, 0.5376972720630219, 0.41207611282919715, 0.4323663217165098, 0.4634746787273313, 0.4261396175680017, 0.3945081496034747, 0.33906793025349047, 0.312590402811645, 0.30600541646851526, 0.3856163621714868, 0.5487399740539116, 0.29199439710562114, 0.17461446555077298, 0.3859703242302569, 0.3447464643092682, 0.45704779152760777, 0.38183610170694376, 0.2974641250963134, 0.34604573498983565, 0.3341668445281159, 0.2670321970322846, 0.5091390511505766, 0.4268898193953999, 0.3239374467197734, 0.587824705253772, 0.5375973657173431, 0.4698061178428485, 0.49039765599003105, 0.9249829945387131, 0.5613441715548568, 0.45041448011684765, 0.47365165804205017, 0.4777280378604711, 0.24609168132788645, 0.4513476943217416, 0.629402871314816, 0.45543033137599187, 0.6188532851539189, 0.5307123015281101, 0.454381360803166, 0.9016626135640475, 0.5017953299590683, 0.37177966711626487, 0.48990672245308564, 0.4458242112214095, 0.563943331501927, 0.719089799267361, 0.6470320202433171, 0.38571044940918764, 0.46132406387481395, 0.5285018576207967, 0.47085859759618215, 0.405954781305834, 0.47150999397248056, 0.510698039697278, 0.4763385758208962, 0.4458248855358057, 0.4113129720189138, 0.4901613515552985, 0.43339573328501707, 0.4742336762739664, 0.39542714231246795, 0.5592580172689393, 0.4073330901339027, 0.5305473860066865, 0.47396297707346813, 0.4681873216451493, 0.4391124558690557, 0.41539926006119365, 0.51130031808844, 0.46224427852804845, 0.3164444322515699, 0.3955995473111597, 0.3088106413122651, 0.2718376826658894, 0.4877675470179971, 0.6692201636858508, 0.380916117893214, 0.4263879316225244, 0.2937539277749048, 0.8582564090412546, 0.40647214467373444, 0.3577185594656885, 0.4149580802171855, 0.31904007472645346, 0.36154842027873474, 0.41574140714311936, 0.5438697973481134, 0.4782903609812142, 0.4725544741036046, 0.40393897811488017, 0.4396199756812661, 0.5503004669611173, 0.5133814987986172, 0.32923007955531775, 0.2148668385171856, 0.30812234125810595, 0.259951411962452, 0.41944227357304514, 0.44481269368308934, 0.5431633406384956, 0.7345053447870955, 0.3711114913784979, 0.3064217361477829, 0.5305587019345205, 0.4302341321204153, 0.27246977423800217, 0.6223683872856297, 0.3622798656603363, 0.44347813149370113, 0.3910529167479773, 0.6437186342886534, 0.4470551097760851, 0.31624267051618726, 0.3059920485097052, 0.36407592228541275, 0.5188127915618129, 0.4032182720147299, 0.6020983345439062, 0.5463391737423842, 0.37687438648531413, 0.2705557433660921, 0.5455252835496605, 0.26746217318472565, 0.4138799946233429, 0.5629602064594904, 0.5021364518001435, 0.43629896316871714, 0.6380874573427886, 0.4722657225583772, 0.45608550459733904, 0.5420091594246078, 0.3720059382173401, 0.4302718858601369, 0.3977440596713464, 0.5160843085515362, 0.5891428977044674, 0.4968079442725656, 0.443020735951146, 0.2903714982507363, 0.211117647414642, 0.3985986298869675, 0.2788035775039177, 0.2733101668010438, 0.33110394793367887, 0.5171374584683929, 0.29298350548978586, 0.4783744231580047, 0.37752366456959763, 0.5005633038775594, 0.6154194927964559, 0.3673790764472887, 0.4134095763145992, 0.33149821427169407, 0.7367547154842006, 0.497102227716669, 0.46639375361767704, 0.6458093721454395]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tba066b0eff66415ca29e80c6a0740ded","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [0.3240132032142771, 0.41015766667931475, 0.6073487162935705, 0.3681387458162304, 0.42779306289458524, 0.3689776913261192, 0.29869353444020275, 0.4655699947454356, 0.45273613925700473, 0.41220203022812174, 0.6361522369012441, 0.7642902001716991, 0.5963183065911111, 0.3098010408070785, 0.3619936496645138, 0.5008338778419372, 0.532689846052258, 0.3929132729867444, 0.6436144000899477, 0.3042617684011208, 0.38647376933663347, 0.5658869486512856, 0.29701355192813, 0.23426776983425024, 0.3114208803958077, 0.3801363651847009, 0.4011432027280558, 0.42988551114082885, 0.49025372097530495, 0.5224802633079141, 0.5964481907844823, 0.2856004371535384, 0.5296796108861437, 0.46955086145926217, 0.6983253057217806, 0.74410310932938, 0.3708526897664872, 0.4932112296668071, 0.5981106068446459, 0.5557607948401384, 0.5146960395934488, 0.4218305717129498, 0.42368653264770856, 0.34151143129454026, 0.4682640025188129, 0.40192810285210717, 0.34106205996928773, 0.5850265319493252, 0.7752587051146077, 0.5607333576442171, 0.8415109438674067, 0.8060250769009898, 0.3562213967212926, 0.3554346710566248, 0.4179799985363684, 0.5985057703633848, 0.508959417936668, 0.2805845412808118, 0.36402241732592866, 0.36256707205344096, 0.4229567984699444, 0.45309394703023637, 0.5605869636516312, 0.423188331721956, 0.6560943150528208, 0.4414009006095597, 0.4714291881943045, 0.514041555204215, 0.5857619960599699, 0.5218492487476987, 0.6902854285781773, 0.48908445339260637, 0.43930276602094487, 0.6495045100152814, 0.8911155499436272, 0.5471842134678463, 0.6613158053044952, 0.39114197217181657, 0.3556929462392995, 0.3542228023891266, 0.45304801525934985, 0.41234805758318943, 0.4028974365829594, 0.5295715091198185, 0.22790239503284104, 0.37949828973231, 0.26164641862153537, 0.3826885842165706, 0.3811904052415163, 0.34672220429794703, 0.7099213751514424, 0.24480521139000966, 0.335032731038143, 0.2891563039633802, 0.35207654036718433, 0.5268637646853165, 0.49584610014892266, 0.6362161862211491, 0.40568186358655883, 0.5982876713439488, 0.5191645350567686, 0.38636835982223977, 0.4321658970734289, 0.6139567452392706, 0.45185600923726, 0.4237381980759495, 0.4203351185454585, 0.4996781510503728, 0.39353067066275643, 0.511509736143508, 0.28723916935820765, 0.4165651842906083, 0.4773922914215555, 0.5807251135750102, 0.38817153538771754, 0.4284521215927289, 0.7030399076660117, 0.4660651199081808, 0.4389987062163312, 0.46241212884365956, 0.2728973078903857, 0.2856990921901744, 0.26561838693917017, 0.3778087705917557, 0.45370491604961616, 0.5124972004878066, 0.49506830542306635, 0.5074508503925521, 0.3487078273077791, 0.41524713806967406, 0.3441847830442143, 0.2982820372991934, 0.39278335368403205, 0.3824094099800566, 0.2793415129600718, 0.5196647701346989, 0.23994318023781494, 0.3705413190031681, 0.3943801424559941, 0.34442874477774066, 0.3647115756745916, 0.36345069697647703, 0.31909357264501226, 0.44836371617821213, 0.44117544370904827, 0.5538992561524556, 0.47185423375029756, 0.31701040814486214, 0.40058023366886375, 0.6138838797638022, 0.37035204804696764, 0.3036703914883419, 0.33137904888479386, 0.20200226960343592, 0.3592394413475197, 0.3957775702673974, 0.41281175206431625, 0.3660740377037289, 0.28579729239476415, 0.4033360898720855, 0.2613195711917163, 0.42424455395000193, 0.4461250037810169, 0.3571184002640398, 0.39614773115488566, 0.39168150041755967, 0.3467009722912849, 0.3738334968540533, 0.4164255669903258, 0.3681008890521092, 0.3617036601470584, 0.33958953619088356, 0.5162106917231927, 0.5352202928650317, 0.5384582567851572, 0.35165456382039134, 0.3841897491792326, 0.30900338878136474, 0.37878393086428364, 0.3446349077289688, 0.2850168109607486, 0.4684051184078293, 0.33084547085524674, 0.3573660879554306, 0.30822227624389914, 0.6786582429214963, 0.4958557260229683, 0.42681213257679873, 0.7983925987596132, 0.5137778261133517, 0.47489745409851347, 0.6512825970270927, 0.4354408185338671, 0.5165845619971688, 0.4807271474595997, 0.6312494796948259, 0.713807951244711, 0.5905140293370988, 0.45993281412202197, 0.5323629740146523, 0.39819139157784605, 0.4865810491247726, 0.44786120309583766, 0.6808663967423626, 0.43766414629218214, 0.4918995283336397, 0.3568597130245199, 0.2961825422737761, 0.35353711008012734, 0.47461534247996295, 0.3490587702486361, 0.29691577919226503, 0.5057637596949399, 0.32114677518431983, 0.38548460481439584, 0.41496061870538137, 0.33826027961256666, 0.33348758597802924, 0.4303752362284969, 0.33536857461933056, 0.4942365271950009, 0.32001154133732057, 0.36820074812128617, 0.2910574562222051, 0.6243430872716716, 0.3839618554152376, 0.7676711740460651, 0.664500467495238, 0.7988018339856888, 0.4271979997946862, 0.44651048708416946, 0.5082621762002016, 0.44804584028705163, 0.6137442977993395, 0.3908031164463858, 0.6103565410499292, 0.45302203623518794, 0.3553196939108839, 0.650046594810351, 0.4190819721043002, 0.3609108219153405, 0.4460126643239753, 0.46721394928602095, 0.36237560009491665, 0.41954244443150646, 0.49927947864763766, 0.5742806236617367, 0.3802222431639123, 0.33297272245006554, 0.3429986989368522, 0.31196790346745445, 0.3851129488281293, 0.4120052051465287, 0.5297006919955752, 0.8693391259700177, 0.5218851003406046, 0.5769935213792772, 0.4007143334456277, 0.46247597399937773, 0.4587956482235423, 0.29110590053030244, 0.3107713850074298, 0.5673664658928216, 0.7078837355099676, 0.3510188857168926, 0.42077457854845957, 0.3916791052508836, 0.3109399452033179, 0.5079176117237651, 0.49269164947870286, 0.592254184394623, 0.5107222912843071, 0.5422969064968266, 0.6508257642356734, 0.5841726155426291, 0.6297622382266184, 0.38787056446573115, 0.3995104537137053, 0.3608116568066187, 0.6385362867570765, 0.42304561358247317, 0.710411442377691, 0.6616156776661514, 0.29336360090171903, 0.3741365537774822, 0.44946261795298126, 0.3800865545933005, 0.3665539979943264, 0.4495305507356509, 0.5701314375532904, 0.5763893650721026, 0.7160260468359885, 0.7205901616164057, 0.4338510099699834, 0.47923293338746153, 0.33275057879275166, 0.26605715417911663, 0.35987510433104913, 0.2626938461619067, 0.37867314708816335]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc186f0d65173455e905339283f3d46d0","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [0.5938917837642285, 0.4308628864746146, 0.3743721209524669, 0.41333508821649123, 0.6354824763137916, 0.6379653143184554, 0.5480450559707134, 0.568414561257795, 0.6380710518527636, 0.558584705361263, 0.5624245264679972, 0.46570016895861854, 0.34578853155013334, 0.5003789272758469, 0.36383286207358245, 0.29431393144639395, 0.40390724934790384, 0.4253290935449829, 0.40427287147525137, 0.381132090659444, 0.545478015434413, 0.3344224271075322, 0.4561618428172544, 0.4625740539029184, 0.39460860066877806, 0.47379477177917073, 0.5173096838205575, 0.33343062188851613, 0.3356270862446477, 0.4389049541127748, 0.47926555842704366, 0.6115951345137434, 0.45579270174984426, 0.4146077029497204, 0.5202876180982852, 0.6125306289693506, 0.5586130486987577, 0.26225379150168976, 0.31325148972032263, 0.33829149283822424, 0.3704906024622351, 0.8516416220791299, 0.3898435936494974, 0.341913509665457, 0.26178273879430003, 0.3820000992536368, 0.3766280555828423, 0.3958103934486615, 0.6302883001377102, 0.7439577512483821, 0.685848010554672, 0.4778058893443572, 0.5452284255945322, 0.4762611489829006, 0.47747716856259353, 0.5349102276356842, 0.5680967158609886, 0.5481912329863915, 0.3771775113169166, 0.30882572746321546, 0.42226098324210387, 0.34789669301081044, 0.3524897259211026, 0.37588047157718923, 0.3825954288647405, 0.3387334049340964, 0.38751831351362187, 0.36086286203426055, 0.6504117754146571, 0.44881256967626026, 0.7431631312207018, 0.6140104031532294, 0.35910670933576355, 0.444682849775357, 0.3845114401314213, 0.313071306369115, 0.3557870050376204, 0.3782493485133856, 0.22158809907721178, 0.4054274708086957, 0.37064144479224304, 0.3260874004627158, 0.549327780422716, 0.7187593422790386, 0.6054975148361269, 0.34892461752565224, 0.4900449136805049, 0.4399230828784163, 0.33626680004259585, 0.4214243065208296, 0.4672586898042078, 0.8221566748253074, 0.4191256121205753, 0.5306756235448185, 0.30571504904553537, 0.4901151295584056, 0.36673380358511115, 0.4257872740214063, 0.5125842481379151, 0.37714283146354627, 0.6169667543848066, 0.3373338802326638, 0.4799078946874001, 0.3639889118597338, 0.5085095097157071, 0.439886334698186, 0.4513367130539379, 0.5641653645122126, 0.46548450112926865, 0.6921854934814368, 0.28696360521955727, 0.36208339428684955, 0.4782113562001937, 0.3791497967821574, 0.6478454294646238, 0.4323306353996025, 0.2755551767099506, 0.39334737951207577, 0.3120946059176583, 0.20699941030661995, 0.26524939618936383, 0.4063924718075496, 0.3289365923410275, 0.3642311003560811, 0.3829137698265652, 0.4157331075942837, 0.4477693173184296, 0.4297101862901116, 0.33968183869514684, 0.32807243474188796, 0.3749889684692308, 0.40247470575818967, 0.6002716087819234, 0.2983714171587472, 0.40520895696404896, 0.2684135998731339, 0.45499988449461143, 0.32165577664546013, 0.3575241030094305, 0.31363634993971, 0.4775264387960739, 0.6268331534874972, 0.3547367489501351, 0.4514985194289554, 0.44266638136037734, 0.28377906252089724, 0.40713684380019194, 0.5309789944064428, 0.3360268395539221, 0.7401753048785931, 0.48682473564178524, 0.3570937048882955, 0.3741160775978704, 0.444884565094702, 0.4069637783662728, 0.5121505804365447, 0.4188035523089574, 0.5007333165670607, 0.4706187289937116, 0.4279218686081234, 0.42132529578520256, 0.38411026046893754, 0.5871517686253357, 0.5499414036851742, 0.4078946119419678, 0.23323096385178016, 0.4400405535015058, 0.34028515135200194, 0.6188342082268473, 0.3930054328826739, 0.5479332078400634, 0.3411906913289379, 0.480272449990737, 0.432141821064312, 0.44740586196375914, 0.430347181361949, 0.43411687211540967, 0.27249128696074776, 0.46243542779002794, 0.4874142970426717, 0.8209338885806959, 0.5722576340982701, 0.5456265241842969, 0.45168188746371146, 0.36767803173013763, 0.3358827274729966, 0.3254750981541554, 0.41643138243032274, 0.3251737719987269, 0.4811189643218099, 0.6972613265424807, 0.4008736345241752, 0.4393875517709872, 0.4497598216112723, 0.3735455454368489, 0.4647385625538687, 0.3353615728735193, 0.24566854825638487, 0.3535571325533207, 0.476040026203855, 0.5684129800721286, 0.6251695482305968, 0.4406275332131863, 0.5364446172173988, 0.31324930468434575, 0.5658697542268409, 0.5171667156532498, 0.6590490736490229, 0.43142551497968556, 0.5218280826164579, 0.4416892742466636, 0.3347178551624485, 0.4636200028181892, 0.6670437274244377, 0.3362546054509785, 0.3249796706094012, 0.3699261547455324, 0.28106561996365653, 0.4106794611235705, 0.3111650522722952, 0.39505326193692636, 0.44880509264090296, 0.44328363373187096, 0.4025903605904261, 0.44930783520031625, 0.4929630778183687, 0.5456635819571409, 0.49222174635878796, 0.4609634581068136, 0.5697190482251193, 0.34850901784946436, 0.33958445469777615, 0.24133495680008782, 0.542580109428222, 0.4729277643243182, 0.4157950591813851, 0.3343029946142733, 0.4688136256755923, 0.4044812829104067, 0.3855152657127791, 0.27505335576782663, 0.41865932142098017, 0.45806635308145327, 0.48238827019606695, 0.3616457666127251, 0.45004445721318265, 0.4678061357036442, 0.2848635838623053, 0.5378410812451964, 0.2557720045988259, 0.37314826193254175, 0.3006942775913749, 0.33707111404938994, 0.40801992908310714, 0.5325479578884306, 0.6549396912633889, 0.5656380316353242, 0.6825509759665508, 0.3328350177507044, 0.30441470189983466, 0.27625825998986947, 0.1966277698677855, 0.3016491415725518, 0.28370359210656315, 0.49804838700672005, 0.3832727332224285, 0.5636104228529857, 0.4702508586602029, 0.49690230248584766, 0.48340349386561005, 0.5194995762432204, 0.5181672560825394, 0.3316683995990604, 0.34189998351275475, 0.29027532834942865, 0.33944230337834164, 0.30832620619023926, 0.2670520093306277, 0.2999011633024168, 0.491646561002654, 0.31686035513684746, 0.5605706243078877, 0.8711012082492952, 0.3764649737029949, 0.4615656636929694, 0.222373430265188, 0.3606867503492457, 0.5121078033908757, 0.695154821156819, 0.7366082591725144, 0.4865767213896682, 0.338002403074421, 0.6986969712692405, 0.5924621280985302, 0.3924824357701025, 0.5131283011508445, 0.3104162662124912, 0.44542225364120813, 0.6830188206929338, 0.4226048476604339]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t857428fe08f445c9ac6d6ef337c911e1","data","plot data",["x", "y0"],[[20001.0, 20201.0, 20401.0, 20601.0, 20801.0, 21001.0, 21201.0, 21401.0, 21601.0, 21801.0, 22001.0, 22201.0, 22401.0, 22601.0, 22801.0, 23001.0, 23201.0, 23401.0, 23601.0, 23801.0, 24001.0, 24201.0, 24401.0, 24601.0, 24801.0, 25001.0, 25201.0, 25401.0, 25601.0, 25801.0, 26001.0, 26201.0, 26401.0, 26601.0, 26801.0, 27001.0, 27201.0, 27401.0, 27601.0, 27801.0, 28001.0, 28201.0, 28401.0, 28601.0, 28801.0, 29001.0, 29201.0, 29401.0, 29601.0, 29801.0, 30001.0, 30201.0, 30401.0, 30601.0, 30801.0, 31001.0, 31201.0, 31401.0, 31601.0, 31801.0, 32001.0, 32201.0, 32401.0, 32601.0, 32801.0, 33001.0, 33201.0, 33401.0, 33601.0, 33801.0, 34001.0, 34201.0, 34401.0, 34601.0, 34801.0, 35001.0, 35201.0, 35401.0, 35601.0, 35801.0, 36001.0, 36201.0, 36401.0, 36601.0, 36801.0, 37001.0, 37201.0, 37401.0, 37601.0, 37801.0, 38001.0, 38201.0, 38401.0, 38601.0, 38801.0, 39001.0, 39201.0, 39401.0, 39601.0, 39801.0, 40001.0, 40201.0, 40401.0, 40601.0, 40801.0, 41001.0, 41201.0, 41401.0, 41601.0, 41801.0, 42001.0, 42201.0, 42401.0, 42601.0, 42801.0, 43001.0, 43201.0, 43401.0, 43601.0, 43801.0, 44001.0, 44201.0, 44401.0, 44601.0, 44801.0, 45001.0, 45201.0, 45401.0, 45601.0, 45801.0, 46001.0, 46201.0, 46401.0, 46601.0, 46801.0, 47001.0, 47201.0, 47401.0, 47601.0, 47801.0, 48001.0, 48201.0, 48401.0, 48601.0, 48801.0, 49001.0, 49201.0, 49401.0, 49601.0, 49801.0, 50001.0, 50201.0, 50401.0, 50601.0, 50801.0, 51001.0, 51201.0, 51401.0, 51601.0, 51801.0, 52001.0, 52201.0, 52401.0, 52601.0, 52801.0, 53001.0, 53201.0, 53401.0, 53601.0, 53801.0, 54001.0, 54201.0, 54401.0, 54601.0, 54801.0, 55001.0, 55201.0, 55401.0, 55601.0, 55801.0, 56001.0, 56201.0, 56401.0, 56601.0, 56801.0, 57001.0, 57201.0, 57401.0, 57601.0, 57801.0, 58001.0, 58201.0, 58401.0, 58601.0, 58801.0, 59001.0, 59201.0, 59401.0, 59601.0, 59801.0, 60001.0, 60201.0, 60401.0, 60601.0, 60801.0, 61001.0, 61201.0, 61401.0, 61601.0, 61801.0, 62001.0, 62201.0, 62401.0, 62601.0, 62801.0, 63001.0, 63201.0, 63401.0, 63601.0, 63801.0, 64001.0, 64201.0, 64401.0, 64601.0, 64801.0, 65001.0, 65201.0, 65401.0, 65601.0, 65801.0, 66001.0, 66201.0, 66401.0, 66601.0, 66801.0, 67001.0, 67201.0, 67401.0, 67601.0, 67801.0, 68001.0, 68201.0, 68401.0, 68601.0, 68801.0, 69001.0, 69201.0, 69401.0, 69601.0, 69801.0, 70001.0, 70201.0, 70401.0, 70601.0, 70801.0, 71001.0, 71201.0, 71401.0, 71601.0, 71801.0, 72001.0, 72201.0, 72401.0, 72601.0, 72801.0, 73001.0, 73201.0, 73401.0, 73601.0, 73801.0, 74001.0, 74201.0, 74401.0, 74601.0, 74801.0, 75001.0, 75201.0, 75401.0, 75601.0, 75801.0, 76001.0, 76201.0, 76401.0, 76601.0, 76801.0, 77001.0, 77201.0, 77401.0, 77601.0, 77801.0, 78001.0, 78201.0, 78401.0, 78601.0, 78801.0, 79001.0, 79201.0, 79401.0, 79601.0, 79801.0], [0.4344424558551425, 0.4124709165606936, 0.489451137417544, 0.347682672194458, 0.2927038666101348, 0.36681053733787783, 0.4236116906443663, 0.47435474346135437, 0.3481960526173341, 0.32321806451849716, 0.3247231572071284, 0.40365283751784226, 0.4990566787514122, 0.4020210979364741, 0.47299532243636305, 0.5062555979754686, 0.5212225147467021, 0.5221063933613755, 0.34427602113366823, 0.48264033723486977, 0.5471828430947271, 0.38685769862999003, 0.2933078161241618, 0.2888825923570668, 0.2780497013359337, 0.39965963924481945, 0.3116543121281259, 0.44835513730444027, 0.2137808898033079, 0.44033821013014884, 0.3263686433056602, 0.4265093380431894, 0.784595301475282, 0.5902915076618729, 0.47363171045751984, 0.44870908787621727, 0.4060519436442927, 0.33392183887591687, 0.4801174946532168, 0.6011287889554611, 0.2471627984641352, 0.31563106239961847, 0.4240621238100908, 0.4965706427934327, 0.6310269081373032, 0.5886053464322889, 0.40991552269666165, 0.6465017360144849, 0.3255876786671793, 0.6678797278170853, 0.48434480170912275, 0.3968101958665432, 0.275989213222385, 0.3485425684751787, 0.40452118107474033, 0.41044706218753446, 0.3402018113893009, 0.39744600732082047, 0.4208993285127733, 0.32826650802803137, 0.32098933868995994, 0.3864199667071296, 0.5231256545444941, 0.45511332137384114, 0.4334990594437854, 0.6348877451657041, 0.35460511741672035, 0.397770817543715, 0.4419167458770831, 0.27514640244392724, 0.46602070153985764, 0.4512248106692979, 0.7379929188058529, 0.5901217093967869, 0.44590290549979, 0.5838163787138734, 0.4110313569883915, 0.3569232255747679, 0.39012245071744744, 0.2378485022883761, 0.18484137826579944, 0.3034854945362734, 0.46604762357498075, 0.48972358818324924, 0.4911317506168318, 0.35269698881312833, 0.36772526380650056, 0.39209920341737536, 0.4433504585228798, 0.5352970536251913, 0.4605397776942307, 0.6481421519083328, 0.43504418501383413, 0.6990085349594254, 0.5503864602167771, 0.6677298052988104, 0.37989172507018276, 0.5504769247363481, 0.43641070680405664, 0.4178130010388552, 0.3142844293571657, 0.3365415476249018, 0.3352222987919302, 0.28558000072151885, 0.3448017630963669, 0.27569305183624965, 0.33237373753415544, 0.3557585241971369, 0.37086577070391846, 0.5210764808828816, 0.45106178251690804, 0.465009902640192, 0.4749468207861377, 0.39640508299683896, 0.28152881318898015, 0.4064428337956908, 0.18047004018619156, 0.3554567039418541, 0.3869998941384711, 0.3565772172529975, 0.4910208285280935, 0.44931996716401534, 0.6228480523750379, 0.32924738134362974, 0.2548175278753136, 0.36368670097066685, 0.3867080801482034, 0.4676685303043939, 0.2634460768540682, 0.32959150698603684, 0.2453693556366742, 0.3257066881452548, 0.46776362087150913, 0.5572315913313892, 0.39909830682944897, 0.3603544361776072, 0.3992929433327459, 0.6151286110180808, 0.5004759165313267, 0.3651747400967346, 0.3426573600729669, 0.535144430087582, 0.5659400684270266, 0.5665039771090195, 0.6030399706527644, 0.9512906533121205, 0.332238182682553, 0.32979911988535304, 0.5788501524821889, 0.49640141349972094, 0.20523932647123794, 0.3736526705140797, 0.26224029495664675, 0.3222248895366757, 0.537178083605527, 0.5991698073399562, 0.34978536808096994, 0.47733467271293367, 0.7275206744515615, 0.5620467862260438, 0.6964810261177045, 1.0551477342168332, 0.5552221800025925, 0.5597549827436699, 0.5250219744086214, 0.4847393441365442, 0.30608667503894205, 0.507562762319211, 0.402401244409856, 0.632793386075882, 0.43385568985954687, 0.508287627023405, 0.32927232869070205, 0.18287254332900965, 0.33719318355035877, 0.3993165099739747, 0.31433934912486183, 0.39367323687841205, 0.40203807907139727, 0.40227435399072653, 0.3477941033424805, 0.3297143692163206, 0.43503339668059804, 0.42068402224689433, 0.28428434052197765, 0.37303218294761165, 0.38665290674673464, 0.36337873126157383, 0.4109925441992464, 0.5366105770583512, 0.3307955573004436, 0.33403503830883885, 0.2569587244946234, 0.4829900011749182, 0.3013053591583433, 0.3312186002531277, 0.5319120473923885, 0.6988140046836202, 0.43232343601459106, 0.5871707327341856, 0.5613086841501395, 0.48786627624516843, 0.4091501996522129, 0.4165588575813335, 0.8124096783033322, 0.4478916747616187, 0.3635257719315333, 0.6575496029570069, 0.5307868349745255, 0.5007239974206394, 0.4868984069617567, 0.28201323582481735, 0.3227494452401779, 0.264882209787212, 0.2906649936718776, 0.3197099576836022, 0.3224217339153196, 0.2818665745893348, 0.4119638938797615, 0.3550461255594739, 0.3584753205698819, 0.4614688371638635, 0.44798037213737146, 0.2819120048728393, 0.3573132957410065, 0.4697389280260313, 0.61554867018131, 0.5070311594994341, 0.4132958464183699, 0.3219686408914501, 0.5965361380580748, 0.6675288319910627, 0.7500503521942161, 0.66064699598225, 0.38393948938282735, 0.5541686111853832, 0.2626010474809636, 0.4210242990515358, 0.8130541782227132, 0.5121770304359401, 0.31011985416643817, 0.7535661347346021, 0.417330675644042, 0.5306257799174552, 0.4431012451574761, 0.3166573295185741, 0.47355133970638685, 0.5259046427426471, 0.5394111206039182, 0.37801123112056845, 0.5349516748620873, 0.5714186705573173, 0.37555467920130714, 0.5207779754796051, 0.4208736018538026, 0.5693760448755152, 0.4425748855392555, 0.6586035460847822, 0.4494494460314707, 0.2921454671649115, 0.5445580685981009, 0.43823654357283487, 0.41548698153574737, 0.2951310581096685, 0.35043291954169026, 0.6790445795659652, 0.5225983887155109, 0.5068013618423544, 0.4959007607839006, 0.39182866059000276, 0.3704078652872228, 0.3305076050342977, 0.47494119694448333, 0.4177214442328697, 0.46188320058526783, 0.5958919870222577, 0.5110749050210159, 0.2919568545826801, 0.4175708790500764, 0.33318213108283345, 0.2586068117015696, 0.2531890481475317, 0.3755541912697557, 0.5031095085150181, 0.32648517597970766, 0.398628838208674, 0.5456328534010969, 0.45474631415819555, 0.389524835751324, 0.36073493932645756, 0.6091961068493427, 0.5158830987273746, 0.473533205697179, 0.5264615929913515, 0.4497838113523584, 0.2563178918837949, 0.45899789711783323, 0.49625989460392667, 0.3553746715052767, 0.23269729897123223]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf6246e42779d4ea08d7cbbb29777ff7e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80000.0, "min": 20000.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t57bc8fb5e25b4d4ba4a1af20783491a6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0551477342168332, "min": 0.17461446555077298}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Transform each draw before summarizing a nonlinear quantity such as half-life.
half_life = np.log(2) / fit.alpha_draws
pd.Series({
    "median half-life": np.median(half_life),
    "lower 95%": np.quantile(half_life, 0.025),
    "upper 95%": np.quantile(half_life, 0.975),
    "tree height": tree.treenode.height,
})
```




    median half-life    0.256635
    lower 95%           0.103592
    upper 95%           0.788645
    tree height         1.000000
    dtype: float64



The posterior median half-life is **0.26 tree heights**, with a 95% interval of **0.10–0.79**. Thus the estimated timescale for halving the expected displacement is roughly one-quarter of the tree's history. Multiply these draws by the saved `original_height` to express them in the original branch-time units.

Computing half-life for each draw preserves the shape of its posterior distribution. Inverting the posterior mean alpha would produce a different summary. The following checks assess sampling of all fitted quantities and the structure of the mean model.


```python
# All-node diagnostics and the separate conditional mean-design check.
fit.diagnostics.sort_values("rhat", ascending=False).head(6)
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
      <td>1.008114</td>
      <td>469.713347</td>
      <td>1270.205887</td>
      <td>472.470117</td>
      <td>0.009996</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.008114</td>
      <td>469.713347</td>
      <td>1270.205887</td>
      <td>468.278752</td>
      <td>0.010859</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_alpha</th>
      <td>1.007487</td>
      <td>539.818842</td>
      <td>1653.435239</td>
      <td>548.174389</td>
      <td>0.021910</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>alpha</th>
      <td>1.007487</td>
      <td>539.818842</td>
      <td>1653.435239</td>
      <td>579.202171</td>
      <td>0.063138</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[62]</th>
      <td>1.006745</td>
      <td>562.887478</td>
      <td>1766.801092</td>
      <td>566.858104</td>
      <td>0.011013</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[98]</th>
      <td>1.006543</td>
      <td>605.166539</td>
      <td>1841.383199</td>
      <td>617.238775</td>
      <td>0.011693</td>
      <td>False</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>




```python
fit.identifiability
```




    {'kind': 'conditional_mean_design',
     'alpha': 1.0,
     'columns': ("optimum['global']",),
     'rank': 1,
     'ncolumns': 1,
     'singular_values': (10.0,),
     'rank_deficient': False,
     'null_combinations': (),
     'note': 'Full rank does not establish identification from categories; inspect prior sensitivity.'}



<a id="understanding-the-mean-design-check"></a>

<details markdown="1">
<summary>Technical detail: understanding the mean-design check</summary>

`fit.identifiability` checks how free optima and a separately estimated root contribute to expected liabilities at observed nodes. It evaluates the design at fixed alpha or, when alpha is estimated, at its prior median. The displayed `alpha: 1.0` is therefore a reference value, not the posterior estimate.

Rank deficiency identifies parameter combinations with indistinguishable effects on those means at the reference alpha. Full rank does not establish precise estimation from categorical observations. In this example there is only one free mean parameter, the global optimum, and the design has rank one. In a regime model, the columns instead describe the free regime optima and any separate free root. Inspect prior sensitivity when the data give little information about those quantities.

</details>

<a id="how-much-evidence-is-there-for-ou"></a>

## What do the data tell us about attraction?

We assess whether the observed categories shift our estimate of attraction toward a timescale shorter than the tree's history. The log-alpha prior makes alpha strictly positive, so its central credible interval excludes zero by construction. The relevant question here is how the observations change our beliefs about the timescale within OU [Ho and Ané (2014); Grabowski et al. (2023)](#references).

We summarize this using the probability that **half-life is shorter than tree height**. This corresponds to enough time to halve an initial expected displacement from the optimum. Comparing the prior and posterior probabilities shows what the data contribute. Tree height is an interpretable reference timescale rather than a universal threshold for selecting OU.

This fit does not calculate a probability that OU is preferable to BM, an AIC score, or a Bayes factor. We examine the practical effect of model choice in the [BM comparison below](#compare-bm-and-ou-on-the-same-observations).


```python
from scipy.stats import lognorm, norm

```


```python
# A half-life shorter than tree height corresponds to alpha above this value.
alpha_cutoff = np.log(2) / tree.treenode.height

# Compute the prior probability from the fitted model's recorded alpha prior.
prior_probability = lognorm.sf(
    alpha_cutoff,
    s=fit.priors["log_alpha_sd"],
    scale=np.exp(fit.priors["log_alpha_mean"]),
)

# Compare with the fraction of posterior draws meeting the same condition.
posterior_probability = np.mean(fit.alpha_draws > alpha_cutoff)
pd.Series(
    {"prior": prior_probability, "posterior": posterior_probability},
    name="P(half-life < tree height)",
)

```




    prior        0.643009
    posterior    0.988000
    Name: P(half-life < tree height), dtype: float64




```python
# Compare densities on the log-alpha scale used by the prior.
log_alpha = np.log(fit.alpha_draws).ravel()
prior_mean = fit.priors["log_alpha_mean"]
prior_sd = fit.priors["log_alpha_sd"]
x = np.linspace(
    min(prior_mean - 3 * prior_sd, log_alpha.min()),
    max(prior_mean + 3 * prior_sd, log_alpha.max()),
    300,
)
density, edges = np.histogram(log_alpha, bins=50, density=True)
centers = (edges[:-1] + edges[1:]) / 2

canvas = toyplot.Canvas(width=600, height=300)
axes = canvas.cartesian(xlabel="log(alpha)", ylabel="Density")
prior_line = axes.plot(x, norm.pdf(x, prior_mean, prior_sd), color="salmon")
posterior_line = axes.plot(centers, density, color="darkcyan")

# The generating value is known only because this is a simulation.
truth_line = axes.plot(
    [np.log(4.0), np.log(4.0)], [0, density.max()],
    color="#262626", style={"stroke-dasharray": "4,3"},
)
canvas.legend(
    [("Prior", prior_line), ("Posterior", posterior_line),
     ("Simulated alpha = 4", truth_line)],
    bounds=(65, 245, 35, 105),
);
```


<div class="toyplot" id="tdfa99121220c4ab4b03cb429c8c6abbc" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="300.0px" viewBox="0 0 600.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t895602085c5d44b3a9ad68ce84ddd558"><g class="toyplot-coordinates-Cartesian" id="t5ff8a3fe2abd41f0b3605b2efa2c0d91"><clipPath id="t5c1a9c989ead44b6b22252b58fdfebde"><rect x="40.0" y="40.0" width="520.0" height="220.0"></rect></clipPath><g clip-path="url(#t5c1a9c989ead44b6b22252b58fdfebde)"><g class="toyplot-mark-Plot" style="fill:none" id="t49c642888a6d43d888e0bd0e2113ac65"><g class="toyplot-Series"><path d="M 50.0 248.93503890749844 L 51.67224080267558 248.8691861502602 L 53.34448160535117 248.79974474904313 L 55.01672240802675 248.72655196205008 L 56.68896321070233 248.64943975759118 L 58.361204013377915 248.5682347702831 L 60.0334448160535 248.48275826564503 L 61.705685618729085 248.3928261136869 L 63.377926421404666 248.2982487720983 L 65.05016722408027 248.19883127964997 L 66.72240802675584 248.09437326043204 L 68.39464882943143 247.98466893955458 L 70.066889632107 247.86950717094163 L 71.7391304347826 247.74867147785042 L 73.41137123745818 247.62194010674784 L 75.0836120401338 247.48908609517352 L 76.75585284280935 247.3498773542139 L 78.42809364548496 247.20407676620516 L 80.10033444816051 247.05144229827266 L 81.77257525083613 246.89172713230363 L 83.44481605351172 246.72467981193412 L 85.1170568561873 246.55004440711437 L 86.78929765886289 246.36756069679635 L 88.46153846153848 246.17696437026484 L 90.13377926421406 245.97798724760602 L 91.80602006688963 245.77035751977962 L 93.47826086956522 245.55380000872862 L 95.15050167224081 245.32803644792367 L 96.8227424749164 245.09278578370328 L 98.49498327759197 244.84776449772724 L 100.16722408026756 244.59268695081732 L 101.83946488294313 244.32726574841038 L 103.51170568561872 244.05121212779858 L 105.18394648829431 243.76423636727714 L 106.8561872909699 243.46604821726234 L 108.52842809364549 243.1563573533824 L 110.20066889632105 242.83487385148075 L 111.87290969899665 242.50130868440507 L 113.54515050167224 242.1553742403858 L 115.21739130434783 241.79678486273846 L 116.8896321070234 241.42525741054678 L 118.56187290969899 241.04051183991118 L 120.23411371237458 240.6422718052658 L 121.90635451505015 240.23026528018838 L 123.57859531772577 239.80422519704436 L 125.25083612040133 239.36389010472428 L 126.92307692307695 238.9090048436466 L 128.5953177257525 238.43932123711426 L 130.2675585284281 237.95459879802496 L 131.93979933110364 237.45460544984917 L 133.61204013377926 236.93911826070214 L 135.28428093645485 236.40792418924863 L 136.95652173913044 235.86082084109373 L 138.62876254180603 235.29761723422573 L 140.30100334448161 234.71813457199374 L 141.97324414715717 234.1222070220192 L 143.6454849498328 233.50968249935903 L 145.31772575250838 232.88042345215968 L 146.98996655518394 232.2343076479652 L 148.66220735785953 231.57122895876927 L 150.33444816053512 230.89109814283057 L 152.0066889632107 230.19384362120752 L 153.6789297658863 229.47941224690334 L 155.35117056856188 228.7477700644587 L 157.02341137123744 227.99890305777467 L 158.69565217391303 227.23281788390392 L 160.36789297658862 226.4495425905061 L 162.0401337792642 225.6491273146288 L 163.7123745819398 224.83164496044745 L 165.3846153846154 223.99719185357532 L 167.05685618729098 223.14588836954104 L 168.72909698996654 222.27787953402319 L 170.40133779264212 221.39333559243198 L 172.07357859531774 220.49245254643776 L 173.74581939799333 219.57545265506025 L 175.4180602006689 218.64258489795972 L 177.09030100334448 217.6941253986032 L 178.76254180602004 216.73037780502102 L 180.43478260869566 215.7516736259208 L 182.10702341137122 214.758372519984 L 183.7792642140468 213.75086253624013 L 185.45150501672242 212.72956030349113 L 187.12374581939798 211.69491116684347 L 188.79598662207354 210.64738926950244 L 190.46822742474916 209.58749757808664 L 192.14046822742472 208.5157678498322 L 193.8127090301003 207.43276054017923 L 195.4849498327759 206.3390646493606 L 197.1571906354515 205.23529750675112 L 198.82943143812707 204.1221044918809 L 200.5016722408027 203.00015869116726 L 202.17391304347825 201.87016048958085 L 203.84615384615384 200.73283709662576 L 205.51839464882943 199.588942006187 L 207.19063545150502 198.4392543899756 L 208.8628762541806 197.28457842448384 L 210.5351170568562 196.1257425515531 L 212.20735785953178 194.96359867284463 L 213.87959866220734 193.7990212787018 L 215.55183946488296 192.6329065120882 L 217.22408026755852 191.46617116848626 L 218.8963210702341 190.29975163284232 L 220.5685618729097 189.13460275484624 L 222.2408026755853 187.9716966640352 L 223.91304347826085 186.81202152641282 L 225.58528428093646 185.65658024447438 L 227.25752508361202 184.5063891027265 L 228.9297658862876 183.36247636098398 L 230.6020066889632 182.22588079791714 L 232.2742474916388 181.09765020750976 L 233.94648829431435 179.97883985126708 L 235.61872909698997 178.87051086919 L 237.29096989966555 177.7737286526979 L 238.96321070234114 176.689561182844 L 240.63545150501673 175.61907733731866 L 242.30769230769232 174.56334516987968 L 243.97993311036788 173.52343016598195 L 245.6521739130435 172.50039347850264 L 247.32441471571906 171.49529014757024 L 248.99665551839465 170.50916730860666 L 250.66889632107024 169.54306239278242 L 252.34113712374582 168.59800132415896 L 254.0133779264214 167.67499671785944 L 255.685618729097 166.77504608365695 L 257.3578595317726 165.89913003940833 L 259.03010033444815 165.04821053878408 L 260.70234113712377 164.22322911775407 L 262.3745819397993 163.42510516428314 L 264.0468227424749 162.65473421567157 L 265.7190635451505 161.91298628794064 L 267.39130434782606 161.20070424161452 L 269.0635451505017 160.51870218818678 L 270.73578595317724 159.86776394148131 L 272.40802675585286 159.24864151802632 L 274.0802675585284 158.66205369045238 L 275.75250836120404 158.10868459780755 L 277.4247491638796 157.5891824165471 L 279.09698996655516 157.10415809581048 L 280.7692307692308 156.65418416043826 L 282.44147157190633 156.2397935850111 L 284.11371237458195 155.86147874200938 L 285.7859531772575 155.51969042699938 L 287.45819397993307 155.21483696354647 L 289.1304347826087 154.94728339034424 L 290.80267558528425 154.717350732823 L 292.47491638795987 154.52531536127378 L 294.1471571906355 154.3714084372831 L 295.81939799331104 154.2558154500311 L 297.49163879598666 154.1786758437552 L 299.1638795986622 154.1400827374262 L 300.8361204013378 154.1400827374262 L 302.50836120401334 154.1786758437552 L 304.18060200668896 154.2558154500311 L 305.8528428093646 154.3714084372831 L 307.5250836120401 154.52531536127378 L 309.1973244147157 154.717350732823 L 310.8695652173913 154.94728339034424 L 312.5418060200669 155.21483696354647 L 314.21404682274243 155.51969042699938 L 315.88628762541805 155.86147874200938 L 317.5585284280936 156.2397935850111 L 319.2307692307692 156.65418416043826 L 320.90301003344484 157.10415809581048 L 322.57525083612035 157.5891824165471 L 324.24749163879596 158.10868459780755 L 325.9197324414716 158.66205369045238 L 327.5919732441471 159.24864151802632 L 329.2642140468227 159.86776394148131 L 330.9364548494983 160.51870218818678 L 332.6086956521739 161.20070424161452 L 334.2809364548495 161.91298628794064 L 335.95317725752506 162.65473421567157 L 337.6254180602006 163.42510516428314 L 339.29765886287623 164.22322911775407 L 340.96989966555185 165.04821053878408 L 342.64214046822735 165.89913003940833 L 344.314381270903 166.77504608365697 L 345.98662207357864 167.6749967178595 L 347.65886287625415 168.598001324159 L 349.33110367892976 169.54306239278242 L 351.0033444816054 170.5091673086067 L 352.67558528428094 171.49529014757024 L 354.3478260869565 172.50039347850267 L 356.0200668896321 173.52343016598195 L 357.6923076923077 174.5633451698797 L 359.3645484949833 175.6190773373187 L 361.0367892976589 176.68956118284402 L 362.7090301003344 177.7737286526979 L 364.38127090301003 178.87051086919 L 366.05351170568565 179.97883985126708 L 367.7257525083612 181.09765020750976 L 369.39799331103677 182.22588079791714 L 371.0702341137124 183.36247636098398 L 372.74247491638795 184.5063891027265 L 374.41471571906357 185.65658024447438 L 376.0869565217391 186.81202152641282 L 377.7591973244147 187.9716966640352 L 379.4314381270903 189.13460275484624 L 381.1036789297659 190.29975163284232 L 382.7759197324414 191.46617116848626 L 384.44816053511704 192.6329065120882 L 386.1204013377927 193.79902127870182 L 387.7926421404682 194.96359867284463 L 389.46488294314383 196.12574255155312 L 391.1371237458194 197.28457842448384 L 392.80936454849507 198.4392543899756 L 394.4816053511706 199.588942006187 L 396.1538461538462 200.7328370966258 L 397.8260869565217 201.87016048958085 L 399.49832775919737 203.0001586911673 L 401.1705685618729 204.1221044918809 L 402.8428093645485 205.23529750675112 L 404.51505016722405 206.33906464936058 L 406.1872909698997 207.43276054017926 L 407.8595317725752 208.51576784983217 L 409.53177257525084 209.58749757808664 L 411.2040133779264 210.64738926950244 L 412.876254180602 211.6949111668435 L 414.5484949832776 212.72956030349116 L 416.2207357859532 213.75086253624013 L 417.8929765886287 214.75837251998396 L 419.5652173913044 215.7516736259208 L 421.23745819397993 216.730377805021 L 422.9096989966555 217.6941253986032 L 424.5819397993311 218.64258489795978 L 426.2541806020067 219.57545265506027 L 427.9264214046823 220.4924525464378 L 429.5986622073579 221.39333559243198 L 431.27090301003346 222.27787953402319 L 432.943143812709 223.14588836954104 L 434.61538461538464 223.99719185357532 L 436.28762541806026 224.83164496044745 L 437.95986622073576 225.64912731462883 L 439.6321070234114 226.4495425905061 L 441.304347826087 227.23281788390392 L 442.97658862876256 227.99890305777467 L 444.6488294314381 228.74777006445873 L 446.32107023411373 229.47941224690334 L 447.9933110367893 230.19384362120755 L 449.6655518394649 230.89109814283057 L 451.33779264214047 231.57122895876927 L 453.01003344481603 232.2343076479652 L 454.68227424749165 232.88042345215968 L 456.35451505016727 233.50968249935903 L 458.02675585284277 234.1222070220192 L 459.6989966555184 234.71813457199374 L 461.371237458194 235.29761723422575 L 463.04347826086956 235.86082084109373 L 464.7157190635451 236.40792418924863 L 466.38795986622074 236.93911826070212 L 468.0602006688963 237.45460544984917 L 469.7324414715719 237.95459879802496 L 471.4046822742475 238.43932123711426 L 473.07692307692304 238.9090048436466 L 474.74916387959865 239.36389010472428 L 476.4214046822743 239.80422519704436 L 478.09364548494983 240.23026528018838 L 479.76588628762545 240.64227180526584 L 481.438127090301 241.04051183991118 L 483.1103678929766 241.42525741054678 L 484.7826086956522 241.79678486273846 L 486.4548494983278 242.1553742403858 L 488.1270903010033 242.50130868440507 L 489.799331103679 242.83487385148078 L 491.47157190635454 243.1563573533824 L 493.1438127090301 243.46604821726234 L 494.81605351170566 243.76423636727714 L 496.48829431438133 244.05121212779858 L 498.16053511705684 244.32726574841038 L 499.83277591973246 244.59268695081735 L 501.505016722408 244.84776449772724 L 503.17725752508363 245.09278578370328 L 504.8494983277592 245.32803644792367 L 506.5217391304348 245.55380000872862 L 508.1939799331103 245.77035751977962 L 509.866220735786 245.977987247606 L 511.53846153846155 246.17696437026484 L 513.2107023411371 246.36756069679635 L 514.8829431438127 246.55004440711437 L 516.5551839464882 246.72467981193415 L 518.2274247491639 246.89172713230363 L 519.8996655518395 247.05144229827266 L 521.571906354515 247.20407676620516 L 523.2441471571907 247.3498773542139 L 524.9163879598661 247.48908609517352 L 526.5886287625418 247.62194010674784 L 528.2608695652174 247.74867147785042 L 529.9331103678929 247.86950717094163 L 531.6053511705685 247.98466893955458 L 533.2775919732442 248.09437326043204 L 534.9498327759198 248.19883127964997 L 536.6220735785953 248.2982487720983 L 538.294314381271 248.3928261136869 L 539.9665551839465 248.48275826564503 L 541.6387959866221 248.56823477028314 L 543.3110367892976 248.64943975759118 L 544.9832775919733 248.72655196205008 L 546.6555183946488 248.79974474904313 L 548.3277591973246 248.8691861502602 L 550.0 248.93503890749844" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta90e42e9f9ed46378137fdfed378c757"><g class="toyplot-Series"><path d="M 108.69195263593227 249.94248466257667 L 117.39605389686491 249.9041411042945 L 126.10015515779762 249.93289877300612 L 134.8042564187303 249.91372699386503 L 143.50835767966296 249.93289877300612 L 152.21245894059564 249.88496932515338 L 160.9165602015283 249.88496932515338 L 169.620661462461 249.76035276073623 L 178.3247627233937 249.69325153374234 L 187.02886398432636 249.66449386503066 L 195.73296524525904 249.50153374233128 L 204.4370665061917 249.2523006134969 L 213.1411677671244 248.81134969325154 L 221.84526902805706 248.34164110429447 L 230.5493702889898 247.7185582822086 L 239.25347154992244 246.85582822085888 L 247.95757281085514 245.65759202453987 L 256.6616740717878 245.03450920245402 L 265.3657753327205 242.36004601226995 L 274.06987659365313 239.2062883435583 L 282.77397785458584 235.64992331288337 L 291.4780791155185 229.50536809815952 L 300.1821803764512 223.48542944785277 L 308.8862816373839 213.5161042944785 L 317.59038289831653 198.30329754601226 L 326.29448415924924 178.34547546012274 L 334.9985854201819 161.4167944785276 L 343.7026866811146 134.4325153374228 L 352.4067879420473 109.50920245398774 L 361.1108892029799 87.16449386503066 L 369.81499046391264 65.37576687116564 L 378.5190917248453 50.0 L 387.223192985778 54.03565950920242 L 395.92729424671063 60.04601226993864 L 404.63139550764333 73.9359662576687 L 413.335496768576 101.13113496932513 L 422.0395980295088 121.83665644171727 L 430.74369929044144 148.39915644171776 L 439.447800551374 174.9616564417178 L 448.1519018123068 199.00306748466278 L 456.8560030732395 216.4589723926379 L 465.56010433417214 229.92714723926372 L 474.2642055951048 237.97929447852766 L 482.96830685603743 242.87768404907973 L 491.67240811697013 245.7534509202454 L 500.3765093779029 247.18174846625766 L 509.0806106388355 248.80176380368098 L 517.7847118997681 249.38650306748465 L 526.4888131607008 249.88496932515338 L 535.1929144216335 249.82745398773002" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="t5c37bf44d48d4f5191ee270626d36562"><g class="toyplot-Series"><path d="M 415.5245300933243 250.0 L 415.5245300933243 50.0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t5cd28e3694054f02aa1ab765409f2d8d" transform="translate(50.0,250.0)translate(0,10.0)"><line x1="0" y1="0" x2="500.0" y2="0" style=""></line><g><g transform="translate(41.666666666666664,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(250.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(458.3333333333333,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(250.0,22)"><text x="-28.668000000000003" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">log(alpha)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t3cee02364749468fb03283a26937f1e0" transform="translate(50.0,250.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="200.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(60.07431851870718,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(120.14863703741436,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(180.22295555612152,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g></g><g transform="translate(100.0,-22)"><text x="-21.672" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Density</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Table" id="t3cbe04b17c8541d1bfc56fd1dfd87ac7"><g transform="translate(150.0,46.666666666666664)"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2" transform="translate(-5.55, -4.440892098500626e-16)"><line y1="-5.55" y2="5.55" transform="rotate(45)"></line></g></g><g transform="translate(160.0,46.666666666666664)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Prior</text></g><g transform="translate(150.0,70.0)"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2" transform="translate(-5.55, -4.440892098500626e-16)"><line y1="-5.55" y2="5.55" transform="rotate(45)"></line></g></g><g transform="translate(160.0,70.0)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Posterior</text></g><g transform="translate(150.0,93.33333333333333)"><g style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2" transform="translate(-5.55, -4.440892098500626e-16)"><line y1="-5.55" y2="5.55" transform="rotate(45)"></line></g></g><g transform="translate(160.0,93.33333333333333)"><text x="0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Simulated alpha = 4</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tdfa99121220c4ab4b03cb429c8c6abbc";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t895602085c5d44b3a9ad68ce84ddd558";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t49c642888a6d43d888e0bd0e2113ac65","data","plot data",["x", "y0"],[[-3.0, -2.979933110367893, -2.959866220735786, -2.939799331103679, -2.919732441471572, -2.899665551839465, -2.879598662207358, -2.859531772575251, -2.839464882943144, -2.819397993311037, -2.79933110367893, -2.779264214046823, -2.759197324414716, -2.739130434782609, -2.719063545150502, -2.6989966555183944, -2.678929765886288, -2.6588628762541804, -2.638795986622074, -2.6187290969899664, -2.5986622073578594, -2.5785953177257523, -2.5585284280936453, -2.5384615384615383, -2.5183946488294313, -2.4983277591973243, -2.4782608695652173, -2.4581939799331103, -2.4381270903010033, -2.4180602006688963, -2.3979933110367893, -2.3779264214046822, -2.3578595317725752, -2.3377926421404682, -2.317725752508361, -2.297658862876254, -2.277591973244147, -2.25752508361204, -2.237458193979933, -2.217391304347826, -2.197324414715719, -2.177257525083612, -2.157190635451505, -2.137123745819398, -2.1170568561872907, -2.096989966555184, -2.0769230769230766, -2.05685618729097, -2.0367892976588626, -2.016722408026756, -1.9966555183946488, -1.9765886287625418, -1.9565217391304348, -1.9364548494983278, -1.9163879598662208, -1.8963210702341138, -1.8762541806020065, -1.8561872909698995, -1.8361204013377925, -1.8160535117056855, -1.7959866220735785, -1.7759197324414715, -1.7558528428093645, -1.7357859531772575, -1.7157190635451505, -1.6956521739130435, -1.6755852842809364, -1.6555183946488294, -1.6354515050167224, -1.6153846153846154, -1.5953177257525084, -1.5752508361204014, -1.5551839464882944, -1.5351170568561872, -1.5150501672240801, -1.4949832775919731, -1.4749163879598661, -1.4548494983277591, -1.434782608695652, -1.414715719063545, -1.394648829431438, -1.374581939799331, -1.354515050167224, -1.334448160535117, -1.31438127090301, -1.294314381270903, -1.274247491638796, -1.254180602006689, -1.2341137123745818, -1.2140468227424748, -1.1939799331103678, -1.1739130434782608, -1.1538461538461537, -1.1337792642140467, -1.1137123745819397, -1.0936454849498327, -1.0735785953177257, -1.0535117056856187, -1.0334448160535117, -1.0133779264214047, -0.9933110367892977, -0.9732441471571907, -0.9531772575250836, -0.9331103678929766, -0.9130434782608696, -0.8929765886287626, -0.8729096989966556, -0.8528428093645486, -0.8327759197324416, -0.8127090301003346, -0.7926421404682276, -0.7725752508361206, -0.7525083612040131, -0.7324414715719061, -0.7123745819397991, -0.6923076923076921, -0.6722408026755851, -0.652173913043478, -0.632107023411371, -0.612040133779264, -0.591973244147157, -0.57190635451505, -0.551839464882943, -0.531772575250836, -0.511705685618729, -0.49163879598662197, -0.47157190635451496, -0.45150501672240795, -0.43143812709030094, -0.41137123745819393, -0.3913043478260869, -0.3712374581939799, -0.3511705685618729, -0.3311036789297659, -0.3110367892976589, -0.29096989966555187, -0.27090301003344486, -0.25083612040133785, -0.23076923076923084, -0.21070234113712383, -0.19063545150501682, -0.1705685618729098, -0.1505016722408028, -0.1304347826086958, -0.11036789297658878, -0.09030100334448132, -0.07023411371237431, -0.0501672240802673, -0.030100334448160293, -0.010033444816053283, 0.010033444816053727, 0.030100334448160737, 0.05016722408026775, 0.07023411371237476, 0.09030100334448177, 0.11036789297658878, 0.1304347826086958, 0.1505016722408028, 0.1705685618729098, 0.19063545150501682, 0.21070234113712383, 0.23076923076923084, 0.25083612040133785, 0.27090301003344486, 0.29096989966555187, 0.3110367892976589, 0.3311036789297659, 0.3511705685618729, 0.3712374581939799, 0.3913043478260869, 0.41137123745819393, 0.43143812709030094, 0.45150501672240795, 0.47157190635451496, 0.49163879598662197, 0.511705685618729, 0.5317725752508364, 0.5518394648829434, 0.5719063545150505, 0.5919732441471575, 0.6120401337792645, 0.6321070234113715, 0.6521739130434785, 0.6722408026755855, 0.6923076923076925, 0.7123745819397995, 0.7324414715719065, 0.7525083612040135, 0.7725752508361206, 0.7926421404682276, 0.8127090301003346, 0.8327759197324416, 0.8528428093645486, 0.8729096989966556, 0.8929765886287626, 0.9130434782608696, 0.9331103678929766, 0.9531772575250836, 0.9732441471571907, 0.9933110367892977, 1.0133779264214047, 1.0334448160535121, 1.0535117056856187, 1.0735785953177261, 1.0936454849498327, 1.1137123745819402, 1.1337792642140467, 1.1538461538461542, 1.1739130434782608, 1.1939799331103682, 1.2140468227424748, 1.2341137123745822, 1.2541806020066888, 1.2742474916387962, 1.2943143812709028, 1.3143812709030103, 1.3344481605351168, 1.3545150501672243, 1.3745819397993309, 1.3946488294314383, 1.4147157190635449, 1.4347826086956523, 1.454849498327759, 1.4749163879598663, 1.4949832775919738, 1.5150501672240804, 1.5351170568561878, 1.5551839464882944, 1.5752508361204018, 1.5953177257525084, 1.6153846153846159, 1.6354515050167224, 1.6555183946488299, 1.6755852842809364, 1.695652173913044, 1.7157190635451505, 1.735785953177258, 1.7558528428093645, 1.775919732441472, 1.7959866220735785, 1.816053511705686, 1.8361204013377925, 1.8561872909699, 1.8762541806020065, 1.896321070234114, 1.9163879598662206, 1.936454849498328, 1.9565217391304346, 1.976588628762542, 1.9966555183946486, 2.016722408026756, 2.0367892976588626, 2.05685618729097, 2.0769230769230766, 2.096989966555184, 2.1170568561872907, 2.137123745819398, 2.1571906354515056, 2.177257525083612, 2.1973244147157196, 2.217391304347826, 2.2374581939799336, 2.25752508361204, 2.2775919732441476, 2.297658862876254, 2.3177257525083617, 2.3377926421404682, 2.3578595317725757, 2.3779264214046822, 2.3979933110367897, 2.4180602006688963, 2.4381270903010037, 2.4581939799331103, 2.4782608695652177, 2.4983277591973243, 2.5183946488294318, 2.5384615384615383, 2.558528428093646, 2.5785953177257523, 2.59866220735786, 2.6187290969899664, 2.638795986622074, 2.6588628762541804, 2.678929765886288, 2.6989966555183944, 2.719063545150502, 2.7391304347826084, 2.759197324414716, 2.7792642140468224, 2.79933110367893, 2.8193979933110374, 2.839464882943144, 2.8595317725752514, 2.879598662207358, 2.8996655518394654, 2.919732441471572, 2.9397993311036794, 2.959866220735786, 2.9799331103678934, 3.0], [0.0044318484119380075, 0.00470589545425996, 0.004994876681718411, 0.005299469346262202, 0.005620372713792224, 0.0059583082464389515, 0.006314019749897475, 0.006688273483337985, 0.007081858229368708, 0.007495585321492877, 0.00793028862647259, 0.008386824478990326, 0.008866071565984214, 0.009368930758026445, 0.009896324885115538, 0.01044919845426369, 0.011028517306279633, 0.01163526820917733, 0.01227045838567921, 0.012935114972333992, 0.013630284407828612, 0.01435703174814759, 0.015116439906315835, 0.01590960881455802, 0.016737654506815386, 0.017601708119682046, 0.01850291480995674, 0.01944243258715238, 0.020421431059466092, 0.02144109009188492, 0.022502598375289194, 0.02360715190561474, 0.024755952372347647, 0.025950205455851496, 0.027191119033264547, 0.028479901292956387, 0.029817758757796055, 0.031205894217759045, 0.03264550457268755, 0.034137778586314865, 0.0356838945529737, 0.03728501787872472, 0.03894229857896831, 0.04065686869493705, 0.04242983963180817, 0.04426229942152248, 0.04615530991375145, 0.0481099038988088, 0.05012708216666709, 0.05220781050659853, 0.05435301665232671, 0.05656358717793355, 0.05884036435013118, 0.061184142942861404, 0.06359566702054004, 0.06607562669660764, 0.06862465487438651, 0.0712433239775716, 0.07393214267800027, 0.0766915526286495, 0.07952192521009997, 0.08242355829897943, 0.0853966730671548, 0.0884414108206793, 0.09155782988771728, 0.09474590256486377, 0.09800551213144548, 0.10133644994153497, 0.1047384126035284, 0.10821099925722591, 0.11175370895841531, 0.11536593818098895, 0.11904697844662146, 0.12279601409200158, 0.12661212018354195, 0.13049426058938787, 0.13444128621840604, 0.13845193343566103, 0.14252482266367386, 0.14665845717851037, 0.15085122210946042, 0.15510138365074755, 0.15940708849334806, 0.16376636348460252, 0.16817711552287062, 0.17263713169400993, 0.1771440796559568, 0.18169550827714903, 0.18628884853395852, 0.19092141467169838, 0.19559040563313662, 0.2002929067577833, 0.20502589175452915, 0.20978622494949709, 0.21457066381022855, 0.21937586174656543, 0.22419837118780817, 0.2290346469349337, 0.23388104978584645, 0.23873385043081113, 0.24358923361438659, 0.24844330255934152, 0.25329208364719213, 0.25813153134916195, 0.2629575334005263, 0.2677659162104728, 0.2725524504987882, 0.2773128571498696, 0.28204281327377, 0.28673795846320754, 0.2913939012347193, 0.2960062256414121, 0.30057049804406355, 0.30508227402665866, 0.30953710544181645, 0.3139305475709612, 0.31825816638354043, 0.3225155458790761, 0.32669829549536783, 0.330802057565746, 0.33482251480790104, 0.33875539782649555, 0.34259649261149955, 0.34634164801397926, 0.3499867831809137, 0.35352789493051795, 0.3569610650495144, 0.36028246749381515, 0.36348837547415985, 0.3665751684083982, 0.36953933872230826, 0.3723774984811051, 0.3750863858341208, 0.3776628712555169, 0.3801039635643347, 0.38240681570768653, 0.3845687302914477, 0.3865871648434168, 0.3884597367945747, 0.39018422816478526, 0.39175858994004165, 0.39318094612916593, 0.39444959748872294, 0.39556302490579354, 0.39651989242918306, 0.3973190499405971, 0.3979595354583094, 0.3984405770668631, 0.3987615944673846, 0.3989222001441554, 0.3989222001441554, 0.3987615944673846, 0.39844057706686303, 0.3979595354583094, 0.397319049940597, 0.39651989242918306, 0.39556302490579354, 0.39444959748872294, 0.39318094612916593, 0.39175858994004165, 0.39018422816478526, 0.3884597367945747, 0.3865871648434168, 0.3845687302914477, 0.38240681570768653, 0.3801039635643347, 0.3776628712555169, 0.3750863858341208, 0.3723774984811051, 0.36953933872230826, 0.3665751684083982, 0.36348837547415985, 0.36028246749381515, 0.3569610650495144, 0.35352789493051795, 0.3499867831809137, 0.3463416480139792, 0.34259649261149944, 0.33875539782649544, 0.334822514807901, 0.3308020575657459, 0.3266982954953677, 0.322515545879076, 0.3182581663835404, 0.3139305475709611, 0.3095371054418163, 0.30508227402665855, 0.30057049804406344, 0.2960062256414121, 0.2913939012347193, 0.28673795846320754, 0.28204281327377, 0.2773128571498696, 0.2725524504987882, 0.2677659162104728, 0.2629575334005263, 0.25813153134916195, 0.25329208364719213, 0.24844330255934152, 0.24358923361438659, 0.23873385043081113, 0.23388104978584637, 0.2290346469349337, 0.22419837118780803, 0.21937586174656543, 0.21457066381022846, 0.20978622494949709, 0.20502589175452904, 0.2002929067577833, 0.1955904056331365, 0.19092141467169838, 0.1862888485339584, 0.18169550827714911, 0.17714407965595677, 0.17263713169401002, 0.1681771155228706, 0.16376636348460255, 0.15940708849334798, 0.1551013836507476, 0.15085122210946036, 0.14665845717851042, 0.14252482266367383, 0.1384519334356611, 0.134441286218406, 0.1304942605893877, 0.1266121201835419, 0.12279601409200144, 0.11904697844662146, 0.11536593818098886, 0.11175370895841531, 0.10821099925722581, 0.1047384126035284, 0.1013364499415349, 0.09800551213144548, 0.09474590256486372, 0.09155782988771728, 0.08844141082067922, 0.0853966730671548, 0.08242355829897936, 0.07952192521009997, 0.07669155262864943, 0.07393214267800027, 0.07124332397757156, 0.06862465487438651, 0.06607562669660762, 0.06359566702054006, 0.06118414294286137, 0.0588403643501312, 0.05656358717793353, 0.05435301665232673, 0.05220781050659853, 0.05012708216666709, 0.0481099038988088, 0.04615530991375145, 0.04426229942152248, 0.04242983963180817, 0.04065686869493705, 0.038942298578968255, 0.03728501787872472, 0.03568389455297367, 0.034137778586314865, 0.03264550457268752, 0.031205894217759045, 0.029817758757796027, 0.028479901292956387, 0.027191119033264512, 0.025950205455851496, 0.024755952372347626, 0.02360715190561474, 0.022502598375289173, 0.02144109009188492, 0.020421431059466075, 0.01944243258715238, 0.018502914809956715, 0.017601708119682046, 0.016737654506815365, 0.01590960881455802, 0.015116439906315815, 0.01435703174814759, 0.013630284407828602, 0.012935114972333992, 0.01227045838567921, 0.01163526820917733, 0.011028517306279633, 0.01044919845426369, 0.009896324885115538, 0.009368930758026457, 0.008866071565984214, 0.008386824478990336, 0.00793028862647259, 0.007495585321492866, 0.007081858229368708, 0.00668827348333798, 0.006314019749897475, 0.005958308246438947, 0.005620372713792224, 0.005299469346262198, 0.004994876681718411, 0.004705895454259956, 0.0044318484119380075]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta90e42e9f9ed46378137fdfed378c757","data","plot data",["x", "y0"],[[-2.295696568368813, -2.191247353237621, -2.0867981381064284, -1.9823489229752367, -1.8778997078440445, -1.7734504927128523, -1.6690012775816603, -1.564552062450468, -1.4601028473192759, -1.3556536321880837, -1.2512044170568917, -1.1467552019256995, -1.0423059867945073, -0.9378567716633152, -0.8334075565321231, -0.7289583414009309, -0.6245091262697386, -0.5200599111385464, -0.41561069600735434, -0.31116148087616213, -0.20671226574497004, -0.10226305061377805, 0.0021861645174141575, 0.10663537964860637, 0.21108459477979857, 0.3155338099109908, 0.419983025042183, 0.524432240173375, 0.628881455304567, 0.7333306704357592, 0.8377798855669514, 0.9422291006981436, 1.0466783158293358, 1.151127530960528, 1.2555767460917202, 1.3600259612229124, 1.4644751763541044, 1.5689243914852964, 1.6733736066164886, 1.777822821747681, 1.8822720368788732, 1.986721252010065, 2.091170467141257, 2.1956196822724494, 2.3000688974036416, 2.404518112534834, 2.508967327666026, 2.6134165427972182, 2.71786575792841, 2.822314973059602], [0.00023935076935330767, 0.00039891794892217943, 0.0002792425642455256, 0.00035902615402996226, 0.0002792425642455256, 0.00047870153870661637, 0.00047870153870661534, 0.0009972948723054487, 0.0012765374365509743, 0.0013962128212276282, 0.0020743733343953374, 0.003111560001593, 0.004946582566635025, 0.006901280516353719, 0.009494247184347871, 0.013084508724647486, 0.01807098308617473, 0.020663949754168895, 0.03179376052909777, 0.04491816104863731, 0.05971801695365052, 0.08528865747956198, 0.11034070467187483, 0.15182817135978152, 0.2151364498537314, 0.2981911668193291, 0.36864007659898607, 0.48093547922058155, 0.5846541459403461, 0.6776419198341063, 0.7683159696241176, 0.8323024086312352, 0.8155079629816115, 0.7904958075841908, 0.732692596785367, 0.6195195746761447, 0.5333532977089561, 0.42281313406261806, 0.3122729704162821, 0.21222434882659857, 0.13958139032787117, 0.08353341850430474, 0.05002431079484109, 0.02963960360491806, 0.017672065137252477, 0.011728187698312126, 0.0049864743615272225, 0.0025530748731019594, 0.0004787015387066174, 0.0007180523080599231]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5c37bf44d48d4f5191ee270626d36562","data","plot data",["x", "y0"],[[1.3862943611198906, 1.3862943611198906], [0.0, 0.8323024086312352]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t5cd28e3694054f02aa1ab765409f2d8d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3cee02364749468fb03283a26937f1e0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.8323024086312352, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The observations raise the probability of a half-life shorter than tree height from **64.3% under the prior to 98.8% under the posterior**. The density shifts toward faster attraction, and the generating alpha of 4 lies within the posterior interval.

The data therefore favor appreciable return toward the optimum over this tree's history under OU. Next we check whether that timescale conclusion changes under a wider alpha prior. Later, the [BM comparison](#compare-bm-and-ou-on-the-same-observations) examines predictions and ancestral conclusions under both evolutionary models.

## A smaller example: examine the alpha prior

An attraction estimate from one categorical trait can depend appreciably on its
prior. To expose that dependence, keep the observations and root convention the
same and broaden only the log-alpha prior, from SD 1 to SD 1.5. This permits more
very weak and very strong attraction. Comparing the timescale probabilities shows whether the inference depends on this choice of prior spread.


```python
# Change only the prior spread on log(alpha).
prior_fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    model="OU",
    priors={"log_alpha_sd": 1.5},
    nchains=4,
    njobs=4,
    nsteps=160000,
    burnin=20000,
    seed=925,
)

# Compare the timescale conclusion alongside parameter uncertainty and mixing.
sensitivity = {}
for label, result in [("Default prior", fit), ("Wider prior", prior_fit)]:
    alpha_summary = result.parameter_summary.loc["alpha"]
    sensitivity[label] = {
        "Prior P(half-life < height)": lognorm.sf(
            alpha_cutoff,
            s=result.priors["log_alpha_sd"],
            scale=np.exp(result.priors["log_alpha_mean"]),
        ),
        "Posterior P(half-life < height)": np.mean(result.alpha_draws > alpha_cutoff),
        "Median alpha": alpha_summary["median"],
        "Alpha, lower 95%": alpha_summary["lower"],
        "Alpha, upper 95%": alpha_summary["upper"],
        "R-hat (alpha)": alpha_summary["rhat"],
        "Bulk ESS (alpha)": alpha_summary["ess_bulk"],
    }

pd.DataFrame(sensitivity).round(3)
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
      <th>Default prior</th>
      <th>Wider prior</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Prior P(half-life &lt; height)</th>
      <td>0.643</td>
      <td>0.597</td>
    </tr>
    <tr>
      <th>Posterior P(half-life &lt; height)</th>
      <td>0.988</td>
      <td>0.988</td>
    </tr>
    <tr>
      <th>Median alpha</th>
      <td>2.701</td>
      <td>3.057</td>
    </tr>
    <tr>
      <th>Alpha, lower 95%</th>
      <td>0.879</td>
      <td>0.916</td>
    </tr>
    <tr>
      <th>Alpha, upper 95%</th>
      <td>6.691</td>
      <td>8.616</td>
    </tr>
    <tr>
      <th>R-hat (alpha)</th>
      <td>1.007</td>
      <td>1.004</td>
    </tr>
    <tr>
      <th>Bulk ESS (alpha)</th>
      <td>539.819</td>
      <td>1080.130</td>
    </tr>
  </tbody>
</table>
</div>



The conclusion about the evolutionary timescale survives this change of prior. Under the wider prior, the probability of a half-life shorter than tree height rises from **59.7% to 98.8%**, essentially the same posterior support as with the default prior. Both fits pass the convergence checks. The wider prior permits a larger upper tail for alpha, so the exact strength remains somewhat prior-sensitive even though appreciable attraction is supported under both assumptions.

## Reconstruct ancestors from the same fit

Given the estimated attraction and optimum, which expression categories are plausible for the ancestors? Reconstruction reuses the fitted posterior, keeping liabilities, cutpoints, and OU parameters paired in each draw. The tied root shares the estimated optimum's posterior uncertainty.

The following figure summarizes ancestral category probabilities. General guidance on reading these probabilities is in the [reconstruction tutorial](pcm-asr-discrete-threshold.md#read-the-category-probabilities).


```python
ancestral = tree.pcm.infer_ancestral_states_discrete_threshold(
    data="trait_",
    nstates=3,
    model_fit=fit,
    inplace=True,
)

# Probabilities retain the declared low/middle/high component order.
ancestral["data"].filter(like="anc").tail()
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
      <th>trait__anc</th>
      <th>trait__anc_posterior</th>
      <th>trait__anc_mcse</th>
    </tr>
    <tr>
      <th>node</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>194</th>
      <td>middle</td>
      <td>(0.0016632318230515061, 0.7251675220995085, 0....</td>
      <td>(0.0001492890420143978, 0.001116398732513371, ...</td>
    </tr>
    <tr>
      <th>195</th>
      <td>middle</td>
      <td>(0.009118162349143193, 0.8164355687059183, 0.1...</td>
      <td>(0.0005143462654915236, 0.0011137451205213223,...</td>
    </tr>
    <tr>
      <th>196</th>
      <td>middle</td>
      <td>(0.01779141475859685, 0.8349440089024934, 0.14...</td>
      <td>(0.0008173570073567016, 0.0009991620734699448,...</td>
    </tr>
    <tr>
      <th>197</th>
      <td>middle</td>
      <td>(0.06060020519194017, 0.8364324750525005, 0.10...</td>
      <td>(0.001530898856073914, 0.0015762997222379873, ...</td>
    </tr>
    <tr>
      <th>198</th>
      <td>middle</td>
      <td>(7.293811766191907e-06, 0.99999269895771, 7.23...</td>
      <td>(2.2004085383073086e-06, 2.200473160325006e-06...</td>
    </tr>
  </tbody>
</table>
</div>




```python
canvas, axes, mark = tree.draw(
    width=850, height=450, layout="d", scale_bar=True,
    tip_labels=False, edge_style={"stroke-width": 1},
    label="OU posterior ancestral categories",
)

posterior_mark = tree.annotate.add_node_pie_markers(
    axes,
    data="trait__anc_posterior",
    size=10,
    colors=list(toyplot.color.brewer.palette("Set2"))[:3],
    mask=(False, True, True),
)

tree.annotate.add_tip_markers(axes, color=("trait_", "Set2"), size=5)
tree.annotate.add_legend_from_annotation_marker(axes, posterior_mark, label="Expression");
```


<div class="toyplot" id="t4c60ee81b0304e9daf50cfdf6d214780" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="450.0px" viewBox="0 0 850.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbbdfb11c39ad4616bf9bc44ff3ba7e55"><g class="toyplot-coordinates-Cartesian" id="tefade0b0774645c290672686101c4bbf"><clipPath id="t86d8cc2f84a6469e911b419960ba1aac"><rect x="38.494023619342805" y="50.0" width="750.0" height="350.0"></rect></clipPath><g clip-path="url(#t86d8cc2f84a6469e911b419960ba1aac)"></g><g class="toyplot-coordinates-Axis" id="t47a49101e9f74df3a4ca4d1fd2347927" transform="translate(38.494023619342805,400.0)rotate(-90.0)"><line x1="3.999915937934597" y1="0" x2="344.25012083921905" y2="0" style=""></line><g><line x1="3.999915937934597" y1="0" x2="3.999915937934597" y2="5.0" style=""></line><line x1="174.1250183885768" y1="0" x2="174.1250183885768" y2="5.0" style=""></line><line x1="344.25012083921905" y1="0" x2="344.25012083921905" y2="5.0" style=""></line></g><g><g transform="translate(3.999915937934597,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(174.1250183885768,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(344.25012083921905,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8d586f3599124901ab890c9c7f1f335f"><clipPath id="t2c88dd88684c455b814141e03f2ebeab"><rect x="35.0" y="35.0" width="780.0" height="380.0"></rect></clipPath><g clip-path="url(#t2c88dd88684c455b814141e03f2ebeab)"><g class="toytree-mark-Toytree" id="t050bffafcb364f36872f5ac7a1c5143e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:1;fill:none"><path d="M 57.3 210.2 L 54.0 210.2 L 54.0 396.0" id="100,0" style=""></path><path d="M 57.3 210.2 L 60.7 210.2 L 60.7 396.0" id="100,1" style=""></path><path d="M 62.3 183.1 L 67.3 183.1 L 67.3 396.0" id="101,2" style=""></path><path d="M 84.1 225.3 L 74.0 225.3 L 74.0 396.0" id="108,3" style=""></path><path d="M 94.1 240.3 L 80.7 240.3 L 80.7 396.0" id="107,4" style=""></path><path d="M 94.5 306.5 L 87.4 306.5 L 87.4 396.0" id="105,5" style=""></path><path d="M 101.5 341.3 L 94.0 341.3 L 94.0 396.0" id="104,6" style=""></path><path d="M 104.0 389.8 L 100.7 389.8 L 100.7 396.0" id="102,7" style=""></path><path d="M 104.0 389.8 L 107.4 389.8 L 107.4 396.0" id="102,8" style=""></path><path d="M 109.1 375.4 L 114.1 375.4 L 114.1 396.0" id="103,9" style=""></path><path d="M 107.6 278.5 L 120.7 278.5 L 120.7 396.0" id="106,10" style=""></path><path d="M 105.7 223.1 L 127.4 223.1 L 127.4 396.0" id="109,11" style=""></path><path d="M 137.4 256.9 L 134.1 256.9 L 134.1 396.0" id="110,12" style=""></path><path d="M 137.4 256.9 L 140.8 256.9 L 140.8 396.0" id="110,13" style=""></path><path d="M 152.4 213.8 L 147.4 213.8 L 147.4 396.0" id="113,14" style=""></path><path d="M 157.4 369.7 L 154.1 369.7 L 154.1 396.0" id="112,15" style=""></path><path d="M 157.4 369.7 L 160.8 369.7 L 160.8 396.0" id="112,16" style=""></path><path d="M 133.6 151.8 L 167.4 151.8 L 167.4 396.0" id="116,17" style=""></path><path d="M 177.5 358.5 L 174.1 358.5 L 174.1 396.0" id="117,18" style=""></path><path d="M 177.5 358.5 L 180.8 358.5 L 180.8 396.0" id="117,19" style=""></path><path d="M 190.8 359.0 L 187.5 359.0 L 187.5 396.0" id="118,20" style=""></path><path d="M 190.8 359.0 L 194.1 359.0 L 194.1 396.0" id="118,21" style=""></path><path d="M 204.2 377.6 L 200.8 377.6 L 200.8 396.0" id="120,22" style=""></path><path d="M 204.2 377.6 L 207.5 377.6 L 207.5 396.0" id="120,23" style=""></path><path d="M 209.2 342.8 L 214.2 342.8 L 214.2 396.0" id="121,24" style=""></path><path d="M 224.2 362.5 L 220.8 362.5 L 220.8 396.0" id="122,25" style=""></path><path d="M 224.2 362.5 L 227.5 362.5 L 227.5 396.0" id="122,26" style=""></path><path d="M 225.4 321.8 L 234.2 321.8 L 234.2 396.0" id="124,27" style=""></path><path d="M 244.2 267.2 L 240.9 267.2 L 240.9 396.0" id="126,28" style=""></path><path d="M 244.2 267.2 L 247.5 267.2 L 247.5 396.0" id="126,29" style=""></path><path d="M 249.2 213.7 L 254.2 213.7 L 254.2 396.0" id="127,30" style=""></path><path d="M 264.2 374.8 L 260.9 374.8 L 260.9 396.0" id="128,31" style=""></path><path d="M 264.2 374.8 L 267.6 374.8 L 267.6 396.0" id="128,32" style=""></path><path d="M 269.2 372.7 L 274.2 372.7 L 274.2 396.0" id="129,33" style=""></path><path d="M 284.2 337.0 L 280.9 337.0 L 280.9 396.0" id="130,34" style=""></path><path d="M 284.2 337.0 L 287.6 337.0 L 287.6 396.0" id="130,35" style=""></path><path d="M 285.5 158.2 L 294.2 158.2 L 294.2 396.0" id="132,36" style=""></path><path d="M 304.3 321.3 L 300.9 321.3 L 300.9 396.0" id="134,37" style=""></path><path d="M 304.3 321.3 L 307.6 321.3 L 307.6 396.0" id="134,38" style=""></path><path d="M 319.3 330.4 L 314.3 330.4 L 314.3 396.0" id="136,39" style=""></path><path d="M 324.3 346.8 L 320.9 346.8 L 320.9 396.0" id="135,40" style=""></path><path d="M 324.3 346.8 L 327.6 346.8 L 327.6 396.0" id="135,41" style=""></path><path d="M 326.8 225.9 L 334.3 225.9 L 334.3 396.0" id="137,42" style=""></path><path d="M 344.3 285.9 L 341.0 285.9 L 341.0 396.0" id="139,43" style=""></path><path d="M 344.3 285.9 L 347.6 285.9 L 347.6 396.0" id="139,44" style=""></path><path d="M 357.6 302.4 L 354.3 302.4 L 354.3 396.0" id="144,45" style=""></path><path d="M 357.6 302.4 L 361.0 302.4 L 361.0 396.0" id="144,46" style=""></path><path d="M 375.2 311.2 L 367.7 311.2 L 367.7 396.0" id="147,47" style=""></path><path d="M 377.7 361.6 L 374.3 361.6 L 374.3 396.0" id="145,48" style=""></path><path d="M 377.7 361.6 L 381.0 361.6 L 381.0 396.0" id="145,49" style=""></path><path d="M 382.7 342.4 L 387.7 342.4 L 387.7 396.0" id="146,50" style=""></path><path d="M 400.2 340.7 L 394.4 340.7 L 394.4 396.0" id="151,51" style=""></path><path d="M 406.0 356.8 L 401.0 356.8 L 401.0 396.0" id="150,52" style=""></path><path d="M 411.0 389.9 L 407.7 389.9 L 407.7 396.0" id="149,53" style=""></path><path d="M 411.0 389.9 L 414.4 389.9 L 414.4 396.0" id="149,54" style=""></path><path d="M 410.6 283.4 L 421.0 283.4 L 421.0 396.0" id="152,55" style=""></path><path d="M 432.7 336.0 L 427.7 336.0 L 427.7 396.0" id="154,56" style=""></path><path d="M 437.7 388.6 L 434.4 388.6 L 434.4 396.0" id="153,57" style=""></path><path d="M 437.7 388.6 L 441.1 388.6 L 441.1 396.0" id="153,58" style=""></path><path d="M 451.1 334.1 L 447.7 334.1 L 447.7 396.0" id="156,59" style=""></path><path d="M 451.1 334.1 L 454.4 334.1 L 454.4 396.0" id="156,60" style=""></path><path d="M 464.4 347.1 L 461.1 347.1 L 461.1 396.0" id="159,61" style=""></path><path d="M 464.4 347.1 L 467.8 347.1 L 467.8 396.0" id="159,62" style=""></path><path d="M 477.8 391.0 L 474.4 391.0 L 474.4 396.0" id="160,63" style=""></path><path d="M 477.8 391.0 L 481.1 391.0 L 481.1 396.0" id="160,64" style=""></path><path d="M 491.1 336.0 L 487.8 336.0 L 487.8 396.0" id="162,65" style=""></path><path d="M 491.1 336.0 L 494.5 336.0 L 494.5 396.0" id="162,66" style=""></path><path d="M 504.5 314.1 L 501.1 314.1 L 501.1 396.0" id="164,67" style=""></path><path d="M 504.5 314.1 L 507.8 314.1 L 507.8 396.0" id="164,68" style=""></path><path d="M 480.8 132.7 L 514.5 132.7 L 514.5 396.0" id="167,69" style=""></path><path d="M 501.0 120.3 L 521.1 120.3 L 521.1 396.0" id="168,70" style=""></path><path d="M 535.3 217.9 L 527.8 217.9 L 527.8 396.0" id="172,71" style=""></path><path d="M 537.8 371.7 L 534.5 371.7 L 534.5 396.0" id="170,72" style=""></path><path d="M 537.8 371.7 L 541.2 371.7 L 541.2 396.0" id="170,73" style=""></path><path d="M 542.8 350.5 L 547.8 350.5 L 547.8 396.0" id="171,74" style=""></path><path d="M 565.8 237.3 L 554.5 237.3 L 554.5 396.0" id="177,75" style=""></path><path d="M 564.5 389.5 L 561.2 389.5 L 561.2 396.0" id="173,76" style=""></path><path d="M 564.5 389.5 L 567.9 389.5 L 567.9 396.0" id="173,77" style=""></path><path d="M 569.5 337.1 L 574.5 337.1 L 574.5 396.0" id="174,78" style=""></path><path d="M 584.5 294.0 L 581.2 294.0 L 581.2 396.0" id="175,79" style=""></path><path d="M 584.5 294.0 L 587.9 294.0 L 587.9 396.0" id="175,80" style=""></path><path d="M 597.9 392.8 L 594.6 392.8 L 594.6 396.0" id="178,81" style=""></path><path d="M 597.9 392.8 L 601.2 392.8 L 601.2 396.0" id="178,82" style=""></path><path d="M 611.2 301.8 L 607.9 301.8 L 607.9 396.0" id="179,83" style=""></path><path d="M 611.2 301.8 L 614.6 301.8 L 614.6 396.0" id="179,84" style=""></path><path d="M 624.6 377.3 L 621.3 377.3 L 621.3 396.0" id="181,85" style=""></path><path d="M 624.6 377.3 L 627.9 377.3 L 627.9 396.0" id="181,86" style=""></path><path d="M 629.6 246.1 L 634.6 246.1 L 634.6 396.0" id="182,87" style=""></path><path d="M 629.2 216.0 L 641.3 216.0 L 641.3 396.0" id="184,88" style=""></path><path d="M 653.0 332.6 L 647.9 332.6 L 647.9 396.0" id="188,89" style=""></path><path d="M 658.0 366.6 L 654.6 366.6 L 654.6 396.0" id="187,90" style=""></path><path d="M 658.0 366.6 L 661.3 366.6 L 661.3 396.0" id="187,91" style=""></path><path d="M 673.0 88.0 L 668.0 88.0 L 668.0 396.0" id="192,92" style=""></path><path d="M 678.0 392.7 L 674.6 392.7 L 674.6 396.0" id="191,93" style=""></path><path d="M 678.0 392.7 L 681.3 392.7 L 681.3 396.0" id="191,94" style=""></path><path d="M 693.8 310.5 L 688.0 310.5 L 688.0 396.0" id="196,95" style=""></path><path d="M 699.7 329.0 L 694.7 329.0 L 694.7 396.0" id="195,96" style=""></path><path d="M 704.7 356.4 L 701.3 356.4 L 701.3 396.0" id="194,97" style=""></path><path d="M 704.7 356.4 L 708.0 356.4 L 708.0 396.0" id="194,98" style=""></path><path d="M 704.3 237.0 L 714.7 237.0 L 714.7 396.0" id="197,99" style=""></path><path d="M 62.3 183.1 L 57.3 183.1 L 57.3 210.2" id="101,100" style=""></path><path d="M 99.7 167.5 L 62.3 167.5 L 62.3 183.1" id="115,101" style=""></path><path d="M 109.1 375.4 L 104.0 375.4 L 104.0 389.8" id="103,102" style=""></path><path d="M 101.5 341.3 L 109.1 341.3 L 109.1 375.4" id="104,103" style=""></path><path d="M 94.5 306.5 L 101.5 306.5 L 101.5 341.3" id="105,104" style=""></path><path d="M 107.6 278.5 L 94.5 278.5 L 94.5 306.5" id="106,105" style=""></path><path d="M 94.1 240.3 L 107.6 240.3 L 107.6 278.5" id="107,106" style=""></path><path d="M 84.1 225.3 L 94.1 225.3 L 94.1 240.3" id="108,107" style=""></path><path d="M 105.7 223.1 L 84.1 223.1 L 84.1 225.3" id="109,108" style=""></path><path d="M 121.6 182.4 L 105.7 182.4 L 105.7 223.1" id="111,109" style=""></path><path d="M 121.6 182.4 L 137.4 182.4 L 137.4 256.9" id="111,110" style=""></path><path d="M 137.0 171.9 L 121.6 171.9 L 121.6 182.4" id="114,111" style=""></path><path d="M 152.4 213.8 L 157.4 213.8 L 157.4 369.7" id="113,112" style=""></path><path d="M 137.0 171.9 L 152.4 171.9 L 152.4 213.8" id="114,113" style=""></path><path d="M 99.7 167.5 L 137.0 167.5 L 137.0 171.9" id="115,114" style=""></path><path d="M 133.6 151.8 L 99.7 151.8 L 99.7 167.5" id="116,115" style=""></path><path d="M 192.6 71.1 L 133.6 71.1 L 133.6 151.8" id="143,116" style=""></path><path d="M 184.1 268.2 L 177.5 268.2 L 177.5 358.5" id="119,117" style=""></path><path d="M 184.1 268.2 L 190.8 268.2 L 190.8 359.0" id="119,118" style=""></path><path d="M 204.8 212.7 L 184.1 212.7 L 184.1 268.2" id="125,119" style=""></path><path d="M 209.2 342.8 L 204.2 342.8 L 204.2 377.6" id="121,120" style=""></path><path d="M 216.7 330.7 L 209.2 330.7 L 209.2 342.8" id="123,121" style=""></path><path d="M 216.7 330.7 L 224.2 330.7 L 224.2 362.5" id="123,122" style=""></path><path d="M 225.4 321.8 L 216.7 321.8 L 216.7 330.7" id="124,123" style=""></path><path d="M 204.8 212.7 L 225.4 212.7 L 225.4 321.8" id="125,124" style=""></path><path d="M 251.7 105.8 L 204.8 105.8 L 204.8 212.7" id="142,125" style=""></path><path d="M 249.2 213.7 L 244.2 213.7 L 244.2 267.2" id="127,126" style=""></path><path d="M 267.3 130.4 L 249.2 130.4 L 249.2 213.7" id="133,127" style=""></path><path d="M 269.2 372.7 L 264.2 372.7 L 264.2 374.8" id="129,128" style=""></path><path d="M 276.7 270.6 L 269.2 270.6 L 269.2 372.7" id="131,129" style=""></path><path d="M 276.7 270.6 L 284.2 270.6 L 284.2 337.0" id="131,130" style=""></path><path d="M 285.5 158.2 L 276.7 158.2 L 276.7 270.6" id="132,131" style=""></path><path d="M 267.3 130.4 L 285.5 130.4 L 285.5 158.2" id="133,132" style=""></path><path d="M 298.6 106.0 L 267.3 106.0 L 267.3 130.4" id="141,133" style=""></path><path d="M 315.5 204.7 L 304.3 204.7 L 304.3 321.3" id="138,134" style=""></path><path d="M 319.3 330.4 L 324.3 330.4 L 324.3 346.8" id="136,135" style=""></path><path d="M 326.8 225.9 L 319.3 225.9 L 319.3 330.4" id="137,136" style=""></path><path d="M 315.5 204.7 L 326.8 204.7 L 326.8 225.9" id="138,137" style=""></path><path d="M 329.9 160.3 L 315.5 160.3 L 315.5 204.7" id="140,138" style=""></path><path d="M 329.9 160.3 L 344.3 160.3 L 344.3 285.9" id="140,139" style=""></path><path d="M 298.6 106.0 L 329.9 106.0 L 329.9 160.3" id="141,140" style=""></path><path d="M 251.7 105.8 L 298.6 105.8 L 298.6 106.0" id="142,141" style=""></path><path d="M 192.6 71.1 L 251.7 71.1 L 251.7 105.8" id="143,142" style=""></path><path d="M 346.8 67.6 L 192.6 67.6 L 192.6 71.1" id="169,143" style=""></path><path d="M 366.4 239.0 L 357.6 239.0 L 357.6 302.4" id="148,144" style=""></path><path d="M 382.7 342.4 L 377.7 342.4 L 377.7 361.6" id="146,145" style=""></path><path d="M 375.2 311.2 L 382.7 311.2 L 382.7 342.4" id="147,146" style=""></path><path d="M 366.4 239.0 L 375.2 239.0 L 375.2 311.2" id="148,147" style=""></path><path d="M 401.4 221.4 L 366.4 221.4 L 366.4 239.0" id="158,148" style=""></path><path d="M 406.0 356.8 L 411.0 356.8 L 411.0 389.9" id="150,149" style=""></path><path d="M 400.2 340.7 L 406.0 340.7 L 406.0 356.8" id="151,150" style=""></path><path d="M 410.6 283.4 L 400.2 283.4 L 400.2 340.7" id="152,151" style=""></path><path d="M 421.7 274.0 L 410.6 274.0 L 410.6 283.4" id="155,152" style=""></path><path d="M 432.7 336.0 L 437.7 336.0 L 437.7 388.6" id="154,153" style=""></path><path d="M 421.7 274.0 L 432.7 274.0 L 432.7 336.0" id="155,154" style=""></path><path d="M 436.4 271.5 L 421.7 271.5 L 421.7 274.0" id="157,155" style=""></path><path d="M 436.4 271.5 L 451.1 271.5 L 451.1 334.1" id="157,156" style=""></path><path d="M 401.4 221.4 L 436.4 221.4 L 436.4 271.5" id="158,157" style=""></path><path d="M 447.1 192.3 L 401.4 192.3 L 401.4 221.4" id="166,158" style=""></path><path d="M 471.1 295.3 L 464.4 295.3 L 464.4 347.1" id="161,159" style=""></path><path d="M 471.1 295.3 L 477.8 295.3 L 477.8 391.0" id="161,160" style=""></path><path d="M 481.1 246.8 L 471.1 246.8 L 471.1 295.3" id="163,161" style=""></path><path d="M 481.1 246.8 L 491.1 246.8 L 491.1 336.0" id="163,162" style=""></path><path d="M 492.8 213.1 L 481.1 213.1 L 481.1 246.8" id="165,163" style=""></path><path d="M 492.8 213.1 L 504.5 213.1 L 504.5 314.1" id="165,164" style=""></path><path d="M 447.1 192.3 L 492.8 192.3 L 492.8 213.1" id="166,165" style=""></path><path d="M 480.8 132.7 L 447.1 132.7 L 447.1 192.3" id="167,166" style=""></path><path d="M 501.0 120.3 L 480.8 120.3 L 480.8 132.7" id="168,167" style=""></path><path d="M 346.8 67.6 L 501.0 67.6 L 501.0 120.3" id="169,168" style=""></path><path d="M 478.2 63.1 L 346.8 63.1 L 346.8 67.6" id="190,169" style=""></path><path d="M 542.8 350.5 L 537.8 350.5 L 537.8 371.7" id="171,170" style=""></path><path d="M 535.3 217.9 L 542.8 217.9 L 542.8 350.5" id="172,171" style=""></path><path d="M 566.4 110.4 L 535.3 110.4 L 535.3 217.9" id="186,172" style=""></path><path d="M 569.5 337.1 L 564.5 337.1 L 564.5 389.5" id="174,173" style=""></path><path d="M 577.0 287.1 L 569.5 287.1 L 569.5 337.1" id="176,174" style=""></path><path d="M 577.0 287.1 L 584.5 287.1 L 584.5 294.0" id="176,175" style=""></path><path d="M 565.8 237.3 L 577.0 237.3 L 577.0 287.1" id="177,176" style=""></path><path d="M 597.5 113.5 L 565.8 113.5 L 565.8 237.3" id="185,177" style=""></path><path d="M 604.6 238.6 L 597.9 238.6 L 597.9 392.8" id="180,178" style=""></path><path d="M 604.6 238.6 L 611.2 238.6 L 611.2 301.8" id="180,179" style=""></path><path d="M 617.1 227.4 L 604.6 227.4 L 604.6 238.6" id="183,180" style=""></path><path d="M 629.6 246.1 L 624.6 246.1 L 624.6 377.3" id="182,181" style=""></path><path d="M 617.1 227.4 L 629.6 227.4 L 629.6 246.1" id="183,182" style=""></path><path d="M 629.2 216.0 L 617.1 216.0 L 617.1 227.4" id="184,183" style=""></path><path d="M 597.5 113.5 L 629.2 113.5 L 629.2 216.0" id="185,184" style=""></path><path d="M 566.4 110.4 L 597.5 110.4 L 597.5 113.5" id="186,185" style=""></path><path d="M 609.7 105.8 L 566.4 105.8 L 566.4 110.4" id="189,186" style=""></path><path d="M 653.0 332.6 L 658.0 332.6 L 658.0 366.6" id="188,187" style=""></path><path d="M 609.7 105.8 L 653.0 105.8 L 653.0 332.6" id="189,188" style=""></path><path d="M 478.2 63.1 L 609.7 63.1 L 609.7 105.8" id="190,189" style=""></path><path d="M 575.6 58.0 L 478.2 58.0 L 478.2 63.1" id="193,190" style=""></path><path d="M 673.0 88.0 L 678.0 88.0 L 678.0 392.7" id="192,191" style=""></path><path d="M 575.6 58.0 L 673.0 58.0 L 673.0 88.0" id="193,192" style=""></path><path d="M 639.9 55.7 L 575.6 55.7 L 575.6 58.0" id="198,193" style=""></path><path d="M 699.7 329.0 L 704.7 329.0 L 704.7 356.4" id="195,194" style=""></path><path d="M 693.8 310.5 L 699.7 310.5 L 699.7 329.0" id="196,195" style=""></path><path d="M 704.3 237.0 L 693.8 237.0 L 693.8 310.5" id="197,196" style=""></path><path d="M 639.9 55.7 L 704.3 55.7 L 704.3 237.0" id="198,197" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="t34e578d59a724a86ae63ce5b13911184"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(57.3309,210.2379) rotate(-45.0)"><title>0.0624931, 0.841141, 0.0963662</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.61948 1.9132179999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.61948 1.9132179999999999 A 5.0 5.0 0 1 1 4.1111249999999995 -2.8458125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.1111249999999995 -2.8458125 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(62.3361,183.1288) rotate(-45.0)"><title>0.0690036, 0.861028, 0.0699687</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.537375 2.10053 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.537375 2.10053 A 5.0 5.0 0 1 1 4.524554 -2.1280065 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.524554 -2.1280065 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(104.0464,389.7579) rotate(-45.0)"><title>0.00957429, 0.982935, 0.00749056</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9909555 0.3006035 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9909555 0.3006035 A 5.0 5.0 0 1 1 4.9944635 -0.235236 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9944635 -0.235236 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(109.0517,375.3705) rotate(-45.0)"><title>0.0212057, 0.961105, 0.0176893</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.955684 0.6642265 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.955684 0.6642265 A 5.0 5.0 0 1 1 4.9691485 -0.5545835 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9691485 -0.5545835 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(101.5438,341.2773) rotate(-45.0)"><title>0.0438733, 0.917989, 0.0381378</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.8112235 1.3609295 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8112235 1.3609295 A 5.0 5.0 0 1 1 4.857133 -1.1867015 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.857133 -1.1867015 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(94.4530,306.5197) rotate(-45.0)"><title>0.0576112, 0.891835, 0.0505534</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.6759845 1.7706415 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.6759845 1.7706415 A 5.0 5.0 0 1 1 4.749881 -1.561611 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.749881 -1.561611 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(107.5918,278.4887) rotate(-45.0)"><title>0.0650865, 0.877758, 0.0571555</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.5876935 1.988232 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5876935 1.988232 A 5.0 5.0 0 1 1 4.681035 -1.7572455 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.681035 -1.7572455 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(94.1402,240.3187) rotate(-45.0)"><title>0.0697444, 0.86931, 0.0609459</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.527548 2.1216295 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.527548 2.1216295 A 5.0 5.0 0 1 1 4.637861 -1.8682195 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.637861 -1.8682195 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(84.0776,225.2690) rotate(-45.0)"><title>0.0696737, 0.869483, 0.0608431</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.5284905 2.119616 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5284905 2.119616 A 5.0 5.0 0 1 1 4.639067 -1.8652225 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.639067 -1.8652225 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(105.7409,223.1359) rotate(-45.0)"><title>0.0698383, 0.869251, 0.0609103</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.526296 2.124299 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.526296 2.124299 A 5.0 5.0 0 1 1 4.6382794999999994 -1.867181 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.6382794999999994 -1.867181 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(137.4147,256.8819) rotate(-45.0)"><title>0.0933505, 0.841195, 0.0654545</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.1643075000000005 2.767407 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.1643075000000005 2.767407 A 5.0 5.0 0 1 1 4.583084 -1.998835 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.583084 -1.998835 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(121.5778,182.4002) rotate(-45.0)"><title>0.0730546, 0.869601, 0.0573443</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.482445 2.2153300000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.482445 2.2153300000000002 A 5.0 5.0 0 1 1 4.6789465 -1.7627989999999998 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.6789465 -1.7627989999999998 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(157.4356,369.6626) rotate(-45.0)"><title>0.0434382, 0.931233, 0.0253287</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.814926 1.3477720000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.814926 1.3477720000000002 A 5.0 5.0 0 1 1 4.936816 -0.792369 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.936816 -0.792369 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(152.4304,213.7625) rotate(-45.0)"><title>0.123907, 0.833441, 0.0426521</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.5597305 3.511171 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.5597305 3.511171 A 5.0 5.0 0 1 1 4.8215245 -1.3239725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8215245 -1.3239725 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(137.0041,171.9392) rotate(-45.0)"><title>0.0727337, 0.871896, 0.0553707</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.4869025 2.2062875 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.4869025 2.2062875 A 5.0 5.0 0 1 1 4.7004459999999995 -1.7046430000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7004459999999995 -1.7046430000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(99.6701,167.5131) rotate(-45.0)"><title>0.0705207, 0.873066, 0.0564135</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.5171465 2.1436855 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5171465 2.1436855 A 5.0 5.0 0 1 1 4.689177 -1.7354025000000002 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.689177 -1.7354025000000002 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(133.5581,151.7505) rotate(-45.0)"><title>0.074557, 0.873747, 0.0516962</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.461334 2.2575425 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.461334 2.2575425 A 5.0 5.0 0 1 1 4.7385465 -1.5956744999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7385465 -1.5956744999999999 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(177.4566,358.4617) rotate(-45.0)"><title>0.0452144, 0.915567, 0.0392183</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.799585 1.401422 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.799585 1.401422 A 5.0 5.0 0 1 1 4.8489645 -1.219649 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8489645 -1.219649 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(190.8039,359.0371) rotate(-45.0)"><title>0.0452244, 0.916187, 0.0385882</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.7994965 1.401725 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7994965 1.401725 A 5.0 5.0 0 1 1 4.8537550000000005 -1.2004415 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8537550000000005 -1.2004415 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(184.1303,268.2470) rotate(-45.0)"><title>0.0661605, 0.854491, 0.0793483</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.574172 2.0191465 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.574172 2.0191465 A 5.0 5.0 0 1 1 4.3913605 -2.3908055 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.3913605 -2.3908055 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(204.1512,377.5766) rotate(-45.0)"><title>1.27418e-06, 0.200244, 0.799754</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 5.0 3.9999999999999996e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.0 3.9999999999999996e-05 A 5.0 5.0 0 0 1 1.5377474999999998 4.7576605 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.5377474999999998 4.7576605 A 5.0 5.0 0 1 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(209.1565,342.8385) rotate(-45.0)"><title>0.00143258, 0.69636, 0.302208</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9997975 0.0450055 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9997975 0.0450055 A 5.0 5.0 0 1 1 -1.6108995000000002 -4.7333925 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6108995000000002 -4.7333925 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(224.1722,362.4784) rotate(-45.0)"><title>0.00891259, 0.89631, 0.0947779</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.992162 0.27985099999999996 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.992162 0.27985099999999996 A 5.0 5.0 0 1 1 4.139321000000001 -2.804643 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.139321000000001 -2.804643 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(216.6643,330.7295) rotate(-45.0)"><title>0.00323296, 0.776175, 0.220592</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9989685 0.1015595 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9989685 0.1015595 A 5.0 5.0 0 1 1 0.9186335 -4.914887 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9186335 -4.914887 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(225.4235,321.8038) rotate(-45.0)"><title>0.00575685, 0.79764, 0.196603</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9967295 0.180817 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9967295 0.180817 A 5.0 5.0 0 1 1 1.6462215 -4.721224 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.6462215 -4.721224 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(204.7769,212.7040) rotate(-45.0)"><title>0.0570056, 0.845158, 0.0978362</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.6826875 1.7528365000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.6826875 1.7528365000000001 A 5.0 5.0 0 1 1 4.0846670000000005 -2.8836605 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0846670000000005 -2.8836605 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(244.1931,267.2331) rotate(-45.0)"><title>0.0982255, 0.836463, 0.0653118</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.0776010000000005 2.8936425 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0776010000000005 2.8936425 A 5.0 5.0 0 1 1 4.5848735000000005 -1.9947270000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5848735000000005 -1.9947270000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(249.1984,213.6845) rotate(-45.0)"><title>0.0982323, 0.83501, 0.0667576</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.0774775000000005 2.8938175 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0774775000000005 2.8938175 A 5.0 5.0 0 1 1 4.566565000000001 -2.0362915 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.566565000000001 -2.0362915 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(264.2141,374.7887) rotate(-45.0)"><title>4.7312e-06, 0.311466, 0.688529</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 5.0 0.0001485 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.0 0.0001485 A 5.0 5.0 0 0 1 -1.8835089999999999 4.631673 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.8835089999999999 4.631673 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(269.2193,372.7204) rotate(-45.0)"><title>6.55365e-06, 0.368317, 0.631676</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 5.0 0.000206 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.0 0.000206 A 5.0 5.0 0 0 1 -3.3841634999999997 3.6806845 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.3841634999999997 3.6806845 A 5.0 5.0 0 1 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(284.2350,337.0478) rotate(-45.0)"><title>0.0403515, 0.879746, 0.0799022</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.840158 1.254141 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.840158 1.254141 A 5.0 5.0 0 1 1 4.3830135 -2.4060745 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.3830135 -2.4060745 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(276.7272,270.5931) rotate(-45.0)"><title>0.0294847, 0.804343, 0.166172</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.914444 0.920999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.914444 0.920999 A 5.0 5.0 0 1 1 2.5134455 -4.3223365000000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.5134455 -4.3223365000000005 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(285.4864,158.2212) rotate(-45.0)"><title>0.0722509, 0.856302, 0.0714475</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.493575 2.192666 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.493575 2.192666 A 5.0 5.0 0 1 1 4.5045865 -2.1699545000000002 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5045865 -2.1699545000000002 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(267.3424,130.3734) rotate(-45.0)"><title>0.0698775, 0.880339, 0.0497839</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.5257724999999995 2.1254135 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5257724999999995 2.1254135 A 5.0 5.0 0 1 1 4.757376 -1.538627 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.757376 -1.538627 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(304.2560,321.2750) rotate(-45.0)"><title>0.327047, 0.666809, 0.00614374</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -2.3270595 4.425471 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.3270595 4.425471 A 5.0 5.0 0 1 1 4.996275 -0.1929635 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.996275 -0.1929635 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(324.2770,346.7913) rotate(-45.0)"><title>0.0659554, 0.905152, 0.0288922</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.576770499999999 2.013249 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.576770499999999 2.013249 A 5.0 5.0 0 1 1 4.9178385 -0.902699 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9178385 -0.902699 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(319.2717,330.3878) rotate(-45.0)"><title>0.0803946, 0.888803, 0.0308028</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.375548 2.4196235 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.375548 2.4196235 A 5.0 5.0 0 1 1 4.906648000000001 -0.9616685 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.906648000000001 -0.9616685 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(326.7796,225.9314) rotate(-45.0)"><title>0.216755, 0.761115, 0.0221293</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 1.0368330000000001 4.891316499999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.0368330000000001 4.891316499999999 A 5.0 5.0 0 1 1 4.951746 -0.692974 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.951746 -0.692974 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(315.5178,204.6692) rotate(-45.0)"><title>0.204103, 0.772864, 0.0230324</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 1.4219870000000001 4.7935325 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.4219870000000001 4.7935325 A 5.0 5.0 0 1 1 4.947734 -0.7210605000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.947734 -0.7210605000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(344.2979,285.8609) rotate(-45.0)"><title>0.111406, 0.83659, 0.0520042</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.824261 3.2210285 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.824261 3.2210285 A 5.0 5.0 0 1 1 4.735449 -1.604843 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.735449 -1.604843 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(329.9079,160.2923) rotate(-45.0)"><title>0.135071, 0.832419, 0.0325095</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.3048794999999997 3.7520355 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.3048794999999997 3.7520355 A 5.0 5.0 0 1 1 4.896054 -1.0142275 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.896054 -1.0142275 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(298.6251,105.9671) rotate(-45.0)"><title>0.063058, 0.9085, 0.0284422</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.6126605 1.929601 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.6126605 1.929601 A 5.0 5.0 0 1 1 4.9203715 -0.8887885 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9203715 -0.8887885 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(251.7010,105.7865) rotate(-45.0)"><title>0.0627418, 0.908964, 0.0282946</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.616485 1.920434 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.616485 1.920434 A 5.0 5.0 0 1 1 4.9211935 -0.8842260000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9211935 -0.8842260000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(192.6295,71.1463) rotate(-45.0)"><title>0.0191611, 0.978175, 0.00266377</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9638075 0.6005105000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9638075 0.6005105000000001 A 5.0 5.0 0 1 1 4.9992995 -0.083681 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9992995 -0.083681 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(357.6452,302.4418) rotate(-45.0)"><title>0.110659, 0.852072, 0.0372694</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.839336 3.203045 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.839336 3.203045 A 5.0 5.0 0 1 1 4.863536 -1.16018 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.863536 -1.16018 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(377.6662,361.5501) rotate(-45.0)"><title>0.0418358, 0.933822, 0.0243421</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.828251 1.2992275 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.828251 1.2992275 A 5.0 5.0 0 1 1 4.941633 -0.7617514999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.941633 -0.7617514999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(382.6714,342.4449) rotate(-45.0)"><title>0.0540392, 0.917156, 0.028805</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.714543 1.6652580000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.714543 1.6652580000000001 A 5.0 5.0 0 1 1 4.918332 -0.9000049999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.918332 -0.9000049999999999 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(375.1636,311.2402) rotate(-45.0)"><title>0.0817393, 0.884427, 0.0338333</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.354948 2.4565075 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.354948 2.4565075 A 5.0 5.0 0 1 1 4.887448 -1.0549175 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.887448 -1.0549175 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(366.4044,238.9630) rotate(-45.0)"><title>0.140456, 0.835916, 0.0236273</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.1760585000000003 3.8616905 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.1760585000000003 3.8616905 A 5.0 5.0 0 1 1 4.945004 -0.73955 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.945004 -0.73955 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(411.0345,389.9447) rotate(-45.0)"><title>0.0278981, 0.96914, 0.00296192</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.923381 0.871962 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.923381 0.871962 A 5.0 5.0 0 1 1 4.999134 -0.09304599999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.999134 -0.09304599999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(406.0292,356.8296) rotate(-45.0)"><title>0.170981, 0.825414, 0.00360502</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.3817105 4.3963 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3817105 4.3963 A 5.0 5.0 0 1 1 4.9987175 -0.113245 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9987175 -0.113245 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(400.1898,340.6747) rotate(-45.0)"><title>0.295789, 0.702185, 0.00202537</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.418751 4.794491 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.418751 4.794491 A 5.0 5.0 0 1 1 4.999595 -0.063627 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.999595 -0.063627 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(410.6173,283.3608) rotate(-45.0)"><title>0.290484, 0.704249, 0.00526688</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.2581675 4.839113 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2581675 4.839113 A 5.0 5.0 0 1 1 4.9972625 -0.165434 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9972625 -0.165434 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(437.7291,388.6048) rotate(-45.0)"><title>0.0395397, 0.957073, 0.00338756</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.846492 1.2294365 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.846492 1.2294365 A 5.0 5.0 0 1 1 4.9988675 -0.1064155 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9988675 -0.1064155 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(432.7238,336.0320) rotate(-45.0)"><title>0.35506, 0.642477, 0.00246215</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -3.066034 3.949612 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.066034 3.949612 A 5.0 5.0 0 1 1 4.9994015 -0.0773475 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9994015 -0.0773475 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(421.6706,273.9611) rotate(-45.0)"><title>0.300063, 0.695142, 0.00479422</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.546978 4.754667 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.546978 4.754667 A 5.0 5.0 0 1 1 4.9977315 -0.150592 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9977315 -0.150592 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(451.0764,334.1145) rotate(-45.0)"><title>0.372615, 0.624709, 0.0026757</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -3.4821605 3.5881134999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.4821605 3.5881134999999995 A 5.0 5.0 0 1 1 4.9992935 -0.08405549999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9992935 -0.08405549999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(436.3735,271.5143) rotate(-45.0)"><title>0.297461, 0.6976, 0.0049389</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.4690375 4.779323 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.4690375 4.779323 A 5.0 5.0 0 1 1 4.9975925 -0.155135 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9975925 -0.155135 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(401.3889,221.4101) rotate(-45.0)"><title>0.15879, 0.822982, 0.0182275</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.711151 4.20115 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.711151 4.20115 A 5.0 5.0 0 1 1 4.967245 -0.571383 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.967245 -0.571383 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(464.4237,347.0574) rotate(-45.0)"><title>0.0315708, 0.944951, 0.0234785</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9019505 0.9853335000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9019505 0.9853335000000001 A 5.0 5.0 0 1 1 4.9456935 -0.7349265 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9456935 -0.7349265 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(477.7710,390.9713) rotate(-45.0)"><title>0.0132566, 0.978903, 0.00784004</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9826654999999995 0.41598749999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9826654999999995 0.41598749999999995 A 5.0 5.0 0 1 1 4.993935 -0.2462025 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.993935 -0.2462025 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(471.0973,295.3289) rotate(-45.0)"><title>0.0730056, 0.885319, 0.0416755</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.4831265 2.2139505 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.4831265 2.2139505 A 5.0 5.0 0 1 1 4.829556999999999 -1.2943645000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.829556999999999 -1.2943645000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(491.1183,336.0211) rotate(-45.0)"><title>0.073175, 0.885671, 0.0411543</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.4807685 2.218719 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.4807685 2.218719 A 5.0 5.0 0 1 1 4.8337705 -1.2785395 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8337705 -1.2785395 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(481.1078,246.8184) rotate(-45.0)"><title>0.0984917, 0.861314, 0.0401941</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.072755 2.9004600000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.072755 2.9004600000000003 A 5.0 5.0 0 1 1 4.8413955 -1.2493555 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8413955 -1.2493555 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(504.4656,314.0829) rotate(-45.0)"><title>0.0923212, 0.862271, 0.0454081</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.182118 2.7404174999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.182118 2.7404174999999995 A 5.0 5.0 0 1 1 4.7978755 -1.407263 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7978755 -1.407263 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(492.7867,213.0989) rotate(-45.0)"><title>0.115685, 0.85149, 0.0328245</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.7362885 3.322672 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.7362885 3.322672 A 5.0 5.0 0 1 1 4.8940365 -1.0239165 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8940365 -1.0239165 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(447.0878,192.3300) rotate(-45.0)"><title>0.12883, 0.845232, 0.0259375</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.449433 3.619587 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.449433 3.619587 A 5.0 5.0 0 1 1 4.9337485 -0.811249 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9337485 -0.811249 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(480.7819,132.6759) rotate(-45.0)"><title>0.108138, 0.862674, 0.0291878</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.889593 3.1418255 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.889593 3.1418255 A 5.0 5.0 0 1 1 4.9161535 -0.9118310000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9161535 -0.9118310000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(500.9658,120.2649) rotate(-45.0)"><title>0.0984786, 0.875089, 0.0264328</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.072992999999999 2.9001254999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.072992999999999 2.9001254999999997 A 5.0 5.0 0 1 1 4.9312005 -0.8265975000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9312005 -0.8265975000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(346.7977,67.5824) rotate(-45.0)"><title>0.0126498, 0.98609, 0.00125971</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.984215 0.3969885 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.984215 0.3969885 A 5.0 5.0 0 1 1 4.9998435 -0.039574500000000006 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9998435 -0.039574500000000006 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(537.8339,371.7081) rotate(-45.0)"><title>0.0333251, 0.946075, 0.0205995</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.890792 1.039304 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.890792 1.039304 A 5.0 5.0 0 1 1 4.958178 -0.6453454999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.958178 -0.6453454999999999 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(542.8391,350.4591) rotate(-45.0)"><title>0.0520426, 0.917722, 0.0302357</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.735062 1.605985 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.735062 1.605985 A 5.0 5.0 0 1 1 4.910043 -0.94418 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.910043 -0.94418 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(535.3312,217.9255) rotate(-45.0)"><title>0.141507, 0.813359, 0.0451334</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.1504885 3.8825795000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.1504885 3.8825795000000003 A 5.0 5.0 0 1 1 4.8002970000000005 -1.3989805 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.8002970000000005 -1.3989805 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(564.5285,389.5056) rotate(-45.0)"><title>0.020466, 0.973122, 0.00641157</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9587175 0.6411885 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9587175 0.6411885 A 5.0 5.0 0 1 1 4.9959435 -0.20137100000000002 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9959435 -0.20137100000000002 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(569.5337,337.0532) rotate(-45.0)"><title>0.131791, 0.850568, 0.017641</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 3.3814945 3.6831365 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.3814945 3.6831365 A 5.0 5.0 0 1 1 4.9693165 -0.553074 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9693165 -0.553074 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(584.5494,294.0326) rotate(-45.0)"><title>0.2921, 0.698626, 0.00927444</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.307235 4.826089 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.307235 4.826089 A 5.0 5.0 0 1 1 4.991513 -0.29120050000000003 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.991513 -0.29120050000000003 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(577.0416,287.1316) rotate(-45.0)"><title>0.280906, 0.709033, 0.0100606</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -0.964853 4.906022500000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.964853 4.906022500000001 A 5.0 5.0 0 1 1 4.9900135 -0.31585399999999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9900135 -0.31585399999999997 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(565.7798,237.3037) rotate(-45.0)"><title>0.321585, 0.665412, 0.0130031</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -2.1738505 4.5027075 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.1738505 4.5027075 A 5.0 5.0 0 1 1 4.9833215 -0.40805099999999994 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9833215 -0.40805099999999994 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(597.8967,392.7516) rotate(-45.0)"><title>0.955929, 0.0440708, 7.74662e-17</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 4.809531 -1.366899 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.809531 -1.366899 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(611.2440,301.7993) rotate(-45.0)"><title>0.350217, 0.641841, 0.00794186</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -2.9444369999999997 4.0410755 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.9444369999999997 4.0410755 A 5.0 5.0 0 1 1 4.9937759999999995 -0.2493975 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9937759999999995 -0.2493975 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(604.5704,238.5725) rotate(-45.0)"><title>0.3129, 0.674843, 0.0122562</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -1.9250325 4.6145695 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.9250325 4.6145695 A 5.0 5.0 0 1 1 4.985182 -0.3846585 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.985182 -0.3846585 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(624.5913,377.2907) rotate(-45.0)"><title>0.0417946, 0.942203, 0.0160027</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.828587 1.2979779999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.828587 1.2979779999999999 A 5.0 5.0 0 1 1 4.9747465 -0.501893 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9747465 -0.501893 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(629.5966,246.0641) rotate(-45.0)"><title>0.239965, 0.741731, 0.0183038</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 0.315052 4.9900645 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.315052 4.9900645 A 5.0 5.0 0 1 1 4.9669704999999995 -0.573764 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9669704999999995 -0.573764 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(617.0835,227.4450) rotate(-45.0)"><title>0.279613, 0.706009, 0.014378</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -0.9249635 4.9136995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.9249635 4.9136995 A 5.0 5.0 0 1 1 4.979611 -0.45108299999999996 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.979611 -0.45108299999999996 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(629.1795,215.9778) rotate(-45.0)"><title>0.263447, 0.720453, 0.0160997</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 -0.4219565 4.9821634999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.4219565 4.9821634999999995 A 5.0 5.0 0 1 1 4.9744399999999995 -0.5049250000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9744399999999995 -0.5049250000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(597.4796,113.4725) rotate(-45.0)"><title>0.1683, 0.817005, 0.0146949</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.4554300000000002 4.3555555 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.4554300000000002 4.3555555 A 5.0 5.0 0 1 1 4.978702999999999 -0.460997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.978702999999999 -0.460997 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(566.4054,110.3557) rotate(-45.0)"><title>0.16016, 0.825615, 0.0142256</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.674896 4.224326 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.674896 4.224326 A 5.0 5.0 0 1 1 4.980040499999999 -0.4463165 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.980040499999999 -0.4463165 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(657.9596,366.6014) rotate(-45.0)"><title>0.530574, 0.469244, 0.000181316</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.9080224999999995 -0.9546275 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9080224999999995 -0.9546275 A 5.0 5.0 0 0 1 4.999997 -0.005696 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.999997 -0.005696 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(652.9544,332.6253) rotate(-45.0)"><title>0.568684, 0.430456, 0.000860624</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 1 1 -4.541588 -2.091406 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.541588 -2.091406 A 5.0 5.0 0 0 1 4.9999270000000005 -0.027037 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9999270000000005 -0.027037 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(609.6799,105.7517) rotate(-45.0)"><title>0.149329, 0.837497, 0.0131738</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 2.9559555 4.0326575 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.9559555 4.0326575 A 5.0 5.0 0 1 1 4.982881 -0.413395 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.982881 -0.413395 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(478.2388,63.0737) rotate(-45.0)"><title>0.0049956, 0.994766, 0.000238515</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.997537 0.15691549999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.997537 0.15691549999999999 A 5.0 5.0 0 1 1 4.9999945 -0.0074930000000000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9999945 -0.0074930000000000005 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(677.9806,392.7399) rotate(-45.0)"><title>0.0105528, 0.98314, 0.00630766</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.989013 0.33128199999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.989013 0.33128199999999997 A 5.0 5.0 0 1 1 4.9960735 -0.19810899999999998 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9960735 -0.19810899999999998 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(672.9753,88.0027) rotate(-45.0)"><title>0.0608253, 0.925209, 0.0139658</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.6392755 1.8647040000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.6392755 1.8647040000000001 A 5.0 5.0 0 1 1 4.9807625 -0.43818599999999996 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9807625 -0.43818599999999996 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(575.6071,57.9661) rotate(-45.0)"><title>0.000118499, 0.999881, 6.7754e-07</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9999985 0.0037229999999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9999985 0.0037229999999999997 A 5.0 5.0 0 1 1 5.0 -2.15e-05 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.0 -2.15e-05 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(704.6752,356.3862) rotate(-45.0)"><title>0.00166323, 0.725168, 0.273169</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.999727 0.052251 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.999727 0.052251 A 5.0 5.0 0 1 1 -0.7253149999999999 -4.947112000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.7253149999999999 -4.947112000000001 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-95" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(699.6699,328.9896) rotate(-45.0)"><title>0.00911816, 0.816436, 0.174446</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9917964999999995 0.28629899999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9917964999999995 0.28629899999999997 A 5.0 5.0 0 1 1 2.2854384999999997 -4.447108 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.2854384999999997 -4.447108 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-96" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(693.8305,310.5391) rotate(-45.0)"><title>0.0177914, 0.834944, 0.147265</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.9687920000000005 0.5577705000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9687920000000005 0.5577705000000001 A 5.0 5.0 0 1 1 3.0080125000000004 -3.9939780000000003 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0080125000000004 -3.9939780000000003 A 5.0 5.0 0 0 1 5.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-97" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(704.2581,237.0414) rotate(-45.0)"><title>0.0606002, 0.836432, 0.102967</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 4.641908 1.8581415000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.641908 1.8581415000000001 A 5.0 5.0 0 1 1 3.989591 -3.0138285 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.989591 -3.0138285 A 5.0 5.0 0 0 1 5.0 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-98" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(639.9326,55.7499) rotate(-45.0)"><title>7.29381e-06, 0.999993, 7.23052e-09</title><path d="M 0 0 L 5.0 0.0 A 5.0 5.0 0 0 1 5.0 0.000229 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g><g class="toytree-Annotation-Markers" id="t8e7ee29f7a8340a0a2e600c9ba540f7e" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(53.994,396)"><circle r="2.5"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(60.6677,396)"><circle r="2.5"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(67.3413,396)"><circle r="2.5"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(74.015,396)"><circle r="2.5"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(80.6886,396)"><circle r="2.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(87.3623,396)"><circle r="2.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(94.0359,396)"><circle r="2.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(100.71,396)"><circle r="2.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(107.383,396)"><circle r="2.5"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(114.057,396)"><circle r="2.5"></circle></g><g id="Mark-10" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(120.731,396)"><circle r="2.5"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(127.404,396)"><circle r="2.5"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(134.078,396)"><circle r="2.5"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(140.752,396)"><circle r="2.5"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(147.425,396)"><circle r="2.5"></circle></g><g id="Mark-15" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(154.099,396)"><circle r="2.5"></circle></g><g id="Mark-16" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(160.772,396)"><circle r="2.5"></circle></g><g id="Mark-17" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(167.446,396)"><circle r="2.5"></circle></g><g id="Mark-18" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(174.12,396)"><circle r="2.5"></circle></g><g id="Mark-19" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(180.793,396)"><circle r="2.5"></circle></g><g id="Mark-20" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(187.467,396)"><circle r="2.5"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(194.141,396)"><circle r="2.5"></circle></g><g id="Mark-22" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(200.814,396)"><circle r="2.5"></circle></g><g id="Mark-23" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(207.488,396)"><circle r="2.5"></circle></g><g id="Mark-24" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(214.162,396)"><circle r="2.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(220.835,396)"><circle r="2.5"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(227.509,396)"><circle r="2.5"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(234.183,396)"><circle r="2.5"></circle></g><g id="Mark-28" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(240.856,396)"><circle r="2.5"></circle></g><g id="Mark-29" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(247.53,396)"><circle r="2.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(254.204,396)"><circle r="2.5"></circle></g><g id="Mark-31" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(260.877,396)"><circle r="2.5"></circle></g><g id="Mark-32" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(267.551,396)"><circle r="2.5"></circle></g><g id="Mark-33" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(274.225,396)"><circle r="2.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(280.898,396)"><circle r="2.5"></circle></g><g id="Mark-35" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(287.572,396)"><circle r="2.5"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(294.246,396)"><circle r="2.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(300.919,396)"><circle r="2.5"></circle></g><g id="Mark-38" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(307.593,396)"><circle r="2.5"></circle></g><g id="Mark-39" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(314.266,396)"><circle r="2.5"></circle></g><g id="Mark-40" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(320.94,396)"><circle r="2.5"></circle></g><g id="Mark-41" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(327.614,396)"><circle r="2.5"></circle></g><g id="Mark-42" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(334.287,396)"><circle r="2.5"></circle></g><g id="Mark-43" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(340.961,396)"><circle r="2.5"></circle></g><g id="Mark-44" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(347.635,396)"><circle r="2.5"></circle></g><g id="Mark-45" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(354.308,396)"><circle r="2.5"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(360.982,396)"><circle r="2.5"></circle></g><g id="Mark-47" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(367.656,396)"><circle r="2.5"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(374.329,396)"><circle r="2.5"></circle></g><g id="Mark-49" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(381.003,396)"><circle r="2.5"></circle></g><g id="Mark-50" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(387.677,396)"><circle r="2.5"></circle></g><g id="Mark-51" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(394.35,396)"><circle r="2.5"></circle></g><g id="Mark-52" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(401.024,396)"><circle r="2.5"></circle></g><g id="Mark-53" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(407.698,396)"><circle r="2.5"></circle></g><g id="Mark-54" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(414.371,396)"><circle r="2.5"></circle></g><g id="Mark-55" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(421.045,396)"><circle r="2.5"></circle></g><g id="Mark-56" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(427.719,396)"><circle r="2.5"></circle></g><g id="Mark-57" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(434.392,396)"><circle r="2.5"></circle></g><g id="Mark-58" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(441.066,396)"><circle r="2.5"></circle></g><g id="Mark-59" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(447.74,396)"><circle r="2.5"></circle></g><g id="Mark-60" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(454.413,396)"><circle r="2.5"></circle></g><g id="Mark-61" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(461.087,396)"><circle r="2.5"></circle></g><g id="Mark-62" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(467.761,396)"><circle r="2.5"></circle></g><g id="Mark-63" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(474.434,396)"><circle r="2.5"></circle></g><g id="Mark-64" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(481.108,396)"><circle r="2.5"></circle></g><g id="Mark-65" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(487.781,396)"><circle r="2.5"></circle></g><g id="Mark-66" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(494.455,396)"><circle r="2.5"></circle></g><g id="Mark-67" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(501.129,396)"><circle r="2.5"></circle></g><g id="Mark-68" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(507.802,396)"><circle r="2.5"></circle></g><g id="Mark-69" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(514.476,396)"><circle r="2.5"></circle></g><g id="Mark-70" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(521.15,396)"><circle r="2.5"></circle></g><g id="Mark-71" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(527.823,396)"><circle r="2.5"></circle></g><g id="Mark-72" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(534.497,396)"><circle r="2.5"></circle></g><g id="Mark-73" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(541.171,396)"><circle r="2.5"></circle></g><g id="Mark-74" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(547.844,396)"><circle r="2.5"></circle></g><g id="Mark-75" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(554.518,396)"><circle r="2.5"></circle></g><g id="Mark-76" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(561.192,396)"><circle r="2.5"></circle></g><g id="Mark-77" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.865,396)"><circle r="2.5"></circle></g><g id="Mark-78" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(574.539,396)"><circle r="2.5"></circle></g><g id="Mark-79" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(581.213,396)"><circle r="2.5"></circle></g><g id="Mark-80" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(587.886,396)"><circle r="2.5"></circle></g><g id="Mark-81" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(594.56,396)"><circle r="2.5"></circle></g><g id="Mark-82" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(601.234,396)"><circle r="2.5"></circle></g><g id="Mark-83" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(607.907,396)"><circle r="2.5"></circle></g><g id="Mark-84" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(614.581,396)"><circle r="2.5"></circle></g><g id="Mark-85" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(621.255,396)"><circle r="2.5"></circle></g><g id="Mark-86" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(627.928,396)"><circle r="2.5"></circle></g><g id="Mark-87" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(634.602,396)"><circle r="2.5"></circle></g><g id="Mark-88" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(641.275,396)"><circle r="2.5"></circle></g><g id="Mark-89" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(647.949,396)"><circle r="2.5"></circle></g><g id="Mark-90" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(654.623,396)"><circle r="2.5"></circle></g><g id="Mark-91" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(661.296,396)"><circle r="2.5"></circle></g><g id="Mark-92" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(667.97,396)"><circle r="2.5"></circle></g><g id="Mark-93" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(674.644,396)"><circle r="2.5"></circle></g><g id="Mark-94" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(681.317,396)"><circle r="2.5"></circle></g><g id="Mark-95" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(687.991,396)"><circle r="2.5"></circle></g><g id="Mark-96" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(694.665,396)"><circle r="2.5"></circle></g><g id="Mark-97" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(701.338,396)"><circle r="2.5"></circle></g><g id="Mark-98" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(708.012,396)"><circle r="2.5"></circle></g><g id="Mark-99" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(714.686,396)"><circle r="2.5"></circle></g></g><g id="t4f6245e74e5d4aa6b681088c945f72bc" class="toytree-Annotation-Legend" transform="translate(741.4866584790279,207.47498161142315)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.294999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g></g><g transform="translate(425.0,42.0)"><text x="-112.427" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU posterior ancestral categories</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tbbdfb11c39ad4616bf9bc44ff3ba7e55";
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
        })(modules["toyplot.coordinates.Axis"],"t47a49101e9f74df3a4ca4d1fd2347927",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0168989733965015, "min": -0.011755807580174943}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 350.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The pies summarize uncertainty about ancestral expression after averaging over liabilities, estimated OU parameters, and cuts. The root's strong support for the middle category is conditional on its equality with the global optimum. For numerical precision, inspect `ancestral["probability_diagnostics"]` using the [probability precision guide](pcm-asr-discrete-threshold.md#how-precisely-is-a-category-probability-estimated).

## Can the fitted OU model reproduce the observed categories?

We now ask whether the fitted process generates category abundances like those observed. This uses the [posterior predictive check introduced for BM](pcm-fit-discrete-threshold.md#simulate-new-data-from-posterior-draws), adding the OU parameters to each simulation.

Each replicate takes **alpha, the optimum, the root, and the cuts from one posterior draw**, preserving their dependence, then simulates fresh liability evolution on the same tree. The table compares observed counts with predictive medians and central 95% intervals from 1,000 replicated traits.


```python
# Select paired parameters, then generate a fresh character on this tree.
rng = np.random.default_rng(946)
replicate_counts = []

for replicate in range(1000):
    chain = int(rng.integers(fit.root_draws.shape[0]))
    draw = int(rng.integers(fit.root_draws.shape[1]))

    simulated = tree.pcm.simulate_discrete_threshold_trait(
        model="ou",
        alpha=fit.alpha_draws[chain, draw],
        optimum=fit.optimum_draws[chain, draw, 0],
        root_state=fit.root_draws[chain, draw],
        thresholds=fit.threshold_draws[chain, draw],
        sigma2=1.0,
        state_labels=fit.state_labels,
        tips_only=True,
        name="expression",
        seed=rng,
    )
    replicate_counts.append(
        simulated.expression.value_counts().reindex(fit.state_labels, fill_value=0)
    )

# Compare observed counts with variation among new datasets.
counts = pd.DataFrame(replicate_counts)
predictive_summary = counts.quantile([0.025, 0.5, 0.975]).T
predictive_summary.columns = ["predictive_2.5%", "predictive_median", "predictive_97.5%"]
predictive_summary["observed_count"] = (
    tree.get_tip_data("trait_").value_counts().reindex(fit.state_labels, fill_value=0)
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
      <th>predictive_2.5%</th>
      <th>predictive_median</th>
      <th>predictive_97.5%</th>
      <th>observed_count</th>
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
      <td>5.0</td>
      <td>15.0</td>
      <td>34.0</td>
      <td>14</td>
    </tr>
    <tr>
      <th>middle</th>
      <td>59.0</td>
      <td>77.0</td>
      <td>89.0</td>
      <td>79</td>
    </tr>
    <tr>
      <th>high</th>
      <td>1.0</td>
      <td>6.0</td>
      <td>19.0</td>
      <td>7</td>
    </tr>
  </tbody>
</table>
</div>



The observed low/middle/high counts, **14, 79, and 7**, are close to the predictive medians, **15, 77, and 6**, and lie within their predictive intervals. This check reveals no obvious discrepancy in category abundance.

The next section adds a measure of phylogenetic clustering and compares both summaries under BM and OU. That comparison will help determine whether model choice changes the patterns we can reproduce or our ancestral conclusions.

## Compare BM and OU on the same observations

The prior-to-posterior shift above measures attraction **within OU**. To examine
whether the model choice matters for this analysis, fit a BM baseline to exactly
the same tip categories on the same height-one tree. Both models fix diffusion
to one and the first cut to zero, and estimate the remaining cut under the same
log-gap prior. BM's free root has Normal(0, 2²) prior, matching the marginal prior
on the OU root tied to its optimum. OU additionally ties that root to the optimum throughout the tree.

We use the optional blocked sampler for BM and retain the existing OU fit. The [sampling guide](pcm-fit-discrete-threshold-optimization.md#try-joint-moves-for-coupled-parameters) describes this computational option. Inspect
both coordinate and ancestral-probability diagnostics before interpreting small
differences. We compare predictive summaries and ancestral probabilities to assess sensitivity to the evolutionary model.


```python
# Match root-location and cut priors; keep observed tips and tree units unchanged.
bm_fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    model="BM",
    priors={"root_mean": 0.0, "root_sd": 2.0},
    sampler="blocked",
    nchains=4,
    njobs=2,
    nsteps=80000,
    burnin=20000,
    seed=947,
)

pd.DataFrame({
    label: {"complete": result.complete, "coordinate checks passed": result.converged}
    for label, result in [("BM", bm_fit), ("OU", fit)]
}).T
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
      <th>complete</th>
      <th>coordinate checks passed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM</th>
      <td>True</td>
      <td>True</td>
    </tr>
    <tr>
      <th>OU</th>
      <td>True</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



Compare category counts and the fraction of close relatives with different
categories. Select each tip's nearest neighbor by patristic distance once from
the tree, counting reciprocal pairs only once. Using the same pairs for every
replicate makes the clustering statistic comparable across models. Replicates
use paired posterior root, cuts and process parameters with fresh evolutionary
variation; they do not reuse fitted tip liabilities.


```python
# Choose pairs once; equal-distance ties follow the tree's tip order.
distances = tree.distance.get_tip_distance_matrix().copy()
np.fill_diagonal(distances, np.inf)
pairs = np.unique(np.sort(np.column_stack((
    np.arange(tree.ntips), np.argmin(distances, axis=1),
)), axis=1), axis=0)


def trait_summaries(states):
    counts = [np.count_nonzero(states == label) for label in fit.state_labels]
    discordance = np.mean(states[pairs[:, 0]] != states[pairs[:, 1]])
    return counts + [discordance]


names = [f"{label} count" for label in fit.state_labels] + ["Close-tip discordance"]
observed = trait_summaries(tree.get_tip_data("trait_").to_numpy())
predictive_draws = {}
for label, result, seed in [("BM", bm_fit, 948), ("OU", fit, 949)]:
    rng = np.random.default_rng(seed)
    summaries = []
    for replicate in range(1000):
        chain = int(rng.integers(result.root_draws.shape[0]))
        draw = int(rng.integers(result.root_draws.shape[1]))
        process = {}
        if label == "OU":
            process = {
                "model": "OU",
                "alpha": result.alpha_draws[chain, draw],
                "optimum": result.optimum_draws[chain, draw, 0],
            }
        simulated = tree.pcm.simulate_discrete_threshold_trait(
            root_state=result.root_draws[chain, draw],
            thresholds=result.threshold_draws[chain, draw],
            sigma2=1.0,
            state_labels=result.state_labels,
            tips_only=True,
            name="expression",
            seed=rng,
            **process,
        )
        summaries.append(trait_summaries(simulated.expression.to_numpy()))
    predictive_draws[label] = pd.DataFrame(summaries, columns=names)

rows = []
for label, draws in predictive_draws.items():
    for name, value in zip(names, observed):
        lower, median, upper = draws[name].quantile([0.025, 0.5, 0.975])
        rows.append([label, name, value, lower, median, upper])
pd.DataFrame(rows, columns=[
    "Model", "Summary", "Observed", "Predictive 2.5%", "Median", "Predictive 97.5%",
]).set_index(["Model", "Summary"]).round(3)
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
      <th></th>
      <th>Observed</th>
      <th>Predictive 2.5%</th>
      <th>Median</th>
      <th>Predictive 97.5%</th>
    </tr>
    <tr>
      <th>Model</th>
      <th>Summary</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th rowspan="4" valign="top">BM</th>
      <th>low count</th>
      <td>14.000</td>
      <td>2.000</td>
      <td>20.000</td>
      <td>54.000</td>
    </tr>
    <tr>
      <th>middle count</th>
      <td>79.000</td>
      <td>40.000</td>
      <td>63.000</td>
      <td>82.000</td>
    </tr>
    <tr>
      <th>high count</th>
      <td>7.000</td>
      <td>1.000</td>
      <td>13.000</td>
      <td>42.000</td>
    </tr>
    <tr>
      <th>Close-tip discordance</th>
      <td>0.279</td>
      <td>0.147</td>
      <td>0.265</td>
      <td>0.397</td>
    </tr>
    <tr>
      <th rowspan="4" valign="top">OU</th>
      <th>low count</th>
      <td>14.000</td>
      <td>5.000</td>
      <td>15.000</td>
      <td>34.000</td>
    </tr>
    <tr>
      <th>middle count</th>
      <td>79.000</td>
      <td>60.000</td>
      <td>77.000</td>
      <td>89.000</td>
    </tr>
    <tr>
      <th>high count</th>
      <td>7.000</td>
      <td>1.000</td>
      <td>7.000</td>
      <td>20.000</td>
    </tr>
    <tr>
      <th>Close-tip discordance</th>
      <td>0.279</td>
      <td>0.147</td>
      <td>0.294</td>
      <td>0.456</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Reconstruct without overwriting the OU features used by the earlier figure.
model_probabilities = {}
comparison_checks = {}
for label, result in [("BM", bm_fit), ("OU", fit)]:
    reconstructed = tree.pcm.infer_ancestral_states_discrete_threshold(
        data="trait_", nstates=3, model_fit=result, inplace=False,
    )
    model_probabilities[label] = np.vstack(
        reconstructed["data"]["trait__anc_posterior"].to_numpy()
    )[tree.ntips:]
    checks = reconstructed["probability_diagnostics"]
    comparison_checks[label] = checks["status"].value_counts()

pd.DataFrame(comparison_checks).fillna(0).astype(int)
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
      <th>BM</th>
      <th>OU</th>
    </tr>
    <tr>
      <th>status</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fixed</th>
      <td>300</td>
      <td>300</td>
    </tr>
    <tr>
      <th>passed</th>
      <td>297</td>
      <td>297</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Total variation summarizes the difference between two category distributions.
p_bm, p_ou = model_probabilities["BM"], model_probabilities["OU"]
total_variation = 0.5 * np.abs(p_bm - p_ou).sum(axis=1)
pd.Series({
    "Internal nodes compared": len(total_variation),
    "Median total variation": np.median(total_variation),
    "Maximum total variation": np.max(total_variation),
    "Fraction with different most-probable category": np.mean(
        p_bm.argmax(axis=1) != p_ou.argmax(axis=1)
    ),
})
```




    Internal nodes compared                           99.000000
    Median total variation                             0.102333
    Maximum total variation                            0.215619
    Fraction with different most-probable category     0.000000
    dtype: float64



Both fits pass their coordinate checks and all **297 nonfixed ancestral-category probability checks**. All three observed counts fall within the central 95% predictive ranges of both models, with OU's medians closer to the observations. Observed close-tip discordance is **0.279**, compared with predictive medians of **0.265 for BM** and **0.294 for OU**. Both predictive ranges include the observation. These summaries provide little separation between the models.

The most-probable category agrees at **all 99 internal nodes**. The probabilities assigned to those categories differ: median total variation is **0.102**, with maximum **0.216**. Total variation ranges from zero for identical distributions to one for nonoverlapping distributions. Here it shows that model choice affects confidence in the ancestral assignments more than the assignments themselves.

For this simulated trait, the categories favor a half-life shorter than tree height under both OU priors examined. BM and OU also reproduce the predictive summaries considered here. An ancestral interpretation should therefore report the stable category assignments together with their sensitivity in probability, and explain the biological reason for choosing the evolutionary model.

<a id="a-smaller-example-fix-a-known-attraction-strength"></a>

## Treat attraction and cutpoints as known

**Optional example.** How would the optimum estimate change if attraction and category boundaries were known? Here we fix alpha at 4 and the cuts at 0 and 0.9, leaving the optimum to be estimated. The root remains tied to it.

We use the generating values to illustrate this conditional analysis. Applying it to empirical data requires independent justification for each fixed value.


```python
conditional_fit = tree.pcm.fit_discrete_threshold_mcmc(
    data="trait_",
    nstates=3,
    model="OU",
    alpha=4.0,
    thresholds=[0.0, 0.9],
    nchains=4,
    njobs=4,
    nsteps=40000,
    burnin=2000,
    seed=924,
)

conditional_fit.parameter_summary[columns]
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
      <th>lower</th>
      <th>upper</th>
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>mcse_mean</th>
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
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root_liability</th>
      <td>0.363457</td>
      <td>0.052491</td>
      <td>0.260895</td>
      <td>0.466426</td>
      <td>1.00042</td>
      <td>20255.320714</td>
      <td>0.000369</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.000000</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>0.900000</td>
      <td>0.000000</td>
      <td>0.900000</td>
      <td>0.900000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.000000</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>alpha</th>
      <td>4.000000</td>
      <td>0.000000</td>
      <td>4.000000</td>
      <td>4.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.000000</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>log_alpha</th>
      <td>1.386294</td>
      <td>0.000000</td>
      <td>1.386294</td>
      <td>1.386294</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.000000</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>optimum['global']</th>
      <td>0.363457</td>
      <td>0.052491</td>
      <td>0.260895</td>
      <td>0.466426</td>
      <td>1.00042</td>
      <td>20255.320714</td>
      <td>0.000369</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



Fixing alpha and the cuts changes the optimum posterior mean from **0.44 to 0.36**, and its 95% interval from **0.25–0.74 to 0.26–0.47**. The narrower interval reflects conditioning on both attraction and category boundaries. It cannot be attributed to fixing alpha alone.

The fixed rows have zero posterior spread and undefined R-hat/ESS because those values were supplied as assumptions. The remaining optimum estimate describes uncertainty conditional on them.

## Validation

Independent Gaussian joint densities, conditional distributions, and small-tree posterior integrals check the OU calculations for estimated attraction, optima, roots, and cuts. The tests include observed root categories and trees with internal branches. Stored R `mvtnorm` fixtures check probabilities and quantiles under matched Gaussian assumptions. These comparisons assess the specified mathematical quantities, not the performance of an entire R threshold fitter.

**The single-optimum confirmation panel completed all 24 fits.** At 20,000 sweeps per chain, 20 passed coordinate checks and 15 passed every ancestral-probability check. A separate, previously difficult case passed both sets in two independently seeded 80,000-sweep runs. The [current validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold-root.md) retains all outcomes, including unresolved probability warnings, coverage, and prior-generative ranks.

The shared [root-probability calibration](pcm-fit-discrete-threshold.md#validation-and-practical-scope) includes OU and supplied regimes. Sampling-efficiency studies and execution checks are linked from the [sampling guide](pcm-fit-discrete-threshold-optimization.md#validation-of-the-sampling-workflow), while the [original OU study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold-ou.md) retains recovery, prior-sensitivity, and scaling evidence.

These records support the calculations used here and show why sampling budgets need to be assessed for each dataset. Inspect the diagnostics for the parameters and ancestral probabilities used in your conclusions, especially when a category is rarely sampled. The prior comparison and predictive checks in this tutorial address the separate question of how assumptions affect the scientific interpretation.

## References

- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759.
- Butler, M. A. and King, A. A. (2004). [Phylogenetic comparative analysis: a modeling approach for adaptive evolution](https://doi.org/10.1086/426002). *The American Naturalist*, 164, 683–695.
- Ho, L. S. T. and Ané, C. (2014). [Intrinsic inference difficulties for trait evolution with Ornstein–Uhlenbeck models](https://doi.org/10.1111/2041-210X.12285). *Methods in Ecology and Evolution*, 5, 1133–1146.
- Grabowski, M., et al. (2023). [A Cautionary Note on “A Cautionary Note on the Use of Ornstein Uhlenbeck Models in Macroevolutionary Studies”](https://doi.org/10.1093/sysbio/syad012). *Systematic Biology*, 72, 955–963. Interpreting evolutionary timescales and model relevance alongside statistical evidence.
- Yu, Y. and Meng, X.-L. (2011). [To center or not to center: that is not the question—an ancillarity–sufficiency interweaving strategy for boosting MCMC efficiency](https://doi.org/10.1198/jcgs.2011.203main). *Journal of Computational and Graphical Statistics*, 20, 531–570.

- Stan Development Team. [Posterior predictive checks](https://mc-stan.org/docs/stan-users-guide/posterior-predictive-checks.html). *Stan User’s Guide*. Model adequacy through comparisons with replicated data.
