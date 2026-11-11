<div class="nb-md-page-hook" aria-hidden="true"></div>

<a id="bayesian-threshold-model-optimization"></a>

# Assessing and improving posterior sampling

A completed fit can still need more sampling. This guide shows how to identify the quantities that need attention, compare samplers, save and resume an analysis, and stop when a requested precision target is met or a sampling budget is exhausted. The same controls apply to **BM, single-optimum OU, and OU with known regimes** through `fit_discrete_threshold_mcmc`.

We work through a short BM run whose parameter summaries pass their checks while some node liabilities fail. We then try joint updates, save a run, and demonstrate manual continuation and a separate bounded precision check. Start with a [model tutorial](pcm-fit-discrete-threshold.md#choose-a-tutorial) for evolutionary assumptions and priors. You can consult this guide as soon as a fit needs attention.

<a id="decide-what-needs-improvement"></a>

## Identify the problem

| What you observe | Useful next step | What it addresses |
| --- | --- | --- |
| Drift, separated chains, high R-hat, or low ESS | Inspect the affected traces, consider joint moves, and reassess after more sampling | Exploration of the posterior |
| Acceptable parameter checks but imprecise ancestral probabilities | Inspect probability diagnostics and set a precision target | Numerical precision of reconstruction |
| A long-running analysis | Save checkpoints and consider parallel chains | Recovery and elapsed time |
| Large liability arrays | Save draws on disk and read selected nodes | Memory use |
| Wide credible intervals with adequate sampling | Examine prior sensitivity and the information in the observations | Uncertainty about evolutionary quantities |

### Read the diagnostics

**R-hat** compares variation within and between chains. **Effective sample size (ESS)** accounts for dependence among the saved draws. The fitter's coordinate checks require rank-normalized split/folded R-hat at most 1.01 and bulk and tail ESS at least 400 for every nonfixed unique liability and parameter. Inspect traces alongside these summaries [Vehtari et al. (2021)](#references).

After assessing exploration, use **Monte Carlo standard error (MCSE)** to judge the precision of a posterior summary. A credible interval describes posterior uncertainty about an evolutionary quantity, whereas MCSE describes numerical uncertainty in its estimated summary. The [reconstruction precision guide](pcm-asr-discrete-threshold.md#how-precisely-is-a-category-probability-estimated) explains diagnostics for ancestral probabilities.

`nsteps` is the total number of sweeps **per chain, including burnin**. Four chains with 4,000 sweeps and 1,000 burnin sweeps retain 12,000 draws altogether at `thin=1`. Increasing this budget gives more opportunities to explore the posterior.

<a id="a-small-analysis-to-work-with"></a>

## Inspect a short run

We recreate the **30-tip BM example** on a [height-one tree](pcm-fit-discrete-threshold.md#recommended-normalize-the-tree-height). Only tip categories enter the fit. The initial 4,000-sweep budget lets us inspect a short run before deciding what to do next.

<details markdown="1">
<summary>Recreate the BM example data</summary>


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```


```python
# an example tree
tree = toytree.rtree.birth_death_conditioned_tree(ntips=30, crown_age=1.5, seed=921)

# Save the original time scale, then use a tree of height one for analysis.
original_height = tree.treenode.height
tree = tree.mod.edges_scale_to_root_height(1.0)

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

</details>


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


<div class="toyplot" id="t3d8d55da0d594f5bb51e4962bd0f8cae" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="400.0px" viewBox="0 0 650.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0b8c486a735649c5ac890243f0e3c3cc"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="tcc8b828639514376865ccba3ba7a96db-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t3d3690099f304202920ad4ab277ef54e"><clipPath id="t6bc07c87ea38456197fbe5afd21b7d43"><rect x="44.80946573527742" y="50.0" width="550.0" height="300.0"></rect></clipPath><g clip-path="url(#t6bc07c87ea38456197fbe5afd21b7d43)"></g><g class="toyplot-coordinates-Axis" id="t9dda970e7ff44c44a36e20c853cbbb26" transform="translate(44.80946573527742,350.0)rotate(-90.0)"><line x1="125.36042394061505" y1="0" x2="299.00329617220734" y2="0" style=""></line><g><line x1="125.36042394061505" y1="0" x2="125.36042394061505" y2="5.0" style=""></line><line x1="212.18186005641118" y1="0" x2="212.18186005641118" y2="5.0" style=""></line><line x1="299.00329617220734" y1="0" x2="299.00329617220734" y2="5.0" style=""></line></g><g><g transform="translate(125.36042394061505,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(212.18186005641118,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(299.00329617220734,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta381e8798ba445cbba189e409d044a97"><clipPath id="t1ca7c308b3254424bf591848c332da70"><rect x="35.0" y="35.0" width="580.0" height="330.0"></rect></clipPath><g clip-path="url(#t1ca7c308b3254424bf591848c332da70)"><g class="toytree-Annotation-TipTiles" id="t0782b535c4844c3282e368b6c2c19dd4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"><path id="TipTile-0" d="M 59.318065 269.63958 L 74.700867 269.63958 L 74.700867 289.63958 L 59.318065 289.63958 Z" style="fill:rgb(47.7%,71.2%,83.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-1" d="M 74.700867 269.63958 L 90.083669 269.63958 L 90.083669 289.63958 L 74.700867 289.63958 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-2" d="M 90.083669 269.63958 L 105.46647 269.63958 L 105.46647 289.63958 L 90.083669 289.63958 Z" style="fill:rgb(98.8%,88.0%,81.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-3" d="M 105.46647 269.63958 L 120.84927 269.63958 L 120.84927 289.63958 L 105.46647 289.63958 Z" style="fill:rgb(87.2%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-4" d="M 120.84927 269.63958 L 136.23208 269.63958 L 136.23208 289.63958 L 120.84927 289.63958 Z" style="fill:rgb(84.6%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-5" d="M 136.23208 269.63958 L 151.61488 269.63958 L 151.61488 289.63958 L 136.23208 289.63958 Z" style="fill:rgb(99.1%,85.4%,77.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-6" d="M 151.61488 269.63958 L 166.99768 269.63958 L 166.99768 289.63958 L 151.61488 289.63958 Z" style="fill:rgb(87.7%,92.5%,95.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-7" d="M 166.99768 269.63958 L 182.38048 269.63958 L 182.38048 289.63958 L 166.99768 289.63958 Z" style="fill:rgb(87.1%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-8" d="M 182.38048 269.63958 L 197.76328 269.63958 L 197.76328 289.63958 L 182.38048 289.63958 Z" style="fill:rgb(88.1%,47.2%,37.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-9" d="M 197.76328 269.63958 L 213.14609 269.63958 L 213.14609 289.63958 L 197.76328 289.63958 Z" style="fill:rgb(81.7%,33.1%,28.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-10" d="M 213.14609 269.63958 L 228.52889 269.63958 L 228.52889 289.63958 L 213.14609 289.63958 Z" style="fill:rgb(55.6%,76.2%,86.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-11" d="M 228.52889 269.63958 L 243.91169 269.63958 L 243.91169 289.63958 L 228.52889 289.63958 Z" style="fill:rgb(94.8%,95.9%,96.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-12" d="M 243.91169 269.63958 L 259.29449 269.63958 L 259.29449 289.63958 L 243.91169 289.63958 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-13" d="M 259.29449 269.63958 L 274.6773 269.63958 L 274.6773 289.63958 L 259.29449 289.63958 Z" style="fill:rgb(98.3%,80.4%,71.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-14" d="M 274.6773 269.63958 L 290.0601 269.63958 L 290.0601 289.63958 L 274.6773 289.63958 Z" style="fill:rgb(81.9%,89.8%,94.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-15" d="M 290.0601 269.63958 L 305.4429 269.63958 L 305.4429 289.63958 L 290.0601 289.63958 Z" style="fill:rgb(73.7%,85.6%,91.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-16" d="M 305.4429 269.63958 L 320.8257 269.63958 L 320.8257 289.63958 L 305.4429 289.63958 Z" style="fill:rgb(7.8%,30.1%,53.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-17" d="M 320.8257 269.63958 L 336.2085 269.63958 L 336.2085 289.63958 L 320.8257 289.63958 Z" style="fill:rgb(33.4%,62.2%,78.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-18" d="M 336.2085 269.63958 L 351.59131 269.63958 L 351.59131 289.63958 L 336.2085 289.63958 Z" style="fill:rgb(99.1%,86.3%,78.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-19" d="M 351.59131 269.63958 L 366.97411 269.63958 L 366.97411 289.63958 L 351.59131 289.63958 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-20" d="M 366.97411 269.63958 L 382.35691 269.63958 L 382.35691 289.63958 L 366.97411 289.63958 Z" style="fill:rgb(14.1%,41.5%,68.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-21" d="M 382.35691 269.63958 L 397.73971 269.63958 L 397.73971 289.63958 L 382.35691 289.63958 Z" style="fill:rgb(8.9%,32.2%,56.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-22" d="M 397.73971 269.63958 L 413.12251 269.63958 L 413.12251 289.63958 L 397.73971 289.63958 Z" style="fill:rgb(26.4%,57.7%,76.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-23" d="M 413.12251 269.63958 L 428.50532 269.63958 L 428.50532 289.63958 L 413.12251 289.63958 Z" style="fill:rgb(90.8%,94.0%,95.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-24" d="M 428.50532 269.63958 L 443.88812 269.63958 L 443.88812 289.63958 L 428.50532 289.63958 Z" style="fill:rgb(74.9%,86.2%,92.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-25" d="M 443.88812 269.63958 L 459.27092 269.63958 L 459.27092 289.63958 L 443.88812 289.63958 Z" style="fill:rgb(96.9%,96.5%,96.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-26" d="M 459.27092 269.63958 L 474.65372 269.63958 L 474.65372 289.63958 L 459.27092 289.63958 Z" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-27" d="M 474.65372 269.63958 L 490.03653 269.63958 L 490.03653 289.63958 L 474.65372 289.63958 Z" style="fill:rgb(97.0%,96.4%,96.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-28" d="M 490.03653 269.63958 L 505.41933 269.63958 L 505.41933 289.63958 L 490.03653 289.63958 Z" style="fill:rgb(65.4%,81.4%,89.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path><path id="TipTile-29" d="M 505.41933 269.63958 L 520.80213 269.63958 L 520.80213 289.63958 L 505.41933 289.63958 Z" style="fill:rgb(70.5%,10.8%,17.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0"></path></g><g class="toytree-mark-Toytree" id="t5823a248038b4300b8b15a05b2079488"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 78.5 131.1 L 67.0 131.1 L 67.0 224.6" id="31,0" style=""></path><path d="M 90.1 144.5 L 82.4 144.5 L 82.4 224.6" id="30,1" style=""></path><path d="M 90.1 144.5 L 97.8 144.5 L 97.8 224.6" id="30,2" style=""></path><path d="M 130.5 135.5 L 113.2 135.5 L 113.2 224.6" id="34,3" style=""></path><path d="M 136.2 172.6 L 128.5 172.6 L 128.5 224.6" id="32,4" style=""></path><path d="M 136.2 172.6 L 143.9 172.6 L 143.9 224.6" id="32,5" style=""></path><path d="M 147.8 138.6 L 159.3 138.6 L 159.3 224.6" id="33,6" style=""></path><path d="M 186.2 160.6 L 174.7 160.6 L 174.7 224.6" id="37,7" style=""></path><path d="M 197.8 215.1 L 190.1 215.1 L 190.1 224.6" id="36,8" style=""></path><path d="M 197.8 215.1 L 205.5 215.1 L 205.5 224.6" id="36,9" style=""></path><path d="M 228.5 186.8 L 220.8 186.8 L 220.8 224.6" id="38,10" style=""></path><path d="M 228.5 186.8 L 236.2 186.8 L 236.2 224.6" id="38,11" style=""></path><path d="M 259.3 194.6 L 251.6 194.6 L 251.6 224.6" id="39,12" style=""></path><path d="M 259.3 194.6 L 267.0 194.6 L 267.0 224.6" id="39,13" style=""></path><path d="M 248.7 120.7 L 282.4 120.7 L 282.4 224.6" id="42,14" style=""></path><path d="M 273.2 104.3 L 297.8 104.3 L 297.8 224.6" id="43,15" style=""></path><path d="M 324.7 168.4 L 313.1 168.4 L 313.1 224.6" id="46,16" style=""></path><path d="M 336.2 190.4 L 328.5 190.4 L 328.5 224.6" id="45,17" style=""></path><path d="M 336.2 190.4 L 343.9 190.4 L 343.9 224.6" id="45,18" style=""></path><path d="M 367.0 205.8 L 359.3 205.8 L 359.3 224.6" id="47,19" style=""></path><path d="M 367.0 205.8 L 374.7 205.8 L 374.7 224.6" id="47,20" style=""></path><path d="M 378.5 167.2 L 390.0 167.2 L 390.0 224.6" id="48,21" style=""></path><path d="M 439.6 108.0 L 405.4 108.0 L 405.4 224.6" id="56,22" style=""></path><path d="M 428.5 197.5 L 420.8 197.5 L 420.8 224.6" id="51,23" style=""></path><path d="M 428.5 197.5 L 436.2 197.5 L 436.2 224.6" id="51,24" style=""></path><path d="M 459.3 222.1 L 451.6 222.1 L 451.6 224.6" id="52,25" style=""></path><path d="M 459.3 222.1 L 467.0 222.1 L 467.0 224.6" id="52,26" style=""></path><path d="M 470.8 220.9 L 482.3 220.9 L 482.3 224.6" id="53,27" style=""></path><path d="M 473.7 143.5 L 497.7 143.5 L 497.7 224.6" id="55,28" style=""></path><path d="M 476.3 80.5 L 513.1 80.5 L 513.1 224.6" id="57,29" style=""></path><path d="M 78.5 131.1 L 90.1 131.1 L 90.1 144.5" id="31,30" style=""></path><path d="M 104.5 103.3 L 78.5 103.3 L 78.5 131.1" id="35,31" style=""></path><path d="M 147.8 138.6 L 136.2 138.6 L 136.2 172.6" id="33,32" style=""></path><path d="M 130.5 135.5 L 147.8 135.5 L 147.8 138.6" id="34,33" style=""></path><path d="M 104.5 103.3 L 130.5 103.3 L 130.5 135.5" id="35,34" style=""></path><path d="M 188.9 83.9 L 104.5 83.9 L 104.5 103.3" id="44,35" style=""></path><path d="M 186.2 160.6 L 197.8 160.6 L 197.8 215.1" id="37,36" style=""></path><path d="M 215.1 129.8 L 186.2 129.8 L 186.2 160.6" id="41,37" style=""></path><path d="M 243.9 181.4 L 228.5 181.4 L 228.5 186.8" id="40,38" style=""></path><path d="M 243.9 181.4 L 259.3 181.4 L 259.3 194.6" id="40,39" style=""></path><path d="M 215.1 129.8 L 243.9 129.8 L 243.9 181.4" id="41,40" style=""></path><path d="M 248.7 120.7 L 215.1 120.7 L 215.1 129.8" id="42,41" style=""></path><path d="M 273.2 104.3 L 248.7 104.3 L 248.7 120.7" id="43,42" style=""></path><path d="M 188.9 83.9 L 273.2 83.9 L 273.2 104.3" id="44,43" style=""></path><path d="M 270.2 67.5 L 188.9 67.5 L 188.9 83.9" id="50,44" style=""></path><path d="M 324.7 168.4 L 336.2 168.4 L 336.2 190.4" id="46,45" style=""></path><path d="M 351.6 159.4 L 324.7 159.4 L 324.7 168.4" id="49,46" style=""></path><path d="M 378.5 167.2 L 367.0 167.2 L 367.0 205.8" id="48,47" style=""></path><path d="M 351.6 159.4 L 378.5 159.4 L 378.5 167.2" id="49,48" style=""></path><path d="M 270.2 67.5 L 351.6 67.5 L 351.6 159.4" id="50,49" style=""></path><path d="M 373.3 51.0 L 270.2 51.0 L 270.2 67.5" id="58,50" style=""></path><path d="M 449.7 196.7 L 428.5 196.7 L 428.5 197.5" id="54,51" style=""></path><path d="M 470.8 220.9 L 459.3 220.9 L 459.3 222.1" id="53,52" style=""></path><path d="M 449.7 196.7 L 470.8 196.7 L 470.8 220.9" id="54,53" style=""></path><path d="M 473.7 143.5 L 449.7 143.5 L 449.7 196.7" id="55,54" style=""></path><path d="M 439.6 108.0 L 473.7 108.0 L 473.7 143.5" id="56,55" style=""></path><path d="M 476.3 80.5 L 439.6 80.5 L 439.6 108.0" id="57,56" style=""></path><path d="M 373.3 51.0 L 476.3 51.0 L 476.3 80.5" id="58,57" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(67.0095,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(82.3923,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(97.7751,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(113.158,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(128.541,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(143.923,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(159.306,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(174.689,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(190.072,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(205.455,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(220.837,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(236.22,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(251.603,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(266.986,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(282.369,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(297.751,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(313.134,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(328.517,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(343.9,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(359.283,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(374.666,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(390.048,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(405.431,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(420.814,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(436.197,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(451.58,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(466.962,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(482.345,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(497.728,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(513.111,224.64)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toytree-Annotation-Markers" id="tbbb1b0997ea64f798c051ee2a42a1468" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(67.0095,224.64)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(82.3923,224.64)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(97.7751,224.64)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(113.158,224.64)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(128.541,224.64)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(143.923,224.64)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(159.306,224.64)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(174.689,224.64)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(190.072,224.64)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(205.455,224.64)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(220.837,224.64)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(236.22,224.64)"><circle r="5.0"></circle></g><g id="Mark-12" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(251.603,224.64)"><circle r="5.0"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(266.986,224.64)"><circle r="5.0"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(282.369,224.64)"><circle r="5.0"></circle></g><g id="Mark-15" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(297.751,224.64)"><circle r="5.0"></circle></g><g id="Mark-16" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(313.134,224.64)"><circle r="5.0"></circle></g><g id="Mark-17" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(328.517,224.64)"><circle r="5.0"></circle></g><g id="Mark-18" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(343.9,224.64)"><circle r="5.0"></circle></g><g id="Mark-19" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(359.283,224.64)"><circle r="5.0"></circle></g><g id="Mark-20" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(374.666,224.64)"><circle r="5.0"></circle></g><g id="Mark-21" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(390.048,224.64)"><circle r="5.0"></circle></g><g id="Mark-22" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(405.431,224.64)"><circle r="5.0"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(420.814,224.64)"><circle r="5.0"></circle></g><g id="Mark-24" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(436.197,224.64)"><circle r="5.0"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(451.58,224.64)"><circle r="5.0"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(466.962,224.64)"><circle r="5.0"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(482.345,224.64)"><circle r="5.0"></circle></g><g id="Mark-28" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(497.728,224.64)"><circle r="5.0"></circle></g><g id="Mark-29" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(513.111,224.64)"><circle r="5.0"></circle></g></g><g id="te32eb81e522b4e87ac8631579ebc50a9" class="toytree-Annotation-Legend" transform="translate(541.3617291787345,119.41813994358881)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.294999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g><g id="tcc8b828639514376865ccba3ba7a96db" class="toytree-Annotation-ColorScale" transform="translate(67.00946573527742,328.41457605938496)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tcc8b828639514376865ccba3ba7a96db-gradient-0)" x="0.0" y="0" width="446.1012634434571" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-17.01" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.354</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="111.52531586086428" y1="12.0" x2="111.52531586086428" y2="17.0"></line><g transform="translate(111.52531586086428,17.0)"><text x="-20.346" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5232</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="223.0506317217286" y1="12.0" x2="223.0506317217286" y2="17.0"></line><g transform="translate(223.0506317217286,17.0)"><text x="-18.348000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3077</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="334.5759475825929" y1="12.0" x2="334.5759475825929" y2="17.0"></line><g transform="translate(334.5759475825929,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.139</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="446.1012634434571" y1="12.0" x2="446.1012634434571" y2="17.0"></line><g transform="translate(446.1012634434571,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.969</text></g><g transform="translate(223.0506317217286,-15.575)"><text x="-22.673999999999996" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-167.26500000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip categories and simulated liability before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t0b8c486a735649c5ac890243f0e3c3cc";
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
        })(modules["toyplot.coordinates.Axis"],"t9dda970e7ff44c44a36e20c853cbbb26",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0057399639558098, "min": -0.721943966541963}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The figure shows the tip categories and their simulated liabilities. All examples below hold the observations, model, and priors fixed while changing sampling or storage settings. For OU, add `model="OU"`; for known regimes, also provide the incoming-edge `regime` feature. The model tutorials explain their additional inputs.


```python
# Keep the model and sampling budget explicit for the two sampler comparisons.
fit_settings = dict(
    data="trait_",
    nstates=3,
    model="BM",
    nchains=4,
    nsteps=4000,
    burnin=1000,
    thin=1,
)

# Run two independent chains at a time.
gibbs_fit = tree.pcm.fit_discrete_threshold_mcmc(
    **fit_settings,
    njobs=2,
    seed=1923,
)
gibbs_fit
```




    PCMDiscreteThresholdMCMCFitResult(model='threshold-BM', nstates=3, nobs=30, complete=True, converged=False)




```python
# Show the sampled quantities that did not pass, including tail ESS.
diagnostic_columns = ["rhat", "ess_bulk", "ess_tail", "mcse_mean", "status"]
failed = ~gibbs_fit.diagnostics["status"].isin(["passed", "fixed"])
gibbs_fit.diagnostics.loc[failed, diagnostic_columns]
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
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>liability[31]</th>
      <td>1.010209</td>
      <td>883.473236</td>
      <td>2603.084476</td>
      <td>0.013035</td>
      <td>check_mixing</td>
    </tr>
    <tr>
      <th>liability[33]</th>
      <td>1.010522</td>
      <td>667.305521</td>
      <td>1316.811349</td>
      <td>0.014195</td>
      <td>check_mixing</td>
    </tr>
    <tr>
      <th>liability[34]</th>
      <td>1.011106</td>
      <td>660.955852</td>
      <td>1264.061883</td>
      <td>0.014240</td>
      <td>check_mixing</td>
    </tr>
    <tr>
      <th>liability[35]</th>
      <td>1.014415</td>
      <td>814.226859</td>
      <td>2397.731080</td>
      <td>0.012510</td>
      <td>check_mixing</td>
    </tr>
    <tr>
      <th>liability[44]</th>
      <td>1.011541</td>
      <td>981.805199</td>
      <td>2486.521229</td>
      <td>0.011242</td>
      <td>check_mixing</td>
    </tr>
  </tbody>
</table>
</div>



Five node liabilities have R-hat above 1.01 in this run. These failures explain `converged=False`: the checks cover all sampled liabilities, not just the root and cutpoints in `parameter_summary`. We next ask whether joint updates improve exploration at the same sweep budget.

<a id="try-joint-moves-for-coupled-parameters"></a>

## Compare Gibbs and joint updates

A cut and nearby liabilities can be strongly dependent. Moving them together may reach plausible parts of the posterior that are difficult to reach through separate updates. Setting `sampler="blocked"` adds such joint moves. Both sampler options target the same posterior.

First inspect mixing and agreement of estimates relative to their MCSEs. Then compare ESS at the stated budget. An efficiency comparison would also need runtime because joint moves add work per sweep. Gibbs remains the default because the benefit varies across datasets.

<details markdown="1">
<summary>Which quantities move together?</summary>

For BM, blocked sampling adds scale and translation moves involving free liabilities and cuts, with corrections that preserve the posterior [Liu and Wu (1999)](#references). For OU, joint updates move free optima or a free root together with affected liabilities. When alpha is estimated, an additional update moves alpha with liabilities. These complementary parameterizations follow the interweaving principle [Yu and Meng (2011)](#references).

Regime assignments determine which liabilities each optimum influences. Fixed parameters remain fixed. Algorithm details and update counts are documented in the public fitter docstring and linked [validation records](#validation-of-the-sampling-workflow).

</details>


```python
blocked_fit = tree.pcm.fit_discrete_threshold_mcmc(
    **fit_settings,
    sampler="blocked",
    njobs=2,
    seed=1924,
)

columns = ["mean", "mcse_mean", "rhat", "ess_bulk", "ess_tail", "status"]
pd.concat(
    {
        "gibbs": gibbs_fit.parameter_summary[columns],
        "blocked": blocked_fit.parameter_summary[columns],
    },
    names=["sampler"],
)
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
      <th>mean</th>
      <th>mcse_mean</th>
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>ess_tail</th>
      <th>status</th>
    </tr>
    <tr>
      <th>sampler</th>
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
      <th rowspan="4" valign="top">gibbs</th>
      <th>root_liability</th>
      <td>0.124116</td>
      <td>0.011447</td>
      <td>1.003387</td>
      <td>1400.375282</td>
      <td>2310.845511</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.063242</td>
      <td>0.010032</td>
      <td>1.008321</td>
      <td>672.061554</td>
      <td>1342.621275</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.031485</td>
      <td>0.009492</td>
      <td>1.008321</td>
      <td>672.061554</td>
      <td>1342.621275</td>
      <td>passed</td>
    </tr>
    <tr>
      <th rowspan="4" valign="top">blocked</th>
      <th>root_liability</th>
      <td>0.129583</td>
      <td>0.011109</td>
      <td>1.000476</td>
      <td>1492.745638</td>
      <td>3413.104442</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.070131</td>
      <td>0.008017</td>
      <td>1.001753</td>
      <td>1092.806578</td>
      <td>2079.509552</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.037209</td>
      <td>0.007517</td>
      <td>1.001753</td>
      <td>1092.806578</td>
      <td>2079.509552</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame({
    "gibbs": {"complete": gibbs_fit.complete, "all coordinate checks passed": gibbs_fit.converged},
    "blocked": {"complete": blocked_fit.complete, "all coordinate checks passed": blocked_fit.converged},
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
      <th>all coordinate checks passed</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>gibbs</th>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>blocked</th>
      <td>True</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



The blocked run passes all coordinate checks at this budget, including the latent liabilities that are omitted from the parameter table. The second cut's bulk ESS rises from about **670 to 1,090**, while the root's ESS changes little. The posterior means are similar relative to their reported MCSEs. This single realization compares sampling at equal sweep counts; it is not a runtime benchmark.

<a id="save-a-run-while-comparing-samplers"></a>

## Save an analysis

`storage_path` saves draws and checkpoints for later continuation. Set it when starting a run and choose an empty directory. Here we repeat the blocked run with the same seed and settings, adding disk storage. This preserves the sampling configuration while preparing the continuation examples.

For work that must survive closing Python, use a durable project directory such as `Path("analysis/threshold-run")`. The tutorial uses temporary directories to keep its example files separate from your analyses.

<details markdown="1">
<summary>Temporary storage for this executable example</summary>


```python
from tempfile import TemporaryDirectory
from pathlib import Path
import shutil

```


```python
# Keep these objects alive while using their saved arrays.
run_directory = TemporaryDirectory(prefix="toytree-threshold-manual-")
bounded_directory = TemporaryDirectory(prefix="toytree-threshold-bounded-")
run_path = Path(run_directory.name)
bounded_path = Path(bounded_directory.name)

```

</details>


```python
stored_settings = dict(
    fit_settings,
    sampler="blocked",
    storage_path=run_path,
    checkpoint_interval=500,
)

stored_fit = tree.pcm.fit_discrete_threshold_mcmc(
    **stored_settings,
    njobs=2,
    seed=1924,
)

# Snapshot the completed 4,000-sweep run before manual continuation.
# No process is writing to this directory while it is copied.
shutil.copytree(run_path, bounded_path, dirs_exist_ok=True)
bounded_settings = dict(stored_settings, storage_path=bounded_path)
stored_fit
```




    PCMDiscreteThresholdMCMCFitResult(model='threshold-BM', nstates=3, nobs=30, complete=True, converged=True)



The saved run returns arrays backed by its files, so keep the directory available while using them. We copied the completed checkpoint into a second directory to let the manual and automatic examples begin from the same 4,000-sweep state.

## Continue the same chains

`checkpoint_interval=500` saves progress every 500 completed sweeps and at normal completion. Checkpoints include chain states and random-generator states. Resume with the same tree, observations, model, priors, sampler, chain count, burnin, and thinning. Set `resume=True` and omit `seed`.

The new `nsteps` is a **total target**. Requesting 8,000 adds 4,000 sweeps to these saved chains, with burnin discarded only once. Worker count can change without changing the seeded draws within the same numerical environment.


```python
# Extend the saved chains from 4,000 to 8,000 total sweeps each.
extended_fit = tree.pcm.fit_discrete_threshold_mcmc(
    **dict(stored_settings, nsteps=8000),
    njobs=2,
    resume=True,
)

# Completion and adequate exploration are separate checks.
pd.DataFrame(
    {
        "total_sweeps": [4000, 8000],
        "retained_per_chain": [
            stored_fit.root_draws.shape[1],
            extended_fit.root_draws.shape[1],
        ],
        "complete": [stored_fit.complete, extended_fit.complete],
        "converged": [stored_fit.converged, extended_fit.converged],
    },
    index=["original run", "extended run"],
)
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
      <th>total_sweeps</th>
      <th>retained_per_chain</th>
      <th>complete</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>original run</th>
      <td>4000</td>
      <td>3000</td>
      <td>True</td>
      <td>True</td>
    </tr>
    <tr>
      <th>extended run</th>
      <td>8000</td>
      <td>7000</td>
      <td>True</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



The extension retains 7,000 draws per chain, compared with 3,000 in the original run. Both runs pass the coordinate checks. More draws improve our numerical description of the same posterior.

Earlier result objects retain their original draw views, and saved generations continue to occupy disk space. Resumption checks model compatibility, the recorded numerical environment, and the integrity of committed data.

<details markdown="1">
<summary>Resume in a fresh Python session</summary>

Recreate or load the same tree, observations, and feature metadata, then repeat the original fitting settings with the durable storage path. For this BM example:

```python
from pathlib import Path
import toytree

# Load or recreate the original tree and its observed trait_ feature first.
# This directory must contain the original saved run.
if __name__ == "__main__":
    resumed_fit = tree.pcm.fit_discrete_threshold_mcmc(
        data="trait_", nstates=3, model="BM", sampler="blocked",
        nchains=4, nsteps=8000, burnin=1000, thin=1,
        storage_path=Path("analysis/threshold-run"),
        checkpoint_interval=500, njobs=2, resume=True,
    )
```

Repeat any nondefault priors or fixed parameters as well. Omit the seed because the saved random-generator states continue each stream. A notebook can call the method directly; a parallel Python script needs the main guard shown above. Resuming at an already completed target rebuilds summaries without adding sweeps.

</details>

<a id="continue-until-checks-pass-or-a-sampling-budget-is-reached"></a>

## Set a precision target and sampling budget

We now return to the separate copy of the **4,000-sweep checkpoint**. `max_steps` allows the fitter to assess diagnostics there and extend the same chains up to a total of 16,000 sweeps per chain. `extension_steps=4000` sets the increment between checks. These are sweep counts, not time limits, and require persistent storage.

`max_probability_mcse=0.02` requests a Monte Carlo standard error of at most **two percentage points** for every nonfixed ancestral category probability, including the root, together with its mixing checks. This is a standard error, not a guaranteed error bound of ±0.02. The [probability precision guide](pcm-asr-discrete-threshold.md#how-precisely-is-a-category-probability-estimated) explains the estimators and diagnostic rules. A probability near 0.5 can meet a precise numerical target while the ancestral category remains uncertain.


```python
# Check the saved 4,000-sweep run and extend only if needed.
bounded_fit = tree.pcm.fit_discrete_threshold_mcmc(
    **bounded_settings,
    max_steps=16000,
    extension_steps=4000,
    max_probability_mcse=0.02,
    njobs=2,
    resume=True,
)
bounded_fit
```




    PCMDiscreteThresholdMCMCFitResult(model='threshold-BM', nstates=3, nobs=30, complete=True, converged=True, stopping_reason='diagnostics_passed')




```python
# Inspect both coordinate mixing and category-probability precision.
bounded_fit.run_history[
    ["nsteps", "converged", "min_bulk_ess", "probability_passed", "max_probability_mcse"]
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
      <th>nsteps</th>
      <th>converged</th>
      <th>min_bulk_ess</th>
      <th>probability_passed</th>
      <th>max_probability_mcse</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>4000</td>
      <td>True</td>
      <td>705.875649</td>
      <td>True</td>
      <td>0.013872</td>
    </tr>
  </tbody>
</table>
</div>



The requested checks already pass at **4,000 sweeps**, with maximum probability MCSE about **0.014**, below the target of 0.02. The fitter stops there without using the additional budget. The separate manual extension demonstrates how to request more draws when needed.

| Result | Meaning | Where to inspect |
| --- | --- | --- |
| `complete=True` | All sweeps for the attained target finished | `chain_diagnostics` |
| `converged=True` | All nonfixed liabilities and parameters passed coordinate checks | `diagnostics` |
| `probability_passed=True` | All requested probability checks passed | `run_history` and `probability_diagnostics` |
| `stopping_reason="diagnostics_passed"` | All requested checks passed at the attained target | `run_history` |
| `stopping_reason="max_steps_reached"` | The budget was exhausted with unresolved checks | `run_history` and the diagnostic tables |

Probability precision is an additional target requested with `max_steps` and `max_probability_mcse`. A fit can pass coordinate checks while some probability checks fail. Inspect the statuses as well as the largest defined MCSE, since undefined precision or poor mixing can still leave rows unresolved.

## Manage runtime and memory

`njobs=2` runs two independent chains at a time. More workers can reduce elapsed time but also increase resource use, and startup overhead may dominate a small analysis. Worker count does not improve mixing within each chain.

Disk-backed draws reduce the need to keep all saved values in memory. To examine a few ancestors, `get_liability_draws` reads selected nodes while preserving the chain and draw dimensions needed for diagnostics.


```python
# Select one internal node and the root.
selected_draws = extended_fit.get_liability_draws([tree.ntips, tree.treenode.idx])
selected_draws.shape
```




    (4, 7000, 2)



The resulting array contains four chains, 7,000 retained draws, and two selected nodes from the manually extended fit. Accessing the full liability array instead can allocate much more memory on a large tree. Thinning saves fewer draws but still performs the intervening sweeps, so consider selective reads and disk storage first.

## When checks still fail

Locate the unresolved quantities before deciding on another run. The following inspection works for either a budget-limited result or the successful fit above:


```python
unresolved = {}
for label, table in {
    "coordinates": bounded_fit.diagnostics,
    "probabilities": bounded_fit.probability_diagnostics,
}.items():
    unresolved[label] = table.loc[~table["status"].isin(["passed", "fixed"])]

pd.Series({label: len(rows) for label, rows in unresolved.items()}, name="Unresolved rows")
```




    coordinates      0
    probabilities    0
    Name: Unresolved rows, dtype: int64



Both counts are zero for this example. When rows remain, inspect their statuses and chain traces:

- If chains overlap but have low ESS or excessive MCSE, extend the saved run and reassess the same quantities.
- If chains remain separated or drift, examine the coupled parameters and consider a new run with joint updates. A sampler change starts a new analysis rather than resuming the old checkpoint.
- For constant or rarely visited category sequences, inspect the probability diagnostics before interpreting a zero or one as certainty.
- If sampling is adequate but posterior intervals remain broad, examine how the observations and prior assumptions constrain the estimate. Changing priors, fixed parameters, or root assumptions is a separate sensitivity analysis with a new storage directory.

Report any unresolved checks and avoid precise claims that depend on those quantities. In the worked example, the stored blocked run meets the requested probability target at 4,000 sweeps, so automatic continuation has no further work to do.

## Validation of the sampling workflow

Independent posterior integrals, matched mathematical references, and paired simulation–fitting studies test that both samplers target the intended distributions. Held-out datasets assess practical mixing without selecting examples for favorable outcomes. The [BM validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold.md) and [OU joint-update record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold-ou-joint.md) describe the comparisons.

On 256 held-out BM datasets with 4,000 sweeps per chain, all fits completed; 163 Gibbs and 181 blocked fits passed all coordinate checks. The median minimum-ESS-per-second ratio for blocked versus Gibbs was about 0.97, illustrating why more accepted moves or more passing fits does not necessarily mean greater computational efficiency. Six independently seeded 40,000-sweep fits revisiting three difficult BM datasets all passed.

Execution checks cover serial/parallel agreement, checkpoint integrity and continuation of the same seeded chains. Separate 256- and 1,024-tip runs verified execution, storage and observation constraints. Their short 1,000-sweep budgets did not pass the full mixing rule; they establish computational feasibility, not a sufficient sampling length for those datasets. Bounded runs and probability-precision checks are also tested against independently recomputed summaries. As in other Bayesian analyses, individual fits still require diagnostics.

## References

- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P.-C. (2021). [Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC](https://doi.org/10.1214/20-BA1221). *Bayesian Analysis*, 16, 667–718. Diagnostics for assessing posterior sampling.
- Liu, J. S. and Wu, Y. N. (1999). [Parameter Expansion for Data Augmentation](https://doi.org/10.1080/01621459.1999.10473879). *Journal of the American Statistical Association*, 94, 1264–1274. Joint transformations for posterior exploration.
- Yu, Y. and Meng, X.-L. (2011). [To Center or Not to Center: That Is Not the Question—An Ancillarity–Sufficiency Interweaving Strategy (ASIS) for Boosting MCMC Efficiency](https://doi.org/10.1080/10618600.2011.607019). *Journal of Computational and Graphical Statistics*, 20, 531–570. Combining complementary parameterizations within an MCMC sampler.
