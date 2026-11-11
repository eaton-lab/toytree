<div class="nb-md-page-hook" aria-hidden="true"></div>

# Continuous traits under supplied evolutionary regimes

Does a trait evolve faster in one environment than another? Do lineages in different environments tend toward different trait values? These are different biological questions. A **regime-specific Brownian motion (BM)** model addresses differences in the accumulation of variance. A **regime-specific Ornstein–Uhlenbeck (OU)** model addresses differences in expected trait trajectories toward optima.

This page uses `fit_continuous_regime_ml` to fit both kinds of model with a brief handoff to ancestral reconstruction. We begin with a BM example that compares one diffusion rate with two supplied rates, then examine OU optima and known measurement error. Reconstruction conditions on the supplied regimes and fitted parameters. The method estimates neither regime assignments nor their uncertainty.

If all branches share one process, start with [continuous ML fitting](pcm-fit-continuous.md). If your question concerns a categorical response and *unobserved* rate regimes, see [hidden-rate CTMCs](pcm-fit-discrete-hidden.md). The [continuous simulation page](pcm-simulate-continuous.md) introduces the generator used here. Regime-specific OU models follow the comparative framework discussed by [Beaulieu et al. (2012)](#references).

Related tutorials: [investigate ancestral states](pcm-asr-continuous-regime.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## What a regime means

A regime is a label you supply for an evolutionary process on a branch: for example, an independently established habitat history. **The label on a nonroot node applies to its entire incoming branch.** Assigning a new regime to a clade therefore includes the branch leading into that clade. This convention matches `simulate_continuous_trait`.

Use a node-indexed Series or a tree feature. Every nonroot node needs a label, including internal nodes. A table of present-day habitats alone does not specify the historical regime map. This first implementation does not place changes partway along a branch. It accepts string or integer regime labels; keep their type consistent.

| Process and sharing | What varies by regime? | What is shared? |
| --- | --- | --- |
| `model="BM", shared=None` | Diffusion variance rate, `sigma2` | Root mean |
| `model="BM", shared=("sigma2",)` | Nothing in the process | Diffusion variance rate and root mean |
| `model="OU", shared=None` | Optimum | Diffusion variance rate and attraction, `alpha` |
| `model="OU", shared=("sigma2", "alpha", "optimum")` | Nothing in the process | Diffusion, attraction, and optimum |

These are the supported sharing structures. A regime-specific OU diffusion or attraction model requires a further extension. More parameters are not automatically more informative: a regime that appears on only a short terminal edge may have very little independent evidence.

## Main example: faster BM evolution in a clade

Under BM, a branch of duration $t$ adds variance $\sigma^2 t$ and has no directional tendency to change the mean. A larger diffusion rate therefore predicts more variability, rather than a systematically larger trait value. This distinction is central to interpreting the fitted table. BM also supplies the covariance underlying the comparative framework of [Felsenstein (1985)](#references).

We generate a tree of 40 tips with a crown age of 3 time units. As in the [simulation examples](pcm-simulate-continuous.md), a fast clade is shown in salmon and slower edges in dark cyan. The root starts at 5 trait units, and the generating diffusion rates are 0.2 and 1.6 trait units squared per time unit. Retaining all simulated node values lets us check reconstruction later; fitting receives only the tips.


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=40, crown_age=3.0, seed=601,
)
regime = pd.Series("slow", index=range(tree.nnodes), name="regime")
fast_nodes = [node.idx for node in tree.treenode.children[0].traverse()]
regime.loc[fast_nodes] = "fast"
tree.set_node_data("regime", regime, inplace=True)

truth = tree.pcm.simulate_continuous_trait(
    model="BM", params={"slow": 0.2, "fast": 1.6}, regime="regime",
    root_state=5.0, name="size", seed=602,
)
observed = truth.iloc[:tree.ntips].copy()
tree.set_node_data("size", observed, inplace=True)

trait_map = toyplot.color.brewer.map(
    "BlueRed", domain_min=observed.min(), domain_max=observed.max(),
)
edge_colors = ["salmon" if value == "fast" else "darkcyan" for value in regime]
canvas, axes, mark = tree.draw(
    width=820, height=540, edge_colors=edge_colors, node_colors=("size", trait_map),
    node_sizes=7, node_mask=(True, False, False), scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Observed sizes; fast clade in salmon, slow edges in dark cyan",
)
trait_tiles = tree.annotate.add_tip_tiles(axes, offset=38, depth=20, color=("size", trait_map))
tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_tiles, side="height+", length=240, label="Size",
);
```


<div class="toyplot" id="t597102708e854c63b4e21d8a5832eb8b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="540.0px" viewBox="0 0 820.0 540.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t930f1c3675ac47bc9c7b28c576139098"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="tf81587844380496694a7cd65886b89b3-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="td238f688594e40cdbb0590842ff181f8"><clipPath id="t9c7724650c9e4f39904d36187a559926"><rect x="50.0" y="65.01894033754377" width="720.0" height="440.0"></rect></clipPath><g clip-path="url(#t9c7724650c9e4f39904d36187a559926)"></g><g class="toyplot-coordinates-Axis" id="tb0597be11cfc4561a511379ecfa8d088" transform="translate(50.0,505.01894033754377)"><line x1="4.996943302267281" y1="0" x2="662.0354576936993" y2="0" style=""></line><g><line x1="4.996943302267378" y1="0" x2="4.996943302267378" y2="-5.0" style=""></line><line x1="114.50336236750603" y1="0" x2="114.50336236750603" y2="-5.0" style=""></line><line x1="224.0097814327447" y1="0" x2="224.0097814327447" y2="-5.0" style=""></line><line x1="333.51620049798333" y1="0" x2="333.51620049798333" y2="-5.0" style=""></line><line x1="443.022619563222" y1="0" x2="443.022619563222" y2="-5.0" style=""></line><line x1="552.5290386284606" y1="0" x2="552.5290386284606" y2="-5.0" style=""></line><line x1="662.0354576936993" y1="0" x2="662.0354576936993" y2="-5.0" style=""></line></g><g><g transform="translate(4.996943302267378,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(114.50336236750603,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(224.0097814327447,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(333.51620049798333,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(443.022619563222,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(552.5290386284606,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(662.0354576936993,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfa4cf1556dd44bcaa1300d6ca81fe9a9"><clipPath id="t1f41621966c541aa9e8304827baa44f6"><rect x="35.0" y="35.0" width="750.0" height="470.0"></rect></clipPath><g clip-path="url(#t1f41621966c541aa9e8304827baa44f6)"><g class="toytree-Annotation-TipTiles" id="t620193e86a1b460d895869f39e69c7ef" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 750.03546 479.2952 L 770.03546 479.2952 L 770.03546 488.74268 L 750.03546 488.74268 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 750.03546 469.84773 L 770.03546 469.84773 L 770.03546 479.2952 L 750.03546 479.2952 Z" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 750.03546 460.40025 L 770.03546 460.40025 L 770.03546 469.84773 L 750.03546 469.84773 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 750.03546 450.95277 L 770.03546 450.95277 L 770.03546 460.40025 L 750.03546 460.40025 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 750.03546 441.5053 L 770.03546 441.5053 L 770.03546 450.95277 L 750.03546 450.95277 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 750.03546 432.05782 L 770.03546 432.05782 L 770.03546 441.5053 L 750.03546 441.5053 Z" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 750.03546 422.61034 L 770.03546 422.61034 L 770.03546 432.05782 L 750.03546 432.05782 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 750.03546 413.16287 L 770.03546 413.16287 L 770.03546 422.61034 L 750.03546 422.61034 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 750.03546 403.71539 L 770.03546 403.71539 L 770.03546 413.16287 L 750.03546 413.16287 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 750.03546 394.26792 L 770.03546 394.26792 L 770.03546 403.71539 L 750.03546 403.71539 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 750.03546 384.82044 L 770.03546 384.82044 L 770.03546 394.26792 L 750.03546 394.26792 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 750.03546 375.37296 L 770.03546 375.37296 L 770.03546 384.82044 L 750.03546 384.82044 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 750.03546 365.92549 L 770.03546 365.92549 L 770.03546 375.37296 L 750.03546 375.37296 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 750.03546 356.47801 L 770.03546 356.47801 L 770.03546 365.92549 L 750.03546 365.92549 Z" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 750.03546 347.03053 L 770.03546 347.03053 L 770.03546 356.47801 L 750.03546 356.47801 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 750.03546 337.58306 L 770.03546 337.58306 L 770.03546 347.03053 L 750.03546 347.03053 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 750.03546 328.13558 L 770.03546 328.13558 L 770.03546 337.58306 L 750.03546 337.58306 Z" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 750.03546 318.68811 L 770.03546 318.68811 L 770.03546 328.13558 L 750.03546 328.13558 Z" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 750.03546 309.24063 L 770.03546 309.24063 L 770.03546 318.68811 L 750.03546 318.68811 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 750.03546 299.79315 L 770.03546 299.79315 L 770.03546 309.24063 L 750.03546 309.24063 Z" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 750.03546 290.34568 L 770.03546 290.34568 L 770.03546 299.79315 L 750.03546 299.79315 Z" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 750.03546 280.8982 L 770.03546 280.8982 L 770.03546 290.34568 L 750.03546 290.34568 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 750.03546 271.45072 L 770.03546 271.45072 L 770.03546 280.8982 L 750.03546 280.8982 Z" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 750.03546 262.00325 L 770.03546 262.00325 L 770.03546 271.45072 L 750.03546 271.45072 Z" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 750.03546 252.55577 L 770.03546 252.55577 L 770.03546 262.00325 L 750.03546 262.00325 Z" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 750.03546 243.1083 L 770.03546 243.1083 L 770.03546 252.55577 L 750.03546 252.55577 Z" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 750.03546 233.66082 L 770.03546 233.66082 L 770.03546 243.1083 L 750.03546 243.1083 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 750.03546 224.21334 L 770.03546 224.21334 L 770.03546 233.66082 L 750.03546 233.66082 Z" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 750.03546 214.76587 L 770.03546 214.76587 L 770.03546 224.21334 L 750.03546 224.21334 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 750.03546 205.31839 L 770.03546 205.31839 L 770.03546 214.76587 L 750.03546 214.76587 Z" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 750.03546 195.87091 L 770.03546 195.87091 L 770.03546 205.31839 L 750.03546 205.31839 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 750.03546 186.42344 L 770.03546 186.42344 L 770.03546 195.87091 L 750.03546 195.87091 Z" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 750.03546 176.97596 L 770.03546 176.97596 L 770.03546 186.42344 L 750.03546 186.42344 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 750.03546 167.52849 L 770.03546 167.52849 L 770.03546 176.97596 L 750.03546 176.97596 Z" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 750.03546 158.08101 L 770.03546 158.08101 L 770.03546 167.52849 L 750.03546 167.52849 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 750.03546 148.63353 L 770.03546 148.63353 L 770.03546 158.08101 L 750.03546 158.08101 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 750.03546 139.18606 L 770.03546 139.18606 L 770.03546 148.63353 L 750.03546 148.63353 Z" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 750.03546 129.73858 L 770.03546 129.73858 L 770.03546 139.18606 L 750.03546 139.18606 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 750.03546 120.2911 L 770.03546 120.2911 L 770.03546 129.73858 L 750.03546 129.73858 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 750.03546 110.84363 L 770.03546 110.84363 L 770.03546 120.2911 L 750.03546 120.2911 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t180c24e6bc00452ca17901c8898dd65c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 689.6 479.3 L 689.6 484.0 L 712.0 484.0" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 689.6 479.3 L 689.6 474.6 L 712.0 474.6" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 586.7 472.2 L 586.7 465.1 L 712.0 465.1" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 286.0 407.6 L 286.0 455.7 L 712.0 455.7" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 589.6 441.5 L 589.6 446.2 L 712.0 446.2" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 589.6 441.5 L 589.6 436.8 L 712.0 436.8" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 708.1 422.6 L 708.1 427.3 L 712.0 427.3" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 708.1 422.6 L 708.1 417.9 L 712.0 417.9" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 711.5 403.7 L 711.5 408.4 L 712.0 408.4" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 711.5 403.7 L 711.5 399.0 L 712.0 399.0" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 678.3 396.6 L 678.3 389.5 L 712.0 389.5" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 647.6 375.4 L 647.6 380.1 L 712.0 380.1" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 647.6 375.4 L 647.6 370.6 L 712.0 370.6" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 490.7 368.3 L 490.7 361.2 L 712.0 361.2" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 441.6 343.5 L 441.6 351.8 L 712.0 351.8" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 703.5 335.2 L 703.5 342.3 L 712.0 342.3" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 709.6 328.1 L 709.6 332.9 L 712.0 332.9" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 709.6 328.1 L 709.6 323.4 L 712.0 323.4" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 317.8 300.4 L 317.8 314.0 L 712.0 314.0" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 611.2 297.4 L 611.2 304.5 L 712.0 304.5" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 686.9 290.3 L 686.9 295.1 L 712.0 295.1" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 686.9 290.3 L 686.9 285.6 L 712.0 285.6" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 526.6 286.8 L 526.6 276.2 L 712.0 276.2" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 406.5 252.0 L 406.5 266.7 L 712.0 266.7" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 673.3 252.6 L 673.3 257.3 L 712.0 257.3" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 673.3 252.6 L 673.3 247.8 L 712.0 247.8" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 577.0 245.5 L 577.0 238.4 L 712.0 238.4" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 532.0 237.2 L 532.0 228.9 L 712.0 228.9" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 495.5 214.8 L 495.5 219.5 L 712.0 219.5" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 495.5 214.8 L 495.5 210.0 L 712.0 210.0" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.3 207.7 L 484.3 200.6 L 712.0 200.6" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 494.2 186.4 L 494.2 191.1 L 712.0 191.1" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 494.2 186.4 L 494.2 181.7 L 712.0 181.7" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 415.7 179.3 L 415.7 172.3 L 712.0 172.3" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 635.2 158.1 L 635.2 162.8 L 712.0 162.8" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 635.2 158.1 L 635.2 153.4 L 712.0 153.4" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 696.8 139.2 L 696.8 143.9 L 712.0 143.9" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 696.8 139.2 L 696.8 134.5 L 712.0 134.5" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 671.8 120.3 L 671.8 125.0 L 712.0 125.0" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 671.8 120.3 L 671.8 115.6 L 712.0 115.6" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 586.7 472.2 L 586.7 479.3 L 689.6 479.3" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 252.4 439.9 L 252.4 472.2 L 586.7 472.2" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 533.3 425.6 L 533.3 441.5 L 589.6 441.5" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 645.8 409.6 L 645.8 422.6 L 708.1 422.6" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 678.3 396.6 L 678.3 403.7 L 711.5 403.7" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 645.8 409.6 L 645.8 396.6 L 678.3 396.6" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 533.3 425.6 L 533.3 409.6 L 645.8 409.6" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 376.0 396.9 L 376.0 425.6 L 533.3 425.6" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 490.7 368.3 L 490.7 375.4 L 647.6 375.4" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 376.0 396.9 L 376.0 368.3 L 490.7 368.3" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 287.1 359.4 L 287.1 396.9 L 376.0 396.9" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 703.5 335.2 L 703.5 328.1 L 709.6 328.1" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 441.6 343.5 L 441.6 335.2 L 703.5 335.2" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 310.1 321.9 L 310.1 343.5 L 441.6 343.5" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 611.2 297.4 L 611.2 290.3 L 686.9 290.3" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 526.6 286.8 L 526.6 297.4 L 611.2 297.4" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 317.8 300.4 L 317.8 286.8 L 526.6 286.8" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 310.1 321.9 L 310.1 300.4 L 317.8 300.4" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 287.1 359.4 L 287.1 321.9 L 310.1 321.9" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 286.0 407.6 L 286.0 359.4 L 287.1 359.4" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 252.4 439.9 L 252.4 407.6 L 286.0 407.6" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 109.9 331.3 L 109.9 439.9 L 252.4 439.9" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 577.0 245.5 L 577.0 252.6 L 673.3 252.6" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 532.0 237.2 L 532.0 245.5 L 577.0 245.5" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 406.5 252.0 L 406.5 237.2 L 532.0 237.2" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 324.8 222.7 L 324.8 252.0 L 406.5 252.0" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.3 207.7 L 484.3 214.8 L 495.5 214.8" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 409.6 193.5 L 409.6 207.7 L 484.3 207.7" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 415.7 179.3 L 415.7 186.4 L 494.2 186.4" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 409.6 193.5 L 409.6 179.3 L 415.7 179.3" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 324.8 222.7 L 324.8 193.5 L 409.6 193.5" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 109.9 331.3 L 109.9 222.7 L 324.8 222.7" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 55.0 232.9 L 55.0 331.3 L 109.9 331.3" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 578.2 148.6 L 578.2 158.1 L 635.2 158.1" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 578.2 148.6 L 578.2 139.2 L 696.8 139.2" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 533.0 134.5 L 533.0 148.6 L 578.2 148.6" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 533.0 134.5 L 533.0 120.3 L 671.8 120.3" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 55.0 232.9 L 55.0 134.5 L 533.0 134.5" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(78.7%,88.2%,93.2%)" transform="translate(712.035,484.019)"><circle r="3.5"></circle></g><g id="Node-1" style="fill:rgb(57.7%,77.5%,87.2%)" transform="translate(712.035,474.571)"><circle r="3.5"></circle></g><g id="Node-2" style="fill:rgb(59.9%,78.6%,87.8%)" transform="translate(712.035,465.124)"><circle r="3.5"></circle></g><g id="Node-3" style="fill:rgb(98.0%,91.5%,87.7%)" transform="translate(712.035,455.677)"><circle r="3.5"></circle></g><g id="Node-4" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(712.035,446.229)"><circle r="3.5"></circle></g><g id="Node-5" style="fill:rgb(93.6%,60.0%,47.4%)" transform="translate(712.035,436.782)"><circle r="3.5"></circle></g><g id="Node-6" style="fill:rgb(90.4%,93.8%,95.7%)" transform="translate(712.035,427.334)"><circle r="3.5"></circle></g><g id="Node-7" style="fill:rgb(90.5%,93.9%,95.7%)" transform="translate(712.035,417.887)"><circle r="3.5"></circle></g><g id="Node-8" style="fill:rgb(97.1%,95.8%,95.0%)" transform="translate(712.035,408.439)"><circle r="3.5"></circle></g><g id="Node-9" style="fill:rgb(97.2%,95.4%,94.4%)" transform="translate(712.035,398.992)"><circle r="3.5"></circle></g><g id="Node-10" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(712.035,389.544)"><circle r="3.5"></circle></g><g id="Node-11" style="fill:rgb(56.8%,77.0%,86.9%)" transform="translate(712.035,380.097)"><circle r="3.5"></circle></g><g id="Node-12" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(712.035,370.649)"><circle r="3.5"></circle></g><g id="Node-13" style="fill:rgb(11.1%,36.5%,62.6%)" transform="translate(712.035,361.202)"><circle r="3.5"></circle></g><g id="Node-14" style="fill:rgb(41.5%,67.3%,81.7%)" transform="translate(712.035,351.754)"><circle r="3.5"></circle></g><g id="Node-15" style="fill:rgb(60.4%,78.9%,88.0%)" transform="translate(712.035,342.307)"><circle r="3.5"></circle></g><g id="Node-16" style="fill:rgb(27.4%,58.4%,76.9%)" transform="translate(712.035,332.859)"><circle r="3.5"></circle></g><g id="Node-17" style="fill:rgb(23.7%,54.2%,74.7%)" transform="translate(712.035,323.412)"><circle r="3.5"></circle></g><g id="Node-18" style="fill:rgb(34.1%,62.6%,79.2%)" transform="translate(712.035,313.964)"><circle r="3.5"></circle></g><g id="Node-19" style="fill:rgb(97.3%,74.4%,63.4%)" transform="translate(712.035,304.517)"><circle r="3.5"></circle></g><g id="Node-20" style="fill:rgb(97.0%,72.7%,61.2%)" transform="translate(712.035,295.069)"><circle r="3.5"></circle></g><g id="Node-21" style="fill:rgb(99.2%,86.1%,78.4%)" transform="translate(712.035,285.622)"><circle r="3.5"></circle></g><g id="Node-22" style="fill:rgb(81.3%,89.5%,93.9%)" transform="translate(712.035,276.174)"><circle r="3.5"></circle></g><g id="Node-23" style="fill:rgb(74.4%,18.5%,21.2%)" transform="translate(712.035,266.727)"><circle r="3.5"></circle></g><g id="Node-24" style="fill:rgb(83.4%,36.6%,29.7%)" transform="translate(712.035,257.28)"><circle r="3.5"></circle></g><g id="Node-25" style="fill:rgb(92.3%,56.9%,45.0%)" transform="translate(712.035,247.832)"><circle r="3.5"></circle></g><g id="Node-26" style="fill:rgb(80.4%,30.6%,26.9%)" transform="translate(712.035,238.385)"><circle r="3.5"></circle></g><g id="Node-27" style="fill:rgb(74.5%,18.8%,21.3%)" transform="translate(712.035,228.937)"><circle r="3.5"></circle></g><g id="Node-28" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(712.035,219.49)"><circle r="3.5"></circle></g><g id="Node-29" style="fill:rgb(85.5%,41.2%,32.9%)" transform="translate(712.035,210.042)"><circle r="3.5"></circle></g><g id="Node-30" style="fill:rgb(96.7%,70.5%,58.4%)" transform="translate(712.035,200.595)"><circle r="3.5"></circle></g><g id="Node-31" style="fill:rgb(96.3%,96.6%,96.7%)" transform="translate(712.035,191.147)"><circle r="3.5"></circle></g><g id="Node-32" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(712.035,181.7)"><circle r="3.5"></circle></g><g id="Node-33" style="fill:rgb(86.4%,43.3%,34.5%)" transform="translate(712.035,172.252)"><circle r="3.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,87.7%,81.2%)" transform="translate(712.035,162.805)"><circle r="3.5"></circle></g><g id="Node-35" style="fill:rgb(98.4%,89.9%,84.9%)" transform="translate(712.035,153.357)"><circle r="3.5"></circle></g><g id="Node-36" style="fill:rgb(98.3%,80.3%,71.0%)" transform="translate(712.035,143.91)"><circle r="3.5"></circle></g><g id="Node-37" style="fill:rgb(98.8%,83.3%,74.7%)" transform="translate(712.035,134.462)"><circle r="3.5"></circle></g><g id="Node-38" style="fill:rgb(98.5%,89.1%,83.6%)" transform="translate(712.035,125.015)"><circle r="3.5"></circle></g><g id="Node-39" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(712.035,115.567)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(712.035,484.019)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(712.035,474.571)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(712.035,465.124)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(712.035,455.677)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(712.035,446.229)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(712.035,436.782)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(712.035,427.334)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(712.035,417.887)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(712.035,408.439)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(712.035,398.992)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(712.035,389.544)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(712.035,380.097)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(712.035,370.649)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(712.035,361.202)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(712.035,351.754)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(712.035,342.307)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(712.035,332.859)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(712.035,323.412)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(712.035,313.964)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(712.035,304.517)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(712.035,295.069)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(712.035,285.622)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(712.035,276.174)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(712.035,266.727)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(712.035,257.28)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(712.035,247.832)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(712.035,238.385)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(712.035,228.937)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(712.035,219.49)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(712.035,210.042)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(712.035,200.595)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(712.035,191.147)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(712.035,181.7)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(712.035,172.252)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(712.035,162.805)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(712.035,153.357)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(712.035,143.91)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(712.035,134.462)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(712.035,125.015)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(712.035,115.567)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g id="tf81587844380496694a7cd65886b89b3" class="toytree-Annotation-ColorScale" transform="translate(263.5162004979833,72.56736654967642)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tf81587844380496694a7cd65886b89b3-gradient-0)" x="0" y="0" width="240.0" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-18.348000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.7663</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="60.0" y1="12.0" x2="60.0" y2="17.0"></line><g transform="translate(60.0,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.603</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="119.99999999999999" y1="12.0" x2="119.99999999999999" y2="17.0"></line><g transform="translate(119.99999999999999,17.0)"><text x="-11.676" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.44</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="180.0" y1="12.0" x2="180.0" y2="17.0"></line><g transform="translate(180.0,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.277</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="240.0" y1="12.0" x2="240.0" y2="17.0"></line><g transform="translate(240.0,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8.114</text></g><g transform="translate(120.0,-15.575)"><text x="-12.006" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g></g></g><g transform="translate(410.0,42.0)"><text x="-206.976" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed sizes; fast clade in salmon, slow edges in dark cyan</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t930f1c3675ac47bc9c7b28c576139098";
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
        })(modules["toyplot.coordinates.Axis"],"tb0597be11cfc4561a511379ecfa8d088",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.26466276041666653, "min": -3.0228157552083337}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 720.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Fit and compare the rate structures

The first fit estimates a separate diffusion rate for each supplied regime. The second imposes one common rate. Both estimate the same kind of root mean and use the same observations, branch lengths, and regime map. This makes their likelihoods suitable for comparison with [AIC](pcm-fit-continuous.md).

AIC balances fit against parameter count. The smallest AIC identifies the best-supported candidate in this comparison; an AIC weight is conditional support among these candidates, not the probability that the historical regime map is correct. With small samples, inspect AICc and its `AICc_defined` flag too. Failed fits remain inspectable and are excluded from normalized weights.

The optimizer uses several starts for covariance parameters and profiles linear means by generalized least squares. `seed` controls those restarts. A converged result means the numerical optimizer stopped successfully; it does not establish biological identifiability.


```python
separate = tree.pcm.fit_continuous_regime_ml(
    observed, regime="regime", model="BM", nstarts=10, seed=603,
)
shared = tree.pcm.fit_continuous_regime_ml(
    observed, regime="regime", model="BM", shared=("sigma2",), seed=603,
)
comparison = toytree.pcm.aic_table([separate, shared], nobs=tree.ntips, rank_by="AIC")
comparison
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
      <td>BMS</td>
      <td>-47.886757</td>
      <td>3</td>
      <td>101.773515</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>102.440181</td>
      <td>0.000000</td>
      <td>0.998665</td>
      <td>1.00000</td>
      <td>0.000000</td>
      <td>0.998416</td>
      <td>1.000000</td>
      <td>0.998665</td>
      <td>1.00000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>BM1</td>
      <td>-55.504414</td>
      <td>2</td>
      <td>115.008829</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>115.333153</td>
      <td>13.235314</td>
      <td>0.001335</td>
      <td>748.19014</td>
      <td>12.892972</td>
      <td>0.001584</td>
      <td>630.482861</td>
      <td>0.001335</td>
      <td>748.19014</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>




```python
rate_table = separate.parameter_table[["sigma2"]].rename(columns={"sigma2": "fitted_sigma2"})
rate_table["generating_sigma2"] = pd.Series({"slow": 0.2, "fast": 1.6})
rate_table["fitted_sd_after_one_time_unit"] = np.sqrt(rate_table.fitted_sigma2)
rate_table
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
      <th>fitted_sigma2</th>
      <th>generating_sigma2</th>
      <th>fitted_sd_after_one_time_unit</th>
    </tr>
    <tr>
      <th>regime</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fast</th>
      <td>1.480475</td>
      <td>1.6</td>
      <td>1.216748</td>
    </tr>
    <tr>
      <th>slow</th>
      <td>0.040275</td>
      <td>0.2</td>
      <td>0.200687</td>
    </tr>
  </tbody>
</table>
</div>



A diffusion rate is a **variance rate**, not the expected amount or direction of change. For example, a rate of 1.6 adds variance 1.6 over one time unit, corresponding to a branch increment standard deviation of $sqrt{1.6}$. Over four time units, the standard deviation doubles; it does not quadruple.

In this realization, BMS has about 13.2 lower AIC than the common-rate model. Its fast rate is about 1.48, close to the generating 1.6; the slow rate is about 0.04, below the generating 0.2. The slow regime occupies relatively few tips in this particular tree. These differences illustrate why strong support for a rate contrast does not imply precise recovery of each rate.

The generating values provide context for this one realization. An estimate need not equal its generating value, and a fast clade provides fewer independent evolutionary replicates than a tip count alone might suggest. Before interpreting a large ratio of fitted rates, inspect the number and duration of edges in each regime, optimizer agreement, and whether a rate is on the zero boundary.


```python
pd.Series({
    "fitted_root": separate.root_state,
    "converged": separate.converged,
    "boundary": separate.boundary,
    "mean_design_rank": separate.mean_design_rank,
    "mean_design_condition": separate.mean_design_condition,
    "optimizer_evaluations": separate.optimizer_nfev,
})
```




    fitted_root              5.041579
    converged                    True
    boundary                    False
    mean_design_rank                1
    mean_design_condition         1.0
    optimizer_evaluations        2008
    dtype: object




```python
separate.optimizer_starts[["start", "log_likelihood", "converged", "optimizer_message"]]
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
      <th>start</th>
      <th>log_likelihood</th>
      <th>converged</th>
      <th>optimizer_message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>6</th>
      <td>6</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>7</th>
      <td>7</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>8</th>
      <td>8</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>9</th>
      <td>9</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>10</th>
      <td>sigma2[0]=0</td>
      <td>-inf</td>
      <td>False</td>
      <td>Singular or non-positive-definite covariance; ...</td>
    </tr>
    <tr>
      <th>11</th>
      <td>sigma2[1]=0</td>
      <td>-inf</td>
      <td>False</td>
      <td>Singular or non-positive-definite covariance; ...</td>
    </tr>
  </tbody>
</table>
</div>



### Reconstruct ancestors from a fitted process

Pass the fitted result to reuse its parameters. Reconstruction verifies the tree, observations, regimes, and any known errors. The [supplied-regime reconstruction tutorial](pcm-asr-continuous-regime.md) explains ancestral means, conditional intervals, OU optima, and latent tip states under measurement error.


```python
ancestral = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    observed, "regime", model_fit=separate,
)
ancestral["data"].tail()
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
      <th>size_anc</th>
      <th>size_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>74</th>
      <td>5.302025</td>
      <td>0.001341</td>
    </tr>
    <tr>
      <th>75</th>
      <td>5.092441</td>
      <td>0.007514</td>
    </tr>
    <tr>
      <th>76</th>
      <td>4.993729</td>
      <td>0.003392</td>
    </tr>
    <tr>
      <th>77</th>
      <td>5.066422</td>
      <td>0.009980</td>
    </tr>
    <tr>
      <th>78</th>
      <td>5.041579</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



## A different question: OU optima

OU adds attraction toward an optimum. On one branch in regime $r$, with parent value $x_0$,

$$E[X_t\mid x_0]=\theta_r+(x_0-\theta_r)e^{-\alpha t},\qquad
\operatorname{Var}(X_t\mid x_0)=\sigma^2\frac{1-e^{-2\alpha t}}{2\alpha}.$$

Here $\theta_r$ is an optimum in trait units and $\alpha$ is an attraction rate in inverse time units. The **phylogenetic half-life**, $\log(2)/\alpha$, is the time needed to halve a deviation from the optimum while the regime stays constant. An optimum is a long-term expectation under that regime, not necessarily the mean of its present-day tips: inherited values and time since the regime changed matter. OU comparative models were developed by [Hansen (1997)](#references); regime-specific extensions and their interpretation are discussed by [Beaulieu et al. (2012)](#references).

In this smaller example, several branches enter a second regime. Diffusion and attraction are common, while optima are 3 and 6. The root begins at the first regime's optimum. We again draw the observed data before fitting.


```python
ou_tree = toytree.rtree.unittree(24, treeheight=3.0, seed=611)
ou_regime = pd.Series(["high" if n.idx % 3 == 0 else "low" for n in ou_tree], name="habitat")
ou_regime.iloc[-1] = "low"
ou_tree.set_node_data("habitat", ou_regime, inplace=True)
ou_truth = ou_tree.pcm.simulate_continuous_trait(
    model="OU", params={"low": (0.6, 0.9), "high": (0.6, 0.9)},
    optimum={"low": 3.0, "high": 6.0}, regime="habitat", root_state=3.0,
    name="shape", seed=612,
)
ou_observed = ou_truth.iloc[:ou_tree.ntips]
ou_tree.set_node_data("shape", ou_observed, inplace=True)
ou_map = toyplot.color.brewer.map("BlueRed", domain_min=ou_observed.min(), domain_max=ou_observed.max())
canvas, axes, mark = ou_tree.draw(
    width=820, height=450, scale_bar=True, tip_labels_style={"font-size": 10},
    edge_colors=["salmon" if r == "high" else "darkcyan" for r in ou_regime],
    label="OU observations; high-optimum branches in salmon",
)
trait_tiles = ou_tree.annotate.add_tip_tiles(axes, offset=38, depth=22, color=("shape", ou_map))
ou_tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_tiles, side="height+", length=210, label="Shape",
);
```


<div class="toyplot" id="tc604817176f4460987399daf8677579e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="450.0px" viewBox="0 0 820.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t55bbf69ef88a4b5c95381a707c848dbc"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t3b02f0b81627455bbff7c5c42044a956-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t8ecd3bd227d443c5960dc246c4f6fa82"><clipPath id="t9dc108767674418fbdd4e87cb9aa9b2d"><rect x="50.0" y="64.94580244295895" width="720.0" height="350.0"></rect></clipPath><g clip-path="url(#t9dc108767674418fbdd4e87cb9aa9b2d)"></g><g class="toyplot-coordinates-Axis" id="t284fd10d855c4a9bb24d749f282d2a46" transform="translate(50.0,414.94580244295895)"><line x1="0.999443369101764" y1="0" x2="660.0333978538896" y2="0" style=""></line><g><line x1="0.999443369101764" y1="0" x2="0.999443369101764" y2="-5.0" style=""></line><line x1="110.83843578323307" y1="0" x2="110.83843578323307" y2="-5.0" style=""></line><line x1="220.67742819736438" y1="0" x2="220.67742819736438" y2="-5.0" style=""></line><line x1="330.5164206114957" y1="0" x2="330.5164206114957" y2="-5.0" style=""></line><line x1="440.35541302562694" y1="0" x2="440.35541302562694" y2="-5.0" style=""></line><line x1="550.1944054397583" y1="0" x2="550.1944054397583" y2="-5.0" style=""></line><line x1="660.0333978538896" y1="0" x2="660.0333978538896" y2="-5.0" style=""></line></g><g><g transform="translate(0.999443369101764,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(110.83843578323307,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(220.67742819736438,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(330.5164206114957,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(440.35541302562694,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(550.1944054397583,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(660.0333978538896,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2059c42eb15f4c088f60d4c461ae2282"><clipPath id="te54f8f001ac64005aee0eda6df194ce5"><rect x="35.0" y="35.0" width="750.0" height="380.0"></rect></clipPath><g clip-path="url(#te54f8f001ac64005aee0eda6df194ce5)"><g class="toytree-Annotation-TipTiles" id="tc41bf6dc1f6d47eaa7d4d41359ebf1f3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 748.0334 387.8916 L 770.0334 387.8916 L 770.0334 400 L 748.0334 400 Z" style="fill:rgb(96.4%,68.8%,56.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 748.0334 375.78321 L 770.0334 375.78321 L 770.0334 387.8916 L 748.0334 387.8916 Z" style="fill:rgb(64.4%,80.9%,89.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 748.0334 363.67481 L 770.0334 363.67481 L 770.0334 375.78321 L 748.0334 375.78321 Z" style="fill:rgb(38.0%,65.1%,80.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 748.0334 351.56642 L 770.0334 351.56642 L 770.0334 363.67481 L 748.0334 363.67481 Z" style="fill:rgb(79.6%,29.0%,26.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 748.0334 339.45802 L 770.0334 339.45802 L 770.0334 351.56642 L 748.0334 351.56642 Z" style="fill:rgb(20.0%,49.4%,72.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 748.0334 327.34963 L 770.0334 327.34963 L 770.0334 339.45802 L 748.0334 339.45802 Z" style="fill:rgb(2.7%,20.3%,40.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 748.0334 315.24123 L 770.0334 315.24123 L 770.0334 327.34963 L 748.0334 327.34963 Z" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 748.0334 303.13284 L 770.0334 303.13284 L 770.0334 315.24123 L 748.0334 315.24123 Z" style="fill:rgb(42.2%,67.7%,81.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 748.0334 291.02444 L 770.0334 291.02444 L 770.0334 303.13284 L 748.0334 303.13284 Z" style="fill:rgb(28.4%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 748.0334 278.91605 L 770.0334 278.91605 L 770.0334 291.02444 L 748.0334 291.02444 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 748.0334 266.80765 L 770.0334 266.80765 L 770.0334 278.91605 L 748.0334 278.91605 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 748.0334 254.69926 L 770.0334 254.69926 L 770.0334 266.80765 L 748.0334 266.80765 Z" style="fill:rgb(45.7%,69.9%,83.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 748.0334 242.59086 L 770.0334 242.59086 L 770.0334 254.69926 L 748.0334 254.69926 Z" style="fill:rgb(61.1%,6.6%,15.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 748.0334 230.48247 L 770.0334 230.48247 L 770.0334 242.59086 L 748.0334 242.59086 Z" style="fill:rgb(97.7%,76.6%,66.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 748.0334 218.37407 L 770.0334 218.37407 L 770.0334 230.48247 L 748.0334 230.48247 Z" style="fill:rgb(24.3%,55.0%,75.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 748.0334 206.26568 L 770.0334 206.26568 L 770.0334 218.37407 L 748.0334 218.37407 Z" style="fill:rgb(81.0%,89.3%,93.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 748.0334 194.15728 L 770.0334 194.15728 L 770.0334 206.26568 L 748.0334 206.26568 Z" style="fill:rgb(66.7%,82.0%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 748.0334 182.04889 L 770.0334 182.04889 L 770.0334 194.15728 L 748.0334 194.15728 Z" style="fill:rgb(57.0%,77.1%,87.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 748.0334 169.94049 L 770.0334 169.94049 L 770.0334 182.04889 L 748.0334 182.04889 Z" style="fill:rgb(99.1%,85.1%,77.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 748.0334 157.8321 L 770.0334 157.8321 L 770.0334 169.94049 L 748.0334 169.94049 Z" style="fill:rgb(10.5%,35.3%,60.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 748.0334 145.7237 L 770.0334 145.7237 L 770.0334 157.8321 L 748.0334 157.8321 Z" style="fill:rgb(15.7%,43.6%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 748.0334 133.61531 L 770.0334 133.61531 L 770.0334 145.7237 L 748.0334 145.7237 Z" style="fill:rgb(96.7%,70.6%,58.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 748.0334 121.50691 L 770.0334 121.50691 L 770.0334 133.61531 L 748.0334 133.61531 Z" style="fill:rgb(18.1%,46.9%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 748.0334 109.39852 L 770.0334 109.39852 L 770.0334 121.50691 L 748.0334 121.50691 Z" style="fill:rgb(19.3%,48.4%,71.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="td32d608b302e4afba79c159973d09dc5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 239.3 383.4 L 239.3 393.9 L 710.0 393.9" id="26,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 333.4 372.8 L 333.4 381.8 L 710.0 381.8" id="25,1" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 363.7 L 427.6 369.7 L 710.0 369.7" id="24,2" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 363.7 L 427.6 357.6 L 710.0 357.6" id="24,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 145.1 364.4 L 145.1 345.5 L 710.0 345.5" id="27,4" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 316.0 L 333.4 333.4 L 710.0 333.4" id="31,5" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 521.7 312.2 L 521.7 321.3 L 710.0 321.3" id="29,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 615.9 303.1 L 615.9 309.2 L 710.0 309.2" id="28,7" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 615.9 303.1 L 615.9 297.1 L 710.0 297.1" id="28,8" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 298.6 L 427.6 285.0 L 710.0 285.0" id="30,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 427.6 266.8 L 427.6 272.9 L 710.0 272.9" id="32,10" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 266.8 L 427.6 260.8 L 710.0 260.8" id="32,11" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 615.9 242.6 L 615.9 248.6 L 710.0 248.6" id="33,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 615.9 242.6 L 615.9 236.5 L 710.0 236.5" id="33,13" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 615.9 218.4 L 615.9 224.4 L 710.0 224.4" id="34,14" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 615.9 218.4 L 615.9 212.3 L 710.0 212.3" id="34,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 615.9 194.2 L 615.9 200.2 L 710.0 200.2" id="36,16" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 615.9 194.2 L 615.9 188.1 L 710.0 188.1" id="36,17" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 521.7 185.1 L 521.7 176.0 L 710.0 176.0" id="37,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 427.6 157.8 L 427.6 163.9 L 710.0 163.9" id="41,19" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 157.8 L 427.6 151.8 L 710.0 151.8" id="41,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 148.8 L 333.4 139.7 L 710.0 139.7" id="42,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 333.4 121.5 L 333.4 127.6 L 710.0 127.6" id="43,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 121.5 L 333.4 115.5 L 710.0 115.5" id="43,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 372.8 L 333.4 363.7 L 427.6 363.7" id="25,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 239.3 383.4 L 239.3 372.8 L 333.4 372.8" id="26,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 145.1 364.4 L 145.1 383.4 L 239.3 383.4" id="27,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 51.0 285.2 L 51.0 364.4 L 145.1 364.4" id="46,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 521.7 312.2 L 521.7 303.1 L 615.9 303.1" id="29,28" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 298.6 L 427.6 312.2 L 521.7 312.2" id="30,29" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 316.0 L 333.4 298.6 L 427.6 298.6" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 239.3 276.6 L 239.3 316.0 L 333.4 316.0" id="40,31" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 237.3 L 333.4 266.8 L 427.6 266.8" id="39,32" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 521.7 230.5 L 521.7 242.6 L 615.9 242.6" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 521.7 230.5 L 521.7 218.4 L 615.9 218.4" id="35,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 427.6 207.8 L 427.6 230.5 L 521.7 230.5" id="38,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 521.7 185.1 L 521.7 194.2 L 615.9 194.2" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 427.6 207.8 L 427.6 185.1 L 521.7 185.1" id="38,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 237.3 L 333.4 207.8 L 427.6 207.8" id="39,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 239.3 276.6 L 239.3 237.3 L 333.4 237.3" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 145.1 205.9 L 145.1 276.6 L 239.3 276.6" id="45,40" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 333.4 148.8 L 333.4 157.8 L 427.6 157.8" id="42,41" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 239.3 135.1 L 239.3 148.8 L 333.4 148.8" id="44,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 239.3 135.1 L 239.3 121.5 L 333.4 121.5" id="44,43" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 145.1 205.9 L 145.1 135.1 L 239.3 135.1" id="45,44" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 51.0 285.2 L 51.0 205.9 L 145.1 205.9" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(710.033,393.946)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(710.033,381.837)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(710.033,369.729)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(710.033,357.621)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(710.033,345.512)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(710.033,333.404)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(710.033,321.295)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(710.033,309.187)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(710.033,297.079)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(710.033,284.97)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(710.033,272.862)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(710.033,260.753)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(710.033,248.645)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(710.033,236.537)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(710.033,224.428)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(710.033,212.32)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(710.033,200.211)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(710.033,188.103)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(710.033,175.995)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(710.033,163.886)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(710.033,151.778)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(710.033,139.67)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(710.033,127.561)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(710.033,115.453)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g id="t3b02f0b81627455bbff7c5c42044a956" class="toytree-Annotation-ColorScale" transform="translate(275.5164206114957,72.45271481907031)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t3b02f0b81627455bbff7c5c42044a956-gradient-0)" x="0" y="0" width="210.0" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.616</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="52.499999999999986" y1="12.0" x2="52.499999999999986" y2="17.0"></line><g transform="translate(52.499999999999986,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.522</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="105.00000000000003" y1="12.0" x2="105.00000000000003" y2="17.0"></line><g transform="translate(105.00000000000003,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.429</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="157.50000000000003" y1="12.0" x2="157.50000000000003" y2="17.0"></line><g transform="translate(157.50000000000003,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5.335</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="210.0" y1="12.0" x2="210.0" y2="17.0"></line><g transform="translate(210.0,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.242</text></g><g transform="translate(105.0,-15.575)"><text x="-18.006" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Shape</text></g></g></g><g transform="translate(410.0,42.0)"><text x="-174.64300000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU observations; high-optimum branches in salmon</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t55bbf69ef88a4b5c95381a707c848dbc";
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
        })(modules["toyplot.coordinates.Axis"],"t284fd10d855c4a9bb24d749f282d2a46",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.2729750192901235, "min": -3.004549583654835}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 720.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
ou_fit = ou_tree.pcm.fit_continuous_regime_ml(
    ou_observed, "habitat", model="OU", bounds_alpha=(0.0, 5.0),
    nstarts=10, seed=613,
)
ou_fit.parameter_table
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
      <th>sigma2</th>
      <th>alpha</th>
      <th>optimum</th>
    </tr>
    <tr>
      <th>regime</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>high</th>
      <td>0.489452</td>
      <td>1.251804</td>
      <td>5.708490</td>
    </tr>
    <tr>
      <th>low</th>
      <td>0.489452</td>
      <td>1.251804</td>
      <td>3.088279</td>
    </tr>
  </tbody>
</table>
</div>




```python
alpha = ou_fit.parameter_table.alpha.iloc[0]
pd.Series({
    "fitted_half_life": np.log(2) / alpha if alpha > 0 else np.inf,
    "tree_height": ou_tree.treenode.height,
    "conditioned_root": ou_fit.root_state,
    "root_regime": ou_fit.root_regime,
    "converged": ou_fit.converged,
    "boundary": ou_fit.boundary,
})
```




    fitted_half_life    0.553719
    tree_height              3.0
    conditioned_root    3.088279
    root_regime              low
    converged               True
    boundary               False
    dtype: object



The fitted optima in this realization are about 3.09 and 5.71, with alpha about 1.25 and a half-life about 0.55 time units. The generating optima were 3 and 6, and the generating alpha was 0.9. These are estimates from one simulated dataset, not guaranteed recovery targets.

Both rows share `sigma2` and `alpha` because that is the fitted model's constraint. Only the optima differ. A half-life much longer than the tree indicates little time for attraction to act; in that setting, optima can become very large and poorly determined. A very short half-life can instead erase information about deep ancestry. Numerical convergence alone resolves neither problem.

`bounds_alpha` uses the tree's original time units. If branch lengths are multiplied by 1,000, divide equivalent alpha bounds and diffusion rates by 1,000. The fitter explicitly evaluates both alpha endpoints, including zero when permitted. At zero, OU reduces to BM and some optima are inactive; the result reports these as `NaN`, rather than presenting arbitrary numbers as identified estimates.

To compare one optimum with multiple optima, change `shared` while keeping the same root convention and bounds:


```python
one_optimum = ou_tree.pcm.fit_continuous_regime_ml(
    ou_observed, "habitat", model="OU", shared=("sigma2", "alpha", "optimum"),
    bounds_alpha=(0.0, 5.0), nstarts=10, seed=613,
)
toytree.pcm.aic_table([ou_fit, one_optimum], nobs=ou_tree.ntips, rank_by="AIC")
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
      <td>OUM</td>
      <td>-14.167489</td>
      <td>4</td>
      <td>36.334979</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>38.440242</td>
      <td>0.000000</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>0.000000</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>OU1</td>
      <td>-34.527942</td>
      <td>3</td>
      <td>75.055884</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>76.255884</td>
      <td>38.720905</td>
      <td>3.907169e-09</td>
      <td>2.559398e+08</td>
      <td>37.815642</td>
      <td>6.143808e-09</td>
      <td>1.627655e+08</td>
      <td>3.907169e-09</td>
      <td>2.559398e+08</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>



### Reusing a fit for simulation

The result provides parameters in the existing simulator's format. For BM, `simulation_params` maps regimes to diffusion rates. For OU, it maps regimes to `(sigma2, alpha)` pairs; `simulation_optimum` provides the separate optimum mapping. Supply `root_state=fit.root_state` to reproduce the fitted root convention. A fresh simulation represents a new realization under those estimates, not a reconstruction of the observed history.

At an OU zero-attraction boundary, `simulation_optimum` raises if optima are unidentified. In that case, simulate the equivalent BM boundary or explicitly supply optima whose effect at zero attraction is absent.


```python
# Inspect the complete generative configuration without generating a new dataset.
{
    "model": ou_fit.process_model,
    "params": ou_fit.simulation_params,
    "optimum": ou_fit.simulation_optimum,
    "root_state": ou_fit.root_state,
}
```




    {'model': 'OU',
     'params': {'high': (0.4894516543221626, 1.2518038590143745),
      'low': (0.4894516543221626, 1.2518038590143745)},
     'optimum': {'high': 5.708490100813831, 'low': 3.0882794434518024},
     'root_state': 3.0882794434518024}



## Known measurement error and a known root

An observed species mean can be noisy even when the evolutionary model is appropriate. `y_stderr` accepts complete, identity-labeled **standard errors**, in trait units. Their squares are added to the tip covariance. A within-species standard deviation is not automatically the standard error of a species mean; use the quantity appropriate to how your observations were measured.

For a small illustration, add known measurement error to the BM tips. The adjacent tile columns show the original exact tips and noisy observations on the same color scale. We fix the root to its known generating value here to isolate the distinction between observed measurements and latent tip states. In an empirical analysis, fix a root only when that assumption is justified.


```python
error = pd.Series(0.35, index=observed.index, name="size_se")
noisy = (observed + np.random.default_rng(621).normal(0.0, error)).rename("noisy")
tree.set_node_data("noisy", noisy, inplace=True)
canvas, axes, mark = tree.draw(width=820, height=410, layout="d", tip_labels=False, scale_bar=True,
                         edge_colors=edge_colors, label="Exact tips (upper row) and noisy measurements (lower row)")
trait_tiles = tree.annotate.add_tip_tiles(axes, offset=15, depth=18, color=("size", trait_map))
tree.annotate.add_tip_tiles(axes, offset=40, depth=18, color=("noisy", trait_map))
tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_tiles, side="height+", length=200, label="Size",
);
```


<div class="toyplot" id="t521eecb651c1447b9b7fc4def0f12cd3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="410.0px" viewBox="0 0 820.0 410.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t930edfd0695f4620932ba0b8df5ad432"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="tdf90e3f3b27e47cc8840104c3a6426ce-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t4536cc7a318b4fa8965369da8bb26db8"><clipPath id="t697fcac7061047f48e1787fb0d6ee10b"><rect x="42.092381365097374" y="50.0" width="720.0" height="310.0"></rect></clipPath><g clip-path="url(#t697fcac7061047f48e1787fb0d6ee10b)"></g><g class="toyplot-coordinates-Axis" id="tfe55ed63ef66499bb9aad1b564da190a" transform="translate(42.092381365097374,360.0)rotate(-90.0)"><line x1="57.83983438012796" y1="0" x2="303.67594025212816" y2="0" style=""></line><g><line x1="57.83983438012796" y1="0" x2="57.83983438012796" y2="5.0" style=""></line><line x1="139.785203004128" y1="0" x2="139.785203004128" y2="5.0" style=""></line><line x1="221.73057162812802" y1="0" x2="221.73057162812802" y2="5.0" style=""></line><line x1="303.67594025212804" y1="0" x2="303.67594025212804" y2="5.0" style=""></line></g><g><g transform="translate(57.83983438012796,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(139.785203004128,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(221.73057162812802,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(303.67594025212804,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1e88d1515bd04da1afdf753d5e61f92f"><clipPath id="t170ae3ddfb3f4f299eeb07c82304280b"><rect x="35.0" y="35.0" width="750.0" height="340.0"></rect></clipPath><g clip-path="url(#t170ae3ddfb3f4f299eeb07c82304280b)"><g class="toytree-Annotation-TipTiles" id="ta1a680775e2a4020840c0d47dc4c98f3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 317.16017 L 66.184763 317.16017 L 66.184763 335.16017 L 50 335.16017 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 66.184763 317.16017 L 82.369525 317.16017 L 82.369525 335.16017 L 66.184763 335.16017 Z" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 82.369525 317.16017 L 98.554288 317.16017 L 98.554288 335.16017 L 82.369525 335.16017 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 98.554288 317.16017 L 114.73905 317.16017 L 114.73905 335.16017 L 98.554288 335.16017 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 114.73905 317.16017 L 130.92381 317.16017 L 130.92381 335.16017 L 114.73905 335.16017 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 130.92381 317.16017 L 147.10858 317.16017 L 147.10858 335.16017 L 130.92381 335.16017 Z" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 147.10858 317.16017 L 163.29334 317.16017 L 163.29334 335.16017 L 147.10858 335.16017 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 163.29334 317.16017 L 179.4781 317.16017 L 179.4781 335.16017 L 163.29334 335.16017 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 179.4781 317.16017 L 195.66286 317.16017 L 195.66286 335.16017 L 179.4781 335.16017 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 195.66286 317.16017 L 211.84763 317.16017 L 211.84763 335.16017 L 195.66286 335.16017 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 211.84763 317.16017 L 228.03239 317.16017 L 228.03239 335.16017 L 211.84763 335.16017 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 228.03239 317.16017 L 244.21715 317.16017 L 244.21715 335.16017 L 228.03239 335.16017 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 244.21715 317.16017 L 260.40192 317.16017 L 260.40192 335.16017 L 244.21715 335.16017 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 260.40192 317.16017 L 276.58668 317.16017 L 276.58668 335.16017 L 260.40192 335.16017 Z" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 276.58668 317.16017 L 292.77144 317.16017 L 292.77144 335.16017 L 276.58668 335.16017 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 292.77144 317.16017 L 308.9562 317.16017 L 308.9562 335.16017 L 292.77144 335.16017 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 308.9562 317.16017 L 325.14097 317.16017 L 325.14097 335.16017 L 308.9562 335.16017 Z" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 325.14097 317.16017 L 341.32573 317.16017 L 341.32573 335.16017 L 325.14097 335.16017 Z" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 341.32573 317.16017 L 357.51049 317.16017 L 357.51049 335.16017 L 341.32573 335.16017 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 357.51049 317.16017 L 373.69525 317.16017 L 373.69525 335.16017 L 357.51049 335.16017 Z" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 373.69525 317.16017 L 389.88002 317.16017 L 389.88002 335.16017 L 373.69525 335.16017 Z" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 389.88002 317.16017 L 406.06478 317.16017 L 406.06478 335.16017 L 389.88002 335.16017 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 406.06478 317.16017 L 422.24954 317.16017 L 422.24954 335.16017 L 406.06478 335.16017 Z" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 422.24954 317.16017 L 438.43431 317.16017 L 438.43431 335.16017 L 422.24954 335.16017 Z" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 438.43431 317.16017 L 454.61907 317.16017 L 454.61907 335.16017 L 438.43431 335.16017 Z" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 454.61907 317.16017 L 470.80383 317.16017 L 470.80383 335.16017 L 454.61907 335.16017 Z" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 470.80383 317.16017 L 486.98859 317.16017 L 486.98859 335.16017 L 470.80383 335.16017 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 486.98859 317.16017 L 503.17336 317.16017 L 503.17336 335.16017 L 486.98859 335.16017 Z" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 503.17336 317.16017 L 519.35812 317.16017 L 519.35812 335.16017 L 503.17336 335.16017 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 519.35812 317.16017 L 535.54288 317.16017 L 535.54288 335.16017 L 519.35812 335.16017 Z" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 535.54288 317.16017 L 551.72764 317.16017 L 551.72764 335.16017 L 535.54288 335.16017 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 551.72764 317.16017 L 567.91241 317.16017 L 567.91241 335.16017 L 551.72764 335.16017 Z" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 567.91241 317.16017 L 584.09717 317.16017 L 584.09717 335.16017 L 567.91241 335.16017 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 584.09717 317.16017 L 600.28193 317.16017 L 600.28193 335.16017 L 584.09717 335.16017 Z" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 600.28193 317.16017 L 616.4667 317.16017 L 616.4667 335.16017 L 600.28193 335.16017 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 616.4667 317.16017 L 632.65146 317.16017 L 632.65146 335.16017 L 616.4667 335.16017 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 632.65146 317.16017 L 648.83622 317.16017 L 648.83622 335.16017 L 632.65146 335.16017 Z" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 648.83622 317.16017 L 665.02098 317.16017 L 665.02098 335.16017 L 648.83622 335.16017 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 665.02098 317.16017 L 681.20575 317.16017 L 681.20575 335.16017 L 665.02098 335.16017 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 681.20575 317.16017 L 697.39051 317.16017 L 697.39051 335.16017 L 681.20575 335.16017 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t0f883f419885466bac0b7343cecb2093" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 342.16017 L 66.184763 342.16017 L 66.184763 360.16017 L 50 360.16017 Z" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 66.184763 342.16017 L 82.369525 342.16017 L 82.369525 360.16017 L 66.184763 360.16017 Z" style="fill:rgb(58.0%,77.6%,87.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 82.369525 342.16017 L 98.554288 342.16017 L 98.554288 360.16017 L 82.369525 360.16017 Z" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 98.554288 342.16017 L 114.73905 342.16017 L 114.73905 360.16017 L 98.554288 360.16017 Z" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 114.73905 342.16017 L 130.92381 342.16017 L 130.92381 360.16017 L 114.73905 360.16017 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 130.92381 342.16017 L 147.10858 342.16017 L 147.10858 360.16017 L 130.92381 360.16017 Z" style="fill:rgb(97.7%,76.7%,66.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 147.10858 342.16017 L 163.29334 342.16017 L 163.29334 360.16017 L 147.10858 360.16017 Z" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 163.29334 342.16017 L 179.4781 342.16017 L 179.4781 360.16017 L 163.29334 360.16017 Z" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 179.4781 342.16017 L 195.66286 342.16017 L 195.66286 360.16017 L 179.4781 360.16017 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 195.66286 342.16017 L 211.84763 342.16017 L 211.84763 360.16017 L 195.66286 360.16017 Z" style="fill:rgb(98.1%,91.2%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 211.84763 342.16017 L 228.03239 342.16017 L 228.03239 360.16017 L 211.84763 360.16017 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 228.03239 342.16017 L 244.21715 342.16017 L 244.21715 360.16017 L 228.03239 360.16017 Z" style="fill:rgb(70.5%,84.0%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 244.21715 342.16017 L 260.40192 342.16017 L 260.40192 360.16017 L 244.21715 360.16017 Z" style="fill:rgb(8.2%,31.0%,54.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 260.40192 342.16017 L 276.58668 342.16017 L 276.58668 360.16017 L 260.40192 360.16017 Z" style="fill:rgb(11.8%,37.7%,64.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 276.58668 342.16017 L 292.77144 342.16017 L 292.77144 360.16017 L 276.58668 360.16017 Z" style="fill:rgb(34.7%,63.0%,79.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 292.77144 342.16017 L 308.9562 342.16017 L 308.9562 360.16017 L 292.77144 360.16017 Z" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 308.9562 342.16017 L 325.14097 342.16017 L 325.14097 360.16017 L 308.9562 360.16017 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 325.14097 342.16017 L 341.32573 342.16017 L 341.32573 360.16017 L 325.14097 360.16017 Z" style="fill:rgb(29.6%,59.8%,77.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 341.32573 342.16017 L 357.51049 342.16017 L 357.51049 360.16017 L 341.32573 360.16017 Z" style="fill:rgb(34.0%,62.5%,79.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 357.51049 342.16017 L 373.69525 342.16017 L 373.69525 360.16017 L 357.51049 360.16017 Z" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 373.69525 342.16017 L 389.88002 342.16017 L 389.88002 360.16017 L 373.69525 360.16017 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 389.88002 342.16017 L 406.06478 342.16017 L 406.06478 360.16017 L 389.88002 360.16017 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 406.06478 342.16017 L 422.24954 342.16017 L 422.24954 360.16017 L 406.06478 360.16017 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 422.24954 342.16017 L 438.43431 342.16017 L 438.43431 360.16017 L 422.24954 360.16017 Z" style="fill:rgb(71.9%,13.6%,18.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 438.43431 342.16017 L 454.61907 342.16017 L 454.61907 360.16017 L 438.43431 360.16017 Z" style="fill:rgb(91.1%,54.2%,42.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 454.61907 342.16017 L 470.80383 342.16017 L 470.80383 360.16017 L 454.61907 360.16017 Z" style="fill:rgb(91.9%,56.0%,44.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 470.80383 342.16017 L 486.98859 342.16017 L 486.98859 360.16017 L 470.80383 360.16017 Z" style="fill:rgb(67.6%,8.7%,16.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 486.98859 342.16017 L 503.17336 342.16017 L 503.17336 360.16017 L 486.98859 360.16017 Z" style="fill:rgb(53.3%,4.1%,14.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 503.17336 342.16017 L 519.35812 342.16017 L 519.35812 360.16017 L 503.17336 360.16017 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 519.35812 342.16017 L 535.54288 342.16017 L 535.54288 360.16017 L 519.35812 360.16017 Z" style="fill:rgb(83.3%,36.4%,29.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 535.54288 342.16017 L 551.72764 342.16017 L 551.72764 360.16017 L 535.54288 360.16017 Z" style="fill:rgb(85.4%,41.1%,32.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 551.72764 342.16017 L 567.91241 342.16017 L 567.91241 360.16017 L 551.72764 360.16017 Z" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 567.91241 342.16017 L 584.09717 342.16017 L 584.09717 360.16017 L 567.91241 360.16017 Z" style="fill:rgb(97.6%,93.3%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 584.09717 342.16017 L 600.28193 342.16017 L 600.28193 360.16017 L 584.09717 360.16017 Z" style="fill:rgb(85.7%,41.7%,33.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 600.28193 342.16017 L 616.4667 342.16017 L 616.4667 360.16017 L 600.28193 360.16017 Z" style="fill:rgb(97.2%,95.3%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 616.4667 342.16017 L 632.65146 342.16017 L 632.65146 360.16017 L 616.4667 360.16017 Z" style="fill:rgb(88.7%,93.0%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 632.65146 342.16017 L 648.83622 342.16017 L 648.83622 360.16017 L 632.65146 360.16017 Z" style="fill:rgb(99.0%,84.3%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 648.83622 342.16017 L 665.02098 342.16017 L 665.02098 360.16017 L 648.83622 360.16017 Z" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 665.02098 342.16017 L 681.20575 342.16017 L 681.20575 360.16017 L 665.02098 360.16017 Z" style="fill:rgb(98.4%,89.6%,84.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 681.20575 342.16017 L 697.39051 342.16017 L 697.39051 360.16017 L 681.20575 360.16017 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="tb77c1163dfd24b7c9ec8ee9703970456"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 66.2 293.8 L 58.1 293.8 L 58.1 302.2" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 66.2 293.8 L 74.3 293.8 L 74.3 302.2" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 78.3 255.3 L 90.5 255.3 L 90.5 302.2" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 189.1 142.7 L 106.6 142.7 L 106.6 302.2" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 130.9 256.3 L 122.8 256.3 L 122.8 302.2" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 130.9 256.3 L 139.0 256.3 L 139.0 302.2" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 163.3 300.7 L 155.2 300.7 L 155.2 302.2" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 163.3 300.7 L 171.4 300.7 L 171.4 302.2" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 195.7 301.9 L 187.6 301.9 L 187.6 302.2" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 195.7 301.9 L 203.8 301.9 L 203.8 302.2" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 207.8 289.5 L 219.9 289.5 L 219.9 302.2" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.2 278.0 L 236.1 278.0 L 236.1 302.2" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.2 278.0 L 252.3 278.0 L 252.3 302.2" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 256.4 219.3 L 268.5 219.3 L 268.5 302.2" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 298.8 201.0 L 284.7 201.0 L 284.7 302.2" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 313.0 299.0 L 300.9 299.0 L 300.9 302.2" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.1 301.3 L 317.0 301.3 L 317.0 302.2" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.1 301.3 L 333.2 301.3 L 333.2 302.2" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 372.7 154.6 L 349.4 154.6 L 349.4 302.2" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 377.7 264.4 L 365.6 264.4 L 365.6 302.2" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 389.9 292.7 L 381.8 292.7 L 381.8 302.2" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 389.9 292.7 L 398.0 292.7 L 398.0 302.2" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 395.9 232.8 L 414.2 232.8 L 414.2 302.2" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 455.6 187.8 L 430.3 187.8 L 430.3 302.2" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 454.6 287.7 L 446.5 287.7 L 446.5 302.2" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 454.6 287.7 L 462.7 287.7 L 462.7 302.2" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 466.8 251.6 L 478.9 251.6 L 478.9 302.2" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 480.9 234.8 L 495.1 234.8 L 495.1 302.2" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 519.4 221.1 L 511.3 221.1 L 511.3 302.2" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 519.4 221.1 L 527.5 221.1 L 527.5 302.2" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 531.5 217.0 L 543.6 217.0 L 543.6 302.2" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 567.9 220.7 L 559.8 220.7 L 559.8 302.2" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 567.9 220.7 L 576.0 220.7 L 576.0 302.2" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 580.1 191.3 L 592.2 191.3 L 592.2 302.2" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 616.5 273.4 L 608.4 273.4 L 608.4 302.2" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 616.5 273.4 L 624.6 273.4 L 624.6 302.2" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 648.8 296.5 L 640.7 296.5 L 640.7 302.2" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 648.8 296.5 L 656.9 296.5 L 656.9 302.2" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 681.2 287.1 L 673.1 287.1 L 673.1 302.2" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 681.2 287.1 L 689.3 287.1 L 689.3 302.2" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 78.3 255.3 L 66.2 255.3 L 66.2 293.8" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 133.7 130.2 L 78.3 130.2 L 78.3 255.3" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 158.2 235.3 L 130.9 235.3 L 130.9 256.3" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 185.5 277.4 L 163.3 277.4 L 163.3 300.7" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 207.8 289.5 L 195.7 289.5 L 195.7 301.9" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 185.5 277.4 L 207.8 277.4 L 207.8 289.5" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 158.2 235.3 L 185.5 235.3 L 185.5 277.4" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 207.3 176.4 L 158.2 176.4 L 158.2 235.3" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 256.4 219.3 L 244.2 219.3 L 244.2 278.0" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 207.3 176.4 L 256.4 176.4 L 256.4 219.3" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 271.5 143.2 L 207.3 143.2 L 207.3 176.4" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 313.0 299.0 L 325.1 299.0 L 325.1 301.3" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 298.8 201.0 L 313.0 201.0 L 313.0 299.0" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 335.8 151.8 L 298.8 151.8 L 298.8 201.0" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 377.7 264.4 L 389.9 264.4 L 389.9 292.7" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 395.9 232.8 L 377.7 232.8 L 377.7 264.4" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 372.7 154.6 L 395.9 154.6 L 395.9 232.8" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 335.8 151.8 L 372.7 151.8 L 372.7 154.6" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 271.5 143.2 L 335.8 143.2 L 335.8 151.8" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 189.1 142.7 L 271.5 142.7 L 271.5 143.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 133.7 130.2 L 189.1 130.2 L 189.1 142.7" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 319.7 76.9 L 133.7 76.9 L 133.7 130.2" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 466.8 251.6 L 454.6 251.6 L 454.6 287.7" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 480.9 234.8 L 466.8 234.8 L 466.8 251.6" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 455.6 187.8 L 480.9 187.8 L 480.9 234.8" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 505.7 157.3 L 455.6 157.3 L 455.6 187.8" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 531.5 217.0 L 519.4 217.0 L 519.4 221.1" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 555.8 189.0 L 531.5 189.0 L 531.5 217.0" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 580.1 191.3 L 567.9 191.3 L 567.9 220.7" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 555.8 189.0 L 580.1 189.0 L 580.1 191.3" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 505.7 157.3 L 555.8 157.3 L 555.8 189.0" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 319.7 76.9 L 505.7 76.9 L 505.7 157.3" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 488.3 56.3 L 319.7 56.3 L 319.7 76.9" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 632.7 252.1 L 616.5 252.1 L 616.5 273.4" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 632.7 252.1 L 648.8 252.1 L 648.8 296.5" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 656.9 235.2 L 632.7 235.2 L 632.7 252.1" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 656.9 235.2 L 681.2 235.2 L 681.2 287.1" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 488.3 56.3 L 656.9 56.3 L 656.9 235.2" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g id="tdf90e3f3b27e47cc8840104c3a6426ce" class="toytree-Annotation-ColorScale" transform="translate(711.3041278426927,79.242112683872)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tdf90e3f3b27e47cc8840104c3a6426ce-gradient-0)" x="0" y="0" width="12.0" height="200.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="200.0" x2="17.0" y2="200.0"></line><g transform="translate(17.0,200.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.7663</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="150.0" x2="17.0" y2="150.0"></line><g transform="translate(17.0,150.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.603</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="100.0" x2="17.0" y2="100.0"></line><g transform="translate(17.0,100.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.44</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="50.0" x2="17.0" y2="50.0"></line><g transform="translate(17.0,50.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.277</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8.114</text></g><g transform="translate(6.0,-22.4)"><text x="-12.006" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g></g></g><g transform="translate(410.0,42.0)"><text x="-198.77200000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Exact tips (upper row) and noisy measurements (lower row)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t930edfd0695f4620932ba0b8df5ad432";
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
        })(modules["toyplot.coordinates.Axis"],"tfe55ed63ef66499bb9aad1b564da190a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0771740960357308, "min": -0.7058340861888308}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 310.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
noisy_fit = tree.pcm.fit_continuous_regime_ml(
    noisy, "regime", model="BM", y_stderr=error, root_state=5.0,
    nstarts=10, seed=622,
)
noisy_fit.parameter_table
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
      <th>sigma2</th>
      <th>alpha</th>
      <th>optimum</th>
    </tr>
    <tr>
      <th>regime</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fast</th>
      <td>1.122311</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>slow</th>
      <td>0.049564</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



Known measurement error distinguishes observations from latent trait values. The [reconstruction tutorial](pcm-asr-continuous-regime.md) demonstrates the resulting latent tip means and variances. Known measurement variance can also permit a valid zero-diffusion boundary; it is not silently added when covariance would otherwise be singular.

## Input expectations and diagnostics

- `data` is a numeric tip Series or feature name. All tips must be finite and observed. Names, node indices, and node objects resolve by identity; row order is immaterial. Duplicate identities or two aliases for one node raise errors.
- `regime` must cover every incoming branch. With OU and `root_state=None`, a root regime label is also required because it selects the fitted root optimum. BM estimates one root mean when `root_state=None`; a numeric root fixes that mean for either process.
- Nonmissing internal continuous observations are not supported in this first regime fitter. Use `root_state` for a known root. Internal fossil conditioning needs a separately validated observation model.
- Branches must be finite and nonnegative. Valid zero branches remain zero. Singular observed covariance and rank-deficient mean or diffusion designs raise actionable errors; no increasing diagonal jitter is used to force a fit.
- Inspect `optimizer_starts`, `converged`, `boundary`, and mean-design conditioning. Inactive boundary parameters remain visible. A full-rank design does not establish that alpha, diffusion, or optima are precisely estimated, especially with few independent regime changes or a star tree.

The returned conditional variances do not integrate model-parameter, tree, or regime-map uncertainty. AIC comparisons also presume that the supplied regime histories and root assumptions define the candidate models you intended to compare. Searching many histories and reporting only the best one would require accounting for that search.

## How far has this implementation been validated?

**Exact calculations.** Focused tests compare edgewise moments, Gaussian likelihoods, profiled means, and ancestral conditioning against independently assembled dense structural equations. They cover fixed and fitted roots, observation error, small alpha, zero branches and diffusion, input alignment, rank failures, unit changes, and the one-regime reduction to the established BM/OU methods. A separate simulation-moment test checks the existing generator.

**Matched R references.** There are 48 stored OUwie 3.0.2 cases across balanced, asymmetric, and multifurcating trees, two branch-unit scales, measurement error, BM, and three OU attraction strengths. They match fixed covariance parameters and profiled means, with zero root variance and the same regime history. In OUwie this requires `shift.point=1`, `root.station=FALSE`, and no height scaling. OU agreement is within $10^{-9}$; BM uses a $10^{-5}$ tolerance because OUwie approximates BM with alpha $10^{-10}$. These tests do not claim agreement of optimized estimates or R ancestral intervals. OUwie's tested explicit-root invert call fails with a dimension mismatch; independent Gaussian references cover that root convention here. See the [OUwie manual](https://cran.r-project.org/web/packages/OUwie/OUwie.pdf) and [reproducible fixture script](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/generate_r_regime_references.R).

**Recovery study.** The confirmation study used 256 independently generated 64-tip datasets: 64 per scenario, cycling balanced, asymmetric, star, and non-ultrametric trees and three branch-unit scales. All 256 selected fits converged, with zero task errors. The table compares nominal 95% intervals at fitted parameters with oracle intervals at the generating parameters.

| Scenario | Datasets | Boundary fits | Fitted-parameter coverage | Generating-parameter coverage |
| --- | --- | --- | --- | --- |
| Different BM rates | 64 | 0.0% | 92.8% | 96.0% |
| Different OU optima | 64 | 29.7% | 90.7% | 93.5% |
| OU with observation error | 64 | 26.6% | 94.6% | 94.1% |
| Weak OU, rare regime | 64 | 43.8% | 94.7% | 94.3% |

Coverage pools 2,976 nonroot ancestors per scenario; related nodes are not independent replicates. Star trees have no nonroot ancestors and still contribute to parameter, convergence, and boundary summaries. Root prediction errors are reported separately because the conditional root variance is zero.

BM rate medians were about 0.150 and 1.147, against generating rates 0.15 and 1.2. OU was substantially harder: attraction and diffusion often reached poorly informative regions, and extreme optimum estimates dominated bias and RMSE. The rare regime occurred on only one terminal edge; some optima exceeded $10^{15}$ in magnitude. A small alpha paired with an enormous optimum can retain finite directional drift through their product, so it is not automatically equivalent to BM with finite optima. These outcomes remain in the results. Full-rank mean design and successful optimization do not establish precise parameter estimation.

The [confirmation results](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-regime-confirmation.json) include bias, RMSE, conditional coverage, convergence, boundaries, and runtime. [Quick results](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-regime-quick.json) and the [validation runner](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/run_validation.py) make the study reproducible with separate cached fit and score stages. Confirmation used commit `4a8303f`. A later scalar-simulator correction preserves OU means with tiny attraction and large optima; the independent study generator does not call that simulator, and the inference code is unchanged.

No paired benchmark establishes that this fitter is statistically more accurate or faster than OUwie. Matching a likelihood is a correctness check under matched assumptions, not evidence of universal superiority. The same care applies when choosing between BM and OU on an empirical dataset.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative covariance and phylogenetic nonindependence.
- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models for comparative adaptation.
- Beaulieu, J. M., Jhwueng, D.-C., Boettiger, C., & O'Meara, B. C. (2012). [Modeling stabilizing selection: expanding the Ornstein–Uhlenbeck model of adaptive evolution](https://doi.org/10.1111/j.1558-5646.2012.01619.x). *Evolution*, 66, 2369–2383. Regime-specific OU model structures and OUwie.
- [OUwie 3.0.2 manual](https://cran.r-project.org/web/packages/OUwie/OUwie.pdf). Parameterization, root treatment, regime-shift conventions, and fixed-parameter calculations used for the external reference fixtures.
- [ToyTree character-model validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README.md). Independent numerical checks, study design, source provenance, and the scope of current comparisons.
