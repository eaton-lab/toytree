<div class="nb-md-page-hook" aria-hidden="true"></div>

# Reconstruct ancestors under supplied continuous regimes

An ancestor connecting a slowly evolving clade to a rapidly evolving one need not be informed equally by both. `infer_ancestral_states_continuous_regime_ml` uses a **supplied branch history** to reconstruct a numeric trait under regime-specific BM rates or OU optima. The historical regime labels are inputs, not inferred ancestral habitats.

We use the fast-clade example from [regime fitting](pcm-fit-continuous-regime.md), then examine OU optima and noisy observations. The likelihood and covariance framework follows [Felsenstein (1985), Hansen (1997), and Beaulieu et al. (2012)](#references).

## Example

```python
result = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    "size", regime="regime", model="BM", seed=603,
)
```

The method fits automatically unless `model_fit` supplies a compatible existing fit. Our main example separates fitting and reconstruction so that diagnostics can be inspected before interpreting the ancestors.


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

# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='Observed size under supplied rate regimes',
    edge_colors=edge_colors,
)
trait_mark = tree.annotate.add_node_markers(
    axes, color=('size', trait_map), size=9,
    mask=(True, False, False),
)
trait_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
regime_legend = tree.annotate.add_legend(
    axes, {"slow": "darkcyan", "fast": "salmon"},
    side="height-", marker="-", label="Branch regime",
)
```


<div class="toyplot" id="t25ae7500b4254d7196929a0d18e04eb3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td9a590967fd64f589e84f77603324cd0"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t7ddb403e4b0b401ab764d93123342c3c-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="tf5bb5a0f14624812943ec85d4abfd831"><clipPath id="tf9ad5ebccb674e84b0ac086e1eb6b19e"><rect x="133.8290728921793" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#tf9ad5ebccb674e84b0ac086e1eb6b19e)"></g><g class="toyplot-coordinates-Axis" id="tb5ae0c9873d44d7eba630eeaf06b01f6" transform="translate(133.8290728921793,340.0)rotate(-90.0)"><line x1="29.44832835907482" y1="0" x2="260.40168015522534" y2="0" style=""></line><g><line x1="29.44832835907482" y1="0" x2="29.44832835907482" y2="5.0" style=""></line><line x1="106.43277895779163" y1="0" x2="106.43277895779163" y2="5.0" style=""></line><line x1="183.41722955650846" y1="0" x2="183.41722955650846" y2="5.0" style=""></line><line x1="260.4016801552253" y1="0" x2="260.4016801552253" y2="5.0" style=""></line></g><g><g transform="translate(29.44832835907482,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(106.43277895779163,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(183.41722955650846,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.4016801552253,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t895fb1bec89d403c958d059805f98a1e"><clipPath id="t4b30db9e013d4527821730a6921b2d91"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#t4b30db9e013d4527821730a6921b2d91)"><g class="toytree-mark-Toytree" id="td085c87acf264354b63df5a3643fb7ee"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 159.2 302.7 L 154.8 302.7 L 154.8 310.6" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 159.2 302.7 L 163.6 302.7 L 163.6 310.6" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 165.8 266.5 L 172.3 266.5 L 172.3 310.6" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 225.7 160.8 L 181.1 160.8 L 181.1 310.6" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 194.3 267.5 L 189.9 267.5 L 189.9 310.6" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 194.3 267.5 L 198.6 267.5 L 198.6 310.6" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 211.8 309.2 L 207.4 309.2 L 207.4 310.6" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 211.8 309.2 L 216.2 309.2 L 216.2 310.6" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 229.3 310.3 L 224.9 310.3 L 224.9 310.6" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 229.3 310.3 L 233.7 310.3 L 233.7 310.6" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.9 298.7 L 242.4 298.7 L 242.4 310.6" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 255.6 287.9 L 251.2 287.9 L 251.2 310.6" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 255.6 287.9 L 260.0 287.9 L 260.0 310.6" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 262.1 232.7 L 268.7 232.7 L 268.7 310.6" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 285.1 215.5 L 277.5 215.5 L 277.5 310.6" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 292.8 307.6 L 286.2 307.6 L 286.2 310.6" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.4 309.7 L 295.0 309.7 L 295.0 310.6" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.4 309.7 L 303.8 309.7 L 303.8 310.6" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.1 172.0 L 312.5 172.0 L 312.5 310.6" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 327.8 275.1 L 321.3 275.1 L 321.3 310.6" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 334.4 301.7 L 330.0 301.7 L 330.0 310.6" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 334.4 301.7 L 338.8 301.7 L 338.8 310.6" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 337.7 245.4 L 347.6 245.4 L 347.6 310.6" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 370.0 203.2 L 356.3 203.2 L 356.3 310.6" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 369.5 296.9 L 365.1 296.9 L 365.1 310.6" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 369.5 296.9 L 373.8 296.9 L 373.8 310.6" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 376.0 263.1 L 382.6 263.1 L 382.6 310.6" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 383.7 247.3 L 391.4 247.3 L 391.4 310.6" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 404.5 234.4 L 400.1 234.4 L 400.1 310.6" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 404.5 234.4 L 408.9 234.4 L 408.9 310.6" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 411.1 230.5 L 417.6 230.5 L 417.6 310.6" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 430.8 234.0 L 426.4 234.0 L 426.4 310.6" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 430.8 234.0 L 435.2 234.0 L 435.2 310.6" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 437.4 206.4 L 443.9 206.4 L 443.9 310.6" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 457.1 283.6 L 452.7 283.6 L 452.7 310.6" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 457.1 283.6 L 461.4 283.6 L 461.4 310.6" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 474.6 305.2 L 470.2 305.2 L 470.2 310.6" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 474.6 305.2 L 479.0 305.2 L 479.0 310.6" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 492.1 296.4 L 487.7 296.4 L 487.7 310.6" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 492.1 296.4 L 496.5 296.4 L 496.5 310.6" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 165.8 266.5 L 159.2 266.5 L 159.2 302.7" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 195.8 149.0 L 165.8 149.0 L 165.8 266.5" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 209.0 247.7 L 194.3 247.7 L 194.3 267.5" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.8 287.3 L 211.8 287.3 L 211.8 309.2" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.9 298.7 L 229.3 298.7 L 229.3 310.3" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.8 287.3 L 235.9 287.3 L 235.9 298.7" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 209.0 247.7 L 223.8 247.7 L 223.8 287.3" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.6 192.4 L 209.0 192.4 L 209.0 247.7" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 262.1 232.7 L 255.6 232.7 L 255.6 287.9" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.6 192.4 L 262.1 192.4 L 262.1 232.7" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 270.4 161.2 L 235.6 161.2 L 235.6 192.4" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 292.8 307.6 L 299.4 307.6 L 299.4 309.7" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 285.1 215.5 L 292.8 215.5 L 292.8 307.6" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 305.1 169.3 L 285.1 169.3 L 285.1 215.5" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 327.8 275.1 L 334.4 275.1 L 334.4 301.7" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 337.7 245.4 L 327.8 245.4 L 327.8 275.1" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.1 172.0 L 337.7 172.0 L 337.7 245.4" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 305.1 169.3 L 325.1 169.3 L 325.1 172.0" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 270.4 161.2 L 305.1 161.2 L 305.1 169.3" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 225.7 160.8 L 270.4 160.8 L 270.4 161.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 195.8 149.0 L 225.7 149.0 L 225.7 160.8" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 296.4 98.9 L 195.8 98.9 L 195.8 149.0" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 376.0 263.1 L 369.5 263.1 L 369.5 296.9" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 383.7 247.3 L 376.0 247.3 L 376.0 263.1" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 370.0 203.2 L 383.7 203.2 L 383.7 247.3" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 397.1 174.4 L 370.0 174.4 L 370.0 203.2" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 411.1 230.5 L 404.5 230.5 L 404.5 234.4" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 424.2 204.2 L 411.1 204.2 L 411.1 230.5" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 437.4 206.4 L 430.8 206.4 L 430.8 234.0" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 424.2 204.2 L 437.4 204.2 L 437.4 206.4" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 397.1 174.4 L 424.2 174.4 L 424.2 204.2" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 296.4 98.9 L 397.1 98.9 L 397.1 174.4" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 387.7 79.6 L 296.4 79.6 L 296.4 98.9" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 465.8 263.5 L 457.1 263.5 L 457.1 283.6" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 465.8 263.5 L 474.6 263.5 L 474.6 305.2" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 479.0 247.6 L 465.8 247.6 L 465.8 263.5" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 479.0 247.6 L 492.1 247.6 L 492.1 296.4" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 387.7 79.6 L 479.0 79.6 L 479.0 247.6" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(154.829,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(163.589,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(172.35,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(181.11,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(189.871,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(198.631,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(207.391,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(216.152,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(224.912,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(233.673,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(242.433,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(251.193,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(259.954,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(268.714,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(277.475,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(286.235,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(294.995,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(303.756,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(312.516,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(321.277,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(330.037,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(338.797,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(347.558,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(356.318,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(365.079,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(373.839,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(382.599,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(391.36,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(400.12,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(408.881,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(417.641,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(426.401,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(435.162,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(443.922,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(452.683,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(461.443,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(470.203,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(478.964,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(487.724,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(496.484,310.552)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Markers" id="t3268725966144cdc88c09238e5d21267" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0" transform="translate(154.829,310.552)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0" transform="translate(163.589,310.552)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0" transform="translate(172.35,310.552)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0" transform="translate(181.11,310.552)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0" transform="translate(189.871,310.552)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0" transform="translate(198.631,310.552)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0" transform="translate(207.391,310.552)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0" transform="translate(216.152,310.552)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0" transform="translate(224.912,310.552)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0" transform="translate(233.673,310.552)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0" transform="translate(242.433,310.552)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0" transform="translate(251.193,310.552)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(259.954,310.552)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0" transform="translate(268.714,310.552)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0" transform="translate(277.475,310.552)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0" transform="translate(286.235,310.552)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0" transform="translate(294.995,310.552)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0" transform="translate(303.756,310.552)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0" transform="translate(312.516,310.552)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0" transform="translate(321.277,310.552)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0" transform="translate(330.037,310.552)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0" transform="translate(338.797,310.552)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0" transform="translate(347.558,310.552)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0" transform="translate(356.318,310.552)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0" transform="translate(365.079,310.552)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0" transform="translate(373.839,310.552)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0" transform="translate(382.599,310.552)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0" transform="translate(391.36,310.552)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(400.12,310.552)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0" transform="translate(408.881,310.552)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0" transform="translate(417.641,310.552)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0" transform="translate(426.401,310.552)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0" transform="translate(435.162,310.552)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0" transform="translate(443.922,310.552)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0" transform="translate(452.683,310.552)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0" transform="translate(461.443,310.552)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0" transform="translate(470.203,310.552)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0" transform="translate(478.964,310.552)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0" transform="translate(487.724,310.552)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0" transform="translate(496.484,310.552)"><circle r="4.5"></circle></g></g><g id="t7ddb403e4b0b401ab764d93123342c3c" class="toytree-Annotation-ColorScale" transform="translate(541.4964845796948,79.5983198447747)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t7ddb403e4b0b401ab764d93123342c3c-gradient-0)" x="0" y="0.0" width="12.0" height="230.95335179615049"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="230.95335179615049" x2="17.0" y2="230.95335179615049"></line><g transform="translate(17.0,230.95335179615049)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.7663</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.21501384711286" x2="17.0" y2="173.21501384711286"></line><g transform="translate(17.0,173.21501384711286)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.603</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.47667589807526" x2="17.0" y2="115.47667589807526"></line><g transform="translate(17.0,115.47667589807526)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.44</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.7383379490376" x2="17.0" y2="57.7383379490376"></line><g transform="translate(17.0,57.7383379490376)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.277</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8.114</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g><g id="t0a97c223cb454b56a6373a10199546a2" class="toytree-Annotation-Legend" transform="translate(71.06707289217931,187.87499574284996)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:1.0"><line y1="-5.0" y2="5.0" transform="rotate(-90)"></line></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">slow</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:1.0"><line y1="-5.0" y2="5.0" transform="rotate(-90)"></line></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">fast</text></g><g transform="translate(20.75,-15.2)"><text x="-42.012" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch regime</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-143.16400000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed size under supplied rate regimes</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "td9a590967fd64f589e84f77603324cd0";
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
        })(modules["toyplot.coordinates.Axis"],"tb5ae0c9873d44d7eba630eeaf06b01f6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.384471404479544, "min": -0.3825230696595459}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit first, then condition on the observations

Estimate a separate BM diffusion rate for each regime, keeping the supplied branch map fixed. `sigma2` is a variance rate in squared trait units per branch-time unit. A faster rate permits larger changes; it does not imply a directional increase. Inspect convergence, boundaries, and restart agreement before interpreting the resulting intervals.


```python
separate = tree.pcm.fit_continuous_regime_ml(
    observed, regime="regime", model="BM", nstarts=10, seed=603,
)
separate.parameter_table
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
      <td>1.480475</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>slow</th>
      <td>0.040275</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>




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



### Reconstruct ancestors under the fitted process

We reuse the separate-rate fit to ask how that process interprets the ancestors. `model_fit` avoids repeating optimization and verifies that the tree, observations, regimes, and observation errors still match. It is useful when you want to examine a particular candidate even when another has more AIC support.

The reconstruction returns a node-indexed `data` table. `size_anc` contains conditional means; `size_anc_var` contains conditional variances in squared trait units. Exact observed tips retain their values and zero variance. The root is conditioned at its estimated value and also has zero conditional variance. That last statement does **not** mean the root was estimated without uncertainty.


```python
ancestral = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    observed, "regime", model_fit=separate, inplace=True,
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




```python
# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='Conditional ancestral size',
    edge_colors=edge_colors,
)
trait_mark = tree.annotate.add_node_markers(
    axes, color=('size_anc', trait_map), size=9,
    mask=False,
)
trait_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
```


<div class="toyplot" id="t0dad046f565f4b3baeaa45bd7ce1625b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf3da9fd71d7e491ba4b683b8578eeccf"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="te297c67d8ef746e2877a9752c771d022-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t5e89b7168acf424ab7c9a491ab7861b2"><clipPath id="tf17b76c8eef44b35b3f9e010dab89cd3"><rect x="34.992393778822205" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#tf17b76c8eef44b35b3f9e010dab89cd3)"></g><g class="toyplot-coordinates-Axis" id="tef4a871c751841e194a82d78eb46828c" transform="translate(34.992393778822205,340.0)rotate(-90.0)"><line x1="29.40966844857806" y1="0" x2="260.4405369752832" y2="0" style=""></line><g><line x1="29.40966844857806" y1="0" x2="29.40966844857806" y2="5.0" style=""></line><line x1="106.41995795747975" y1="0" x2="106.41995795747975" y2="5.0" style=""></line><line x1="183.43024746638147" y1="0" x2="183.43024746638147" y2="5.0" style=""></line><line x1="260.4405369752831" y1="0" x2="260.4405369752831" y2="5.0" style=""></line></g><g><g transform="translate(29.40966844857806,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(106.41995795747975,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(183.43024746638147,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.4405369752831,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t74ac72a7cdfb451eaee5400d30fc74bc"><clipPath id="t423d831854284f90bf4051f30e81bf42"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#t423d831854284f90bf4051f30e81bf42)"><g class="toytree-mark-Toytree" id="tc6a580de6ecc4cb5bdc083c806fca57f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 61.6 302.7 L 56.0 302.7 L 56.0 310.6" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 61.6 302.7 L 67.3 302.7 L 67.3 310.6" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 70.1 266.5 L 78.6 266.5 L 78.6 310.6" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 147.4 160.8 L 89.9 160.8 L 89.9 310.6" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 106.8 267.5 L 101.2 267.5 L 101.2 310.6" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 106.8 267.5 L 112.5 267.5 L 112.5 310.6" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 129.4 309.2 L 123.8 309.2 L 123.8 310.6" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 129.4 309.2 L 135.0 309.2 L 135.0 310.6" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 152.0 310.4 L 146.3 310.4 L 146.3 310.6" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 152.0 310.4 L 157.6 310.4 L 157.6 310.6" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.5 298.7 L 168.9 298.7 L 168.9 310.6" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 185.9 287.9 L 180.2 287.9 L 180.2 310.6" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 185.9 287.9 L 191.5 287.9 L 191.5 310.6" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 194.3 232.8 L 202.8 232.8 L 202.8 310.6" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 224.0 215.5 L 214.1 215.5 L 214.1 310.6" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 233.9 307.6 L 225.4 307.6 L 225.4 310.6" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 242.3 309.7 L 236.7 309.7 L 236.7 310.6" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 242.3 309.7 L 248.0 309.7 L 248.0 310.6" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 275.5 172.0 L 259.3 172.0 L 259.3 310.6" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 279.0 275.1 L 270.6 275.1 L 270.6 310.6" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 287.5 301.7 L 281.9 301.7 L 281.9 310.6" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 287.5 301.7 L 293.1 301.7 L 293.1 310.6" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 291.7 245.4 L 304.4 245.4 L 304.4 310.6" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 333.4 203.2 L 315.7 203.2 L 315.7 310.6" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.7 297.0 L 327.0 297.0 L 327.0 310.6" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.7 297.0 L 338.3 297.0 L 338.3 310.6" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 341.1 263.1 L 349.6 263.1 L 349.6 310.6" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 351.0 247.3 L 360.9 247.3 L 360.9 310.6" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 377.8 234.4 L 372.2 234.4 L 372.2 310.6" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 377.8 234.4 L 383.5 234.4 L 383.5 310.6" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 386.3 230.5 L 394.8 230.5 L 394.8 310.6" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 411.7 234.0 L 406.1 234.0 L 406.1 310.6" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 411.7 234.0 L 417.4 234.0 L 417.4 310.6" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 420.2 206.4 L 428.7 206.4 L 428.7 310.6" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 445.6 283.6 L 440.0 283.6 L 440.0 310.6" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 445.6 283.6 L 451.3 283.6 L 451.3 310.6" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 468.2 305.2 L 462.5 305.2 L 462.5 310.6" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 468.2 305.2 L 473.8 305.2 L 473.8 310.6" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 490.8 296.4 L 485.1 296.4 L 485.1 310.6" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 490.8 296.4 L 496.4 296.4 L 496.4 310.6" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 70.1 266.5 L 61.6 266.5 L 61.6 302.7" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.8 149.0 L 70.1 149.0 L 70.1 266.5" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 125.9 247.7 L 106.8 247.7 L 106.8 267.5" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 144.9 287.3 L 129.4 287.3 L 129.4 309.2" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.5 298.7 L 152.0 298.7 L 152.0 310.4" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 144.9 287.3 L 160.5 287.3 L 160.5 298.7" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 125.9 247.7 L 144.9 247.7 L 144.9 287.3" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.1 192.4 L 125.9 192.4 L 125.9 247.7" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 194.3 232.8 L 185.9 232.8 L 185.9 287.9" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.1 192.4 L 194.3 192.4 L 194.3 232.8" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 204.9 161.2 L 160.1 161.2 L 160.1 192.4" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 233.9 307.6 L 242.3 307.6 L 242.3 309.7" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 224.0 215.5 L 233.9 215.5 L 233.9 307.6" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 249.7 169.2 L 224.0 169.2 L 224.0 215.5" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 279.0 275.1 L 287.5 275.1 L 287.5 301.7" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 291.7 245.4 L 279.0 245.4 L 279.0 275.1" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 275.5 172.0 L 291.7 172.0 L 291.7 245.4" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 249.7 169.2 L 275.5 169.2 L 275.5 172.0" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 204.9 161.2 L 249.7 161.2 L 249.7 169.2" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 147.4 160.8 L 204.9 160.8 L 204.9 161.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.8 149.0 L 147.4 149.0 L 147.4 160.8" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 238.5 98.9 L 108.8 98.9 L 108.8 149.0" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 341.1 263.1 L 332.7 263.1 L 332.7 297.0" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 351.0 247.3 L 341.1 247.3 L 341.1 263.1" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 333.4 203.2 L 351.0 203.2 L 351.0 247.3" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 368.3 174.4 L 333.4 174.4 L 333.4 203.2" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 386.3 230.5 L 377.8 230.5 L 377.8 234.4" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 403.3 204.2 L 386.3 204.2 L 386.3 230.5" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 420.2 206.4 L 411.7 206.4 L 411.7 234.0" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 403.3 204.2 L 420.2 204.2 L 420.2 206.4" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 368.3 174.4 L 403.3 174.4 L 403.3 204.2" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 238.5 98.9 L 368.3 98.9 L 368.3 174.4" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 356.2 79.6 L 238.5 79.6 L 238.5 98.9" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 456.9 263.5 L 445.6 263.5 L 445.6 283.6" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 456.9 263.5 L 468.2 263.5 L 468.2 305.2" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.8 247.6 L 456.9 247.6 L 456.9 263.5" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.8 247.6 L 490.8 247.6 L 490.8 296.4" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 356.2 79.6 L 473.8 79.6 L 473.8 247.6" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9924,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(67.2855,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(78.5786,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(89.8717,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(101.165,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(112.458,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(123.751,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(135.044,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(146.337,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(157.63,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(168.923,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(180.217,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(191.51,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(202.803,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(214.096,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(225.389,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(236.682,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(247.975,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(259.268,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(270.561,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(281.854,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(293.148,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(304.441,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(315.734,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(327.027,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(338.32,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(349.613,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(360.906,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(372.199,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(383.492,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(394.786,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(406.079,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(417.372,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(428.665,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(439.958,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(451.251,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(462.544,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(473.837,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(485.13,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(496.423,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Markers" id="tb3aaba1dab72486ca4e6a7464271b88c" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0" transform="translate(55.9924,310.59)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0" transform="translate(67.2855,310.59)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0" transform="translate(78.5786,310.59)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0" transform="translate(89.8717,310.59)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0" transform="translate(101.165,310.59)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0" transform="translate(112.458,310.59)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0" transform="translate(123.751,310.59)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0" transform="translate(135.044,310.59)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0" transform="translate(146.337,310.59)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0" transform="translate(157.63,310.59)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0" transform="translate(168.923,310.59)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0" transform="translate(180.217,310.59)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(191.51,310.59)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0" transform="translate(202.803,310.59)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0" transform="translate(214.096,310.59)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0" transform="translate(225.389,310.59)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0" transform="translate(236.682,310.59)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0" transform="translate(247.975,310.59)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0" transform="translate(259.268,310.59)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0" transform="translate(270.561,310.59)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0" transform="translate(281.854,310.59)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0" transform="translate(293.148,310.59)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0" transform="translate(304.441,310.59)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0" transform="translate(315.734,310.59)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0" transform="translate(327.027,310.59)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0" transform="translate(338.32,310.59)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0" transform="translate(349.613,310.59)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0" transform="translate(360.906,310.59)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(372.199,310.59)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0" transform="translate(383.492,310.59)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0" transform="translate(394.786,310.59)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0" transform="translate(406.079,310.59)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0" transform="translate(417.372,310.59)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0" transform="translate(428.665,310.59)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0" transform="translate(439.958,310.59)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0" transform="translate(451.251,310.59)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0" transform="translate(462.544,310.59)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0" transform="translate(473.837,310.59)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0" transform="translate(485.13,310.59)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0" transform="translate(496.423,310.59)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(68.2%,82.8%,90.2%);fill-opacity:1.0" transform="translate(61.6389,302.693)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(68.4%,82.9%,90.2%);fill-opacity:1.0" transform="translate(70.1088,266.529)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(98.0%,91.7%,88.0%);fill-opacity:1.0" transform="translate(106.811,267.532)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(90.6%,93.9%,95.7%);fill-opacity:1.0" transform="translate(129.398,309.219)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(97.1%,95.6%,94.7%);fill-opacity:1.0" transform="translate(151.984,310.387)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(97.4%,94.4%,92.7%);fill-opacity:1.0" transform="translate(160.454,298.714)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(96.9%,96.8%,96.8%);fill-opacity:1.0" transform="translate(144.926,287.296)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(96.9%,96.6%,96.5%);fill-opacity:1.0" transform="translate(125.868,247.749)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(21.6%,51.5%,73.3%);fill-opacity:1.0" transform="translate(185.863,287.922)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(39.0%,65.7%,80.8%);fill-opacity:1.0" transform="translate(194.333,232.756)"><circle r="4.5"></circle></g><g id="Mark-50" style="fill:rgb(76.6%,87.1%,92.6%);fill-opacity:1.0" transform="translate(160.101,192.444)"><circle r="4.5"></circle></g><g id="Mark-51" style="fill:rgb(26.8%,58.0%,76.6%);fill-opacity:1.0" transform="translate(242.329,309.739)"><circle r="4.5"></circle></g><g id="Mark-52" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0" transform="translate(233.859,307.592)"><circle r="4.5"></circle></g><g id="Mark-53" style="fill:rgb(63.7%,80.5%,88.9%);fill-opacity:1.0" transform="translate(223.977,215.515)"><circle r="4.5"></circle></g><g id="Mark-54" style="fill:rgb(98.3%,80.7%,71.4%);fill-opacity:1.0" transform="translate(287.501,301.735)"><circle r="4.5"></circle></g><g id="Mark-55" style="fill:rgb(99.0%,86.8%,79.6%);fill-opacity:1.0" transform="translate(279.031,275.137)"><circle r="4.5"></circle></g><g id="Mark-56" style="fill:rgb(96.9%,96.5%,96.3%);fill-opacity:1.0" transform="translate(291.736,245.4)"><circle r="4.5"></circle></g><g id="Mark-57" style="fill:rgb(82.3%,90.0%,94.2%);fill-opacity:1.0" transform="translate(275.502,171.952)"><circle r="4.5"></circle></g><g id="Mark-58" style="fill:rgb(82.3%,89.9%,94.2%);fill-opacity:1.0" transform="translate(249.74,169.244)"><circle r="4.5"></circle></g><g id="Mark-59" style="fill:rgb(84.1%,90.8%,94.5%);fill-opacity:1.0" transform="translate(204.92,161.162)"><circle r="4.5"></circle></g><g id="Mark-60" style="fill:rgb(84.3%,90.9%,94.5%);fill-opacity:1.0" transform="translate(147.396,160.771)"><circle r="4.5"></circle></g><g id="Mark-61" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0" transform="translate(108.752,148.963)"><circle r="4.5"></circle></g><g id="Mark-62" style="fill:rgb(87.3%,45.4%,36.1%);fill-opacity:1.0" transform="translate(332.673,296.975)"><circle r="4.5"></circle></g><g id="Mark-63" style="fill:rgb(84.2%,38.4%,30.8%);fill-opacity:1.0" transform="translate(341.143,263.12)"><circle r="4.5"></circle></g><g id="Mark-64" style="fill:rgb(83.9%,37.6%,30.2%);fill-opacity:1.0" transform="translate(351.025,247.276)"><circle r="4.5"></circle></g><g id="Mark-65" style="fill:rgb(88.4%,48.0%,38.1%);fill-opacity:1.0" transform="translate(333.379,203.158)"><circle r="4.5"></circle></g><g id="Mark-66" style="fill:rgb(87.0%,44.6%,35.6%);fill-opacity:1.0" transform="translate(377.846,234.447)"><circle r="4.5"></circle></g><g id="Mark-67" style="fill:rgb(88.4%,47.9%,38.1%);fill-opacity:1.0" transform="translate(386.316,230.521)"><circle r="4.5"></circle></g><g id="Mark-68" style="fill:rgb(98.2%,79.6%,70.0%);fill-opacity:1.0" transform="translate(411.725,234.008)"><circle r="4.5"></circle></g><g id="Mark-69" style="fill:rgb(95.1%,63.4%,50.0%);fill-opacity:1.0" transform="translate(420.195,206.379)"><circle r="4.5"></circle></g><g id="Mark-70" style="fill:rgb(94.6%,62.3%,49.1%);fill-opacity:1.0" transform="translate(403.255,204.241)"><circle r="4.5"></circle></g><g id="Mark-71" style="fill:rgb(94.7%,62.4%,49.2%);fill-opacity:1.0" transform="translate(368.317,174.436)"><circle r="4.5"></circle></g><g id="Mark-72" style="fill:rgb(98.5%,89.4%,84.1%);fill-opacity:1.0" transform="translate(238.535,98.8635)"><circle r="4.5"></circle></g><g id="Mark-73" style="fill:rgb(98.7%,88.1%,81.9%);fill-opacity:1.0" transform="translate(445.605,283.589)"><circle r="4.5"></circle></g><g id="Mark-74" style="fill:rgb(98.6%,82.2%,73.3%);fill-opacity:1.0" transform="translate(468.191,305.246)"><circle r="4.5"></circle></g><g id="Mark-75" style="fill:rgb(99.0%,87.1%,80.1%);fill-opacity:1.0" transform="translate(456.898,263.518)"><circle r="4.5"></circle></g><g id="Mark-76" style="fill:rgb(98.6%,88.6%,82.7%);fill-opacity:1.0" transform="translate(490.777,296.437)"><circle r="4.5"></circle></g><g id="Mark-77" style="fill:rgb(98.9%,87.5%,80.8%);fill-opacity:1.0" transform="translate(473.837,247.624)"><circle r="4.5"></circle></g><g id="Mark-78" style="fill:rgb(98.8%,87.9%,81.4%);fill-opacity:1.0" transform="translate(356.186,79.5595)"><circle r="4.5"></circle></g></g><g id="te297c67d8ef746e2877a9752c771d022" class="toytree-Annotation-ColorScale" transform="translate(541.435470997651,79.55946302471682)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#te297c67d8ef746e2877a9752c771d022-gradient-0)" x="0" y="0.0" width="12.0" height="231.03086852670515"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="231.03086852670515" x2="17.0" y2="231.03086852670515"></line><g transform="translate(17.0,231.03086852670515)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.7663</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.2731513950289" x2="17.0" y2="173.2731513950289"></line><g transform="translate(17.0,173.2731513950289)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.603</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.51543426335257" x2="17.0" y2="115.51543426335257"></line><g transform="translate(17.0,115.51543426335257)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.44</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.75771713167629" x2="17.0" y2="57.75771713167629"></line><g transform="translate(17.0,57.75771713167629)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.277</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8.114</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-86.359" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral size</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf3da9fd71d7e491ba4b683b8578eeccf";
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
        })(modules["toyplot.coordinates.Axis"],"tef4a871c751841e194a82d78eb46828c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.3838378379463183, "min": -0.38189271376753586}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Compare nonroot internal nodes with the truth retained from simulation.
internal = ancestral["data"].iloc[tree.ntips:-1].copy()
internal["truth"] = truth.loc[internal.index]
internal["half_width"] = 1.96 * np.sqrt(internal.size_anc_var)
canvas = toyplot.Canvas(width=760, height=360)
axes = canvas.cartesian(xlabel="Internal node index", ylabel="Size",
                        label="Conditional 95% intervals; simulated truth in salmon")
for idx, row in internal.iterrows():
    axes.plot([idx, idx], [row.size_anc-row.half_width, row.size_anc+row.half_width],
              color="darkcyan", opacity=0.65)
axes.scatterplot(internal.index, internal.size_anc, color="darkcyan", size=5)
axes.scatterplot(internal.index, internal.truth, color="salmon", size=5);
```


<div class="toyplot" id="tdd29a4a5cf764e58953db38ae0a67076" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="360.0px" viewBox="0 0 760.0 360.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3c0f8354ee874e3e86eab384ee6d8f2f"><g class="toyplot-coordinates-Cartesian" id="t808156aa3b6c4669b6d58714f25c5e1f"><clipPath id="t37292ea9b6b6479cbf521e3c047da086"><rect x="40.0" y="40.0" width="680.0" height="280.0"></rect></clipPath><g clip-path="url(#t37292ea9b6b6479cbf521e3c047da086)"><g class="toyplot-mark-Plot" style="fill:none" id="t442abef7cc8446fc807ba0169e4444ff"><g class="toyplot-Series"><path d="M 52.304425780881274 217.7441165347417 L 52.304425780881274 182.775275735752" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tad19509e8c954e12a26271c8d35e59b4"><g class="toyplot-Series"><path d="M 68.74681513635925 238.81337737463377 L 68.74681513635925 161.498048214998" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7e35cba0361944578dd52e7b9713e7c1"><g class="toyplot-Series"><path d="M 85.1892044918372 185.95334783308886 L 85.1892044918372 115.52915850819724" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t949f2c2406874bdcbff3602e85c43c77"><g class="toyplot-Series"><path d="M 101.63159384731517 179.8533083587311 L 101.63159384731517 165.01681401596636" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4199e0f0279b49ac897a1e0c3092802d"><g class="toyplot-Series"><path d="M 118.07398320279316 162.25446873038962 L 118.07398320279316 156.50829548905915" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t06403c2df4c245d99df9e2a023f7509a"><g class="toyplot-Series"><path d="M 134.5163725582711 176.8126965503774 L 134.5163725582711 136.80138262115207" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta2d80e1da4aa49dbaa8a5f1b009b54f1"><g class="toyplot-Series"><path d="M 150.95876191374907 188.5641425678812 L 150.95876191374907 135.62231303799433" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7c56c9b84722459aaea3b8eb48152b32"><g class="toyplot-Series"><path d="M 167.40115126922706 199.95803786343222 L 167.40115126922706 123.53525296027645" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t506ba1e314ac4051bfc9d2360d8c9832"><g class="toyplot-Series"><path d="M 183.843540624705 272.89724005570764 L 183.843540624705 215.417333258176" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf254f0c8fe4446cbad10a96cf602f116"><g class="toyplot-Series"><path d="M 200.285929980183 269.787628826603 L 200.285929980183 181.32698888578403" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t260ecc95e7154e34b828a816e5eb3abc"><g class="toyplot-Series"><path d="M 216.72831933566093 234.71448155276366 L 216.72831933566093 149.34314470395674" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9fc3d6572c8d4d5ab3fbd01ae648a590"><g class="toyplot-Series"><path d="M 233.17070869113888 240.87505424355328 L 233.17070869113888 229.53841890659947" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb65567d489d1487bb6d9b1de9b65806d"><g class="toyplot-Series"><path d="M 249.6130980466169 234.18711056802627 L 249.6130980466169 213.012627142746" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t341b874acd98425fbbc0c04cfdb892b0"><g class="toyplot-Series"><path d="M 266.05548740209485 252.5381454943662 L 266.05548740209485 157.05700796419057" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t583cc8ca726541e2afddf50b915fd528"><g class="toyplot-Series"><path d="M 282.49787675757284 150.00705553957405 L 282.49787675757284 113.52649270263356" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta0c053595e4c49a9ba2073e3669cf1b4"><g class="toyplot-Series"><path d="M 298.94026611305077 172.80618743828012 L 298.94026611305077 106.75601602793898" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tbe806c68e2f848b2b07fe45abbc6090a"><g class="toyplot-Series"><path d="M 315.38265546852875 203.10752493762485 L 315.38265546852875 119.938831554606" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t69e5bb04a9f1431582fc981db7d557c1"><g class="toyplot-Series"><path d="M 331.8250448240067 225.3260407175437 L 331.8250448240067 146.9501037401269" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t3fa139bd8c5f45919e94d11dd7a4e731"><g class="toyplot-Series"><path d="M 348.26743417948467 224.27846635820057 L 348.26743417948467 148.12275483514784" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7e153c9e6cbf4f0aac511a65c64cc86c"><g class="toyplot-Series"><path d="M 364.7098235349627 219.86561861096845 L 364.7098235349627 146.41284591602349" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tafc40df9b0d041f7b1e72e77908ebd3b"><g class="toyplot-Series"><path d="M 381.15221289044064 219.69322822861093 L 381.15221289044064 146.06601593624367" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tcf9664ce5cbb45b6a466620d94e3e64c"><g class="toyplot-Series"><path d="M 397.5946022459186 217.79988053788279 L 397.5946022459186 137.43995039460444" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t87d6ba8c942e434595bede374f277136"><g class="toyplot-Series"><path d="M 414.03699160139655 118.20352535749967 L 414.03699160139655 73.5284414984385" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t66ac905dc244405e954d2fa78fa23f7d"><g class="toyplot-Series"><path d="M 430.47938095687454 125.03584424005633 L 430.47938095687454 54.04992782058843" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t53ef58b0ff204073960903954cc14235"><g class="toyplot-Series"><path d="M 446.92177031235246 127.66485514435232 L 446.92177031235246 50.0" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t784b893df84a4782b9b0860dda003a6b"><g class="toyplot-Series"><path d="M 463.36415966783045 143.3762118658994 L 463.36415966783045 53.020292154965524" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t24eebef6edd046e2bc44db570c0ad6aa"><g class="toyplot-Series"><path d="M 479.8065490233084 133.9969748341482 L 479.8065490233084 56.35828840800472" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t24f5e2ce52ab4182b78777161bbca365"><g class="toyplot-Series"><path d="M 496.2489383787864 136.64806291943134 L 496.2489383787864 59.720001209946574" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t89bbc8593af341a4bd04e4c0b9f7c85c"><g class="toyplot-Series"><path d="M 512.6913277342644 173.05308106364703 L 512.6913277342644 87.97495291626451" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta070e11364404221acdaf603ad8c6b8a"><g class="toyplot-Series"><path d="M 529.1337170897423 150.54068681765392 L 529.1337170897423 73.80360236118977" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tcb22305c06be4b4089b36e78e81f994b"><g class="toyplot-Series"><path d="M 545.5761064452203 149.1788200018205 L 545.5761064452203 73.07311323541421" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t187f06b5e2844283b10c64777fa47093"><g class="toyplot-Series"><path d="M 562.0184958006982 154.39209078534356 L 562.0184958006982 68.04121122560862" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tfb5df61fdb3041c4b53f709475e18ea4"><g class="toyplot-Series"><path d="M 578.4608851561763 178.9411199791385 L 578.4608851561763 112.45862188722359" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2cba1cc01c264cb4a3335c4430f9aff3"><g class="toyplot-Series"><path d="M 594.9032745116543 147.58745547547647 L 594.9032745116543 137.96810216401943" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta8eefd25892646a088d30eb989eb7e84"><g class="toyplot-Series"><path d="M 611.3456638671322 135.92929981197108 L 611.3456638671322 131.15266186182458" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t663a0579c3384754b0bf945717c80dc7"><g class="toyplot-Series"><path d="M 627.7880532226102 146.1708255042838 L 627.7880532226102 134.86167323949047" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2069d4e6e14c40cda67764c6c0ac431c"><g class="toyplot-Series"><path d="M 644.2304425780882 147.6008755287931 L 644.2304425780882 140.00213153524268" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t332a51cf0685479fa25c55173a5f2cbb"><g class="toyplot-Series"><path d="M 660.6728319335662 147.89874025874624 L 660.6728319335662 134.8656475596371" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t7fac3bc45a214c05b34432a1658c499b"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.304425780881274, 200.25969613524686)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(68.74681513635925, 200.15571279481588)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(85.1892044918372, 150.74125317064303)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(101.63159384731517, 172.43506118734874)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(118.07398320279316, 159.3813821097244)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.5163725582711, 156.80703958576476)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.95876191374907, 162.09322780293778)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.40115126922706, 161.74664541185433)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(183.843540624705, 244.15728665694184)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(200.285929980183, 225.55730885619352)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(216.72831933566093, 192.02881312836018)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(233.17070869113888, 235.20673657507638)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(249.6130980466169, 223.59986885538615)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.05548740209485, 204.7975767292784)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.49787675757284, 131.7667741211038)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.94026611305077, 139.78110173310955)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(315.38265546852875, 161.5231782461154)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.8250448240067, 186.1380722288353)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(348.26743417948467, 186.2006105966742)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(364.7098235349627, 183.13923226349593)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(381.15221289044064, 182.8796220824273)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(397.5946022459186, 177.61991546624358)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.03699160139655, 95.86598342796908)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(430.47938095687454, 89.54288603032239)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(446.92177031235246, 88.83242757217616)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(463.36415966783045, 98.19825201043247)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.8065490233084, 95.17763162107647)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(496.2489383787864, 98.18403206468895)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.6913277342644, 130.5140169899558)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(529.1337170897423, 112.17214458942185)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.5761064452203, 111.12596661861735)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(562.0184958006982, 111.21665100547611)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.4608851561763, 145.69987093318105)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(594.9032745116543, 142.77777881974797)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(611.3456638671322, 133.54098083689783)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(627.7880532226102, 140.51624937188717)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(644.2304425780882, 143.8015035320179)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(660.6728319335662, 141.38219390919164)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t0f1d5d7588594b2a9197818a93aefde5"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.304425780881274, 186.00140171665373)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(68.74681513635925, 186.58225441930293)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(85.1892044918372, 127.11563359226876)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(101.63159384731517, 172.49326893150504)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(118.07398320279316, 160.25297948393245)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.5163725582711, 160.3962866069334)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.95876191374907, 165.4178123987411)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.40115126922706, 125.65889676860881)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(183.843540624705, 219.80779459608678)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(200.285929980183, 246.01446370563625)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(216.72831933566093, 213.9794232825915)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(233.17070869113888, 235.05573603594632)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(249.6130980466169, 215.39692276303742)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.05548740209485, 206.2185768428396)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.49787675757284, 123.95224888568009)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.94026611305077, 143.57335315540365)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(315.38265546852875, 168.4733151135227)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.8250448240067, 215.13630634962243)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(348.26743417948467, 206.70884297665555)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(364.7098235349627, 214.1317898967204)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(381.15221289044064, 217.5296548944749)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(397.5946022459186, 188.57012529528438)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.03699160139655, 87.05988897346614)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(430.47938095687454, 109.67609041458002)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(446.92177031235246, 111.23845323578439)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(463.36415966783045, 112.46759335598408)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.8065490233084, 86.948705029346)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(496.2489383787864, 104.65089463413118)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.6913277342644, 141.45074107109903)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(529.1337170897423, 113.91193616573801)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.5761064452203, 126.49555220343004)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(562.0184958006982, 123.06084750450916)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.4608851561763, 151.01700747243845)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(594.9032745116543, 142.17718263003883)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(611.3456638671322, 133.76143550486353)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(627.7880532226102, 143.96425211808148)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(644.2304425780882, 137.03933916000426)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(660.6728319335662, 135.1785861279468)"><circle r="2.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="td4f0d610b15e46f99fc4ef45b966c192" transform="translate(50.0,310.0)translate(0,10.0)"><line x1="2.3044257808812723" y1="0" x2="610.6728319335662" y2="0" style=""></line><g><g transform="translate(2.3044257808812723,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(166.72831933566093,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">50</text></g><g transform="translate(331.1522128904406,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">60</text></g><g transform="translate(495.5761064452203,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">70</text></g><g transform="translate(660.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">80</text></g></g><g transform="translate(330.0,22)"><text x="-55.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Internal node index</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t107572d0aa2946d8948c0a4ce29fd6eb" transform="translate(50.0,310.0)rotate(-90.0)translate(0,-10.0)"><line x1="37.102759944292394" y1="0" x2="260.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(83.20359585905076,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(166.40719171810153,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(249.6107875771523,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(130.0,-22)"><text x="-12.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(380.0,42.0)"><text x="-174.64999999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional 95% intervals; simulated truth in salmon</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tdd29a4a5cf764e58953db38ae0a67076";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t3c0f8354ee874e3e86eab384ee6d8f2f";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t442abef7cc8446fc807ba0169e4444ff","data","plot data",["x", "y0"],[[40.0, 40.0], [2.771992078970432, 3.822693086479407]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tad19509e8c954e12a26271c8d35e59b4","data","plot data",["x", "y0"],[[41.0, 41.0], [2.138928669199537, 4.462005225007598]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7e35cba0361944578dd52e7b9713e7c1","data","plot data",["x", "y0"],[[42.0, 42.0], [3.7272022586935334, 5.84322226353179]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t949f2c2406874bdcbff3602e85c43c77","data","plot data",["x", "y0"],[[43.0, 43.0], [3.9104887925078695, 4.356277649034522]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4199e0f0279b49ac897a1e0c3092802d","data","plot data",["x", "y0"],[[44.0, 44.0], [4.439277225466777, 4.611931219023277]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t06403c2df4c245d99df9e2a023f7509a","data","plot data",["x", "y0"],[[45.0, 45.0], [4.001849381463201, 5.204060461288574]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta2d80e1da4aa49dbaa8a5f1b009b54f1","data","plot data",["x", "y0"],[[46.0, 46.0], [3.648756288064597, 5.239487703674682]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7c56c9b84722459aaea3b8eb48152b32","data","plot data",["x", "y0"],[[47.0, 47.0], [3.3064064419457893, 5.602664918340791]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t506ba1e314ac4051bfc9d2360d8c9832","data","plot data",["x", "y0"],[[48.0, 48.0], [1.1148184030154633, 2.8419044202743855]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf254f0c8fe4446cbad10a96cf602f116","data","plot data",["x", "y0"],[[49.0, 49.0], [1.2082522022701367, 3.8662094404006186]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t260ecc95e7154e34b828a816e5eb3abc","data","plot data",["x", "y0"],[[50.0, 50.0], [2.2620872833060046, 4.827220916275075]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9fc3d6572c8d4d5ab3fbd01ae648a590","data","plot data",["x", "y0"],[[51.0, 51.0], [2.0769819213566896, 2.417611290193057]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb65567d489d1487bb6d9b1de9b65806d","data","plot data",["x", "y0"],[[52.0, 52.0], [2.2779330823755157, 2.914158091843571]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t341b874acd98425fbbc0c04cfdb892b0","data","plot data",["x", "y0"],[[53.0, 53.0], [1.7265436040461464, 4.595444176922928]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t583cc8ca726541e2afddf50b915fd528","data","plot data",["x", "y0"],[[54.0, 54.0], [4.807272534574662, 5.9033959190357015]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta0c053595e4c49a9ba2073e3669cf1b4","data","plot data",["x", "y0"],[[55.0, 55.0], [4.122232072581636, 6.1068269307844]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbe806c68e2f848b2b07fe45abbc6090a","data","plot data",["x", "y0"],[[56.0, 56.0], [3.211774502013531, 5.710725795053467]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t69e5bb04a9f1431582fc981db7d557c1","data","plot data",["x", "y0"],[[57.0, 57.0], [2.544179683829301, 4.899124087620089]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3fa139bd8c5f45919e94d11dd7a4e731","data","plot data",["x", "y0"],[[58.0, 58.0], [2.575655918375635, 4.863889700124162]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7e153c9e6cbf4f0aac511a65c64cc86c","data","plot data",["x", "y0"],[[59.0, 59.0], [2.7082477763858224, 4.915266954360295]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tafc40df9b0d041f7b1e72e77908ebd3b","data","plot data",["x", "y0"],[[60.0, 60.0], [2.713427551988596, 4.92568807787662]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcf9664ce5cbb45b6a466620d94e3e64c","data","plot data",["x", "y0"],[[61.0, 61.0], [2.7703165503299525, 5.184873556958919]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t87d6ba8c942e434595bede374f277136","data","plot data",["x", "y0"],[[62.0, 62.0], [5.762866155670992, 7.105208496702203]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t66ac905dc244405e954d2fa78fa23f7d","data","plot data",["x", "y0"],[[63.0, 63.0], [5.557576984811995, 7.690475079135949]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t53ef58b0ff204073960903954cc14235","data","plot data",["x", "y0"],[[64.0, 64.0], [5.478583676976189, 7.812162362563251]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t784b893df84a4782b9b0860dda003a6b","data","plot data",["x", "y0"],[[65.0, 65.0], [5.0065080244959, 7.721412313728764]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t24eebef6edd046e2bc44db570c0ad6aa","data","plot data",["x", "y0"],[[66.0, 66.0], [5.2883238803766925, 7.621116280288879]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t24f5e2ce52ab4182b78777161bbca365","data","plot data",["x", "y0"],[[67.0, 67.0], [5.20866722437789, 7.520107640961659]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t89bbc8593af341a4bd04e4c0b9f7c85c","data","plot data",["x", "y0"],[[68.0, 68.0], [4.114813714552221, 6.6711373706688155]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta070e11364404221acdaf603ad8c6b8a","data","plot data",["x", "y0"],[[69.0, 69.0], [4.791238633858885, 7.09694079925745]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcb22305c06be4b4089b36e78e81f994b","data","plot data",["x", "y0"],[[70.0, 70.0], [4.832158344172261, 7.118889644083009]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t187f06b5e2844283b10c64777fa47093","data","plot data",["x", "y0"],[[71.0, 71.0], [4.675516352630378, 7.2700820882872765]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tfb5df61fdb3041c4b53f709475e18ea4","data","plot data",["x", "y0"],[[72.0, 72.0], [3.937897114533335, 5.935481996698107]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2cba1cc01c264cb4a3335c4430f9aff3","data","plot data",["x", "y0"],[[73.0, 73.0], [4.879973721317734, 5.169004297825284]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta8eefd25892646a088d30eb989eb7e84","data","plot data",["x", "y0"],[[74.0, 74.0], [5.2302637401305825, 5.373786321721835]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t663a0579c3384754b0bf945717c80dc7","data","plot data",["x", "y0"],[[75.0, 75.0], [4.922538888020158, 5.262342479079834]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2069d4e6e14c40cda67764c6c0ac431c","data","plot data",["x", "y0"],[[76.0, 76.0], [4.8795704919507195, 5.107888268216751]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t332a51cf0685479fa25c55173a5f2cbb","data","plot data",["x", "y0"],[[77.0, 77.0], [4.870620616441201, 5.262223063563425]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7fac3bc45a214c05b34432a1658c499b","data","point",["x", "y0"],[[40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0], [3.2973425827249194, 3.3004669471035677, 4.785212261112662, 4.133383220771195, 4.525604222245027, 4.602954921375887, 4.444121995869639, 4.45453568014329, 1.9783614116449244, 2.5372308213353776, 3.54465409979054, 2.2472966057748733, 2.5960455871095434, 3.1609938904845376, 5.355334226805182, 5.114529501683018, 4.461250148533499, 3.7216518857246954, 3.719772809249898, 3.8117573653730585, 3.819557814932608, 3.9775950536444356, 6.434037326186598, 6.624026031973972, 6.64537301976972, 6.363960169112332, 6.454720080332786, 6.3643874326697745, 5.392975542610518, 5.944089716558167, 5.975523994127635, 5.972799220458827, 4.936689555615721, 5.024489009571509, 5.302025030926209, 5.092440683549996, 4.993729380083735, 5.066421840002313]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0f1d5d7588594b2a9197818a93aefde5","data","point",["x", "y0"],[[40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0], [3.725758394306761, 3.708305641915111, 5.495086015198865, 4.131634265586166, 4.499415529160038, 4.495109611803904, 4.344228939521592, 5.538856263606389, 2.709985201742403, 1.922559224566359, 2.885108982551368, 2.251833685499945, 2.842517689897167, 3.1182974150831497, 5.590135534210866, 5.00058456387293, 4.252420926801875, 2.8503483734969617, 3.1035664972437784, 2.880530856673642, 2.778435960333147, 3.6485765263805794, 6.698632094104462, 6.0190881030182375, 5.972144133677926, 5.935212432965078, 6.701972813425911, 6.170079046635676, 5.064362218624185, 5.891814584745853, 5.513717463228142, 5.616919273902868, 4.776926732736504, 5.042534990142065, 5.295401078388775, 4.988839309396789, 5.196910633916471, 5.252820267774412]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td4f0d610b15e46f99fc4ef45b966c192",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80.0, "min": 39.85984848484849}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 660.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t107572d0aa2946d8948c0a4ce29fd6eb",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.812162362563251, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 260.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


These normal intervals describe the conditional Gaussian distribution **at the fitted rates and root**. They exclude uncertainty in those estimates, in the regime history, and in the phylogeny. Consequently, repeated-data coverage can be lower than 95%, even when the conditional equations are correct. The validation section below measures that distinction rather than treating every missed simulated ancestor as a numerical defect.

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

# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = ou_tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='Observed OU trait in supplied regimes',
    edge_colors=["salmon" if r == "high" else "darkcyan" for r in ou_regime],
)
trait_mark = ou_tree.annotate.add_node_markers(
    axes, color=('shape', ou_map), size=9,
    mask=(True, False, False),
)
trait_scale = ou_tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
```


<div class="toyplot" id="tf9230f0923844f348069ed44dc3bad08" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t32102bc50984470092cddf2f2af462d6"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t0ab338e889304e32a5263ba46d3cf928-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="tf7f6d76b2bdd456a8816876fb29b97ba"><clipPath id="t082d727488524e3ebd091850bb2d576f"><rect x="34.99399287689261" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#t082d727488524e3ebd091850bb2d576f)"></g><g class="toyplot-coordinates-Axis" id="t627a8b0f5614406391fe402b368a9c76" transform="translate(34.99399287689261,340.0)rotate(-90.0)"><line x1="29.40966844857806" y1="0" x2="260.4405369752832" y2="0" style=""></line><g><line x1="29.40966844857806" y1="0" x2="29.40966844857806" y2="5.0" style=""></line><line x1="106.41995795747977" y1="0" x2="106.41995795747977" y2="5.0" style=""></line><line x1="183.43024746638147" y1="0" x2="183.43024746638147" y2="5.0" style=""></line><line x1="260.4405369752832" y1="0" x2="260.4405369752832" y2="5.0" style=""></line></g><g><g transform="translate(29.40966844857806,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(106.41995795747977,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(183.43024746638147,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.4405369752832,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t9bd216e4e25a421b845e18404612d2fd"><clipPath id="t2064851be3a040b6a77a572a5e5f64aa"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#t2064851be3a040b6a77a572a5e5f64aa)"><g class="toytree-mark-Toytree" id="tf821967f271440a29f5a381a6ae48d31"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 73.0 145.6 L 56.0 145.6 L 56.0 310.6" id="26,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 90.0 178.6 L 75.4 178.6 L 75.4 310.6" id="25,1" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 104.6 211.6 L 94.9 211.6 L 94.9 310.6" id="24,2" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 104.6 211.6 L 114.3 211.6 L 114.3 310.6" id="24,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 103.4 112.6 L 133.7 112.6 L 133.7 310.6" id="27,4" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 181.1 178.6 L 153.2 178.6 L 153.2 310.6" id="31,5" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 187.2 244.6 L 172.6 244.6 L 172.6 310.6" id="29,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 201.8 277.6 L 192.1 277.6 L 192.1 310.6" id="28,7" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 201.8 277.6 L 211.5 277.6 L 211.5 310.6" id="28,8" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 209.1 211.6 L 230.9 211.6 L 230.9 310.6" id="30,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 260.1 211.6 L 250.4 211.6 L 250.4 310.6" id="32,10" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 260.1 211.6 L 269.8 211.6 L 269.8 310.6" id="32,11" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 299.0 277.6 L 289.2 277.6 L 289.2 310.6" id="33,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.0 277.6 L 308.7 277.6 L 308.7 310.6" id="33,13" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 337.8 277.6 L 328.1 277.6 L 328.1 310.6" id="34,14" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 337.8 277.6 L 347.6 277.6 L 347.6 310.6" id="34,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 376.7 277.6 L 367.0 277.6 L 367.0 310.6" id="36,16" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 376.7 277.6 L 386.4 277.6 L 386.4 310.6" id="36,17" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 391.3 244.6 L 405.9 244.6 L 405.9 310.6" id="37,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 435.0 211.6 L 425.3 211.6 L 425.3 310.6" id="41,19" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 435.0 211.6 L 444.7 211.6 L 444.7 310.6" id="41,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 449.6 178.6 L 464.2 178.6 L 464.2 310.6" id="42,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 493.3 178.6 L 483.6 178.6 L 483.6 310.6" id="43,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 493.3 178.6 L 503.1 178.6 L 503.1 310.6" id="43,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 90.0 178.6 L 104.6 178.6 L 104.6 211.6" id="25,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 73.0 145.6 L 90.0 145.6 L 90.0 178.6" id="26,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 103.4 112.6 L 73.0 112.6 L 73.0 145.6" id="27,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 230.6 79.6 L 103.4 79.6 L 103.4 112.6" id="46,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 187.2 244.6 L 201.8 244.6 L 201.8 277.6" id="29,28" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 209.1 211.6 L 187.2 211.6 L 187.2 244.6" id="30,29" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 181.1 178.6 L 209.1 178.6 L 209.1 211.6" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.3 145.6 L 181.1 145.6 L 181.1 178.6" id="40,31" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 307.5 178.6 L 260.1 178.6 L 260.1 211.6" id="39,32" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 318.4 244.6 L 299.0 244.6 L 299.0 277.6" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 318.4 244.6 L 337.8 244.6 L 337.8 277.6" id="35,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 354.8 211.6 L 318.4 211.6 L 318.4 244.6" id="38,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 391.3 244.6 L 376.7 244.6 L 376.7 277.6" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 354.8 211.6 L 391.3 211.6 L 391.3 244.6" id="38,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 307.5 178.6 L 354.8 178.6 L 354.8 211.6" id="39,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 244.3 145.6 L 307.5 145.6 L 307.5 178.6" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 357.9 112.6 L 244.3 112.6 L 244.3 145.6" id="45,40" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 449.6 178.6 L 435.0 178.6 L 435.0 211.6" id="42,41" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 471.5 145.6 L 449.6 145.6 L 449.6 178.6" id="44,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 471.5 145.6 L 493.3 145.6 L 493.3 178.6" id="44,43" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 357.9 112.6 L 471.5 112.6 L 471.5 145.6" id="45,44" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 230.6 79.6 L 357.9 79.6 L 357.9 112.6" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.994,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(75.4317,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(94.8694,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(114.307,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(133.745,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(153.183,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(172.62,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(192.058,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(211.496,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(230.933,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(250.371,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(269.809,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(289.246,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(308.684,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(328.122,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(347.56,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(366.997,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(386.435,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(405.873,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(425.31,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(444.748,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(464.186,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(483.623,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(503.061,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-Annotation-Markers" id="t090e53a19bd24860a38cf9a57bab71f8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(96.4%,68.8%,56.1%);fill-opacity:1.0" transform="translate(55.994,310.59)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(64.4%,80.9%,89.1%);fill-opacity:1.0" transform="translate(75.4317,310.59)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(38.0%,65.1%,80.5%);fill-opacity:1.0" transform="translate(94.8694,310.59)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(79.6%,29.0%,26.1%);fill-opacity:1.0" transform="translate(114.307,310.59)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(20.0%,49.4%,72.2%);fill-opacity:1.0" transform="translate(133.745,310.59)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(2.7%,20.3%,40.0%);fill-opacity:1.0" transform="translate(153.183,310.59)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0" transform="translate(172.62,310.59)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(42.2%,67.7%,81.9%);fill-opacity:1.0" transform="translate(192.058,310.59)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(28.4%,59.0%,77.2%);fill-opacity:1.0" transform="translate(211.496,310.59)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(230.933,310.59)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(250.371,310.59)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(45.7%,69.9%,83.1%);fill-opacity:1.0" transform="translate(269.809,310.59)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(61.1%,6.6%,15.5%);fill-opacity:1.0" transform="translate(289.246,310.59)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(97.7%,76.6%,66.1%);fill-opacity:1.0" transform="translate(308.684,310.59)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(24.3%,55.0%,75.1%);fill-opacity:1.0" transform="translate(328.122,310.59)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(81.0%,89.3%,93.8%);fill-opacity:1.0" transform="translate(347.56,310.59)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(66.7%,82.0%,89.7%);fill-opacity:1.0" transform="translate(366.997,310.59)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(57.0%,77.1%,87.0%);fill-opacity:1.0" transform="translate(386.435,310.59)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(99.1%,85.1%,77.0%);fill-opacity:1.0" transform="translate(405.873,310.59)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(10.5%,35.3%,60.9%);fill-opacity:1.0" transform="translate(425.31,310.59)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(15.7%,43.6%,69.3%);fill-opacity:1.0" transform="translate(444.748,310.59)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(96.7%,70.6%,58.5%);fill-opacity:1.0" transform="translate(464.186,310.59)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(18.1%,46.9%,71.0%);fill-opacity:1.0" transform="translate(483.623,310.59)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(19.3%,48.4%,71.8%);fill-opacity:1.0" transform="translate(503.061,310.59)"><circle r="4.5"></circle></g></g><g id="t0ab338e889304e32a5263ba46d3cf928" class="toytree-Annotation-ColorScale" transform="translate(548.0731511996412,79.55946302471682)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t0ab338e889304e32a5263ba46d3cf928-gradient-0)" x="0" y="0.0" width="12.0" height="231.03086852670515"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="231.03086852670515" x2="17.0" y2="231.03086852670515"></line><g transform="translate(17.0,231.03086852670515)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.616</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.27315139502883" x2="17.0" y2="173.27315139502883"></line><g transform="translate(17.0,173.27315139502883)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.522</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.51543426335252" x2="17.0" y2="115.51543426335252"></line><g transform="translate(17.0,115.51543426335252)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.429</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.75771713167626" x2="17.0" y2="57.75771713167626"></line><g transform="translate(17.0,57.75771713167626)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5.335</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.242</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-127.596" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed OU trait in supplied regimes</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t32102bc50984470092cddf2f2af462d6";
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
        })(modules["toyplot.coordinates.Axis"],"t627a8b0f5614406391fe402b368a9c76",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.383837837946318, "min": -0.3818927137675358}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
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



The optima describe long-term expectations within regimes, not the value assigned to every ancestor on those branches. The conditional ancestor combines inherited history, attraction, and descendant evidence. A short half-life erases older deviations more rapidly. Reuse the fitted process to inspect these ancestral values:


```python
ou_ancestral = ou_tree.pcm.infer_ancestral_states_continuous_regime_ml(
    ou_observed, "habitat", model_fit=ou_fit, inplace=True,
)
# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = ou_tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='OU ancestral means',
    edge_colors=["salmon" if r == "high" else "darkcyan" for r in ou_regime],
)
trait_mark = ou_tree.annotate.add_node_markers(
    axes, color=('shape_anc', ou_map), size=9,
    mask=False,
)
trait_scale = ou_tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
```


<div class="toyplot" id="tc60c9c9667024d7993dc0c06c4394130" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7a82556821ed4a708f7bf017221ce551"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t5ca47a92ead0485284a36b0b9cb7ff0e-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t8026987da5cf4572b338391cc7dbc7b6"><clipPath id="t3636b44f959c44f6912d907430b30b0b"><rect x="34.99399287689261" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#t3636b44f959c44f6912d907430b30b0b)"></g><g class="toyplot-coordinates-Axis" id="t9377abd7f3744af7a7602672964a6f1a" transform="translate(34.99399287689261,340.0)rotate(-90.0)"><line x1="29.40966844857806" y1="0" x2="260.4405369752832" y2="0" style=""></line><g><line x1="29.40966844857806" y1="0" x2="29.40966844857806" y2="5.0" style=""></line><line x1="106.41995795747977" y1="0" x2="106.41995795747977" y2="5.0" style=""></line><line x1="183.43024746638147" y1="0" x2="183.43024746638147" y2="5.0" style=""></line><line x1="260.4405369752832" y1="0" x2="260.4405369752832" y2="5.0" style=""></line></g><g><g transform="translate(29.40966844857806,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(106.41995795747977,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(183.43024746638147,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.4405369752832,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta041d6406b3c4f4892373eeea99c4019"><clipPath id="tfaf589d5bd0a4b10b360973c3e9f1799"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#tfaf589d5bd0a4b10b360973c3e9f1799)"><g class="toytree-mark-Toytree" id="t3e2f216f4a3f4386ac57bb34a5c6a3ad"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 73.0 145.6 L 56.0 145.6 L 56.0 310.6" id="26,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 90.0 178.6 L 75.4 178.6 L 75.4 310.6" id="25,1" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 104.6 211.6 L 94.9 211.6 L 94.9 310.6" id="24,2" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 104.6 211.6 L 114.3 211.6 L 114.3 310.6" id="24,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 103.4 112.6 L 133.7 112.6 L 133.7 310.6" id="27,4" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 181.1 178.6 L 153.2 178.6 L 153.2 310.6" id="31,5" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 187.2 244.6 L 172.6 244.6 L 172.6 310.6" id="29,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 201.8 277.6 L 192.1 277.6 L 192.1 310.6" id="28,7" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 201.8 277.6 L 211.5 277.6 L 211.5 310.6" id="28,8" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 209.1 211.6 L 230.9 211.6 L 230.9 310.6" id="30,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 260.1 211.6 L 250.4 211.6 L 250.4 310.6" id="32,10" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 260.1 211.6 L 269.8 211.6 L 269.8 310.6" id="32,11" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 299.0 277.6 L 289.2 277.6 L 289.2 310.6" id="33,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.0 277.6 L 308.7 277.6 L 308.7 310.6" id="33,13" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 337.8 277.6 L 328.1 277.6 L 328.1 310.6" id="34,14" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 337.8 277.6 L 347.6 277.6 L 347.6 310.6" id="34,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 376.7 277.6 L 367.0 277.6 L 367.0 310.6" id="36,16" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 376.7 277.6 L 386.4 277.6 L 386.4 310.6" id="36,17" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 391.3 244.6 L 405.9 244.6 L 405.9 310.6" id="37,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 435.0 211.6 L 425.3 211.6 L 425.3 310.6" id="41,19" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 435.0 211.6 L 444.7 211.6 L 444.7 310.6" id="41,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 449.6 178.6 L 464.2 178.6 L 464.2 310.6" id="42,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 493.3 178.6 L 483.6 178.6 L 483.6 310.6" id="43,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 493.3 178.6 L 503.1 178.6 L 503.1 310.6" id="43,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 90.0 178.6 L 104.6 178.6 L 104.6 211.6" id="25,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 73.0 145.6 L 90.0 145.6 L 90.0 178.6" id="26,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 103.4 112.6 L 73.0 112.6 L 73.0 145.6" id="27,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 230.6 79.6 L 103.4 79.6 L 103.4 112.6" id="46,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 187.2 244.6 L 201.8 244.6 L 201.8 277.6" id="29,28" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 209.1 211.6 L 187.2 211.6 L 187.2 244.6" id="30,29" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 181.1 178.6 L 209.1 178.6 L 209.1 211.6" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.3 145.6 L 181.1 145.6 L 181.1 178.6" id="40,31" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 307.5 178.6 L 260.1 178.6 L 260.1 211.6" id="39,32" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 318.4 244.6 L 299.0 244.6 L 299.0 277.6" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 318.4 244.6 L 337.8 244.6 L 337.8 277.6" id="35,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 354.8 211.6 L 318.4 211.6 L 318.4 244.6" id="38,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 391.3 244.6 L 376.7 244.6 L 376.7 277.6" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 354.8 211.6 L 391.3 211.6 L 391.3 244.6" id="38,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 307.5 178.6 L 354.8 178.6 L 354.8 211.6" id="39,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 244.3 145.6 L 307.5 145.6 L 307.5 178.6" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 357.9 112.6 L 244.3 112.6 L 244.3 145.6" id="45,40" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 449.6 178.6 L 435.0 178.6 L 435.0 211.6" id="42,41" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 471.5 145.6 L 449.6 145.6 L 449.6 178.6" id="44,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 471.5 145.6 L 493.3 145.6 L 493.3 178.6" id="44,43" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 357.9 112.6 L 471.5 112.6 L 471.5 145.6" id="45,44" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 230.6 79.6 L 357.9 79.6 L 357.9 112.6" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.994,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(75.4317,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(94.8694,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(114.307,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(133.745,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(153.183,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(172.62,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(192.058,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(211.496,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(230.933,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(250.371,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(269.809,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(289.246,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(308.684,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(328.122,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(347.56,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(366.997,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(386.435,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(405.873,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(425.31,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(444.748,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(464.186,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(483.623,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(503.061,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-Annotation-Markers" id="tb2336f783c934a119dc543a90a56b8e1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(96.4%,68.8%,56.1%);fill-opacity:1.0" transform="translate(55.994,310.59)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(64.4%,80.9%,89.1%);fill-opacity:1.0" transform="translate(75.4317,310.59)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(38.0%,65.1%,80.5%);fill-opacity:1.0" transform="translate(94.8694,310.59)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(79.6%,29.0%,26.1%);fill-opacity:1.0" transform="translate(114.307,310.59)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(20.0%,49.4%,72.2%);fill-opacity:1.0" transform="translate(133.745,310.59)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(2.7%,20.3%,40.0%);fill-opacity:1.0" transform="translate(153.183,310.59)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0" transform="translate(172.62,310.59)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(42.2%,67.7%,81.9%);fill-opacity:1.0" transform="translate(192.058,310.59)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(28.4%,59.0%,77.2%);fill-opacity:1.0" transform="translate(211.496,310.59)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(230.933,310.59)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(250.371,310.59)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(45.7%,69.9%,83.1%);fill-opacity:1.0" transform="translate(269.809,310.59)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(61.1%,6.6%,15.5%);fill-opacity:1.0" transform="translate(289.246,310.59)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(97.7%,76.6%,66.1%);fill-opacity:1.0" transform="translate(308.684,310.59)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(24.3%,55.0%,75.1%);fill-opacity:1.0" transform="translate(328.122,310.59)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(81.0%,89.3%,93.8%);fill-opacity:1.0" transform="translate(347.56,310.59)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(66.7%,82.0%,89.7%);fill-opacity:1.0" transform="translate(366.997,310.59)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(57.0%,77.1%,87.0%);fill-opacity:1.0" transform="translate(386.435,310.59)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(99.1%,85.1%,77.0%);fill-opacity:1.0" transform="translate(405.873,310.59)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(10.5%,35.3%,60.9%);fill-opacity:1.0" transform="translate(425.31,310.59)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(15.7%,43.6%,69.3%);fill-opacity:1.0" transform="translate(444.748,310.59)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(96.7%,70.6%,58.5%);fill-opacity:1.0" transform="translate(464.186,310.59)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(18.1%,46.9%,71.0%);fill-opacity:1.0" transform="translate(483.623,310.59)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(19.3%,48.4%,71.8%);fill-opacity:1.0" transform="translate(503.061,310.59)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(97.2%,95.2%,94.0%);fill-opacity:1.0" transform="translate(104.588,211.577)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(44.2%,69.0%,82.6%);fill-opacity:1.0" transform="translate(90.01,178.573)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(60.6%,79.0%,88.0%);fill-opacity:1.0" transform="translate(73.002,145.568)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(87.0%,92.2%,95.1%);fill-opacity:1.0" transform="translate(103.373,112.564)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(48.6%,71.8%,84.1%);fill-opacity:1.0" transform="translate(201.777,277.586)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(67.3%,82.3%,89.9%);fill-opacity:1.0" transform="translate(187.198,244.582)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(97.2%,95.3%,94.2%);fill-opacity:1.0" transform="translate(209.066,211.577)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(37.8%,65.0%,80.4%);fill-opacity:1.0" transform="translate(181.124,178.573)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(72.2%,84.8%,91.3%);fill-opacity:1.0" transform="translate(260.09,211.577)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(90.9%,53.6%,42.5%);fill-opacity:1.0" transform="translate(298.965,277.586)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(31.9%,61.2%,78.4%);fill-opacity:1.0" transform="translate(337.841,277.586)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(72.8%,85.1%,91.5%);fill-opacity:1.0" transform="translate(318.403,244.582)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(94.7%,95.8%,96.5%);fill-opacity:1.0" transform="translate(376.716,277.586)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(45.9%,70.1%,83.2%);fill-opacity:1.0" transform="translate(391.294,244.582)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(82.1%,89.9%,94.2%);fill-opacity:1.0" transform="translate(354.849,211.577)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(97.9%,91.9%,88.4%);fill-opacity:1.0" transform="translate(307.469,178.573)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(59.8%,78.5%,87.8%);fill-opacity:1.0" transform="translate(244.297,145.568)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(64.2%,80.8%,89.1%);fill-opacity:1.0" transform="translate(435.029,211.577)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(96.9%,96.7%,96.5%);fill-opacity:1.0" transform="translate(449.607,178.573)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(33.9%,62.4%,79.1%);fill-opacity:1.0" transform="translate(493.342,178.573)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(54.4%,75.4%,86.1%);fill-opacity:1.0" transform="translate(471.475,145.568)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0" transform="translate(357.886,112.564)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(17.0%,45.4%,70.2%);fill-opacity:1.0" transform="translate(230.63,79.5595)"><circle r="4.5"></circle></g></g><g id="t5ca47a92ead0485284a36b0b9cb7ff0e" class="toytree-Annotation-ColorScale" transform="translate(548.0731511996412,79.55946302471682)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t5ca47a92ead0485284a36b0b9cb7ff0e-gradient-0)" x="0" y="0.0" width="12.0" height="231.03086852670515"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="231.03086852670515" x2="17.0" y2="231.03086852670515"></line><g transform="translate(17.0,231.03086852670515)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.616</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.27315139502883" x2="17.0" y2="173.27315139502883"></line><g transform="translate(17.0,173.27315139502883)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.522</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.51543426335252" x2="17.0" y2="115.51543426335252"></line><g transform="translate(17.0,115.51543426335252)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.429</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.75771713167626" x2="17.0" y2="57.75771713167626"></line><g transform="translate(17.0,57.75771713167626)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5.335</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.242</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-67.30499999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU ancestral means</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t7a82556821ed4a708f7bf017221ce551";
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
        })(modules["toyplot.coordinates.Axis"],"t9377abd7f3744af7a7602672964a6f1a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.383837837946318, "min": -0.3818927137675358}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Known measurement error and a known root

An observed species mean can be noisy even when the evolutionary model is appropriate. `y_stderr` accepts complete, identity-labeled **standard errors**, in trait units. Their squares are added to the tip covariance. A within-species standard deviation is not automatically the standard error of a species mean; use the quantity appropriate to how your observations were measured.

For a small illustration, add known measurement error to the BM tips. The drawing shows the noisy observations on the same color scale used above. We fix the root to its known generating value here to isolate the distinction between observed measurements and latent tip states. In an empirical analysis, fix a root only when that assumption is justified.


```python
error = pd.Series(0.35, index=observed.index, name="size_se")
noisy = (observed + np.random.default_rng(621).normal(0.0, error)).rename("noisy")
tree.set_node_data("noisy", noisy, inplace=True)

# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='Noisy measurements supplied to inference',
    edge_colors=edge_colors,
)
trait_mark = tree.annotate.add_node_markers(
    axes, color=('noisy', trait_map), size=9,
    mask=(True, False, False),
)
trait_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
```


<div class="toyplot" id="tae7ba21190ef4c279d92aff8ec7ec4ac" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t19443042880e4dcd91b61686a59a0625"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="tfd18be26f7b94228bc2550e642719420-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t69cbb3316ba84f2a88749cbcbe72d464"><clipPath id="tf9d66e4c16fd4129bba646469784cb67"><rect x="34.992393778822205" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#tf9d66e4c16fd4129bba646469784cb67)"></g><g class="toyplot-coordinates-Axis" id="t5acb88a9ef28452eae2e61e353534789" transform="translate(34.992393778822205,340.0)rotate(-90.0)"><line x1="29.40966844857806" y1="0" x2="260.4405369752832" y2="0" style=""></line><g><line x1="29.40966844857806" y1="0" x2="29.40966844857806" y2="5.0" style=""></line><line x1="106.41995795747975" y1="0" x2="106.41995795747975" y2="5.0" style=""></line><line x1="183.43024746638147" y1="0" x2="183.43024746638147" y2="5.0" style=""></line><line x1="260.4405369752831" y1="0" x2="260.4405369752831" y2="5.0" style=""></line></g><g><g transform="translate(29.40966844857806,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(106.41995795747975,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(183.43024746638147,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(260.4405369752831,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tc37d9efd07244bdab39a4bc575e22876"><clipPath id="t013b99063cd1476fac89ad724fefc763"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#t013b99063cd1476fac89ad724fefc763)"><g class="toytree-mark-Toytree" id="t7347d27072e6435392c412dc927e8b31"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 61.6 302.7 L 56.0 302.7 L 56.0 310.6" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 61.6 302.7 L 67.3 302.7 L 67.3 310.6" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 70.1 266.5 L 78.6 266.5 L 78.6 310.6" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 147.4 160.8 L 89.9 160.8 L 89.9 310.6" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 106.8 267.5 L 101.2 267.5 L 101.2 310.6" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 106.8 267.5 L 112.5 267.5 L 112.5 310.6" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 129.4 309.2 L 123.8 309.2 L 123.8 310.6" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 129.4 309.2 L 135.0 309.2 L 135.0 310.6" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 152.0 310.4 L 146.3 310.4 L 146.3 310.6" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 152.0 310.4 L 157.6 310.4 L 157.6 310.6" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.5 298.7 L 168.9 298.7 L 168.9 310.6" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 185.9 287.9 L 180.2 287.9 L 180.2 310.6" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 185.9 287.9 L 191.5 287.9 L 191.5 310.6" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 194.3 232.8 L 202.8 232.8 L 202.8 310.6" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 224.0 215.5 L 214.1 215.5 L 214.1 310.6" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 233.9 307.6 L 225.4 307.6 L 225.4 310.6" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 242.3 309.7 L 236.7 309.7 L 236.7 310.6" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 242.3 309.7 L 248.0 309.7 L 248.0 310.6" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 275.5 172.0 L 259.3 172.0 L 259.3 310.6" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 279.0 275.1 L 270.6 275.1 L 270.6 310.6" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 287.5 301.7 L 281.9 301.7 L 281.9 310.6" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 287.5 301.7 L 293.1 301.7 L 293.1 310.6" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 291.7 245.4 L 304.4 245.4 L 304.4 310.6" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 333.4 203.2 L 315.7 203.2 L 315.7 310.6" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.7 297.0 L 327.0 297.0 L 327.0 310.6" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.7 297.0 L 338.3 297.0 L 338.3 310.6" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 341.1 263.1 L 349.6 263.1 L 349.6 310.6" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 351.0 247.3 L 360.9 247.3 L 360.9 310.6" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 377.8 234.4 L 372.2 234.4 L 372.2 310.6" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 377.8 234.4 L 383.5 234.4 L 383.5 310.6" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 386.3 230.5 L 394.8 230.5 L 394.8 310.6" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 411.7 234.0 L 406.1 234.0 L 406.1 310.6" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 411.7 234.0 L 417.4 234.0 L 417.4 310.6" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 420.2 206.4 L 428.7 206.4 L 428.7 310.6" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 445.6 283.6 L 440.0 283.6 L 440.0 310.6" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 445.6 283.6 L 451.3 283.6 L 451.3 310.6" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 468.2 305.2 L 462.5 305.2 L 462.5 310.6" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 468.2 305.2 L 473.8 305.2 L 473.8 310.6" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 490.8 296.4 L 485.1 296.4 L 485.1 310.6" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 490.8 296.4 L 496.4 296.4 L 496.4 310.6" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 70.1 266.5 L 61.6 266.5 L 61.6 302.7" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.8 149.0 L 70.1 149.0 L 70.1 266.5" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 125.9 247.7 L 106.8 247.7 L 106.8 267.5" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 144.9 287.3 L 129.4 287.3 L 129.4 309.2" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.5 298.7 L 152.0 298.7 L 152.0 310.4" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 144.9 287.3 L 160.5 287.3 L 160.5 298.7" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 125.9 247.7 L 144.9 247.7 L 144.9 287.3" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.1 192.4 L 125.9 192.4 L 125.9 247.7" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 194.3 232.8 L 185.9 232.8 L 185.9 287.9" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.1 192.4 L 194.3 192.4 L 194.3 232.8" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 204.9 161.2 L 160.1 161.2 L 160.1 192.4" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 233.9 307.6 L 242.3 307.6 L 242.3 309.7" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 224.0 215.5 L 233.9 215.5 L 233.9 307.6" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 249.7 169.2 L 224.0 169.2 L 224.0 215.5" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 279.0 275.1 L 287.5 275.1 L 287.5 301.7" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 291.7 245.4 L 279.0 245.4 L 279.0 275.1" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 275.5 172.0 L 291.7 172.0 L 291.7 245.4" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 249.7 169.2 L 275.5 169.2 L 275.5 172.0" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 204.9 161.2 L 249.7 161.2 L 249.7 169.2" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 147.4 160.8 L 204.9 160.8 L 204.9 161.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.8 149.0 L 147.4 149.0 L 147.4 160.8" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 238.5 98.9 L 108.8 98.9 L 108.8 149.0" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 341.1 263.1 L 332.7 263.1 L 332.7 297.0" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 351.0 247.3 L 341.1 247.3 L 341.1 263.1" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 333.4 203.2 L 351.0 203.2 L 351.0 247.3" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 368.3 174.4 L 333.4 174.4 L 333.4 203.2" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 386.3 230.5 L 377.8 230.5 L 377.8 234.4" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 403.3 204.2 L 386.3 204.2 L 386.3 230.5" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 420.2 206.4 L 411.7 206.4 L 411.7 234.0" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 403.3 204.2 L 420.2 204.2 L 420.2 206.4" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 368.3 174.4 L 403.3 174.4 L 403.3 204.2" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 238.5 98.9 L 368.3 98.9 L 368.3 174.4" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 356.2 79.6 L 238.5 79.6 L 238.5 98.9" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 456.9 263.5 L 445.6 263.5 L 445.6 283.6" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 456.9 263.5 L 468.2 263.5 L 468.2 305.2" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.8 247.6 L 456.9 247.6 L 456.9 263.5" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.8 247.6 L 490.8 247.6 L 490.8 296.4" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 356.2 79.6 L 473.8 79.6 L 473.8 247.6" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9924,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(67.2855,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(78.5786,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(89.8717,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(101.165,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(112.458,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(123.751,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(135.044,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(146.337,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(157.63,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(168.923,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(180.217,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(191.51,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(202.803,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(214.096,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(225.389,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(236.682,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(247.975,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(259.268,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(270.561,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(281.854,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(293.148,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(304.441,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(315.734,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(327.027,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(338.32,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(349.613,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(360.906,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(372.199,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(383.492,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(394.786,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(406.079,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(417.372,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(428.665,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(439.958,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(451.251,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(462.544,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(473.837,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(485.13,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(496.423,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Markers" id="t62dbbfd6cb2545b5b40c643bb16d3638" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0" transform="translate(55.9924,310.59)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(58.0%,77.6%,87.3%);fill-opacity:1.0" transform="translate(67.2855,310.59)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0" transform="translate(78.5786,310.59)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0" transform="translate(89.8717,310.59)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0" transform="translate(101.165,310.59)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(97.7%,76.7%,66.4%);fill-opacity:1.0" transform="translate(112.458,310.59)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0" transform="translate(123.751,310.59)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0" transform="translate(135.044,310.59)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0" transform="translate(146.337,310.59)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(98.1%,91.2%,87.2%);fill-opacity:1.0" transform="translate(157.63,310.59)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0" transform="translate(168.923,310.59)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(70.5%,84.0%,90.9%);fill-opacity:1.0" transform="translate(180.217,310.59)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(8.2%,31.0%,54.9%);fill-opacity:1.0" transform="translate(191.51,310.59)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(11.8%,37.7%,64.3%);fill-opacity:1.0" transform="translate(202.803,310.59)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(34.7%,63.0%,79.4%);fill-opacity:1.0" transform="translate(214.096,310.59)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0" transform="translate(225.389,310.59)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0" transform="translate(236.682,310.59)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(29.6%,59.8%,77.6%);fill-opacity:1.0" transform="translate(247.975,310.59)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(34.0%,62.5%,79.1%);fill-opacity:1.0" transform="translate(259.268,310.59)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0" transform="translate(270.561,310.59)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0" transform="translate(281.854,310.59)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0" transform="translate(293.148,310.59)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0" transform="translate(304.441,310.59)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(71.9%,13.6%,18.8%);fill-opacity:1.0" transform="translate(315.734,310.59)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(91.1%,54.2%,42.9%);fill-opacity:1.0" transform="translate(327.027,310.59)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(91.9%,56.0%,44.3%);fill-opacity:1.0" transform="translate(338.32,310.59)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(67.6%,8.7%,16.5%);fill-opacity:1.0" transform="translate(349.613,310.59)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(53.3%,4.1%,14.2%);fill-opacity:1.0" transform="translate(360.906,310.59)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(372.199,310.59)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(83.3%,36.4%,29.6%);fill-opacity:1.0" transform="translate(383.492,310.59)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(85.4%,41.1%,32.8%);fill-opacity:1.0" transform="translate(394.786,310.59)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0" transform="translate(406.079,310.59)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(97.6%,93.3%,90.8%);fill-opacity:1.0" transform="translate(417.372,310.59)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(85.7%,41.7%,33.3%);fill-opacity:1.0" transform="translate(428.665,310.59)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(97.2%,95.3%,94.2%);fill-opacity:1.0" transform="translate(439.958,310.59)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(88.7%,93.0%,95.4%);fill-opacity:1.0" transform="translate(451.251,310.59)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(99.0%,84.3%,76.0%);fill-opacity:1.0" transform="translate(462.544,310.59)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0" transform="translate(473.837,310.59)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(98.4%,89.6%,84.4%);fill-opacity:1.0" transform="translate(485.13,310.59)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0" transform="translate(496.423,310.59)"><circle r="4.5"></circle></g></g><g id="tfd18be26f7b94228bc2550e642719420" class="toytree-Annotation-ColorScale" transform="translate(541.435470997651,79.55946302471682)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tfd18be26f7b94228bc2550e642719420-gradient-0)" x="0" y="0.0" width="12.0" height="231.03086852670515"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="231.03086852670515" x2="17.0" y2="231.03086852670515"></line><g transform="translate(17.0,231.03086852670515)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.7663</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.2731513950289" x2="17.0" y2="173.2731513950289"></line><g transform="translate(17.0,173.2731513950289)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.603</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.51543426335257" x2="17.0" y2="115.51543426335257"></line><g transform="translate(17.0,115.51543426335257)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.44</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.75771713167629" x2="17.0" y2="57.75771713167629"></line><g transform="translate(17.0,57.75771713167629)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6.277</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8.114</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-142.76500000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Noisy measurements supplied to inference</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t19443042880e4dcd91b61686a59a0625";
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
        })(modules["toyplot.coordinates.Axis"],"t5acb88a9ef28452eae2e61e353534789",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.3838378379463183, "min": -0.38189271376753586}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
noisy_rec = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    noisy, "regime", model="BM", y_stderr=error, root_state=5.0,
    nstarts=10, seed=622,
)
tip_check = noisy_rec["data"].iloc[:tree.ntips].copy()
tip_check["measurement"] = noisy
tip_check.head(8)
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
      <th>noisy_anc</th>
      <th>noisy_anc_var</th>
      <th>measurement</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>3.551040</td>
      <td>0.087802</td>
      <td>3.725239</td>
    </tr>
    <tr>
      <th>1</th>
      <td>3.195763</td>
      <td>0.087802</td>
      <td>2.991828</td>
    </tr>
    <tr>
      <th>2</th>
      <td>3.474358</td>
      <td>0.110551</td>
      <td>3.466548</td>
    </tr>
    <tr>
      <th>3</th>
      <td>4.895818</td>
      <td>0.116688</td>
      <td>4.952862</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4.315822</td>
      <td>0.109185</td>
      <td>4.262741</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5.344286</td>
      <td>0.109185</td>
      <td>5.491977</td>
    </tr>
    <tr>
      <th>6</th>
      <td>3.979406</td>
      <td>0.063791</td>
      <td>3.747558</td>
    </tr>
    <tr>
      <th>7</th>
      <td>4.027573</td>
      <td>0.063791</td>
      <td>4.090980</td>
    </tr>
  </tbody>
</table>
</div>



The latent tip means can differ from their measurements and have positive conditional variance. Exact observations instead have zero conditional variance. The numeric `root_state=5.0` is fixed in this example, whereas `root_state=None` estimates a BM root mean or conditions an OU root at its fitted root-regime optimum.

## Inputs, options, and returned uncertainty

Supply a complete finite numeric tip Series or feature. Nonmissing internal observations are not supported. `regime` must label every incoming branch; an OU fit with an estimated root also needs its root regime. Labels align by node identity, including when the rows are reordered.

`y_stderr` contains known standard errors in trait units, not variances or within-species standard deviations. Supply the same errors again when reusing `model_fit`; the saved fit verifies the tree, data, regimes, and errors. The `data` table contains `{trait}_anc` and `{trait}_anc_var`; `inplace=True` also adds those features to the tree.

OU defaults share diffusion and attraction across regimes while allowing optima to differ. `shared=("sigma2", "alpha", "optimum")` imposes one common OU process. `bounds_alpha` has inverse-time units and can include zero. BM defaults allow separate rates; `shared=("sigma2",)` imposes one rate. See the fitting page for optimization and boundary diagnostics.

Zero branches are preserved. Singular covariance produces an explicit diagnostic rather than progressively enlarged jitter. All reconstructed variances condition on the fitted rates, optima, root, and supplied regime map.

## Validation

Independent dense Gaussian calculations check the regime-specific covariance, likelihood, and ancestral conditioning. Tests include supplied roots, known measurement error, non-ultrametric and multifurcating trees, zero branches, and OU's BM boundary. The recovery study additionally measures ancestral interval coverage against saved simulation truth and a known-parameter oracle, separating numerical correctness from uncertainty introduced by estimating parameters.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) includes these checks and matched OUwie likelihood references. Those R comparisons concern likelihood conventions; the ancestral means and variances are checked directly against the independent Gaussian oracle. Conditional intervals can understate uncertainty when estimated model parameters are treated as known.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative covariance and phylogenetic nonindependence.
- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models for comparative adaptation.
- Beaulieu, J. M., Jhwueng, D.-C., Boettiger, C., & O'Meara, B. C. (2012). [Modeling stabilizing selection: expanding the Ornstein–Uhlenbeck model of adaptive evolution](https://doi.org/10.1111/j.1558-5646.2012.01619.x). *Evolution*, 66, 2369–2383. Regime-specific OU model structures and OUwie.
- [OUwie 3.0.2 manual](https://cran.r-project.org/web/packages/OUwie/OUwie.pdf). Parameterization, root treatment, regime-shift conventions, and fixed-parameter calculations used for the external reference fixtures.
- [ToyTree character-model validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README.md). Independent numerical checks, study design, source provenance, and the scope of current comparisons.
