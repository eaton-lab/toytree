<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic threshold regression: a switch or a continuous association?

A predictor can be strongly associated with a trait without producing a switch. **Phylogenetic threshold regression asks whether a step-like relationship is supported beyond a continuous linear association.** It searches possible cutoffs in a measured, continuous predictor and compares the best step with a continuous regression, while accounting for shared ancestry and correlations among response traits.

Here we use `pgls_threshold()` to relate a transcription factor's expression to two flower pigment pathways. Does the TF accompany gradual changes, or two expression regimes separated by a cutoff? The two pathway responses share one cutoff but have separate jumps, whose signs are estimated freely. The method applies equally to a single continuous response or other small sets of correlated traits.

This is a **threshold in an observed predictor**. The [discrete threshold model](pcm-fit-discrete-threshold.md) instead models categories obtained by cutting an unobserved evolving liability ([Felsenstein, 2012](https://doi.org/10.1086/663681)). The [multivariate PGLS Cookbook](cookbook-pgls-multivariate-pigments.md) introduces the continuous regression used as the comparator here.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

from toytree.pcm.examples.flower_pigments import simulate_flower_pigments
```

## Input data (simulated)

`simulate_flower_pigments()` returns a tree, generating species-level traits, independent specimen tables (`rna`, `chemistry`, and `images`), gene annotations, and simulation truth. It first generates a phylogenetic TF predictor with six separated branch shifts. Under `mechanism="threshold"`, pathway means change when centered TF expression exceeds **0.2**: the anthocyanin pathway increases by **1.8** synthetic log-expression units and the carotenoid pathway decreases by **1.6**. Multivariate Gaussian residuals have lambda 0.7 and covariance between pathways. Further regressions generate log pigments and numerical color summaries.

We use 40 species and the **generating population values** for fitting. The known cutoff is used only to evaluate recovery after fitting; it is not passed to the search. The simulator also supplies three independently sampled plants per tissue or assay, with 18 quantitative RNA gene columns, two whole-bud pigment measures, and two color summaries. These retain the independent-assay sampling design, but are not the input to this fixed-predictor analysis.

In real data, species means of expression are uncertain. This first threshold model does not propagate that uncertainty. The [hierarchical Cookbook](cookbook-pgls-replicate-uncertainty.md) models uncertain means for affine relationships; its sampler does not support inserting a hard step in a latent TF predictor unchanged.


```python
example = simulate_flower_pigments(mechanism="threshold", seed=81031)
tree = example.tree
data = example.population
responses = ["anthocyanin_module", "carotenoid_module"]
predictor = "tf_flower"
```

### View the traits across the phylogeny

The tiles show generating population TF expression, both pathway scores, both log pigment abundances, and both numerical color summaries. Each column is standardized separately for display. A red tile means a relatively high value in that trait, not a red flower. These are continuous traits; no color category has been imposed on the responses.


```python
traits = {
    "TF": "tf_flower", "A pathway": "anthocyanin_module",
    "C pathway": "carotenoid_module", "A pigment": "log_anthocyanin",
    "C pigment": "log_carotenoid", "Color a": "color_a", "Color b": "color_b",
}
values = data[list(traits.values())]
standardized = (values - values.mean()) / values.std()
limit = float(np.ceil(standardized.abs().to_numpy().max()))
plot_tree = tree.copy()
for label, column in traits.items():
    plot_tree = plot_tree.set_node_data(label, standardized[column].to_dict())

canvas, axes, mark = plot_tree.draw(
    width=710, height=760, tip_labels_style={"font-size": 11},
)
for idx, label in enumerate(traits):
    plot_tree.annotate.add_tip_tiles(
        axes, color=(label, "BlueRed", -limit, limit), depth=23,
        offset=40 + 29 * idx, label=label, label_style={"font-size": 11},
        style={"stroke": "#666666", "stroke-width": 0.4},
    )
plot_tree.annotate.add_color_scale(
    axes, -limit, limit, colormap="BlueRed", side="height+", length=180,
    gap=22, label="Within-column standard deviations", ticks=[-limit, 0, limit],
)
canvas
```




<div class="toyplot" id="t7b0926259c8f4e75a71c26683b30e76e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="710.0px" height="760.0px" viewBox="0 0 710.0 760.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7934dff7c32e42e8ac10f0bc6eca841d"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t5a3be4f4d37544198722d731eaf45ba9-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="tf0cb7505707f4a2597e38ea19c113a72"><clipPath id="tcc34945522864982abcfd4780fece6ae"><rect x="35.0" y="35.0" width="640.0" height="690.0"></rect></clipPath><g clip-path="url(#tcc34945522864982abcfd4780fece6ae)"><g class="toytree-Annotation-TipTiles" id="tabcc39f8caca4f45987d9a4385c1fa5e" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 462.67873 696.11997 L 485.67873 696.11997 L 485.67873 709.6 L 462.67873 709.6 Z" style="fill:rgb(98.7%,82.8%,74.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 462.67873 682.63994 L 485.67873 682.63994 L 485.67873 696.11997 L 462.67873 696.11997 Z" style="fill:rgb(98.0%,91.7%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 462.67873 669.15991 L 485.67873 669.15991 L 485.67873 682.63994 L 462.67873 682.63994 Z" style="fill:rgb(90.8%,53.5%,42.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 462.67873 655.67988 L 485.67873 655.67988 L 485.67873 669.15991 L 462.67873 669.15991 Z" style="fill:rgb(90.0%,51.7%,41.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 462.67873 642.19985 L 485.67873 642.19985 L 485.67873 655.67988 L 462.67873 655.67988 Z" style="fill:rgb(80.1%,88.9%,93.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 462.67873 628.71982 L 485.67873 628.71982 L 485.67873 642.19985 L 462.67873 642.19985 Z" style="fill:rgb(51.0%,73.3%,84.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 462.67873 615.23979 L 485.67873 615.23979 L 485.67873 628.71982 L 462.67873 628.71982 Z" style="fill:rgb(18.4%,47.3%,71.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 462.67873 601.75976 L 485.67873 601.75976 L 485.67873 615.23979 L 462.67873 615.23979 Z" style="fill:rgb(95.3%,96.1%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 462.67873 588.27973 L 485.67873 588.27973 L 485.67873 601.75976 L 462.67873 601.75976 Z" style="fill:rgb(71.3%,12.5%,18.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 462.67873 574.7997 L 485.67873 574.7997 L 485.67873 588.27973 L 462.67873 588.27973 Z" style="fill:rgb(73.4%,16.7%,20.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 462.67873 561.31967 L 485.67873 561.31967 L 485.67873 574.7997 L 462.67873 574.7997 Z" style="fill:rgb(99.0%,84.7%,76.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 462.67873 547.83964 L 485.67873 547.83964 L 485.67873 561.31967 L 462.67873 561.31967 Z" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 462.67873 534.35961 L 485.67873 534.35961 L 485.67873 547.83964 L 462.67873 547.83964 Z" style="fill:rgb(46.0%,70.1%,83.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 462.67873 520.87958 L 485.67873 520.87958 L 485.67873 534.35961 L 462.67873 534.35961 Z" style="fill:rgb(45.4%,69.7%,83.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 462.67873 507.39955 L 485.67873 507.39955 L 485.67873 520.87958 L 462.67873 520.87958 Z" style="fill:rgb(98.5%,89.0%,83.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 462.67873 493.91952 L 485.67873 493.91952 L 485.67873 507.39955 L 462.67873 507.39955 Z" style="fill:rgb(70.0%,83.7%,90.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 462.67873 480.43949 L 485.67873 480.43949 L 485.67873 493.91952 L 462.67873 493.91952 Z" style="fill:rgb(92.8%,58.0%,45.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 462.67873 466.95946 L 485.67873 466.95946 L 485.67873 480.43949 L 462.67873 480.43949 Z" style="fill:rgb(87.6%,46.1%,36.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 462.67873 453.47943 L 485.67873 453.47943 L 485.67873 466.95946 L 462.67873 466.95946 Z" style="fill:rgb(98.2%,79.6%,70.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 462.67873 439.9994 L 485.67873 439.9994 L 485.67873 453.47943 L 462.67873 453.47943 Z" style="fill:rgb(50.6%,73.1%,84.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 462.67873 426.51937 L 485.67873 426.51937 L 485.67873 439.9994 L 462.67873 439.9994 Z" style="fill:rgb(64.4%,80.9%,89.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 462.67873 413.03934 L 485.67873 413.03934 L 485.67873 426.51937 L 462.67873 426.51937 Z" style="fill:rgb(99.2%,85.6%,77.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 462.67873 399.55931 L 485.67873 399.55931 L 485.67873 413.03934 L 462.67873 413.03934 Z" style="fill:rgb(88.1%,92.7%,95.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 462.67873 386.07928 L 485.67873 386.07928 L 485.67873 399.55931 L 462.67873 399.55931 Z" style="fill:rgb(84.8%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 462.67873 372.59925 L 485.67873 372.59925 L 485.67873 386.07928 L 462.67873 386.07928 Z" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 462.67873 359.11922 L 485.67873 359.11922 L 485.67873 372.59925 L 462.67873 372.59925 Z" style="fill:rgb(86.2%,91.8%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 462.67873 345.63919 L 485.67873 345.63919 L 485.67873 359.11922 L 462.67873 359.11922 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 462.67873 332.15916 L 485.67873 332.15916 L 485.67873 345.63919 L 462.67873 345.63919 Z" style="fill:rgb(98.5%,89.0%,83.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 462.67873 318.67913 L 485.67873 318.67913 L 485.67873 332.15916 L 462.67873 332.15916 Z" style="fill:rgb(98.3%,90.2%,85.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 462.67873 305.1991 L 485.67873 305.1991 L 485.67873 318.67913 L 462.67873 318.67913 Z" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 462.67873 291.71907 L 485.67873 291.71907 L 485.67873 305.1991 L 462.67873 305.1991 Z" style="fill:rgb(80.1%,88.9%,93.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 462.67873 278.23904 L 485.67873 278.23904 L 485.67873 291.71907 L 462.67873 291.71907 Z" style="fill:rgb(84.5%,91.0%,94.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 462.67873 264.75901 L 485.67873 264.75901 L 485.67873 278.23904 L 462.67873 278.23904 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 462.67873 251.27898 L 485.67873 251.27898 L 485.67873 264.75901 L 462.67873 264.75901 Z" style="fill:rgb(97.6%,93.4%,90.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 462.67873 237.79895 L 485.67873 237.79895 L 485.67873 251.27898 L 462.67873 251.27898 Z" style="fill:rgb(97.9%,92.0%,88.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 462.67873 224.31892 L 485.67873 224.31892 L 485.67873 237.79895 L 462.67873 237.79895 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 462.67873 210.83889 L 485.67873 210.83889 L 485.67873 224.31892 L 462.67873 224.31892 Z" style="fill:rgb(88.0%,92.7%,95.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 462.67873 197.35886 L 485.67873 197.35886 L 485.67873 210.83889 L 462.67873 210.83889 Z" style="fill:rgb(89.1%,93.2%,95.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 462.67873 183.87883 L 485.67873 183.87883 L 485.67873 197.35886 L 462.67873 197.35886 Z" style="fill:rgb(98.8%,88.0%,81.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 462.67873 170.3988 L 485.67873 170.3988 L 485.67873 183.87883 L 462.67873 183.87883 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(474.179,155.278)rotate(-90)"><text x="-6.721" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">TF</text></g></g><g class="toytree-Annotation-TipTiles" id="tb3c84f59d49a48b0b9e6b6d525a8629e" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 491.67873 696.11997 L 514.67873 696.11997 L 514.67873 709.6 L 491.67873 709.6 Z" style="fill:rgb(97.3%,74.3%,63.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 491.67873 682.63994 L 514.67873 682.63994 L 514.67873 696.11997 L 491.67873 696.11997 Z" style="fill:rgb(97.9%,78.2%,68.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 491.67873 669.15991 L 514.67873 669.15991 L 514.67873 682.63994 L 491.67873 682.63994 Z" style="fill:rgb(98.1%,91.3%,87.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 491.67873 655.67988 L 514.67873 655.67988 L 514.67873 669.15991 L 491.67873 669.15991 Z" style="fill:rgb(96.2%,67.7%,54.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 491.67873 642.19985 L 514.67873 642.19985 L 514.67873 655.67988 L 491.67873 655.67988 Z" style="fill:rgb(86.1%,91.7%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 491.67873 628.71982 L 514.67873 628.71982 L 514.67873 642.19985 L 491.67873 642.19985 Z" style="fill:rgb(97.1%,95.8%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 491.67873 615.23979 L 514.67873 615.23979 L 514.67873 628.71982 L 491.67873 628.71982 Z" style="fill:rgb(87.4%,92.4%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 491.67873 601.75976 L 514.67873 601.75976 L 514.67873 615.23979 L 491.67873 615.23979 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 491.67873 588.27973 L 514.67873 588.27973 L 514.67873 601.75976 L 491.67873 601.75976 Z" style="fill:rgb(95.5%,64.2%,50.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 491.67873 574.7997 L 514.67873 574.7997 L 514.67873 588.27973 L 491.67873 588.27973 Z" style="fill:rgb(98.8%,83.2%,74.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 491.67873 561.31967 L 514.67873 561.31967 L 514.67873 574.7997 L 491.67873 574.7997 Z" style="fill:rgb(96.6%,70.1%,57.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 491.67873 547.83964 L 514.67873 547.83964 L 514.67873 561.31967 L 491.67873 561.31967 Z" style="fill:rgb(67.3%,82.4%,89.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 491.67873 534.35961 L 514.67873 534.35961 L 514.67873 547.83964 L 491.67873 547.83964 Z" style="fill:rgb(65.9%,81.7%,89.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 491.67873 520.87958 L 514.67873 520.87958 L 514.67873 534.35961 L 491.67873 534.35961 Z" style="fill:rgb(63.7%,80.5%,88.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 491.67873 507.39955 L 514.67873 507.39955 L 514.67873 520.87958 L 491.67873 520.87958 Z" style="fill:rgb(96.7%,70.7%,58.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 491.67873 493.91952 L 514.67873 493.91952 L 514.67873 507.39955 L 491.67873 507.39955 Z" style="fill:rgb(52.5%,74.2%,85.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 491.67873 480.43949 L 514.67873 480.43949 L 514.67873 493.91952 L 491.67873 493.91952 Z" style="fill:rgb(92.6%,57.7%,45.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 491.67873 466.95946 L 514.67873 466.95946 L 514.67873 480.43949 L 491.67873 480.43949 Z" style="fill:rgb(97.3%,74.3%,63.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 491.67873 453.47943 L 514.67873 453.47943 L 514.67873 466.95946 L 491.67873 466.95946 Z" style="fill:rgb(81.3%,32.4%,27.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 491.67873 439.9994 L 514.67873 439.9994 L 514.67873 453.47943 L 491.67873 453.47943 Z" style="fill:rgb(84.2%,90.8%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 491.67873 426.51937 L 514.67873 426.51937 L 514.67873 439.9994 L 491.67873 439.9994 Z" style="fill:rgb(92.0%,94.5%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 491.67873 413.03934 L 514.67873 413.03934 L 514.67873 426.51937 L 491.67873 426.51937 Z" style="fill:rgb(92.6%,57.6%,45.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 491.67873 399.55931 L 514.67873 399.55931 L 514.67873 413.03934 L 491.67873 413.03934 Z" style="fill:rgb(83.9%,90.7%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 491.67873 386.07928 L 514.67873 386.07928 L 514.67873 399.55931 L 491.67873 399.55931 Z" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 491.67873 372.59925 L 514.67873 372.59925 L 514.67873 386.07928 L 491.67873 386.07928 Z" style="fill:rgb(37.4%,64.7%,80.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 491.67873 359.11922 L 514.67873 359.11922 L 514.67873 372.59925 L 491.67873 372.59925 Z" style="fill:rgb(70.9%,84.2%,91.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 491.67873 345.63919 L 514.67873 345.63919 L 514.67873 359.11922 L 491.67873 359.11922 Z" style="fill:rgb(65.5%,81.4%,89.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 491.67873 332.15916 L 514.67873 332.15916 L 514.67873 345.63919 L 491.67873 345.63919 Z" style="fill:rgb(96.5%,69.3%,56.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 491.67873 318.67913 L 514.67873 318.67913 L 514.67873 332.15916 L 491.67873 332.15916 Z" style="fill:rgb(87.8%,46.6%,37.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 491.67873 305.1991 L 514.67873 305.1991 L 514.67873 318.67913 L 491.67873 318.67913 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 491.67873 291.71907 L 514.67873 291.71907 L 514.67873 305.1991 L 491.67873 305.1991 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 491.67873 278.23904 L 514.67873 278.23904 L 514.67873 291.71907 L 491.67873 291.71907 Z" style="fill:rgb(58.5%,77.9%,87.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 491.67873 264.75901 L 514.67873 264.75901 L 514.67873 278.23904 L 491.67873 278.23904 Z" style="fill:rgb(82.9%,90.2%,94.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 491.67873 251.27898 L 514.67873 251.27898 L 514.67873 264.75901 L 491.67873 264.75901 Z" style="fill:rgb(65.2%,81.3%,89.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 491.67873 237.79895 L 514.67873 237.79895 L 514.67873 251.27898 L 491.67873 251.27898 Z" style="fill:rgb(95.7%,64.8%,51.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 491.67873 224.31892 L 514.67873 224.31892 L 514.67873 237.79895 L 491.67873 237.79895 Z" style="fill:rgb(85.0%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 491.67873 210.83889 L 514.67873 210.83889 L 514.67873 224.31892 L 491.67873 224.31892 Z" style="fill:rgb(69.0%,83.2%,90.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 491.67873 197.35886 L 514.67873 197.35886 L 514.67873 210.83889 L 491.67873 210.83889 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 491.67873 183.87883 L 514.67873 183.87883 L 514.67873 197.35886 L 491.67873 197.35886 Z" style="fill:rgb(94.1%,61.1%,48.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 491.67873 170.3988 L 514.67873 170.3988 L 514.67873 183.87883 L 491.67873 183.87883 Z" style="fill:rgb(62.6%,79.9%,88.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(503.179,136.319)rotate(-90)"><text x="-25.679500000000004" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">A pathway</text></g></g><g class="toytree-Annotation-TipTiles" id="t57d6448da44644a798466a22e3299303" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 520.67873 696.11997 L 543.67873 696.11997 L 543.67873 709.6 L 520.67873 709.6 Z" style="fill:rgb(83.3%,90.4%,94.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 520.67873 682.63994 L 543.67873 682.63994 L 543.67873 696.11997 L 520.67873 696.11997 Z" style="fill:rgb(57.6%,77.4%,87.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 520.67873 669.15991 L 543.67873 669.15991 L 543.67873 682.63994 L 520.67873 682.63994 Z" style="fill:rgb(74.6%,86.1%,92.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 520.67873 655.67988 L 543.67873 655.67988 L 543.67873 669.15991 L 520.67873 669.15991 Z" style="fill:rgb(37.1%,64.5%,80.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 520.67873 642.19985 L 543.67873 642.19985 L 543.67873 655.67988 L 520.67873 655.67988 Z" style="fill:rgb(96.2%,67.9%,55.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 520.67873 628.71982 L 543.67873 628.71982 L 543.67873 642.19985 L 520.67873 642.19985 Z" style="fill:rgb(99.1%,84.9%,76.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 520.67873 615.23979 L 543.67873 615.23979 L 543.67873 628.71982 L 520.67873 628.71982 Z" style="fill:rgb(95.3%,96.1%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 520.67873 601.75976 L 543.67873 601.75976 L 543.67873 615.23979 L 520.67873 615.23979 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 520.67873 588.27973 L 543.67873 588.27973 L 543.67873 601.75976 L 520.67873 601.75976 Z" style="fill:rgb(22.0%,52.0%,73.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 520.67873 574.7997 L 543.67873 574.7997 L 543.67873 588.27973 L 520.67873 588.27973 Z" style="fill:rgb(48.8%,71.9%,84.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 520.67873 561.31967 L 543.67873 561.31967 L 543.67873 574.7997 L 520.67873 574.7997 Z" style="fill:rgb(62.4%,79.9%,88.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 520.67873 547.83964 L 543.67873 547.83964 L 543.67873 561.31967 L 520.67873 561.31967 Z" style="fill:rgb(97.0%,96.1%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 520.67873 534.35961 L 543.67873 534.35961 L 543.67873 547.83964 L 520.67873 547.83964 Z" style="fill:rgb(95.5%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 520.67873 520.87958 L 543.67873 520.87958 L 543.67873 534.35961 L 520.67873 534.35961 Z" style="fill:rgb(94.5%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 520.67873 507.39955 L 543.67873 507.39955 L 543.67873 520.87958 L 520.67873 520.87958 Z" style="fill:rgb(53.2%,74.7%,85.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 520.67873 493.91952 L 543.67873 493.91952 L 543.67873 507.39955 L 520.67873 507.39955 Z" style="fill:rgb(97.6%,93.6%,91.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 520.67873 480.43949 L 543.67873 480.43949 L 543.67873 493.91952 L 520.67873 493.91952 Z" style="fill:rgb(60.4%,78.8%,87.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 520.67873 466.95946 L 543.67873 466.95946 L 543.67873 480.43949 L 520.67873 480.43949 Z" style="fill:rgb(42.3%,67.8%,81.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 520.67873 453.47943 L 543.67873 453.47943 L 543.67873 466.95946 L 520.67873 466.95946 Z" style="fill:rgb(77.6%,87.6%,92.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 520.67873 439.9994 L 543.67873 439.9994 L 543.67873 453.47943 L 520.67873 453.47943 Z" style="fill:rgb(97.9%,91.8%,88.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 520.67873 426.51937 L 543.67873 426.51937 L 543.67873 439.9994 L 520.67873 439.9994 Z" style="fill:rgb(97.7%,92.8%,89.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 520.67873 413.03934 L 543.67873 413.03934 L 543.67873 426.51937 L 520.67873 426.51937 Z" style="fill:rgb(65.1%,81.3%,89.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 520.67873 399.55931 L 543.67873 399.55931 L 543.67873 413.03934 L 520.67873 413.03934 Z" style="fill:rgb(96.6%,70.5%,58.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 520.67873 386.07928 L 543.67873 386.07928 L 543.67873 399.55931 L 520.67873 399.55931 Z" style="fill:rgb(94.4%,61.7%,48.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 520.67873 372.59925 L 543.67873 372.59925 L 543.67873 386.07928 L 520.67873 386.07928 Z" style="fill:rgb(98.0%,91.8%,88.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 520.67873 359.11922 L 543.67873 359.11922 L 543.67873 372.59925 L 520.67873 372.59925 Z" style="fill:rgb(97.8%,77.1%,66.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 520.67873 345.63919 L 543.67873 345.63919 L 543.67873 359.11922 L 520.67873 359.11922 Z" style="fill:rgb(98.0%,91.7%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 520.67873 332.15916 L 543.67873 332.15916 L 543.67873 345.63919 L 520.67873 345.63919 Z" style="fill:rgb(46.1%,70.2%,83.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 520.67873 318.67913 L 543.67873 318.67913 L 543.67873 332.15916 L 520.67873 332.15916 Z" style="fill:rgb(74.6%,86.1%,92.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 520.67873 305.1991 L 543.67873 305.1991 L 543.67873 318.67913 L 520.67873 318.67913 Z" style="fill:rgb(96.6%,70.1%,57.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 520.67873 291.71907 L 543.67873 291.71907 L 543.67873 305.1991 L 520.67873 305.1991 Z" style="fill:rgb(97.5%,75.5%,64.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 520.67873 278.23904 L 543.67873 278.23904 L 543.67873 291.71907 L 520.67873 291.71907 Z" style="fill:rgb(95.9%,66.1%,52.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 520.67873 264.75901 L 543.67873 264.75901 L 543.67873 278.23904 L 520.67873 278.23904 Z" style="fill:rgb(92.5%,57.3%,45.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 520.67873 251.27898 L 543.67873 251.27898 L 543.67873 264.75901 L 520.67873 264.75901 Z" style="fill:rgb(96.9%,72.3%,60.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 520.67873 237.79895 L 543.67873 237.79895 L 543.67873 251.27898 L 520.67873 251.27898 Z" style="fill:rgb(94.4%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 520.67873 224.31892 L 543.67873 224.31892 L 543.67873 237.79895 L 520.67873 237.79895 Z" style="fill:rgb(96.1%,67.3%,54.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 520.67873 210.83889 L 543.67873 210.83889 L 543.67873 224.31892 L 520.67873 224.31892 Z" style="fill:rgb(89.5%,50.6%,40.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 520.67873 197.35886 L 543.67873 197.35886 L 543.67873 210.83889 L 520.67873 210.83889 Z" style="fill:rgb(97.2%,73.6%,62.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 520.67873 183.87883 L 543.67873 183.87883 L 543.67873 197.35886 L 520.67873 197.35886 Z" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 520.67873 170.3988 L 543.67873 170.3988 L 543.67873 183.87883 L 520.67873 183.87883 Z" style="fill:rgb(92.9%,58.4%,46.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(532.179,136.017)rotate(-90)"><text x="-25.982" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">C pathway</text></g></g><g class="toytree-Annotation-TipTiles" id="tbca0e47e09c24448a165d55b6c8230bd" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 549.67873 696.11997 L 572.67873 696.11997 L 572.67873 709.6 L 549.67873 709.6 Z" style="fill:rgb(97.1%,73.0%,61.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 549.67873 682.63994 L 572.67873 682.63994 L 572.67873 696.11997 L 549.67873 696.11997 Z" style="fill:rgb(99.1%,86.4%,78.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 549.67873 669.15991 L 572.67873 669.15991 L 572.67873 682.63994 L 549.67873 682.63994 Z" style="fill:rgb(98.2%,90.5%,86.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 549.67873 655.67988 L 572.67873 655.67988 L 572.67873 669.15991 L 549.67873 669.15991 Z" style="fill:rgb(96.9%,71.8%,60.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 549.67873 642.19985 L 572.67873 642.19985 L 572.67873 655.67988 L 549.67873 655.67988 Z" style="fill:rgb(65.0%,81.2%,89.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 549.67873 628.71982 L 572.67873 628.71982 L 572.67873 642.19985 L 549.67873 642.19985 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 549.67873 615.23979 L 572.67873 615.23979 L 572.67873 628.71982 L 549.67873 628.71982 Z" style="fill:rgb(76.3%,86.9%,92.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 549.67873 601.75976 L 572.67873 601.75976 L 572.67873 615.23979 L 549.67873 615.23979 Z" style="fill:rgb(95.5%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 549.67873 588.27973 L 572.67873 588.27973 L 572.67873 601.75976 L 549.67873 601.75976 Z" style="fill:rgb(92.5%,57.4%,45.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 549.67873 574.7997 L 572.67873 574.7997 L 572.67873 588.27973 L 549.67873 588.27973 Z" style="fill:rgb(97.7%,77.1%,66.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 549.67873 561.31967 L 572.67873 561.31967 L 572.67873 574.7997 L 549.67873 574.7997 Z" style="fill:rgb(98.0%,78.4%,68.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 549.67873 547.83964 L 572.67873 547.83964 L 572.67873 561.31967 L 549.67873 561.31967 Z" style="fill:rgb(55.4%,76.1%,86.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 549.67873 534.35961 L 572.67873 534.35961 L 572.67873 547.83964 L 549.67873 547.83964 Z" style="fill:rgb(40.5%,66.6%,81.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 549.67873 520.87958 L 572.67873 520.87958 L 572.67873 534.35961 L 549.67873 534.35961 Z" style="fill:rgb(57.0%,77.1%,87.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 549.67873 507.39955 L 572.67873 507.39955 L 572.67873 520.87958 L 549.67873 520.87958 Z" style="fill:rgb(97.4%,74.9%,64.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 549.67873 493.91952 L 572.67873 493.91952 L 572.67873 507.39955 L 549.67873 507.39955 Z" style="fill:rgb(55.5%,76.1%,86.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 549.67873 480.43949 L 572.67873 480.43949 L 572.67873 493.91952 L 549.67873 493.91952 Z" style="fill:rgb(96.8%,71.3%,59.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 549.67873 466.95946 L 572.67873 466.95946 L 572.67873 480.43949 L 549.67873 480.43949 Z" style="fill:rgb(98.0%,78.4%,68.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 549.67873 453.47943 L 572.67873 453.47943 L 572.67873 466.95946 L 549.67873 466.95946 Z" style="fill:rgb(80.3%,30.4%,26.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 549.67873 439.9994 L 572.67873 439.9994 L 572.67873 453.47943 L 549.67873 453.47943 Z" style="fill:rgb(79.4%,88.5%,93.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 549.67873 426.51937 L 572.67873 426.51937 L 572.67873 439.9994 L 549.67873 439.9994 Z" style="fill:rgb(88.1%,92.7%,95.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 549.67873 413.03934 L 572.67873 413.03934 L 572.67873 426.51937 L 549.67873 426.51937 Z" style="fill:rgb(96.4%,69.1%,56.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 549.67873 399.55931 L 572.67873 399.55931 L 572.67873 413.03934 L 549.67873 413.03934 Z" style="fill:rgb(70.5%,84.0%,90.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 549.67873 386.07928 L 572.67873 386.07928 L 572.67873 399.55931 L 549.67873 399.55931 Z" style="fill:rgb(91.2%,94.2%,95.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 549.67873 372.59925 L 572.67873 372.59925 L 572.67873 386.07928 L 549.67873 386.07928 Z" style="fill:rgb(41.3%,67.1%,81.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 549.67873 359.11922 L 572.67873 359.11922 L 572.67873 372.59925 L 549.67873 372.59925 Z" style="fill:rgb(59.1%,78.2%,87.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 549.67873 345.63919 L 572.67873 345.63919 L 572.67873 359.11922 L 549.67873 359.11922 Z" style="fill:rgb(45.1%,69.5%,82.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 549.67873 332.15916 L 572.67873 332.15916 L 572.67873 345.63919 L 549.67873 345.63919 Z" style="fill:rgb(98.6%,82.5%,73.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 549.67873 318.67913 L 572.67873 318.67913 L 572.67873 332.15916 L 549.67873 332.15916 Z" style="fill:rgb(85.6%,41.4%,33.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 549.67873 305.1991 L 572.67873 305.1991 L 572.67873 318.67913 L 549.67873 318.67913 Z" style="fill:rgb(92.7%,94.9%,96.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 549.67873 291.71907 L 572.67873 291.71907 L 572.67873 305.1991 L 549.67873 305.1991 Z" style="fill:rgb(78.4%,88.0%,93.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 549.67873 278.23904 L 572.67873 278.23904 L 572.67873 291.71907 L 549.67873 291.71907 Z" style="fill:rgb(84.0%,90.8%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 549.67873 264.75901 L 572.67873 264.75901 L 572.67873 278.23904 L 549.67873 278.23904 Z" style="fill:rgb(84.8%,91.2%,94.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 549.67873 251.27898 L 572.67873 251.27898 L 572.67873 264.75901 L 549.67873 264.75901 Z" style="fill:rgb(83.2%,90.4%,94.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 549.67873 237.79895 L 572.67873 237.79895 L 572.67873 251.27898 L 549.67873 251.27898 Z" style="fill:rgb(89.5%,50.5%,40.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 549.67873 224.31892 L 572.67873 224.31892 L 572.67873 237.79895 L 549.67873 237.79895 Z" style="fill:rgb(97.6%,93.4%,91.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 549.67873 210.83889 L 572.67873 210.83889 L 572.67873 224.31892 L 549.67873 224.31892 Z" style="fill:rgb(86.1%,91.8%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 549.67873 197.35886 L 572.67873 197.35886 L 572.67873 210.83889 L 549.67873 210.83889 Z" style="fill:rgb(94.1%,95.6%,96.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 549.67873 183.87883 L 572.67873 183.87883 L 572.67873 197.35886 L 549.67873 197.35886 Z" style="fill:rgb(89.9%,51.5%,40.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 549.67873 170.3988 L 572.67873 170.3988 L 572.67873 183.87883 L 549.67873 183.87883 Z" style="fill:rgb(67.2%,82.3%,89.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(561.179,137.238)rotate(-90)"><text x="-24.761" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">A pigment</text></g></g><g class="toytree-Annotation-TipTiles" id="t47d9fdd3dc2a42ebbed9654e00be170c" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 578.67873 696.11997 L 601.67873 696.11997 L 601.67873 709.6 L 578.67873 709.6 Z" style="fill:rgb(86.2%,91.8%,94.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 578.67873 682.63994 L 601.67873 682.63994 L 601.67873 696.11997 L 578.67873 696.11997 Z" style="fill:rgb(76.0%,86.8%,92.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 578.67873 669.15991 L 601.67873 669.15991 L 601.67873 682.63994 L 578.67873 682.63994 Z" style="fill:rgb(76.0%,86.8%,92.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 578.67873 655.67988 L 601.67873 655.67988 L 601.67873 669.15991 L 578.67873 669.15991 Z" style="fill:rgb(32.2%,61.4%,78.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 578.67873 642.19985 L 601.67873 642.19985 L 601.67873 655.67988 L 578.67873 655.67988 Z" style="fill:rgb(90.4%,52.6%,41.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 578.67873 628.71982 L 601.67873 628.71982 L 601.67873 642.19985 L 578.67873 642.19985 Z" style="fill:rgb(98.6%,82.2%,73.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 578.67873 615.23979 L 601.67873 615.23979 L 601.67873 628.71982 L 578.67873 628.71982 Z" style="fill:rgb(95.4%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 578.67873 601.75976 L 601.67873 601.75976 L 601.67873 615.23979 L 578.67873 615.23979 Z" style="fill:rgb(98.9%,87.1%,80.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 578.67873 588.27973 L 601.67873 588.27973 L 601.67873 601.75976 L 578.67873 601.75976 Z" style="fill:rgb(24.1%,54.8%,75.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 578.67873 574.7997 L 601.67873 574.7997 L 601.67873 588.27973 L 578.67873 588.27973 Z" style="fill:rgb(53.4%,74.8%,85.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 578.67873 561.31967 L 601.67873 561.31967 L 601.67873 574.7997 L 578.67873 574.7997 Z" style="fill:rgb(56.4%,76.7%,86.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 578.67873 547.83964 L 601.67873 547.83964 L 601.67873 561.31967 L 578.67873 561.31967 Z" style="fill:rgb(97.3%,94.8%,93.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 578.67873 534.35961 L 601.67873 534.35961 L 601.67873 547.83964 L 578.67873 547.83964 Z" style="fill:rgb(93.6%,95.3%,96.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 578.67873 520.87958 L 601.67873 520.87958 L 601.67873 534.35961 L 578.67873 534.35961 Z" style="fill:rgb(98.6%,88.9%,83.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 578.67873 507.39955 L 601.67873 507.39955 L 601.67873 520.87958 L 578.67873 520.87958 Z" style="fill:rgb(57.8%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 578.67873 493.91952 L 601.67873 493.91952 L 601.67873 507.39955 L 578.67873 507.39955 Z" style="fill:rgb(96.4%,96.6%,96.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 578.67873 480.43949 L 601.67873 480.43949 L 601.67873 493.91952 L 578.67873 493.91952 Z" style="fill:rgb(64.2%,80.8%,89.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 578.67873 466.95946 L 601.67873 466.95946 L 601.67873 480.43949 L 578.67873 480.43949 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 578.67873 453.47943 L 601.67873 453.47943 L 601.67873 466.95946 L 578.67873 466.95946 Z" style="fill:rgb(82.7%,90.1%,94.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 578.67873 439.9994 L 601.67873 439.9994 L 601.67873 453.47943 L 578.67873 453.47943 Z" style="fill:rgb(96.9%,96.5%,96.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 578.67873 426.51937 L 601.67873 426.51937 L 601.67873 439.9994 L 578.67873 439.9994 Z" style="fill:rgb(89.6%,93.4%,95.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 578.67873 413.03934 L 601.67873 413.03934 L 601.67873 426.51937 L 578.67873 426.51937 Z" style="fill:rgb(54.5%,75.5%,86.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 578.67873 399.55931 L 601.67873 399.55931 L 601.67873 413.03934 L 578.67873 413.03934 Z" style="fill:rgb(95.9%,65.7%,52.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 578.67873 386.07928 L 601.67873 386.07928 L 601.67873 399.55931 L 578.67873 399.55931 Z" style="fill:rgb(93.3%,59.2%,46.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 578.67873 372.59925 L 601.67873 372.59925 L 601.67873 386.07928 L 578.67873 386.07928 Z" style="fill:rgb(95.1%,96.0%,96.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 578.67873 359.11922 L 601.67873 359.11922 L 601.67873 372.59925 L 578.67873 372.59925 Z" style="fill:rgb(98.4%,80.7%,71.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 578.67873 345.63919 L 601.67873 345.63919 L 601.67873 359.11922 L 578.67873 359.11922 Z" style="fill:rgb(99.1%,86.3%,78.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 578.67873 332.15916 L 601.67873 332.15916 L 601.67873 345.63919 L 578.67873 345.63919 Z" style="fill:rgb(58.0%,77.6%,87.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 578.67873 318.67913 L 601.67873 318.67913 L 601.67873 332.15916 L 578.67873 332.15916 Z" style="fill:rgb(72.5%,85.0%,91.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 578.67873 305.1991 L 601.67873 305.1991 L 601.67873 318.67913 L 578.67873 318.67913 Z" style="fill:rgb(93.4%,59.4%,46.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 578.67873 291.71907 L 601.67873 291.71907 L 601.67873 305.1991 L 578.67873 305.1991 Z" style="fill:rgb(99.0%,86.8%,79.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 578.67873 278.23904 L 601.67873 278.23904 L 601.67873 291.71907 L 578.67873 291.71907 Z" style="fill:rgb(97.4%,74.9%,64.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 578.67873 264.75901 L 601.67873 264.75901 L 601.67873 278.23904 L 578.67873 278.23904 Z" style="fill:rgb(91.4%,54.8%,43.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 578.67873 251.27898 L 601.67873 251.27898 L 601.67873 264.75901 L 578.67873 264.75901 Z" style="fill:rgb(98.1%,78.9%,69.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 578.67873 237.79895 L 601.67873 237.79895 L 601.67873 251.27898 L 578.67873 251.27898 Z" style="fill:rgb(84.8%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 578.67873 224.31892 L 601.67873 224.31892 L 601.67873 237.79895 L 578.67873 237.79895 Z" style="fill:rgb(97.8%,77.3%,67.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 578.67873 210.83889 L 601.67873 210.83889 L 601.67873 224.31892 L 578.67873 224.31892 Z" style="fill:rgb(90.2%,52.1%,41.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 578.67873 197.35886 L 601.67873 197.35886 L 601.67873 210.83889 L 578.67873 210.83889 Z" style="fill:rgb(97.0%,72.3%,60.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 578.67873 183.87883 L 601.67873 183.87883 L 601.67873 197.35886 L 578.67873 197.35886 Z" style="fill:rgb(88.4%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 578.67873 170.3988 L 601.67873 170.3988 L 601.67873 183.87883 L 578.67873 183.87883 Z" style="fill:rgb(88.7%,48.6%,38.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(590.179,136.935)rotate(-90)"><text x="-25.0635" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">C pigment</text></g></g><g class="toytree-Annotation-TipTiles" id="t5273bf8914aa4cb9bc12490105dd106d" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 607.67873 696.11997 L 630.67873 696.11997 L 630.67873 709.6 L 607.67873 709.6 Z" style="fill:rgb(97.9%,78.0%,68.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 607.67873 682.63994 L 630.67873 682.63994 L 630.67873 696.11997 L 607.67873 696.11997 Z" style="fill:rgb(99.0%,86.9%,79.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 607.67873 669.15991 L 630.67873 669.15991 L 630.67873 682.63994 L 607.67873 682.63994 Z" style="fill:rgb(98.4%,89.6%,84.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 607.67873 655.67988 L 630.67873 655.67988 L 630.67873 669.15991 L 607.67873 669.15991 Z" style="fill:rgb(97.2%,73.5%,62.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 607.67873 642.19985 L 630.67873 642.19985 L 630.67873 655.67988 L 607.67873 655.67988 Z" style="fill:rgb(70.8%,84.1%,90.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 607.67873 628.71982 L 630.67873 628.71982 L 630.67873 642.19985 L 607.67873 642.19985 Z" style="fill:rgb(99.1%,86.4%,79.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 607.67873 615.23979 L 630.67873 615.23979 L 630.67873 628.71982 L 607.67873 628.71982 Z" style="fill:rgb(72.4%,84.9%,91.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 607.67873 601.75976 L 630.67873 601.75976 L 630.67873 615.23979 L 607.67873 615.23979 Z" style="fill:rgb(97.6%,93.4%,90.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 607.67873 588.27973 L 630.67873 588.27973 L 630.67873 601.75976 L 607.67873 601.75976 Z" style="fill:rgb(97.2%,73.6%,62.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 607.67873 574.7997 L 630.67873 574.7997 L 630.67873 588.27973 L 607.67873 588.27973 Z" style="fill:rgb(98.2%,90.4%,85.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 607.67873 561.31967 L 630.67873 561.31967 L 630.67873 574.7997 L 607.67873 574.7997 Z" style="fill:rgb(98.2%,79.7%,70.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 607.67873 547.83964 L 630.67873 547.83964 L 630.67873 561.31967 L 607.67873 561.31967 Z" style="fill:rgb(66.1%,81.7%,89.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 607.67873 534.35961 L 630.67873 534.35961 L 630.67873 547.83964 L 607.67873 547.83964 Z" style="fill:rgb(42.8%,68.1%,82.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 607.67873 520.87958 L 630.67873 520.87958 L 630.67873 534.35961 L 607.67873 534.35961 Z" style="fill:rgb(67.9%,82.7%,90.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 607.67873 507.39955 L 630.67873 507.39955 L 630.67873 520.87958 L 607.67873 520.87958 Z" style="fill:rgb(98.8%,87.7%,81.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 607.67873 493.91952 L 630.67873 493.91952 L 630.67873 507.39955 L 607.67873 507.39955 Z" style="fill:rgb(56.9%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 607.67873 480.43949 L 630.67873 480.43949 L 630.67873 493.91952 L 607.67873 493.91952 Z" style="fill:rgb(96.0%,66.3%,53.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 607.67873 466.95946 L 630.67873 466.95946 L 630.67873 480.43949 L 607.67873 480.43949 Z" style="fill:rgb(98.5%,81.4%,72.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 607.67873 453.47943 L 630.67873 453.47943 L 630.67873 466.95946 L 607.67873 466.95946 Z" style="fill:rgb(72.5%,14.9%,19.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 607.67873 439.9994 L 630.67873 439.9994 L 630.67873 453.47943 L 607.67873 453.47943 Z" style="fill:rgb(74.0%,85.8%,91.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 607.67873 426.51937 L 630.67873 426.51937 L 630.67873 439.9994 L 607.67873 439.9994 Z" style="fill:rgb(77.4%,87.5%,92.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 607.67873 413.03934 L 630.67873 413.03934 L 630.67873 426.51937 L 607.67873 426.51937 Z" style="fill:rgb(96.4%,68.9%,56.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 607.67873 399.55931 L 630.67873 399.55931 L 630.67873 413.03934 L 607.67873 413.03934 Z" style="fill:rgb(83.2%,90.4%,94.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 607.67873 386.07928 L 630.67873 386.07928 L 630.67873 399.55931 L 607.67873 399.55931 Z" style="fill:rgb(97.8%,92.5%,89.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 607.67873 372.59925 L 630.67873 372.59925 L 630.67873 386.07928 L 607.67873 386.07928 Z" style="fill:rgb(28.0%,58.7%,77.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 607.67873 359.11922 L 630.67873 359.11922 L 630.67873 372.59925 L 607.67873 372.59925 Z" style="fill:rgb(80.8%,89.2%,93.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 607.67873 345.63919 L 630.67873 345.63919 L 630.67873 359.11922 L 607.67873 359.11922 Z" style="fill:rgb(17.3%,45.8%,70.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 607.67873 332.15916 L 630.67873 332.15916 L 630.67873 345.63919 L 607.67873 345.63919 Z" style="fill:rgb(98.8%,87.9%,81.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 607.67873 318.67913 L 630.67873 318.67913 L 630.67873 332.15916 L 607.67873 332.15916 Z" style="fill:rgb(91.9%,56.0%,44.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 607.67873 305.1991 L 630.67873 305.1991 L 630.67873 318.67913 L 607.67873 318.67913 Z" style="fill:rgb(97.4%,94.5%,92.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 607.67873 291.71907 L 630.67873 291.71907 L 630.67873 305.1991 L 607.67873 305.1991 Z" style="fill:rgb(73.2%,85.4%,91.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 607.67873 278.23904 L 630.67873 278.23904 L 630.67873 291.71907 L 607.67873 291.71907 Z" style="fill:rgb(83.3%,90.4%,94.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 607.67873 264.75901 L 630.67873 264.75901 L 630.67873 278.23904 L 607.67873 278.23904 Z" style="fill:rgb(84.1%,90.8%,94.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 607.67873 251.27898 L 630.67873 251.27898 L 630.67873 264.75901 L 607.67873 264.75901 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 607.67873 237.79895 L 630.67873 237.79895 L 630.67873 251.27898 L 607.67873 251.27898 Z" style="fill:rgb(94.4%,61.7%,48.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 607.67873 224.31892 L 630.67873 224.31892 L 630.67873 237.79895 L 607.67873 237.79895 Z" style="fill:rgb(98.2%,90.5%,85.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 607.67873 210.83889 L 630.67873 210.83889 L 630.67873 224.31892 L 607.67873 224.31892 Z" style="fill:rgb(96.9%,96.7%,96.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 607.67873 197.35886 L 630.67873 197.35886 L 630.67873 210.83889 L 607.67873 210.83889 Z" style="fill:rgb(97.1%,95.7%,94.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 607.67873 183.87883 L 630.67873 183.87883 L 630.67873 197.35886 L 607.67873 197.35886 Z" style="fill:rgb(90.0%,51.6%,40.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 607.67873 170.3988 L 630.67873 170.3988 L 630.67873 183.87883 L 607.67873 183.87883 Z" style="fill:rgb(44.6%,69.2%,82.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(619.179,144.272)rotate(-90)"><text x="-17.726499999999998" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Color a</text></g></g><g class="toytree-Annotation-TipTiles" id="tb709ca111de14cad9095da0450189cc9" style="stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"><path id="TipTile-0" d="M 636.67873 696.11997 L 659.67873 696.11997 L 659.67873 709.6 L 636.67873 709.6 Z" style="fill:rgb(81.6%,89.6%,94.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-1" d="M 636.67873 682.63994 L 659.67873 682.63994 L 659.67873 696.11997 L 636.67873 696.11997 Z" style="fill:rgb(71.1%,84.3%,91.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-2" d="M 636.67873 669.15991 L 659.67873 669.15991 L 659.67873 682.63994 L 636.67873 682.63994 Z" style="fill:rgb(87.3%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-3" d="M 636.67873 655.67988 L 659.67873 655.67988 L 659.67873 669.15991 L 636.67873 669.15991 Z" style="fill:rgb(33.7%,62.4%,79.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-4" d="M 636.67873 642.19985 L 659.67873 642.19985 L 659.67873 655.67988 L 636.67873 655.67988 Z" style="fill:rgb(90.4%,52.5%,41.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-5" d="M 636.67873 628.71982 L 659.67873 628.71982 L 659.67873 642.19985 L 636.67873 642.19985 Z" style="fill:rgb(99.1%,85.1%,77.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-6" d="M 636.67873 615.23979 L 659.67873 615.23979 L 659.67873 628.71982 L 636.67873 628.71982 Z" style="fill:rgb(95.6%,96.2%,96.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-7" d="M 636.67873 601.75976 L 659.67873 601.75976 L 659.67873 615.23979 L 636.67873 615.23979 Z" style="fill:rgb(98.8%,87.8%,81.3%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-8" d="M 636.67873 588.27973 L 659.67873 588.27973 L 659.67873 601.75976 L 636.67873 601.75976 Z" style="fill:rgb(24.7%,55.6%,75.4%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-9" d="M 636.67873 574.7997 L 659.67873 574.7997 L 659.67873 588.27973 L 636.67873 588.27973 Z" style="fill:rgb(59.8%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-10" d="M 636.67873 561.31967 L 659.67873 561.31967 L 659.67873 574.7997 L 636.67873 574.7997 Z" style="fill:rgb(52.9%,74.5%,85.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-11" d="M 636.67873 547.83964 L 659.67873 547.83964 L 659.67873 561.31967 L 636.67873 561.31967 Z" style="fill:rgb(99.0%,84.9%,76.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-12" d="M 636.67873 534.35961 L 659.67873 534.35961 L 659.67873 547.83964 L 636.67873 547.83964 Z" style="fill:rgb(99.2%,85.7%,77.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-13" d="M 636.67873 520.87958 L 659.67873 520.87958 L 659.67873 534.35961 L 636.67873 534.35961 Z" style="fill:rgb(96.9%,72.2%,60.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-14" d="M 636.67873 507.39955 L 659.67873 507.39955 L 659.67873 520.87958 L 636.67873 520.87958 Z" style="fill:rgb(47.4%,71.0%,83.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-15" d="M 636.67873 493.91952 L 659.67873 493.91952 L 659.67873 507.39955 L 636.67873 507.39955 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-16" d="M 636.67873 480.43949 L 659.67873 480.43949 L 659.67873 493.91952 L 636.67873 493.91952 Z" style="fill:rgb(60.4%,78.8%,88.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-17" d="M 636.67873 466.95946 L 659.67873 466.95946 L 659.67873 480.43949 L 636.67873 480.43949 Z" style="fill:rgb(48.7%,71.8%,84.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-18" d="M 636.67873 453.47943 L 659.67873 453.47943 L 659.67873 466.95946 L 636.67873 466.95946 Z" style="fill:rgb(67.6%,82.5%,90.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-19" d="M 636.67873 439.9994 L 659.67873 439.9994 L 659.67873 453.47943 L 636.67873 453.47943 Z" style="fill:rgb(97.2%,95.1%,93.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-20" d="M 636.67873 426.51937 L 659.67873 426.51937 L 659.67873 439.9994 L 636.67873 439.9994 Z" style="fill:rgb(92.2%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-21" d="M 636.67873 413.03934 L 659.67873 413.03934 L 659.67873 426.51937 L 636.67873 426.51937 Z" style="fill:rgb(54.6%,75.6%,86.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-22" d="M 636.67873 399.55931 L 659.67873 399.55931 L 659.67873 413.03934 L 636.67873 413.03934 Z" style="fill:rgb(95.8%,65.3%,51.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-23" d="M 636.67873 386.07928 L 659.67873 386.07928 L 659.67873 399.55931 L 636.67873 399.55931 Z" style="fill:rgb(96.6%,70.1%,57.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-24" d="M 636.67873 372.59925 L 659.67873 372.59925 L 659.67873 386.07928 L 636.67873 386.07928 Z" style="fill:rgb(98.4%,89.8%,84.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-25" d="M 636.67873 359.11922 L 659.67873 359.11922 L 659.67873 372.59925 L 636.67873 372.59925 Z" style="fill:rgb(97.5%,75.5%,64.8%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-26" d="M 636.67873 345.63919 L 659.67873 345.63919 L 659.67873 359.11922 L 636.67873 359.11922 Z" style="fill:rgb(97.8%,77.1%,66.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-27" d="M 636.67873 332.15916 L 659.67873 332.15916 L 659.67873 345.63919 L 636.67873 345.63919 Z" style="fill:rgb(64.3%,80.8%,89.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-28" d="M 636.67873 318.67913 L 659.67873 318.67913 L 659.67873 332.15916 L 636.67873 332.15916 Z" style="fill:rgb(67.1%,82.3%,89.9%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-29" d="M 636.67873 305.1991 L 659.67873 305.1991 L 659.67873 318.67913 L 636.67873 318.67913 Z" style="fill:rgb(96.6%,70.2%,58.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-30" d="M 636.67873 291.71907 L 659.67873 291.71907 L 659.67873 305.1991 L 636.67873 305.1991 Z" style="fill:rgb(98.9%,84.1%,75.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-31" d="M 636.67873 278.23904 L 659.67873 278.23904 L 659.67873 291.71907 L 636.67873 291.71907 Z" style="fill:rgb(97.7%,76.6%,66.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-32" d="M 636.67873 264.75901 L 659.67873 264.75901 L 659.67873 278.23904 L 636.67873 278.23904 Z" style="fill:rgb(96.2%,67.8%,55.0%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-33" d="M 636.67873 251.27898 L 659.67873 251.27898 L 659.67873 264.75901 L 636.67873 264.75901 Z" style="fill:rgb(99.2%,86.1%,78.5%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-34" d="M 636.67873 237.79895 L 659.67873 237.79895 L 659.67873 251.27898 L 636.67873 251.27898 Z" style="fill:rgb(64.6%,81.0%,89.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-35" d="M 636.67873 224.31892 L 659.67873 224.31892 L 659.67873 237.79895 L 636.67873 237.79895 Z" style="fill:rgb(98.8%,83.7%,75.2%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-36" d="M 636.67873 210.83889 L 659.67873 210.83889 L 659.67873 224.31892 L 636.67873 224.31892 Z" style="fill:rgb(93.5%,59.7%,47.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-37" d="M 636.67873 197.35886 L 659.67873 197.35886 L 659.67873 210.83889 L 636.67873 210.83889 Z" style="fill:rgb(98.2%,79.6%,70.1%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-38" d="M 636.67873 183.87883 L 659.67873 183.87883 L 659.67873 197.35886 L 636.67873 197.35886 Z" style="fill:rgb(69.7%,83.6%,90.6%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><path id="TipTile-39" d="M 636.67873 170.3988 L 659.67873 170.3988 L 659.67873 183.87883 L 636.67873 183.87883 Z" style="fill:rgb(94.4%,61.8%,48.7%);fill-opacity:1.0;stroke:rgb(40.0%,40.0%,40.0%);stroke-opacity:1.0;stroke-width:0.4"></path><g class="toytree-Annotation-TileLabel" transform="translate(648.179,144.272)rotate(-90)"><text x="-17.726499999999998" y="2.8104999999999993" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:11.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Color b</text></g></g><g class="toytree-mark-Toytree" id="t042a3fce586a4b96b101b2f7e16bc0c8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 162.5 691.1 L 162.5 702.9 L 422.7 702.9" id="42,0" style=""></path><path d="M 199.7 679.3 L 199.7 689.4 L 422.7 689.4" id="41,1" style=""></path><path d="M 236.8 669.2 L 236.8 675.9 L 422.7 675.9" id="40,2" style=""></path><path d="M 236.8 669.2 L 236.8 662.4 L 422.7 662.4" id="40,3" style=""></path><path d="M 199.7 633.8 L 199.7 648.9 L 422.7 648.9" id="45,4" style=""></path><path d="M 274.0 628.7 L 274.0 635.5 L 422.7 635.5" id="43,5" style=""></path><path d="M 274.0 628.7 L 274.0 622.0 L 422.7 622.0" id="43,6" style=""></path><path d="M 236.8 618.6 L 236.8 608.5 L 422.7 608.5" id="44,7" style=""></path><path d="M 274.0 588.3 L 274.0 595.0 L 422.7 595.0" id="46,8" style=""></path><path d="M 274.0 588.3 L 274.0 581.5 L 422.7 581.5" id="46,9" style=""></path><path d="M 236.8 578.2 L 236.8 568.1 L 422.7 568.1" id="47,10" style=""></path><path d="M 311.2 544.5 L 311.2 554.6 L 422.7 554.6" id="49,11" style=""></path><path d="M 348.3 534.4 L 348.3 541.1 L 422.7 541.1" id="48,12" style=""></path><path d="M 348.3 534.4 L 348.3 527.6 L 422.7 527.6" id="48,13" style=""></path><path d="M 274.0 529.3 L 274.0 514.1 L 422.7 514.1" id="50,14" style=""></path><path d="M 274.0 490.5 L 274.0 500.7 L 422.7 500.7" id="52,15" style=""></path><path d="M 311.2 480.4 L 311.2 487.2 L 422.7 487.2" id="51,16" style=""></path><path d="M 311.2 480.4 L 311.2 473.7 L 422.7 473.7" id="51,17" style=""></path><path d="M 125.3 445.1 L 125.3 460.2 L 422.7 460.2" id="59,18" style=""></path><path d="M 199.7 440.0 L 199.7 446.7 L 422.7 446.7" id="57,19" style=""></path><path d="M 199.7 440.0 L 199.7 433.3 L 422.7 433.3" id="57,20" style=""></path><path d="M 162.5 429.9 L 162.5 419.8 L 422.7 419.8" id="58,21" style=""></path><path d="M 162.5 399.6 L 162.5 406.3 L 422.7 406.3" id="61,22" style=""></path><path d="M 162.5 399.6 L 162.5 392.8 L 422.7 392.8" id="61,23" style=""></path><path d="M 199.7 372.6 L 199.7 379.3 L 422.7 379.3" id="62,24" style=""></path><path d="M 199.7 372.6 L 199.7 365.9 L 422.7 365.9" id="62,25" style=""></path><path d="M 199.7 345.6 L 199.7 352.4 L 422.7 352.4" id="63,26" style=""></path><path d="M 199.7 345.6 L 199.7 338.9 L 422.7 338.9" id="63,27" style=""></path><path d="M 162.5 283.8 L 162.5 325.4 L 422.7 325.4" id="74,28" style=""></path><path d="M 236.8 280.3 L 236.8 311.9 L 422.7 311.9" id="72,29" style=""></path><path d="M 385.5 291.7 L 385.5 298.5 L 422.7 298.5" id="66,30" style=""></path><path d="M 385.5 291.7 L 385.5 285.0 L 422.7 285.0" id="66,31" style=""></path><path d="M 348.3 281.6 L 348.3 271.5 L 422.7 271.5" id="67,32" style=""></path><path d="M 311.2 269.8 L 311.2 258.0 L 422.7 258.0" id="68,33" style=""></path><path d="M 348.3 237.8 L 348.3 244.5 L 422.7 244.5" id="69,34" style=""></path><path d="M 348.3 237.8 L 348.3 231.1 L 422.7 231.1" id="69,35" style=""></path><path d="M 311.2 227.7 L 311.2 217.6 L 422.7 217.6" id="70,36" style=""></path><path d="M 199.7 242.2 L 199.7 204.1 L 422.7 204.1" id="73,37" style=""></path><path d="M 162.5 183.9 L 162.5 190.6 L 422.7 190.6" id="75,38" style=""></path><path d="M 162.5 183.9 L 162.5 177.1 L 422.7 177.1" id="75,39" style=""></path><path d="M 199.7 679.3 L 199.7 669.2 L 236.8 669.2" id="41,40" style=""></path><path d="M 162.5 691.1 L 162.5 679.3 L 199.7 679.3" id="42,41" style=""></path><path d="M 125.3 640.0 L 125.3 691.1 L 162.5 691.1" id="56,42" style=""></path><path d="M 236.8 618.6 L 236.8 628.7 L 274.0 628.7" id="44,43" style=""></path><path d="M 199.7 633.8 L 199.7 618.6 L 236.8 618.6" id="45,44" style=""></path><path d="M 162.5 588.9 L 162.5 633.8 L 199.7 633.8" id="55,45" style=""></path><path d="M 236.8 578.2 L 236.8 588.3 L 274.0 588.3" id="47,46" style=""></path><path d="M 199.7 544.0 L 199.7 578.2 L 236.8 578.2" id="54,47" style=""></path><path d="M 311.2 544.5 L 311.2 534.4 L 348.3 534.4" id="49,48" style=""></path><path d="M 274.0 529.3 L 274.0 544.5 L 311.2 544.5" id="50,49" style=""></path><path d="M 236.8 509.9 L 236.8 529.3 L 274.0 529.3" id="53,50" style=""></path><path d="M 274.0 490.5 L 274.0 480.4 L 311.2 480.4" id="52,51" style=""></path><path d="M 236.8 509.9 L 236.8 490.5 L 274.0 490.5" id="53,52" style=""></path><path d="M 199.7 544.0 L 199.7 509.9 L 236.8 509.9" id="54,53" style=""></path><path d="M 162.5 588.9 L 162.5 544.0 L 199.7 544.0" id="55,54" style=""></path><path d="M 125.3 640.0 L 125.3 588.9 L 162.5 588.9" id="56,55" style=""></path><path d="M 88.2 542.5 L 88.2 640.0 L 125.3 640.0" id="60,56" style=""></path><path d="M 162.5 429.9 L 162.5 440.0 L 199.7 440.0" id="58,57" style=""></path><path d="M 125.3 445.1 L 125.3 429.9 L 162.5 429.9" id="59,58" style=""></path><path d="M 88.2 542.5 L 88.2 445.1 L 125.3 445.1" id="60,59" style=""></path><path d="M 51.0 424.6 L 51.0 542.5 L 88.2 542.5" id="78,60" style=""></path><path d="M 125.3 379.3 L 125.3 399.6 L 162.5 399.6" id="65,61" style=""></path><path d="M 162.5 359.1 L 162.5 372.6 L 199.7 372.6" id="64,62" style=""></path><path d="M 162.5 359.1 L 162.5 345.6 L 199.7 345.6" id="64,63" style=""></path><path d="M 125.3 379.3 L 125.3 359.1 L 162.5 359.1" id="65,64" style=""></path><path d="M 88.2 306.6 L 88.2 379.3 L 125.3 379.3" id="77,65" style=""></path><path d="M 348.3 281.6 L 348.3 291.7 L 385.5 291.7" id="67,66" style=""></path><path d="M 311.2 269.8 L 311.2 281.6 L 348.3 281.6" id="68,67" style=""></path><path d="M 274.0 248.8 L 274.0 269.8 L 311.2 269.8" id="71,68" style=""></path><path d="M 311.2 227.7 L 311.2 237.8 L 348.3 237.8" id="70,69" style=""></path><path d="M 274.0 248.8 L 274.0 227.7 L 311.2 227.7" id="71,70" style=""></path><path d="M 236.8 280.3 L 236.8 248.8 L 274.0 248.8" id="72,71" style=""></path><path d="M 199.7 242.2 L 199.7 280.3 L 236.8 280.3" id="73,72" style=""></path><path d="M 162.5 283.8 L 162.5 242.2 L 199.7 242.2" id="74,73" style=""></path><path d="M 125.3 233.8 L 125.3 283.8 L 162.5 283.8" id="76,74" style=""></path><path d="M 125.3 233.8 L 125.3 183.9 L 162.5 183.9" id="76,75" style=""></path><path d="M 88.2 306.6 L 88.2 233.8 L 125.3 233.8" id="77,76" style=""></path><path d="M 51.0 424.6 L 51.0 306.6 L 88.2 306.6" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.679,702.86)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(422.679,689.38)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(422.679,675.9)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(422.679,662.42)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(422.679,648.94)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(422.679,635.46)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(422.679,621.98)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(422.679,608.5)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(422.679,595.02)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(422.679,581.54)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(422.679,568.06)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(422.679,554.58)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(422.679,541.1)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(422.679,527.62)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(422.679,514.14)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(422.679,500.66)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(422.679,487.18)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(422.679,473.699)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(422.679,460.219)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(422.679,446.739)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(422.679,433.259)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(422.679,419.779)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(422.679,406.299)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(422.679,392.819)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(422.679,379.339)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(422.679,365.859)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(422.679,352.379)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(422.679,338.899)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(422.679,325.419)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(422.679,311.939)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(422.679,298.459)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(422.679,284.979)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(422.679,271.499)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(422.679,258.019)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(422.679,244.539)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(422.679,231.059)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(422.679,217.579)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(422.679,204.099)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(422.679,190.619)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(422.679,177.139)"><text x="15.0" y="2.8104999999999993" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:11.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g></g></g><g id="t5a3be4f4d37544198722d731eaf45ba9" class="toytree-Annotation-ColorScale" transform="translate(146.83919828478926,72.77481109838317)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t5a3be4f4d37544198722d731eaf45ba9-gradient-0)" x="0" y="0" width="180.0" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="0.0" y1="12.0" x2="0.0" y2="17.0"></line><g transform="translate(0.0,17.0)"><text x="-5.334" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="90.0" y1="12.0" x2="90.0" y2="17.0"></line><g transform="translate(90.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="180.0" y1="12.0" x2="180.0" y2="17.0"></line><g transform="translate(180.0,17.0)"><text x="-3.3360000000000003" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(90.0,-15.575)"><text x="-100.01400000000001" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Within-column standard deviations</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



## Model and cutoff search

For each species, let $t$ be TF expression and $X$ contain an intercept and any declared nuisance covariates. We compare

$$Y = XB + tb + E \qquad \text{(continuous)}$$

with

$$Y = XB + I(t > \tau)d + E \qquad \text{(step)}.$$

Both use $\mathrm{Cov}(E)=C_\lambda\otimes\Sigma$ in tip-major order. $C_\lambda$ is the root-height-normalized phylogenetic covariance transformed by Pagel's lambda; $\Sigma$ describes residual association between pathways. The fit estimates coefficients and covariance by maximum likelihood. Here lambda is estimated separately in every candidate model. For a prespecified known lambda, supply, for example, `lambda_=0.7`.

`formula="~1"` supplies the intercept. A formula such as `"~stage + leaf_tf"` would include those measured covariates in **both** models. Exclude the tested TF and transformations of it from that formula: the function appends either its continuous value or its step indicator. This controls only declared covariates and modeled phylogenetic dependence; it cannot remove unknown confounding.

With fixed observed predictor values, there are finitely many distinct partitions. Moving a cutoff between adjacent values does not change any fitted group. The function enumerates every partition with at least `min_group_size=5` tips per side; tied predictor values stay together. With only two distinct predictor levels, the continuous and step models are identical: descriptive fitting is allowed, but the shape test is unavailable. Fix the size rule before examining results. It then selects the partition with the largest likelihood. A nearly tied partition deserves attention even when a single winner is returned.

This approach builds on established threshold-regression methods. [Fong et al. (2017)](https://doi.org/10.1186/s12859-017-1863-x) implement the same step-shaped mean function, nuisance covariates, and exact cutoff searches in **chngpt**. Their paper provides a foundation for threshold regression; it does not describe the multivariate phylogenetic model fitted here.

Phylogenetic breakpoint estimation also has a direct precedent: [Osorio-Canadas et al. (2016)](https://doi.org/10.1111/ele.12687) developed a PGLS piecewise-regression analysis of bee body size and seasonal activity, with bootstrap uncertainty for the breakpoint. Their implementation fits regressions separately to the groups on either side of the cutoff. Here, the step model retains covariance across all species and estimates a shared cutoff for correlated responses. The bootstrap below evaluates the entire search against continuous linear regression. These are extensions and combinations of established approaches.



```python
fit = tree.pcm.pgls_threshold(
    responses=responses,
    predictor=predictor,
    formula="~1",
    data=data,
    min_group_size=5,
)
```


```python
fit.model_comparison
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
      <th>log_likelihood</th>
      <th>lambda_</th>
      <th>converged</th>
      <th>coefficients_per_response</th>
    </tr>
    <tr>
      <th>model</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>nuisance</th>
      <td>-84.315481</td>
      <td>1.000000</td>
      <td>True</td>
      <td>1</td>
    </tr>
    <tr>
      <th>continuous</th>
      <td>-71.481054</td>
      <td>0.856037</td>
      <td>True</td>
      <td>2</td>
    </tr>
    <tr>
      <th>step</th>
      <td>-34.394016</td>
      <td>1.000000</td>
      <td>True</td>
      <td>2</td>
    </tr>
  </tbody>
</table>
</div>



The nuisance-only fit is included for context. Our inferential comparison below is **step versus continuous**, so it answers a question about shape beyond an existing association. It is not a test of whether any TF association exists. For that separate question under a linear model, use the joint term test in the multivariate PGLS Cookbook.

The following plots show raw species values together with the estimated means from both fitted models. The gray line is continuous regression; the colored line is the selected step. The regression coefficients and lambda come from PGLS, although the plot coordinates are the original, unwhitened data. The lines show fitted mean relationships, not confidence bands or species-specific phylogenetic predictions.


```python
colors = ["darkcyan", "salmon"]
scatter_canvas = toyplot.Canvas(width=740, height=335)
order = np.argsort(data[predictor].to_numpy())
lo, hi = fit.threshold_interval
xmin, xmax = data[predictor].min(), data[predictor].max()
for idx, response in enumerate(responses):
    ax = scatter_canvas.cartesian(
        bounds=(55 + 370 * idx, 340 + 370 * idx, 30, 280),
        xlabel="TF population expression", ylabel=response.replace("_", " "),
    )
    ax.y.ticks.labels.angle = -90
    ax.scatterplot(data[predictor], data[response], color=colors[idx], size=5)
    ax.plot(data[predictor].iloc[order], fit.linear_fittedvalues[response].iloc[order],
            color="#555555", style={"stroke-dasharray": "5,3"})
    intercept = fit.params.loc["Intercept", response]
    jump = fit.params.loc["step", response]
    ax.plot([xmin, fit.cutoff, fit.cutoff, xmax],
            [intercept, intercept, intercept + jump, intercept + jump],
            color=colors[idx], style={"stroke-width": 2.5})
scatter_canvas
```




<div class="toyplot" id="tf8e7e3fb86db49c1a81ac34f0433eb89" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="740.0px" height="335.0px" viewBox="0 0 740.0 335.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t47357f09cc054f69a367e67b5d428b1b"><g class="toyplot-coordinates-Cartesian" id="td389456a9b354fbba068d2eb80a58be0"><clipPath id="t4fd27eb3566e40e2a4a7668e1f0006ec"><rect x="45.0" y="20.0" width="305.0" height="270.0"></rect></clipPath><g clip-path="url(#t4fd27eb3566e40e2a4a7668e1f0006ec)"><g class="toyplot-mark-Point" id="tefffcf226e6148a9be10082c6fe6bf82"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(234.6457171371259, 96.40019391237418)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(209.53800112085938, 103.210828923538)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.281842906582, 134.70863341851265)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.67130913665017, 85.01914036062699)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.55187360010294, 179.86970068625183)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(109.31298653354457, 149.77351342103807)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(57.45689655172413, 176.64909978475643)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(187.80582453858688, 159.36437800267225)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(337.5431034482758, 79.09066247279273)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.9568078345219, 111.82420200766498)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.33376478769569, 89.18873634317725)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(179.87137216886737, 211.78882534341318)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(103.32611243826796, 213.85634136145168)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(102.55317346493058, 217.14353006008338)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.65002334042413, 90.10859080727724)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(136.21585664032733, 232.40216345678303)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(275.9552416335085, 70.25894703169949)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(292.54377973208244, 96.43736261864714)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(240.3992572473706, 36.19516516768343)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.88788614097362, 184.5711841501316)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(127.77341046551038, 165.35591709945345)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.8036858502711, 70.08173680974397)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.86372895847236, 185.19034701857765)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(161.41212877268066, 198.16269624527092)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(155.48590921534878, 250.3267264421128)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(165.10468769144967, 206.4524762004672)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(185.56610322240059, 214.52758990570106)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.50879829473288, 87.79210438372098)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(214.6709715906928, 55.23498547689093)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(145.11696891258097, 194.78090600471302)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.53323804700045, 222.04907920294934)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(160.78881947303492, 224.89966512287435)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.04873849047618, 187.7386967869986)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(203.6308771259238, 214.92367298680455)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.37180952770956, 79.97515135063722)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(184.56651332551752, 182.41797900487066)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.65877326676406, 209.2319358384461)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.24664286512353, 169.26932304203595)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.17431528921884, 74.83715738086767)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.02918938910835, 218.853761957425)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:5,3" id="t561a02eba30c4dd8b1dea1dcd39d4f59"><g class="toyplot-Series"><path d="M 57.45689655172413 237.46534916666837 L 102.55317346493058 206.593928885778 L 103.32611243826796 206.06480041818185 L 108.88788614097362 202.25739401490188 L 109.31298653354457 201.96638434007022 L 127.77341046551038 189.32898842235474 L 136.21585664032733 183.54956888040044 L 145.11696891258097 177.45616169175372 L 151.53323804700045 173.06379596574942 L 151.55187360010294 173.0510386821914 L 155.48590921534878 170.35792796016904 L 160.78881947303492 166.7277309132609 L 161.41212877268066 166.30103397348057 L 165.10468769144967 163.77323021458793 L 169.65877326676406 160.65565378890523 L 169.86372895847236 160.51534789824674 L 172.24664286512353 158.88408381746714 L 175.02918938910835 156.97924445881242 L 175.04873849047618 156.96586179031405 L 179.87137216886737 153.66444621153067 L 184.56651332551752 150.45030779819737 L 185.56610322240059 149.7660216014765 L 187.80582453858688 148.2327824341472 L 203.6308771259238 137.3994746129466 L 208.37180952770956 134.15398902706312 L 209.53800112085938 133.3556528169707 L 214.6709715906928 129.84179093057577 L 218.50879829473288 127.21454164847488 L 218.65002334042413 127.11786365112901 L 222.17431528921884 124.7052498969338 L 229.8036858502711 119.48243503968511 L 231.33376478769569 118.4349935839063 L 234.6457171371259 116.16774049943714 L 240.3992572473706 112.22905715340003 L 275.9552416335085 87.88860573214785 L 282.281842906582 83.55762365957963 L 284.67130913665017 81.92187407481013 L 292.54377973208244 76.53264097097114 L 331.9568078345219 49.55178493634299 L 337.5431034482758 45.72759164345969" style="stroke:rgb(33.3%,33.3%,33.3%);stroke-dasharray:5,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2.5" id="td17bf97ba8164352a0906f0d40b1e2c6"><g class="toyplot-Series"><path d="M 57.45689655172413 196.45569394074528 L 206.00134332681665 196.45569394074528 L 206.00134332681665 78.40586762063661 L 337.5431034482758 78.40586762063661" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t343fa6872a15445480bb62b94226a0fe" transform="translate(55.0,280.0)translate(0,10.0)"><line x1="2.456896551724132" y1="0" x2="282.5431034482758" y2="0" style=""></line><g><g transform="translate(11.98187895478266,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(136.821403504411,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(261.6609280540393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(142.5,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t72b801501a934a04a6876dec6ba08ec2" transform="translate(55.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="29.673273557887182" y1="0" x2="243.80483483231657" y2="0" style=""></line><g><g transform="translate(0.0,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(62.5,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(125.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(187.5,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(250.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(125.0,-22)"><text x="-58.344" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">anthocyanin module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7c92e39a8dae46d5bbbf232a7c9f2742"><clipPath id="tfef3e8386fd042db915d1e24e03220e2"><rect x="415.0" y="20.0" width="305.0" height="270.0"></rect></clipPath><g clip-path="url(#tfef3e8386fd042db915d1e24e03220e2)"><g class="toyplot-mark-Point" id="t2586dce8d1cc4ea2a709d78bd9352334"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(604.6457171371259, 169.09688733739537)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(579.5380011208595, 211.80294883027815)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(652.281842906582, 184.41735948180826)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(654.6713091366502, 238.26333212075207)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(521.5518736001029, 59.10777830348995)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.31298653354463, 91.11604704605142)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(427.4568965517241, 136.79710331546005)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(557.8058245385869, 107.38026413509932)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(707.5431034482758, 264.9153097794336)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.9568078345219, 223.2659830944241)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(601.3337647876957, 204.08190850962592)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(549.8713721688673, 129.86680826051472)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(473.32611243826796, 136.27515943110924)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(472.5531734649306, 139.13101969212326)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.6500233404241, 217.57252264301678)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(506.21585664032733, 121.06125490649495)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(645.9552416335084, 207.3658886262599)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(662.5437797320825, 231.64348466940407)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.3992572473705, 179.60463086514457)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(478.8878861409736, 114.37905984058949)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.7734104655104, 117.85150514993734)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(599.8036858502711, 199.69119330236947)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.8637289584724, 63.91314494080586)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(531.4121287726807, 48.742239797387455)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(525.4859092153488, 114.30223459265696)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(535.1046876914497, 76.49812112797316)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(555.5661032224006, 113.98866322428553)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.5087982947329, 226.70361569552892)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(584.6709715906928, 184.3789565582743)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.116968912581, 63.283113067076215)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(521.5332380470005, 73.34928792506965)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(530.7888194730349, 55.67924132123678)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.0487384904761, 42.1785983789284)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(573.6308771259238, 67.31156132032312)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.3718095277095, 139.23704588649602)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(554.5665133255175, 57.9887406259757)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.6587732667641, 32.325894156231996)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(542.2466428651236, 69.9045692263481)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(592.1743152892188, 151.5420774334419)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.0291893891084, 43.80080562845393)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:5,3" id="t4a8ff1576fed40c98f927d901a876f2b"><g class="toyplot-Series"><path d="M 427.4568965517241 50.852889267569566 L 472.5531734649306 78.29798199875263 L 473.32611243826796 78.76838406408537 L 478.8878861409736 82.15321770155825 L 479.31298653354463 82.4119290740431 L 497.7734104655104 93.64673782876275 L 506.21585664032733 98.78471670430972 L 515.116968912581 104.20183466712615 L 521.5332380470005 108.10670472372277 L 521.5518736001029 108.11804611414355 L 525.4859092153488 110.51225644942244 L 530.7888194730349 113.73954867240232 L 531.4121287726807 114.11888778196806 L 535.1046876914497 116.36613808460433 L 539.6587732667641 119.13770393162096 L 539.8637289584724 119.26243768681641 L 542.2466428651236 120.71265259622757 L 545.0291893891084 122.40607947327497 L 545.0487384904761 122.4179768390128 L 549.8713721688673 125.35297807573819 L 554.5665133255175 128.21038878124415 L 555.5661032224006 128.81872807865247 L 557.8058245385869 130.18179756957844 L 573.6308771259238 139.81274862505504 L 578.3718095277095 142.69802737322541 L 579.5380011208595 143.40775861063827 L 584.6709715906928 146.53162736818857 L 588.5087982947329 148.8672860297963 L 588.6500233404241 148.95323402240822 L 592.1743152892188 151.09807891797666 L 599.8036858502711 155.74122901508184 L 601.3337647876957 156.6724180443773 L 604.6457171371259 158.68803542064802 L 610.3992572473705 162.1895759616145 L 645.9552416335084 183.82855273355904 L 652.281842906582 187.67885192670323 L 654.6713091366502 189.13305450729464 L 662.5437797320825 193.92415258244148 L 701.9568078345219 217.91048327599367 L 707.5431034482758 221.31024067588626" style="stroke:rgb(33.3%,33.3%,33.3%);stroke-dasharray:5,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2.5" id="t2c136ecdff0f4ee0ae31e87fb1a3d2f2"><g class="toyplot-Series"><path d="M 427.4568965517241 88.71001169879064 L 576.0013433268167 88.71001169879064 L 576.0013433268167 188.58342770973888 L 707.5431034482758 188.58342770973888" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t6b0f6c1953bb4b03873f5f0412a8232a" transform="translate(425.0,280.0)translate(0,10.0)"><line x1="2.456896551724132" y1="0" x2="282.5431034482758" y2="0" style=""></line><g><g transform="translate(11.98187895478266,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(136.821403504411,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(261.6609280540393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(142.5,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t771e2a07269a4dff96032b70e3bf066d" transform="translate(425.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="15.08469022056637" y1="0" x2="247.67410584376802" y2="0" style=""></line><g><g transform="translate(0.0,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(61.104008633096704,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(122.20801726619341,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(183.3120258992901,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(244.41603453238682,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(125.0,-22)"><text x="-53.675999999999995" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">carotenoid module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tf8e7e3fb86db49c1a81ac34f0433eb89";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t47357f09cc054f69a367e67b5d428b1b";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tefffcf226e6148a9be10082c6fe6bf82","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [1.9375968974020132, 1.828626737223392, 1.3246618653037978, 2.119693754229968, 0.602084789019971, 1.083623785263391, 0.6536144034438971, 0.930169951957244, 2.2145494004353163, 1.6908127678773601, 2.052980218509164, 0.09137879450538944, 0.05829853821677261, 0.0057035190386657, 2.0382625470835642, -0.23843461530852827, 2.355856847492808, 1.9370021981016456, 2.900877357317065, 0.5268610535978949, 0.8343053264087448, 2.3586922110440964, 0.5169544477027572, 0.30939686007566536, -0.5252276230738051, 0.17676038079252487, 0.04755856150878321, 2.0753263298604643, 2.596240232369745, 0.3635055039245916, -0.07278526724718987, -0.11839464196598959, 0.47618085140802274, 0.041221232211126696, 2.2003975783898047, 0.5613123359220699, 0.1322890265848624, 0.7716908313274249, 2.2826054819061175, -0.021660191318800204]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t561a02eba30c4dd8b1dea1dcd39d4f59","data","plot data",["x", "y0"],[[-2.1525956212573045, -1.4301276837047385, -1.4177447628929871, -1.3286419931929208, -1.3218316437606465, -1.0260851804740598, -0.8908324036748222, -0.7482315358108121, -0.6454392645719267, -0.6451407124399838, -0.5821152302549424, -0.49715959978747715, -0.4871738312274895, -0.4280169427005538, -0.35505790842445006, -0.3517744019797134, -0.3135987694587184, -0.2690207957116513, -0.2687076080182769, -0.19144628079375695, -0.11622745608918769, -0.10021345891178395, -0.06433185291774723, 0.18919446648193702, 0.26514689290921134, 0.2838299437676151, 0.3660630424333006, 0.4275472032851691, 0.4298097086287411, 0.4862708648452352, 0.6084977090850858, 0.6330104416182244, 0.6860697970007196, 0.7782447733313517, 1.3478718127551217, 1.4492275539900774, 1.4875081584490963, 1.6136296031411212, 2.2450486708542683, 2.3345442954796756], [-0.31944558666669376, 0.17449713782755152, 0.1829631933090904, 0.24388169576157026, 0.24853785055887656, 0.4507361852423242, 0.543206897913593, 0.6407014129319403, 0.7109792645480091, 0.7111833810849381, 0.7542731526372954, 0.8123563053878256, 0.8191834564243107, 0.8596283165665933, 0.9095095393775166, 0.9117544336280516, 0.9378546589205261, 0.9683320886590011, 0.968546211354975, 1.0213688606155094, 1.0727950752288418, 1.0837436543763759, 1.1082754810536448, 1.2816084061928548, 1.3335361755669897, 1.346309554928469, 1.4025313451107875, 1.444567333624402, 1.4461141815819356, 1.4847160016490595, 1.5682810393650384, 1.5850401026574992, 1.6213161520090058, 1.6843350855455994, 2.0737823082856344, 2.1430780214467258, 2.169250014803038, 2.2554777444644616, 2.687171441018512, 2.748358533704645]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td17bf97ba8164352a0906f0d40b1e2c6","data","plot data",["x", "y0"],[[-2.1525956212573045, 0.2271706796955742, 0.2271706796955742, 2.3345442954796756], [0.3367088969480751, 0.3367088969480751, 2.225506118069814, 2.225506118069814]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t343fa6872a15445480bb62b94226a0fe",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3739051719422806, "min": -2.1919564977199095}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t72b801501a934a04a6876dec6ba08ec2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2586dce8d1cc4ea2a709d78bd9352334","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [-1.1850108504577803, -1.8839185399567513, -1.435738625723814, -2.316956958914779, 0.6150201375964197, 0.09118758620429496, -0.6564074945653438, -0.1749850831979293, -2.753130922863941, -2.0715172674473896, -1.7575595580605914, -0.5429894846838847, -0.6478656018806126, -0.69460329266228, -1.978340721771081, -0.39888186308914875, -1.8113036607814605, -2.208619591212812, -1.3569757307137338, -0.2895241431066653, -0.34635258017694603, -1.6857031397096978, 0.5363777253420935, 0.7846577561091937, -0.28826685656113193, 0.3304178142217825, -0.2831350922892608, -2.127775975803929, -1.4351101412038454, 0.5466885361681508, 0.38195016493564304, 0.6711299912533227, 0.8920752818213099, 0.480760811566055, -0.6963384684182509, 0.633333791684707, 1.0533200911734695, 0.438324841094872, -0.897716934777672, 0.8655269867779162]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4a8ff1576fed40c98f927d901a876f2b","data","plot data",["x", "y0"],[[-2.1525956212573045, -1.4301276837047385, -1.4177447628929871, -1.3286419931929208, -1.3218316437606465, -1.0260851804740598, -0.8908324036748222, -0.7482315358108121, -0.6454392645719267, -0.6451407124399838, -0.5821152302549424, -0.49715959978747715, -0.4871738312274895, -0.4280169427005538, -0.35505790842445006, -0.3517744019797134, -0.3135987694587184, -0.2690207957116513, -0.2687076080182769, -0.19144628079375695, -0.11622745608918769, -0.10021345891178395, -0.06433185291774723, 0.18919446648193702, 0.26514689290921134, 0.2838299437676151, 0.3660630424333006, 0.4275472032851691, 0.4298097086287411, 0.4862708648452352, 0.6084977090850858, 0.6330104416182244, 0.6860697970007196, 0.7782447733313517, 1.3478718127551217, 1.4492275539900774, 1.4875081584490963, 1.6136296031411212, 2.2450486708542683, 2.3345442954796756], [0.7501158411448965, 0.3009621220169246, 0.29326373895081015, 0.2378691140613477, 0.2336351631590705, 0.04977146900800704, -0.03431432160514803, -0.12296837367141902, -0.1868736745501828, -0.18705928251068274, -0.22624182370294904, -0.2790581985231082, -0.28526628728932185, -0.3220437484233376, -0.36740191573538233, -0.369443250796465, -0.3931767985923076, -0.42089064118511815, -0.4210853479810221, -0.46911822344012366, -0.5158812880806692, -0.5258370882158308, -0.5481444543186116, -0.7057601536961484, -0.7529792938591979, -0.7645944276824875, -0.8157182218071545, -0.8539425333352628, -0.8553491185092081, -0.8904506600209496, -0.9664383112564896, -0.9816777210779771, -1.0146643846596348, -1.0719689808603816, -1.4261024862720688, -1.4891147055891931, -1.5129135137708838, -1.5913224133230444, -1.983871629489529, -2.039510489786022]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2c136ecdff0f4ee0ae31e87fb1a3d2f2","data","plot data",["x", "y0"],[[-2.1525956212573045, 0.2271706796955742, 0.2271706796955742, 2.3345442954796756], [0.13056365008429324, 0.13056365008429324, -1.503918575306927, -1.503918575306927]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6b0f6c1953bb4b03873f5f0412a8232a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3739051719422806, "min": -2.1919564977199095}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t771e2a07269a4dff96032b70e3bf066d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0913846013138435, "min": -3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



### Inspect the selected partition

`threshold_interval` is **$[\mathrm{lower},\mathrm{upper})$**: every cutoff in this interval gives exactly the same observed groups under $I(t>\tau)$. It is an equivalence interval, **not a confidence interval**. The displayed `cutoff` is just a representative midpoint; these data cannot locate a physiological switch more precisely within the gap.

The profile retains each candidate likelihood, group sizes, lambda, optimizer success, and a descriptive clade cover. The loss below is the difference from the best log likelihood. A loss of 2 is only a convenient descriptive near-tie flag, not a confidence-set threshold.


```python
partition_summary = pd.Series({
    "candidate partitions": len(fit.profile),
    "cutoff lower (included)": fit.threshold_interval[0],
    "cutoff upper (excluded)": fit.threshold_interval[1],
    "generating cutoff": 0.2,
    "all fits completed": fit.complete,
    "one-clade separation": fit.diagnostics["one_clade_separation"],
})
best_partitions = fit.profile.sort_values("log_likelihood", ascending=False).head(5)
best_partitions = best_partitions[["lower", "upper", "n_low", "n_high", "lambda_", "loglik_loss"]]
```


```python
partition_summary
```




    candidate partitions             31
    cutoff lower (included)    0.189194
    cutoff upper (excluded)    0.265147
    generating cutoff               0.2
    all fits completed             True
    one-clade separation          False
    dtype: object




```python
best_partitions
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
      <th>lower</th>
      <th>upper</th>
      <th>n_low</th>
      <th>n_high</th>
      <th>lambda_</th>
      <th>loglik_loss</th>
    </tr>
    <tr>
      <th>partition</th>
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
      <th>19</th>
      <td>0.189194</td>
      <td>0.265147</td>
      <td>24</td>
      <td>16</td>
      <td>1.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>20</th>
      <td>0.265147</td>
      <td>0.283830</td>
      <td>25</td>
      <td>15</td>
      <td>0.524708</td>
      <td>19.169573</td>
    </tr>
    <tr>
      <th>18</th>
      <td>-0.064332</td>
      <td>0.189194</td>
      <td>23</td>
      <td>17</td>
      <td>0.778108</td>
      <td>20.517365</td>
    </tr>
    <tr>
      <th>17</th>
      <td>-0.100213</td>
      <td>-0.064332</td>
      <td>22</td>
      <td>18</td>
      <td>0.829726</td>
      <td>25.430170</td>
    </tr>
    <tr>
      <th>21</th>
      <td>0.283830</td>
      <td>0.366063</td>
      <td>26</td>
      <td>14</td>
      <td>0.629392</td>
      <td>26.767517</td>
    </tr>
  </tbody>
</table>
</div>




```python
profile_canvas = toyplot.Canvas(width=700, height=300)
profile_axes = profile_canvas.cartesian(
    bounds=(65, 650, 25, 245), xlabel="Representative TF cutoff",
    ylabel="Log-likelihood loss from best step",
)
profile_axes.y.ticks.labels.angle = -90
profile_axes.plot(fit.profile.cutoff, fit.profile.loglik_loss, color="#555555")
profile_axes.scatterplot(fit.profile.cutoff, fit.profile.loglik_loss, color="darkcyan", size=5)
profile_axes.scatterplot([fit.cutoff], [0], color="salmon", size=10)
profile_canvas
```




<div class="toyplot" id="t1b96671ceec24d4a8a74a185e4c36a8b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="300.0px" viewBox="0 0 700.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb730fff91aee4bc68d9416562c58dd58"><g class="toyplot-coordinates-Cartesian" id="t52ceaeda76134f278996f2ae8e7bd855"><clipPath id="t6453183aaf1d4572968c157975b89fdb"><rect x="55.0" y="15.0" width="605.0" height="240.0"></rect></clipPath><g clip-path="url(#t6453183aaf1d4572968c157975b89fdb)"><g class="toyplot-mark-Plot" style="fill:none" id="t0f877c58ba6044aabc3fd4a59b5e2194"><g class="toyplot-Series"><path d="M 67.47881355932202 31.16105959946395 L 116.06910222891493 32.468061676902025 L 147.3939574639201 43.07227318786847 L 175.05925790429416 42.34773023803734 L 186.68158203130906 42.29621267672508 L 193.82065055164514 42.25122680475782 L 210.50384697677345 48.62788670864177 L 221.20741569889069 55.31123266575655 L 229.00246811375638 54.529739645008426 L 243.8970438572566 55.922829780086445 L 252.49252783488757 60.9079507125795 L 257.1665767495365 63.075120408486974 L 266.4961097116231 63.97618244676082 L 271.5570803357708 74.32722539266112 L 280.3027293362506 80.72819215965691 L 297.49314154473257 97.24629177028798 L 307.778610146728 114.12837911331835 L 313.6292523387671 130.77214817493763 L 346.256722019105 151.92157769132012 L 383.40172340481365 240.24802354665476 L 394.07080291126505 157.72376928191352 L 405.4479571629127 125.01492083844659 L 421.6504523816285 97.30580362882444 L 428.83716786526554 77.66578534066474 L 435.45759639866833 62.147941772494384 L 455.6026470540644 55.59709509631432 L 472.14587435356873 48.757659995111 L 480.8912497369989 44.156417017167584 L 497.26477768398786 44.21561555856495 L 571.8754683692462 43.73402660528789 L 647.521186440678 45.64055412010012" style="stroke:rgb(33.3%,33.3%,33.3%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t7920e4600b874d648663d58467574297"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(67.47881355932202, 31.16105959946395)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(116.06910222891493, 32.468061676902025)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(147.3939574639201, 43.07227318786847)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.05925790429416, 42.34773023803734)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(186.68158203130906, 42.29621267672508)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(193.82065055164514, 42.25122680475782)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(210.50384697677345, 48.62788670864177)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(221.20741569889069, 55.31123266575655)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.00246811375638, 54.529739645008426)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(243.8970438572566, 55.922829780086445)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(252.49252783488757, 60.9079507125795)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(257.1665767495365, 63.075120408486974)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.4961097116231, 63.97618244676082)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(271.5570803357708, 74.32722539266112)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.3027293362506, 80.72819215965691)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(297.49314154473257, 97.24629177028798)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(307.778610146728, 114.12837911331835)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(313.6292523387671, 130.77214817493763)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(346.256722019105, 151.92157769132012)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(383.40172340481365, 240.24802354665476)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(394.07080291126505, 157.72376928191352)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(405.4479571629127, 125.01492083844659)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(421.6504523816285, 97.30580362882444)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(428.83716786526554, 77.66578534066474)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(435.45759639866833, 62.147941772494384)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(455.6026470540644, 55.59709509631432)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(472.14587435356873, 48.757659995111)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(480.8912497369989, 44.156417017167584)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.26477768398786, 44.21561555856495)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(571.8754683692462, 43.73402660528789)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(647.521186440678, 45.64055412010012)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t262eb91b069b4e859fb44af3db052b61"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(383.40172340481365, 240.24802354665476)"><circle r="5.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t8999a5d05b814e4bb846f5d2b089196b" transform="translate(65.0,245.0)translate(0,10.0)"><line x1="2.47881355932203" y1="0" x2="582.5211864406781" y2="0" style=""></line><g><g transform="translate(41.70249970597519,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(267.1798748397093,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(492.65724997344347,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(292.5,22)"><text x="-70.34400000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Representative TF cutoff</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tfbb490b82be4436e8ed11224596fc176" transform="translate(65.0,245.0)rotate(-90.0)translate(0,-10.0)"><line x1="4.751976453345246" y1="0" x2="213.83894040053605" y2="0" style=""></line><g><g transform="translate(4.751976453345246,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(47.80158116267619,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(90.85118587200714,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(133.9007905813381,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(176.95039529066904,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(220.0,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">50</text></g></g><g transform="translate(110.0,-22)"><text x="-97.68599999999999" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Log-likelihood loss from best step</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t1b96671ceec24d4a8a74a185e4c36a8b";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tb730fff91aee4bc68d9416562c58dd58";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0f877c58ba6044aabc3fd4a59b5e2194","data","plot data",["x", "y0"],[[-1.1739584121173532, -0.958458792074441, -0.8195319697428172, -0.6968354001913695, -0.6452899885059553, -0.613627971347463, -0.5396374150212098, -0.4921667155074833, -0.45759538696402163, -0.39153742556250193, -0.3534161552020817, -0.3326865857192159, -0.2913097825851848, -0.26886420186496407, -0.23007694440601695, -0.15383686844147232, -0.10822045750048581, -0.0822726559147656, 0.062431306782094895, 0.2271706796955742, 0.2744884183384132, 0.32494649310045787, 0.39680512285923486, 0.4286784559569551, 0.45804028673698816, 0.5473842869651605, 0.6207540753516552, 0.659540119309472, 0.7321572851660356, 1.0630582930432366, 1.3985496833725994], [48.56884641773992, 48.26524268287106, 45.8019885873769, 45.970292792426676, 45.98225981550624, 45.99270959135691, 44.51147417771284, 42.95899860860125, 43.14053175531066, 42.81693061089038, 41.65893602158988, 41.15552380432561, 40.94621595019831, 38.5417704237434, 37.054888764732866, 33.217896596707035, 29.296353656413515, 25.430169710243213, 20.517365130693058, 0.0, 19.16957305925139, 26.767517027451717, 33.20407257696556, 37.76625576558442, 41.37089828737902, 42.89259557598622, 44.48132911892648, 45.550152632872965, 45.536401393623024, 45.648269773490554, 45.205402172804085]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7920e4600b874d648663d58467574297","data","point",["x", "y0"],[[-1.1739584121173532, -0.958458792074441, -0.8195319697428172, -0.6968354001913695, -0.6452899885059553, -0.613627971347463, -0.5396374150212098, -0.4921667155074833, -0.45759538696402163, -0.39153742556250193, -0.3534161552020817, -0.3326865857192159, -0.2913097825851848, -0.26886420186496407, -0.23007694440601695, -0.15383686844147232, -0.10822045750048581, -0.0822726559147656, 0.062431306782094895, 0.2271706796955742, 0.2744884183384132, 0.32494649310045787, 0.39680512285923486, 0.4286784559569551, 0.45804028673698816, 0.5473842869651605, 0.6207540753516552, 0.659540119309472, 0.7321572851660356, 1.0630582930432366, 1.3985496833725994], [48.56884641773992, 48.26524268287106, 45.8019885873769, 45.970292792426676, 45.98225981550624, 45.99270959135691, 44.51147417771284, 42.95899860860125, 43.14053175531066, 42.81693061089038, 41.65893602158988, 41.15552380432561, 40.94621595019831, 38.5417704237434, 37.054888764732866, 33.217896596707035, 29.296353656413515, 25.430169710243213, 20.517365130693058, 0.0, 19.16957305925139, 26.767517027451717, 33.20407257696556, 37.76625576558442, 41.37089828737902, 42.89259557598622, 44.48132911892648, 45.550152632872965, 45.536401393623024, 45.648269773490554, 45.205402172804085]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t262eb91b069b4e859fb44af3db052b61","data","point",["x", "y0"],[[0.2271706796955742], [0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8999a5d05b814e4bb846f5d2b089196b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.4095433077123, "min": -1.1849520364570538}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 585.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tfbb490b82be4436e8ed11224596fc176",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 50.0, "min": -1.1038374185849982}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



The selected fit may put lambda at a boundary; inspect the profile and `optimizer_records` rather than hiding the endpoint. `low_clades` and `high_clades` in the full profile list maximal descendant clades containing only one group, including isolated tips. If one group is entirely a single clade, `one_clade_separation` is flagged. **These covers do not count evolutionary transitions**: ancestral predictor states and transition histories have not been reconstructed.

`diagnostics["whitened_leverage"]` reports the selected design's leverage in tip-order Cholesky-whitened coordinates. It is a design diagnostic, not a raw-tip influence score. Both clade representation and leverage help identify fragile examples, but neither replaces a comparison that selects the cutoff within each clade-held-out training fold. Such predictive validation is a separate future extension.

The selected jump estimates below are in pathway-score units. Opposite signs were not imposed by the fitter. Their presence is descriptive: the whole-search shape test is not a joint confidence statement that both jumps have opposite signs.


```python
fit.params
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
      <th>anthocyanin_module</th>
      <th>carotenoid_module</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.336709</td>
      <td>0.130564</td>
    </tr>
    <tr>
      <th>step</th>
      <td>1.888797</td>
      <td>-1.634482</td>
    </tr>
  </tbody>
</table>
</div>



## Bootstrap the entire search

Define $\Delta=2(\ell_{\mathrm{best\ step}}-\ell_{\mathrm{continuous}})$. These models are nonnested: **$\Delta$ can be negative**, and it is never clipped to zero. A conventional chi-square likelihood-ratio reference does not account for the cutoff search. [Davies (1987)](https://doi.org/10.1093/biomet/74.1.33) discusses the general difficulty of testing with a nuisance parameter present only under the alternative; his analytic test is not the nonnested bootstrap used here.

`compare_linear()` simulates new responses under the fitted continuous model, keeping the tree, TF values, and nuisance covariates fixed. For every bootstrap replicate it refits the continuous model, searches **all** eligible partitions again, and re-estimates residual covariance and any free lambda in each fit. This follows the simulation-based model comparison principle discussed by [Boettiger, Coop, and Ralph (2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3448289/); the code here implements the specific continuous-versus-step comparison described above.

The p-value is $(1+\#\{\Delta^*\geq\Delta\})/(B+1)$. It measures whether the observed step advantage is unusually large under the fitted continuous model. It is a **plug-in parametric bootstrap**: null-parameter estimation and model misspecification can still affect calibration. We use 199 replicates for a runnable tutorial, giving minimum p-value 0.005 (the example reaches this resolution limit); use at least 999 and assess Monte Carlo precision for an empirical analysis.


```python
comparison = fit.compare_linear(nrep=199, seed=81051)
```


```python
bootstrap_summary = pd.Series({
    "observed delta": comparison.statistic,
    "whole-search p-value": comparison.pvalue,
    "Monte Carlo SE (approximate)": comparison.mcse,
    "bootstrap replicates": len(comparison.replicates),
    "failed replicates": int((~comparison.replicates.success).sum()),
    "completed entire search": comparison.complete,
})
```


```python
bootstrap_summary
```




    observed delta                  74.174074
    whole-search p-value                0.005
    Monte Carlo SE (approximate)        0.005
    bootstrap replicates                  199
    failed replicates                       0
    completed entire search              True
    dtype: object




```python
bootstrap_canvas = toyplot.Canvas(width=700, height=300)
bootstrap_axes = bootstrap_canvas.cartesian(
    bounds=(65, 650, 25, 245), xlabel="Best-step versus continuous delta",
    ylabel="Bootstrap replicates",
)
bootstrap_axes.y.ticks.labels.angle = -90
counts, edges = np.histogram(comparison.replicates.statistic.dropna(), bins=20)
bootstrap_axes.bars((counts, edges), color="#b8c9d9")
bootstrap_axes.plot([comparison.statistic, comparison.statistic],
                    [0, max(counts) + 2], color="salmon",
                    style={"stroke-width": 2.5})
bootstrap_canvas
```




<div class="toyplot" id="t9c8b4f9d7ad3430081803039a0d77d05" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="300.0px" viewBox="0 0 700.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t39ddb91bfb764c02830cb6f8e7ce9c0e"><g class="toyplot-coordinates-Cartesian" id="tf39708e354a84c988535c72cf29368dc"><clipPath id="tecbea5069ead4acfbcb4528cb006d3af"><rect x="55.0" y="15.0" width="605.0" height="240.0"></rect></clipPath><g clip-path="url(#tecbea5069ead4acfbcb4528cb006d3af)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="t6b1b86378841481680b97ce1eef9e1d2"><g class="toyplot-Series"><rect class="toyplot-Datum" x="104.02985551553361" y="232.05882352941177" width="10.730231722075388" height="12.941176470588232" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="114.760087237609" y="245.0" width="10.730231722075374" height="0.0" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="125.49031895968437" y="238.52941176470588" width="10.73023172207536" height="6.470588235294116" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="136.22055068175973" y="238.52941176470588" width="10.730231722075388" height="6.470588235294116" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="146.95078240383512" y="238.52941176470588" width="10.730231722075388" height="6.470588235294116" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="157.6810141259105" y="232.05882352941177" width="10.73023172207536" height="12.941176470588232" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="168.41124584798587" y="212.64705882352942" width="10.730231722075388" height="32.35294117647058" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="179.14147757006126" y="180.2941176470588" width="10.730231722075388" height="64.70588235294119" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="189.87170929213664" y="154.41176470588235" width="10.73023172207536" height="90.58823529411765" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="200.601941014212" y="115.58823529411764" width="10.730231722075388" height="129.41176470588238" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="211.3321727362874" y="154.41176470588235" width="10.73023172207536" height="90.58823529411765" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="222.06240445836275" y="37.94117647058824" width="10.730231722075388" height="207.05882352941177" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="232.79263618043814" y="115.58823529411764" width="10.73023172207536" height="129.41176470588238" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="243.5228679025135" y="63.82352941176471" width="10.730231722075388" height="181.1764705882353" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="254.25309962458888" y="154.41176470588235" width="10.730231722075388" height="90.58823529411765" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="264.9833313466643" y="128.52941176470588" width="10.73023172207536" height="116.47058823529412" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="275.71356306873963" y="206.17647058823528" width="10.730231722075416" height="38.823529411764724" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="286.44379479081505" y="206.17647058823528" width="10.73023172207536" height="38.823529411764724" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="297.1740265128904" y="232.05882352941177" width="10.73023172207536" height="12.941176470588232" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="307.90425823496577" y="225.58823529411765" width="10.730231722075416" height="19.411764705882348" style="fill:rgb(72.2%,78.8%,85.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2.5" id="t99bc37a3d38343bf96e589b5aa1b55f4"><g class="toyplot-Series"><path d="M 621.5986131066669 245.0 L 621.5986131066669 25.0" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.5"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t88b2f969e4d944dbaedb32b107a41d2b" transform="translate(65.0,245.0)translate(0,10.0)"><line x1="39.02985551553362" y1="0" x2="556.5986131066669" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-7.2250000000000005" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-40</text></g><g transform="translate(195.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(390.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(585.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">80</text></g></g><g transform="translate(292.5,22)"><text x="-98.02199999999999" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Best-step versus continuous delta</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t17c508c6357f4e9f9f0afb664f90a828" transform="translate(65.0,245.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="220.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(64.70588235294117,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(129.41176470588235,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(194.11764705882354,-6)rotate(90)"><text x="-11.12" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g></g><g transform="translate(110.0,-22)"><text x="-58.014" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Bootstrap replicates</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t9c8b4f9d7ad3430081803039a0d77d05";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t39ddb91bfb764c02830cb6f8e7ce9c0e";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6b1b86378841481680b97ce1eef9e1d2","data","bar data",["left", "right", "baseline", "magnitude0"],[[-31.99387579168541, -29.79280261792636, -27.591729444167306, -25.390656270408257, -23.189583096649205, -20.988509922890152, -18.787436749131103, -16.58636357537205, -14.385290401612998, -12.184217227853946, -9.983144054094893, -7.782070880335844, -5.580997706576792, -3.379924532817739, -1.1788513590586902, 1.0222218147003659, 3.223294988459415, 5.424368162218464, 7.62544133597752, 9.826514509736569], [-29.79280261792636, -27.591729444167306, -25.390656270408257, -23.189583096649205, -20.988509922890152, -18.787436749131103, -16.58636357537205, -14.385290401612998, -12.184217227853946, -9.983144054094893, -7.782070880335844, -5.580997706576792, -3.379924532817739, -1.1788513590586902, 1.0222218147003659, 3.223294988459415, 5.424368162218464, 7.62544133597752, 9.826514509736569, 12.027587683495625], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2.0, 0.0, 1.0, 1.0, 1.0, 2.0, 5.0, 10.0, 14.0, 20.0, 14.0, 32.0, 20.0, 28.0, 14.0, 18.0, 6.0, 6.0, 2.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t99bc37a3d38343bf96e589b5aa1b55f4","data","plot data",["x", "y0"],[[74.17407448341885, 74.17407448341885], [0.0, 34.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t88b2f969e4d944dbaedb32b107a41d2b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80.0, "min": -40.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 585.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t17c508c6357f4e9f9f0afb664f90a828",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 34.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



The histogram contains the full-search statistics simulated under continuous regression. The salmon line is the observed statistic. A small p-value indicates that the observed relative fit is unusual under the specified linear comparator. To describe the step as better fitting, also confirm that the observed delta is positive, as it is here. It does not show molecular bistability, causation, or that a discontinuity fits better than every smooth nonlinear relationship; a steep sigmoid can also resemble a step.

`comparison.replicates` retains each bootstrap result; `comparison.partitions` retains each searched cutoff within every replicate. If a candidate fails, the replicate is marked incomplete. If any replicate fails, the p-value is withheld instead of discarding failures and changing the denominator. Inspect errors and model identification before rerunning.

## A continuous relationship as a control

Now keep the same species design and simulate strong opposing **continuous** TF slopes using `mechanism="reciprocal"`. Reusing the seed keeps this comparison reproducible; it does not select a favorable dataset. A strong TF association alone should not be mistaken for a switch. We fit and bootstrap this dataset independently, still searching all partitions. First inspect the new response values on the same tree and predictor design:


```python
continuous_example = simulate_flower_pigments(mechanism="reciprocal", seed=81031)
```


```python
control_canvas = toyplot.Canvas(width=740, height=320)
for idx, response in enumerate(responses):
    ax = control_canvas.cartesian(
        bounds=(55 + 370 * idx, 340 + 370 * idx, 25, 270),
        xlabel="TF population expression", ylabel=response.replace("_", " "),
    )
    ax.y.ticks.labels.angle = -90
    ax.scatterplot(continuous_example.population[predictor],
                   continuous_example.population[response], color=colors[idx], size=5)
control_canvas
```




<div class="toyplot" id="tf4edd2ba716241988a4498242a8391e1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="740.0px" height="320.0px" viewBox="0 0 740.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3c3c8127e77f4079a5b354bf3b89679c"><g class="toyplot-coordinates-Cartesian" id="t8239feb3f61446f592c96cf9d0750100"><clipPath id="t5cd8cc858b7249ce9847813591d590ab"><rect x="45.0" y="15.0" width="305.0" height="265.0"></rect></clipPath><g clip-path="url(#t5cd8cc858b7249ce9847813591d590ab)"><g class="toyplot-mark-Point" id="t287475a658284b2087aedd7ce28389cb"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(234.6457171371259, 138.70954049293337)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(209.53800112085938, 168.47342648954793)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.281842906582, 134.03900277222317)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.67130913665017, 81.61986796651556)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.55187360010294, 185.06937305980475)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(109.31298653354457, 193.1256306723307)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(57.45689655172413, 267.55)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(187.80582453858688, 131.3023742759871)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(337.5431034482758, 27.450000000000003)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.9568078345219, 65.63754732151259)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.33376478769569, 134.43567980258285)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(179.87137216886737, 191.53932420496312)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(103.32611243826796, 263.3759867729712)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(102.55317346493058, 267.404003530747)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.65002334042413, 146.92287443196977)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(136.21585664032733, 252.1596631816388)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(275.9552416335085, 74.63744610777567)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(292.54377973208244, 85.99182945785171)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(240.3992572473706, 72.59270289461438)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.88788614097362, 228.6975026408975)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(127.77341046551038, 192.0605854282454)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.8036858502711, 116.5104301535655)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.86372895847236, 173.7638582750005)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(161.41212877268066, 194.58131707347735)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(155.48590921534878, 252.72510226579388)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(165.10468769144967, 199.59868894868927)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(185.56610322240059, 189.11963765067318)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.50879829473288, 144.70931545782182)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(214.6709715906928, 115.28717895452156)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(145.11696891258097, 206.00967960235263)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.53323804700045, 227.73465755514363)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(160.78881947303492, 222.18347609963664)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.04873849047618, 171.6160857405744)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(203.6308771259238, 173.0599457483403)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.37180952770956, 146.04203335462736)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(184.56651332551752, 157.5638525999265)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.65877326676406, 198.25947804563248)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.24664286512353, 155.4945810034412)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.17431528921884, 128.27041383357206)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.02918938910835, 203.09488271222187)"><circle r="2.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t91637bbe9eab4634aabd4311572f4e60" transform="translate(55.0,270.0)translate(0,10.0)"><line x1="2.456896551724132" y1="0" x2="282.5431034482758" y2="0" style=""></line><g><g transform="translate(11.98187895478266,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(136.821403504411,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(261.6609280540393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(142.5,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="ta7427bfb864847228da37e24bc32eaf1" transform="translate(55.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.449999999999991" y1="0" x2="242.55" y2="0" style=""></line><g><g transform="translate(20.379744219659692,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(83.57458275322904,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(146.76942128679838,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(209.96425982036772,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(122.5,-22)"><text x="-58.344" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">anthocyanin module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t118b14f8a47c4b71aea7a3918b079e64"><clipPath id="td6ee0dc023844f85a513724acd98b0c3"><rect x="415.0" y="15.0" width="305.0" height="265.0"></rect></clipPath><g clip-path="url(#td6ee0dc023844f85a513724acd98b0c3)"><g class="toyplot-mark-Point" id="t32d6be09fe054473a8a604adebcf82e5"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(604.6457171371259, 108.50376472119896)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(579.5380011208595, 129.27998010275002)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(652.281842906582, 155.9523146799294)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(654.6713091366502, 206.18792508881472)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(521.5518736001029, 38.81191033876796)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.31298653354463, 37.84668079806445)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(427.4568965517241, 42.41846305298985)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(557.8058245385869, 107.933718840897)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(707.5431034482758, 267.55)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.9568078345219, 226.0538438499844)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(601.3337647876957, 137.70831405952487)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(549.8713721688673, 122.60553375792932)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(473.32611243826796, 74.33562839728125)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(472.5531734649306, 76.36475614058935)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.6500233404241, 140.91582547072505)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(506.21585664032733, 83.84161006261844)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(645.9552416335084, 172.17594937767583)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(662.5437797320825, 205.7780259461911)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.3992572473705, 122.04023554930353)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(478.8878861409736, 58.520845376251145)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.7734104655104, 74.9865255188291)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(599.8036858502711, 132.66919918305652)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.8637289584724, 56.0743132856753)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(531.4121287726807, 36.42838643236955)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(525.4859092153488, 91.35394006199107)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(535.1046876914497, 64.06083164526594)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(555.5661032224006, 112.31051947520929)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.5087982947329, 149.04885497653683)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(584.6709715906928, 108.17838277859016)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.116968912581, 38.03284553653553)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(521.5332380470005, 51.63913644700261)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(530.7888194730349, 42.242791640418545)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.0487384904761, 40.139160072699596)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(573.6308771259238, 82.98100182583872)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.3718095277095, 63.029906883691446)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(554.5665133255175, 61.11424826721128)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.6587732667641, 27.450000000000003)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(542.2466428651236, 63.15883195022724)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(592.1743152892188, 83.87013065529024)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.0291893891084, 41.58796598812862)"><circle r="2.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t10e4741f624543f2a0d925d665a1e536" transform="translate(425.0,270.0)translate(0,10.0)"><line x1="2.456896551724132" y1="0" x2="282.5431034482758" y2="0" style=""></line><g><g transform="translate(11.98187895478266,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(136.821403504411,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(261.6609280540393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(142.5,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t39064794f0904f6f9d215b87aca053c4" transform="translate(425.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.4499999999999766" y1="0" x2="242.55" y2="0" style=""></line><g><g transform="translate(3.594068597794433,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(58.68646992578318,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(113.77887125377192,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(168.87127258176068,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(223.9636739097494,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(122.5,-22)"><text x="-53.675999999999995" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">carotenoid module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tf4edd2ba716241988a4498242a8391e1";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t3c3c8127e77f4079a5b354bf3b89679c";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t287475a658284b2087aedd7ce28389cb","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [0.7550597147026609, 0.2840736866142457, 0.8289666638948675, 1.658451096834155, 0.02145814782398553, -0.10602469412119098, -1.283721655687677, 0.8722712843312714, 2.5156392663670246, 1.9113565716462015, 0.822689615965566, -0.08092285820899181, -1.2176717483869157, -1.281411396295599, 0.6250912848494312, -1.0401837786158683, 1.7689414789724176, 1.5892688409286548, 1.8012976533152816, -0.6689167402757339, -0.08917133601790916, 1.1063401492206735, 0.2003574859210152, -0.1290595880290752, -1.0491313303032532, -0.20845486763797355, -0.04263355151182234, 0.6601188128171164, 1.1256969705597157, -0.3099028783051393, -0.653680605361924, -0.5658382817747191, 0.2343440041915735, 0.21149625204487002, 0.6390297820080949, 0.45670762544180094, -0.18726309099714267, 0.4894519388145784, 0.9202492602668292, -0.26377890745928634]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t91637bbe9eab4634aabd4311572f4e60",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3739051719422806, "min": -2.1919564977199095}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta7427bfb864847228da37e24bc32eaf1",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5544082553675826, "min": -1.322490644688235}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 245.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t32d6be09fe054473a8a604adebcf82e5","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [-0.13386668805835594, -0.5109824949708435, -0.9951206689158759, -1.9069634856740558, 1.131132707548407, 1.1486529012128122, 1.0656690024405, -0.12351960086373151, -3.0207663592476814, -2.2675562041308046, -0.6639679113551709, -0.38983246004887917, 0.48633020843377717, 0.44949885430151093, -0.7221884886740737, 0.3137840598507091, -1.2896011109855579, -1.899523273725709, -0.3795715493788151, 0.7733894514476713, 0.4745155642023019, -0.5725013069777664, 0.8177972469258643, 1.1743968210911855, 0.17742532764282198, 0.6728313683822256, -0.20296432515983368, -0.8698137384320641, -0.1279605751504858, 1.1452737648168005, 0.8983015765931844, 1.0688576710833044, 1.1070413682359315, 0.32940523838050534, 0.6915440172543801, 0.7263157565560572, 1.3373664179130296, 0.6892038566618468, 0.3132663733461398, 1.0807436233472372]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t10e4741f624543f2a0d925d665a1e536",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3739051719422806, "min": -2.1919564977199095}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t39064794f0904f6f9d215b87aca053c4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.381837160537118, "min": -3.06523710187177}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 245.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>




```python
continuous_fit = continuous_example.tree.pcm.pgls_threshold(
    responses, predictor, data=continuous_example.population,
)
```


```python
continuous_comparison = continuous_fit.compare_linear(nrep=199, seed=81052)
```


```python
shape_comparison = pd.DataFrame({
    "generating relationship": ["step", "continuous"],
    "delta": [comparison.statistic, continuous_comparison.statistic],
    "whole-search p-value": [comparison.pvalue, continuous_comparison.pvalue],
    "complete": [comparison.complete, continuous_comparison.complete],
})
```


```python
shape_comparison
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
      <th>generating relationship</th>
      <th>delta</th>
      <th>whole-search p-value</th>
      <th>complete</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>step</td>
      <td>74.174074</td>
      <td>0.005</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>continuous</td>
      <td>-61.182068</td>
      <td>0.410</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



## Shared locations, separate locations, and smooth transitions

A step-versus-line comparison leaves two questions open: **do the pathways change at the same TF level, and can a smooth curve explain the pattern?** Both responses retain their full residual covariance in these extensions. With `cutoffs="response_specific"`, the step fit enumerates every admissible pair of partitions for two responses. It solves a joint generalized least-squares problem for each pair; fitting two independent regressions would discard cross-pathway information.

The sigmoid replaces the indicator by

$$g_j(t)=\operatorname{logistic}\{2\log(9)(t-\tau_j)/w_j\}.$$

Here $w_j>0$ spans the **10–90% transition in the original TF units**. Each pathway has its own width even when its cutoff location is shared. Amplitudes can be positive or negative. A very narrow sigmoid may be indistinguishable from a step with this species sampling.

For this extension demonstration, fix lambda to the simulator's value of 0.7, declared before fitting. All compared models use that setting. Real analyses can estimate lambda, refitting it in every search and bootstrap replicate. Bounds are explicit analysis settings retained across bootstrap replicates. The sigmoid uses deterministic multistart optimization; this is **not an exhaustive search**.


```python
shared_step = tree.pcm.pgls_threshold(
    responses, predictor, data=data, lambda_=0.7,
)
separate_step = tree.pcm.pgls_threshold(
    responses, predictor, data=data, lambda_=0.7,
    cutoffs="response_specific",
)
smooth = tree.pcm.pgls_sigmoid(
    responses, predictor, data=data, lambda_=0.7,
    cutoff_bounds=(-2, 2), width_bounds=(0.05, 4),
)
```


```python
location_comparison = pd.DataFrame({
    "separate step location": separate_step.cutoff,
    "step interval lower": separate_step.threshold_interval.lower,
    "step interval upper": separate_step.threshold_interval.upper,
    "shared sigmoid location": smooth.cutoff,
    "sigmoid 10–90% width": smooth.width,
})
location_comparison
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
      <th>separate step location</th>
      <th>step interval lower</th>
      <th>step interval upper</th>
      <th>shared sigmoid location</th>
      <th>sigmoid 10–90% width</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>anthocyanin_module</th>
      <td>0.227171</td>
      <td>0.189194</td>
      <td>0.265147</td>
      <td>0.236242</td>
      <td>0.050000</td>
    </tr>
    <tr>
      <th>carotenoid_module</th>
      <td>0.227171</td>
      <td>0.189194</td>
      <td>0.265147</td>
      <td>0.236242</td>
      <td>0.074894</td>
    </tr>
  </tbody>
</table>
</div>




```python
curve_canvas = toyplot.Canvas(width=740, height=340)
for j, response in enumerate(responses):
    ax = curve_canvas.cartesian(
        bounds=(55 + 370*j, 340 + 370*j, 30, 280),
        xlabel="TF population expression", ylabel=response.replace("_", " "),
    )
    ax.y.ticks.labels.angle = -90
    ax.scatterplot(data[predictor], data[response], color=colors[j], size=5)
    ax.plot(data[predictor].iloc[order], separate_step.fittedvalues[response].iloc[order],
            color=colors[j], style={"stroke-dasharray": "5,3"})
    ax.plot(data[predictor].iloc[order], smooth.fittedvalues[response].iloc[order], color="#555555")
curve_canvas
```




<div class="toyplot" id="tcb15dc7fe4a0414395bd85ba46caa358" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="740.0px" height="340.0px" viewBox="0 0 740.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te04ff3a49be643acbb44ee0fd1e489dc"><g class="toyplot-coordinates-Cartesian" id="tfd8195c03a604ce3b9507ba109818452"><clipPath id="t308606e0536e4f9ebcbce12385b8ac46"><rect x="45.0" y="20.0" width="305.0" height="270.0"></rect></clipPath><g clip-path="url(#t308606e0536e4f9ebcbce12385b8ac46)"><g class="toyplot-mark-Point" id="td79deb817ccc4aedbf3df4a5ab168b6b"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(234.6457171371259, 96.40019391237418)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(209.53800112085938, 103.210828923538)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.281842906582, 134.70863341851265)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.67130913665017, 85.01914036062699)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.55187360010294, 179.86970068625183)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(109.31298653354457, 149.77351342103807)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(57.45689655172413, 176.64909978475643)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(187.80582453858688, 159.36437800267225)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(337.5431034482758, 79.09066247279273)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.9568078345219, 111.82420200766498)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.33376478769569, 89.18873634317725)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(179.87137216886737, 211.78882534341318)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(103.32611243826796, 213.85634136145168)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(102.55317346493058, 217.14353006008338)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.65002334042413, 90.10859080727724)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(136.21585664032733, 232.40216345678303)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(275.9552416335085, 70.25894703169949)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(292.54377973208244, 96.43736261864714)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(240.3992572473706, 36.19516516768343)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.88788614097362, 184.5711841501316)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(127.77341046551038, 165.35591709945345)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.8036858502711, 70.08173680974397)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.86372895847236, 185.19034701857765)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(161.41212877268066, 198.16269624527092)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(155.48590921534878, 250.3267264421128)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(165.10468769144967, 206.4524762004672)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(185.56610322240059, 214.52758990570106)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.50879829473288, 87.79210438372098)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(214.6709715906928, 55.23498547689093)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(145.11696891258097, 194.78090600471302)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.53323804700045, 222.04907920294934)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(160.78881947303492, 224.89966512287435)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.04873849047618, 187.7386967869986)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(203.6308771259238, 214.92367298680455)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.37180952770956, 79.97515135063722)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(184.56651332551752, 182.41797900487066)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.65877326676406, 209.2319358384461)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(172.24664286512353, 169.26932304203595)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(222.17431528921884, 74.83715738086767)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(175.02918938910835, 218.853761957425)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:5,3" id="tee225b7d698b4e40a5c488a16b9bbb32"><g class="toyplot-Series"><path d="M 57.45689655172413 196.97138272715353 L 102.55317346493058 196.97138272715353 L 103.32611243826796 196.97138272715353 L 108.88788614097362 196.97138272715353 L 109.31298653354457 196.97138272715353 L 127.77341046551038 196.97138272715353 L 136.21585664032733 196.97138272715353 L 145.11696891258097 196.97138272715353 L 151.53323804700045 196.97138272715353 L 151.55187360010294 196.97138272715353 L 155.48590921534878 196.97138272715353 L 160.78881947303492 196.97138272715353 L 161.41212877268066 196.97138272715353 L 165.10468769144967 196.97138272715353 L 169.65877326676406 196.97138272715353 L 169.86372895847236 196.97138272715353 L 172.24664286512353 196.97138272715353 L 175.02918938910835 196.97138272715353 L 175.04873849047618 196.97138272715353 L 179.87137216886737 196.97138272715353 L 184.56651332551752 196.97138272715353 L 185.56610322240059 196.97138272715353 L 187.80582453858688 196.97138272715353 L 203.6308771259238 196.97138272715353 L 208.37180952770956 79.79748685989397 L 209.53800112085938 79.79748685989397 L 214.6709715906928 79.79748685989397 L 218.50879829473288 79.79748685989397 L 218.65002334042413 79.79748685989397 L 222.17431528921884 79.79748685989397 L 229.8036858502711 79.79748685989397 L 231.33376478769569 79.79748685989397 L 234.6457171371259 79.79748685989397 L 240.3992572473706 79.79748685989397 L 275.9552416335085 79.79748685989397 L 282.281842906582 79.79748685989397 L 284.67130913665017 79.79748685989397 L 292.54377973208244 79.79748685989397 L 331.9568078345219 79.79748685989397 L 337.5431034482758 79.79748685989397" style="stroke:rgb(0%,54.5%,54.5%);stroke-dasharray:5,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="taf0b7d120481496b9cb27119ad94f477"><g class="toyplot-Series"><path d="M 57.45689655172413 197.4084227510413 L 102.55317346493058 197.4084227510413 L 103.32611243826796 197.4084227510413 L 108.88788614097362 197.4084227510413 L 109.31298653354457 197.4084227510413 L 127.77341046551038 197.4084227510413 L 136.21585664032733 197.4084227510413 L 145.11696891258097 197.4084227510413 L 151.53323804700045 197.4084227510413 L 151.55187360010294 197.4084227510413 L 155.48590921534878 197.4084227510413 L 160.78881947303492 197.4084227510413 L 161.41212877268066 197.4084227510413 L 165.10468769144967 197.4084227510413 L 169.65877326676406 197.4084227510413 L 169.86372895847236 197.4084227510413 L 172.24664286512353 197.4084227510413 L 175.02918938910835 197.4084227510413 L 175.04873849047618 197.4084227510413 L 179.87137216886737 197.4084227510413 L 184.56651332551752 197.40842275103714 L 185.56610322240059 197.40842275102423 L 187.80582453858688 197.40842275064242 L 203.6308771259238 195.54216871795202 L 208.37180952770956 87.58320790082229 L 209.53800112085938 80.70632478520373 L 214.6709715906928 78.92664885641196 L 218.50879829473288 78.92534129249832 L 218.65002334042413 78.92534022675157 L 222.17431528921884 78.92533541630037 L 229.8036858502711 78.92533538240656 L 231.33376478769569 78.9253353824059 L 234.6457171371259 78.92533538240582 L 240.3992572473706 78.92533538240582 L 275.9552416335085 78.92533538240582 L 282.281842906582 78.92533538240582 L 284.67130913665017 78.92533538240582 L 292.54377973208244 78.92533538240582 L 331.9568078345219 78.92533538240582 L 337.5431034482758 78.92533538240582" style="stroke:rgb(33.3%,33.3%,33.3%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t1973fbec281e4442b9d883c8aaec15ed" transform="translate(55.0,280.0)translate(0,10.0)"><line x1="2.456896551724132" y1="0" x2="282.5431034482758" y2="0" style=""></line><g><g transform="translate(11.98187895478266,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(136.821403504411,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(261.6609280540393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(142.5,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tdd33fab517de4a6eafbbe8d16fb4c754" transform="translate(55.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="29.673273557887182" y1="0" x2="243.80483483231657" y2="0" style=""></line><g><g transform="translate(0.0,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(62.5,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(125.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(187.5,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(250.0,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(125.0,-22)"><text x="-58.344" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">anthocyanin module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="te827844ec3644202be19e8cbc08abde1"><clipPath id="t2421acb0d8ce4cf29ac8d0cc5d01ef2a"><rect x="415.0" y="20.0" width="305.0" height="270.0"></rect></clipPath><g clip-path="url(#t2421acb0d8ce4cf29ac8d0cc5d01ef2a)"><g class="toyplot-mark-Point" id="t788fc213c22e4dfa8bddf34381c7d623"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(604.6457171371259, 169.09688733739537)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(579.5380011208595, 211.80294883027815)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(652.281842906582, 184.41735948180826)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(654.6713091366502, 238.26333212075207)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(521.5518736001029, 59.10777830348995)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.31298653354463, 91.11604704605142)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(427.4568965517241, 136.79710331546005)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(557.8058245385869, 107.38026413509932)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(707.5431034482758, 264.9153097794336)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(701.9568078345219, 223.2659830944241)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(601.3337647876957, 204.08190850962592)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(549.8713721688673, 129.86680826051472)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(473.32611243826796, 136.27515943110924)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(472.5531734649306, 139.13101969212326)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.6500233404241, 217.57252264301678)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(506.21585664032733, 121.06125490649495)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(645.9552416335084, 207.3658886262599)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(662.5437797320825, 231.64348466940407)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.3992572473705, 179.60463086514457)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(478.8878861409736, 114.37905984058949)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.7734104655104, 117.85150514993734)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(599.8036858502711, 199.69119330236947)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.8637289584724, 63.91314494080586)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(531.4121287726807, 48.742239797387455)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(525.4859092153488, 114.30223459265696)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(535.1046876914497, 76.49812112797316)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(555.5661032224006, 113.98866322428553)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.5087982947329, 226.70361569552892)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(584.6709715906928, 184.3789565582743)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.116968912581, 63.283113067076215)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(521.5332380470005, 73.34928792506965)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(530.7888194730349, 55.67924132123678)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.0487384904761, 42.1785983789284)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(573.6308771259238, 67.31156132032312)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.3718095277095, 139.23704588649602)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(554.5665133255175, 57.9887406259757)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.6587732667641, 32.325894156231996)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(542.2466428651236, 69.9045692263481)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(592.1743152892188, 151.5420774334419)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.0291893891084, 43.80080562845393)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:5,3" id="t87484a10c5d3422ca92423f6890c4698"><g class="toyplot-Series"><path d="M 427.4568965517241 88.5152750528268 L 472.5531734649306 88.5152750528268 L 473.32611243826796 88.5152750528268 L 478.8878861409736 88.5152750528268 L 479.31298653354463 88.5152750528268 L 497.7734104655104 88.5152750528268 L 506.21585664032733 88.5152750528268 L 515.116968912581 88.5152750528268 L 521.5332380470005 88.5152750528268 L 521.5518736001029 88.5152750528268 L 525.4859092153488 88.5152750528268 L 530.7888194730349 88.5152750528268 L 531.4121287726807 88.5152750528268 L 535.1046876914497 88.5152750528268 L 539.6587732667641 88.5152750528268 L 539.8637289584724 88.5152750528268 L 542.2466428651236 88.5152750528268 L 545.0291893891084 88.5152750528268 L 545.0487384904761 88.5152750528268 L 549.8713721688673 88.5152750528268 L 554.5665133255175 88.5152750528268 L 555.5661032224006 88.5152750528268 L 557.8058245385869 88.5152750528268 L 573.6308771259238 88.5152750528268 L 578.3718095277095 191.04713148235177 L 579.5380011208595 191.04713148235177 L 584.6709715906928 191.04713148235177 L 588.5087982947329 191.04713148235177 L 588.6500233404241 191.04713148235177 L 592.1743152892188 191.04713148235177 L 599.8036858502711 191.04713148235177 L 601.3337647876957 191.04713148235177 L 604.6457171371259 191.04713148235177 L 610.3992572473705 191.04713148235177 L 645.9552416335084 191.04713148235177 L 652.281842906582 191.04713148235177 L 654.6713091366502 191.04713148235177 L 662.5437797320825 191.04713148235177 L 701.9568078345219 191.04713148235177 L 707.5431034482758 191.04713148235177" style="stroke:rgb(98%,50.2%,44.7%);stroke-dasharray:5,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t82b01518864e450193a33b51fbb49402"><g class="toyplot-Series"><path d="M 427.4568965517241 87.54542169118979 L 472.5531734649306 87.54542169118979 L 473.32611243826796 87.54542169118979 L 478.8878861409736 87.54542169118979 L 479.31298653354463 87.54542169118979 L 497.7734104655104 87.54542169118979 L 506.21585664032733 87.54542169118979 L 515.116968912581 87.54542169118979 L 521.5332380470005 87.54542169118979 L 521.5518736001029 87.54542169118979 L 525.4859092153488 87.54542169118979 L 530.7888194730349 87.54542169118979 L 531.4121287726807 87.54542169118979 L 535.1046876914497 87.54542169118979 L 539.6587732667641 87.54542169118986 L 539.8637289584724 87.54542169118989 L 542.2466428651236 87.54542169119082 L 545.0291893891084 87.54542169120387 L 545.0487384904761 87.54542169120407 L 549.8713721688673 87.54542169252197 L 554.5665133255175 87.54542180116972 L 555.5661032224006 87.54542197263112 L 557.8058245385869 87.54542400185039 L 573.6308771259238 93.8194728864631 L 578.3718095277095 176.65664041666304 L 579.5380011208595 186.9114411474674 L 584.6709715906928 192.9491375979396 L 588.5087982947329 192.99957626189956 L 588.6500233404241 192.9997511202361 L 592.1743152892188 193.00093796175778 L 599.8036858502711 193.00098277522403 L 601.3337647876957 193.00098280149328 L 604.6457171371259 193.00098280930453 L 610.3992572473705 193.00098280966634 L 645.9552416335084 193.00098280966796 L 652.281842906582 193.00098280966796 L 654.6713091366502 193.00098280966796 L 662.5437797320825 193.00098280966796 L 701.9568078345219 193.00098280966796 L 707.5431034482758 193.00098280966796" style="stroke:rgb(33.3%,33.3%,33.3%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t2cc0797e7f744ed3bdf4c7979e26f920" transform="translate(425.0,280.0)translate(0,10.0)"><line x1="2.456896551724132" y1="0" x2="282.5431034482758" y2="0" style=""></line><g><g transform="translate(11.98187895478266,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(136.821403504411,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(261.6609280540393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(142.5,22)"><text x="-73.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TF population expression</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="te2f7dcad008c49ef8e4e794a126416b7" transform="translate(425.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="15.08469022056637" y1="0" x2="247.67410584376802" y2="0" style=""></line><g><g transform="translate(0.0,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(61.104008633096704,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(122.20801726619341,-6)rotate(90)"><text x="-8.89" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(183.3120258992901,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(244.41603453238682,-6)rotate(90)"><text x="-5.56" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(125.0,-22)"><text x="-53.675999999999995" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">carotenoid module</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tcb15dc7fe4a0414395bd85ba46caa358";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "te04ff3a49be643acbb44ee0fd1e489dc";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td79deb817ccc4aedbf3df4a5ab168b6b","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [1.9375968974020132, 1.828626737223392, 1.3246618653037978, 2.119693754229968, 0.602084789019971, 1.083623785263391, 0.6536144034438971, 0.930169951957244, 2.2145494004353163, 1.6908127678773601, 2.052980218509164, 0.09137879450538944, 0.05829853821677261, 0.0057035190386657, 2.0382625470835642, -0.23843461530852827, 2.355856847492808, 1.9370021981016456, 2.900877357317065, 0.5268610535978949, 0.8343053264087448, 2.3586922110440964, 0.5169544477027572, 0.30939686007566536, -0.5252276230738051, 0.17676038079252487, 0.04755856150878321, 2.0753263298604643, 2.596240232369745, 0.3635055039245916, -0.07278526724718987, -0.11839464196598959, 0.47618085140802274, 0.041221232211126696, 2.2003975783898047, 0.5613123359220699, 0.1322890265848624, 0.7716908313274249, 2.2826054819061175, -0.021660191318800204]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tee225b7d698b4e40a5c488a16b9bbb32","data","plot data",["x", "y0"],[[-2.1525956212573045, -1.4301276837047385, -1.4177447628929871, -1.3286419931929208, -1.3218316437606465, -1.0260851804740598, -0.8908324036748222, -0.7482315358108121, -0.6454392645719267, -0.6451407124399838, -0.5821152302549424, -0.49715959978747715, -0.4871738312274895, -0.4280169427005538, -0.35505790842445006, -0.3517744019797134, -0.3135987694587184, -0.2690207957116513, -0.2687076080182769, -0.19144628079375695, -0.11622745608918769, -0.10021345891178395, -0.06433185291774723, 0.18919446648193702, 0.26514689290921134, 0.2838299437676151, 0.3660630424333006, 0.4275472032851691, 0.4298097086287411, 0.4862708648452352, 0.6084977090850858, 0.6330104416182244, 0.6860697970007196, 0.7782447733313517, 1.3478718127551217, 1.4492275539900774, 1.4875081584490963, 1.6136296031411212, 2.2450486708542683, 2.3345442954796756], [0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 0.3284578763655435, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966, 2.2032402102416966]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"taf0b7d120481496b9cb27119ad94f477","data","plot data",["x", "y0"],[[-2.1525956212573045, -1.4301276837047385, -1.4177447628929871, -1.3286419931929208, -1.3218316437606465, -1.0260851804740598, -0.8908324036748222, -0.7482315358108121, -0.6454392645719267, -0.6451407124399838, -0.5821152302549424, -0.49715959978747715, -0.4871738312274895, -0.4280169427005538, -0.35505790842445006, -0.3517744019797134, -0.3135987694587184, -0.2690207957116513, -0.2687076080182769, -0.19144628079375695, -0.11622745608918769, -0.10021345891178395, -0.06433185291774723, 0.18919446648193702, 0.26514689290921134, 0.2838299437676151, 0.3660630424333006, 0.4275472032851691, 0.4298097086287411, 0.4862708648452352, 0.6084977090850858, 0.6330104416182244, 0.6860697970007196, 0.7782447733313517, 1.3478718127551217, 1.4492275539900774, 1.4875081584490963, 1.6136296031411212, 2.2450486708542683, 2.3345442954796756], [0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833395, 0.3214652359833396, 0.3214652359834062, 0.321465235983612, 0.32146523598972154, 0.35132530051276717, 2.0786686735868436, 2.1886988034367403, 2.2171736182974087, 2.217194539320027, 2.217194556371975, 2.217194633339194, 2.217194633881495, 2.2171946338815056, 2.217194633881507, 2.217194633881507, 2.217194633881507, 2.217194633881507, 2.217194633881507, 2.217194633881507, 2.217194633881507, 2.217194633881507]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1973fbec281e4442b9d883c8aaec15ed",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3739051719422806, "min": -2.1919564977199095}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tdd33fab517de4a6eafbbe8d16fb4c754",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t788fc213c22e4dfa8bddf34381c7d623","data","point",["x", "y0"],[[0.6860697970007196, 0.2838299437676151, 1.4492275539900774, 1.4875081584490963, -0.6451407124399838, -1.3218316437606465, -2.1525956212573045, -0.06433185291774723, 2.3345442954796756, 2.2450486708542683, 0.6330104416182244, -0.19144628079375695, -1.4177447628929871, -1.4301276837047385, 0.4298097086287411, -0.8908324036748222, 1.3478718127551217, 1.6136296031411212, 0.7782447733313517, -1.3286419931929208, -1.0260851804740598, 0.6084977090850858, -0.3517744019797134, -0.4871738312274895, -0.5821152302549424, -0.4280169427005538, -0.10021345891178395, 0.4275472032851691, 0.3660630424333006, -0.7482315358108121, -0.6454392645719267, -0.49715959978747715, -0.2687076080182769, 0.18919446648193702, 0.26514689290921134, -0.11622745608918769, -0.35505790842445006, -0.3135987694587184, 0.4862708648452352, -0.2690207957116513], [-1.1850108504577803, -1.8839185399567513, -1.435738625723814, -2.316956958914779, 0.6150201375964197, 0.09118758620429496, -0.6564074945653438, -0.1749850831979293, -2.753130922863941, -2.0715172674473896, -1.7575595580605914, -0.5429894846838847, -0.6478656018806126, -0.69460329266228, -1.978340721771081, -0.39888186308914875, -1.8113036607814605, -2.208619591212812, -1.3569757307137338, -0.2895241431066653, -0.34635258017694603, -1.6857031397096978, 0.5363777253420935, 0.7846577561091937, -0.28826685656113193, 0.3304178142217825, -0.2831350922892608, -2.127775975803929, -1.4351101412038454, 0.5466885361681508, 0.38195016493564304, 0.6711299912533227, 0.8920752818213099, 0.480760811566055, -0.6963384684182509, 0.633333791684707, 1.0533200911734695, 0.438324841094872, -0.897716934777672, 0.8655269867779162]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t87484a10c5d3422ca92423f6890c4698","data","plot data",["x", "y0"],[[-2.1525956212573045, -1.4301276837047385, -1.4177447628929871, -1.3286419931929208, -1.3218316437606465, -1.0260851804740598, -0.8908324036748222, -0.7482315358108121, -0.6454392645719267, -0.6451407124399838, -0.5821152302549424, -0.49715959978747715, -0.4871738312274895, -0.4280169427005538, -0.35505790842445006, -0.3517744019797134, -0.3135987694587184, -0.2690207957116513, -0.2687076080182769, -0.19144628079375695, -0.11622745608918769, -0.10021345891178395, -0.06433185291774723, 0.18919446648193702, 0.26514689290921134, 0.2838299437676151, 0.3660630424333006, 0.4275472032851691, 0.4298097086287411, 0.4862708648452352, 0.6084977090850858, 0.6330104416182244, 0.6860697970007196, 0.7782447733313517, 1.3478718127551217, 1.4492275539900774, 1.4875081584490963, 1.6136296031411212, 2.2450486708542683, 2.3345442954796756], [0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, 0.13375062014272476, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796, -1.544238414016796]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t82b01518864e450193a33b51fbb49402","data","plot data",["x", "y0"],[[-2.1525956212573045, -1.4301276837047385, -1.4177447628929871, -1.3286419931929208, -1.3218316437606465, -1.0260851804740598, -0.8908324036748222, -0.7482315358108121, -0.6454392645719267, -0.6451407124399838, -0.5821152302549424, -0.49715959978747715, -0.4871738312274895, -0.4280169427005538, -0.35505790842445006, -0.3517744019797134, -0.3135987694587184, -0.2690207957116513, -0.2687076080182769, -0.19144628079375695, -0.11622745608918769, -0.10021345891178395, -0.06433185291774723, 0.18919446648193702, 0.26514689290921134, 0.2838299437676151, 0.3660630424333006, 0.4275472032851691, 0.4298097086287411, 0.4862708648452352, 0.6084977090850858, 0.6330104416182244, 0.6860697970007196, 0.7782447733313517, 1.3478718127551217, 1.4492275539900774, 1.4875081584490963, 1.6136296031411212, 2.2450486708542683, 2.3345442954796756], [0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.1496227925800615, 0.14962279258006148, 0.14962279258006003, 0.1496227925800597, 0.14962279258004468, 0.14962279257983152, 0.14962279257982725, 0.14962279255825983, 0.149622790780181, 0.14962278797412212, 0.1496227547648569, 0.04694456678727721, -1.3087302798107832, -1.476555615009003, -1.5753657681484792, -1.576191224040626, -1.5761940856914483, -1.5762135089919522, -1.5762142423884544, -1.5762142428183656, -1.5762142429462012, -1.5762142429521218, -1.5762142429521486, -1.5762142429521486, -1.5762142429521486, -1.5762142429521486, -1.5762142429521486, -1.5762142429521486]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2cc0797e7f744ed3bdf4c7979e26f920",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3739051719422806, "min": -2.1919564977199095}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te2f7dcad008c49ef8e4e794a126416b7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0913846013138435, "min": -3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



The dashed lines show selected pathway-specific steps; gray lines show a sigmoid with a shared location and separate widths. These connections between fitted species values are descriptive. Inspect the complete search profiles, including competing optima and failures. A width at a bound is unresolved under that bound, and a small amplitude can leave its location and width weakly identified.

### Compare a prespecified family

`compare_pgls_shapes(null, alternative)` simulates under its fitted null and completely refits **both** models on every replicate. It covers nested location comparisons and nonnested shape comparisons. Negative statistics are preserved. If any required search fails, its p-value is withheld. The Holm helper withholds the family adjustment when a member is incomplete.

The following four questions are declared together. A small linear-versus-sigmoid p-value supports nonlinearity. A shared-versus-separate step comparison concerns cutoff locations *within the step family*. Failure to reject a shared location does not demonstrate equality. A sigmoid-versus-step comparison asks whether the observed relative fit is unusual under that particular bounded sigmoid; it cannot establish a physical discontinuity.

Failed L-BFGS-B starts receive a deterministic bounded Powell retry under the same declared policy in every bootstrap fit. All attempts remain in the search profile; an unsuccessful or inferior retry does not erase the original failure.


```python
linear_step_test = shared_step.compare_linear(nrep=199, seed=91101)
linear_sigmoid_test = smooth.compare_linear(nrep=199, seed=91102)
location_test = toytree.pcm.compare_pgls_shapes(
    shared_step, separate_step, nrep=199, seed=91103,
)
shape_test = toytree.pcm.compare_pgls_shapes(
    smooth, shared_step, nrep=199, seed=91104,
)
```


```python
family = {
    "linear versus step": linear_step_test,
    "linear versus sigmoid": linear_sigmoid_test,
    "shared versus separate step": location_test,
    "sigmoid versus step": shape_test,
}
family_table = toytree.pcm.adjust_pgls_comparisons(family)
family_table["MC 95% interval"] = [
    tuple(round(v, 4) for v in test.mc_interval) if test.mc_interval else None
    for test in family.values()
]
family_table["failed replicates"] = [test.replicates.success.eq(False).sum() for test in family.values()]
family_table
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
      <th>pvalue</th>
      <th>complete</th>
      <th>pvalue_holm</th>
      <th>MC 95% interval</th>
      <th>failed replicates</th>
    </tr>
    <tr>
      <th>comparison</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>linear versus step</th>
      <td>0.005</td>
      <td>True</td>
      <td>NaN</td>
      <td>(0.0, 0.0184)</td>
      <td>0</td>
    </tr>
    <tr>
      <th>linear versus sigmoid</th>
      <td>NaN</td>
      <td>False</td>
      <td>NaN</td>
      <td>None</td>
      <td>3</td>
    </tr>
    <tr>
      <th>shared versus separate step</th>
      <td>1.000</td>
      <td>True</td>
      <td>NaN</td>
      <td>(0.9816, 1.0)</td>
      <td>0</td>
    </tr>
    <tr>
      <th>sigmoid versus step</th>
      <td>0.210</td>
      <td>True</td>
      <td>NaN</td>
      <td>(0.1521, 0.2689)</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



The Monte Carlo intervals describe the bootstrap tail probability conditional on the fitted null, using exact binomial intervals. They are not biological parameter intervals. Unlike a plug-in MCSE, they retain finite uncertainty when every replicate exceeds the observed statistic. The reported p-value uses the plus-one rule.

The linear-versus-sigmoid comparison has three incomplete bootstrap searches out of 199. Its p-value is therefore withheld, and so is the Holm adjustment for this four-test family. Available p-values are unadjusted pairwise results; no family-level conclusion is reported. The completed sigmoid-versus-step comparison has p = 0.21; this supplies no evidence of a discontinuity in this example. Inspect the recorded failures before extending the analysis. Dropping those replicates or ignoring the incomplete family would change the declared procedure.

### Declared wider-bound sensitivity

Here the wider setting was declared with the original bounds. Compare the fitted widths, locations, likelihoods, and completion diagnostics; do not select whichever bounds yield a preferred p-value. If biological interpretation changes with these settings, report that sensitivity. Bootstrap Monte Carlo error concerns a simulation estimate, while a step's cutoff equivalence interval describes identical observed partitions. Neither is a confidence interval for a biological threshold.


```python
wider_smooth = tree.pcm.pgls_sigmoid(
    responses, predictor, data=data, lambda_=0.7,
    cutoff_bounds=(-3, 3), width_bounds=(0.02, 8),
)
bound_sensitivity = pd.DataFrame({
    "initial width": smooth.width,
    "wider-bound width": wider_smooth.width,
    "initial location": smooth.cutoff,
    "wider-bound location": wider_smooth.cutoff,
})
bound_sensitivity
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
      <th>initial width</th>
      <th>wider-bound width</th>
      <th>initial location</th>
      <th>wider-bound location</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>anthocyanin_module</th>
      <td>0.050000</td>
      <td>0.020000</td>
      <td>0.236242</td>
      <td>0.249453</td>
    </tr>
    <tr>
      <th>carotenoid_module</th>
      <td>0.074894</td>
      <td>0.047328</td>
      <td>0.236242</td>
      <td>0.249453</td>
    </tr>
  </tbody>
</table>
</div>



The anthocyanin width reaches the lower bound in both fits, moving from 0.05 to 0.02 when the allowed range widens. This width is bound-sensitive; the fitted near-step curve does not resolve a physical discontinuity.

For uncertain expression means, use the separate [nonlinear hierarchical Cookbook](cookbook-pgls-nonlinear-uncertainty.md). Its credible intervals and allocation probabilities come from a latent-state model. Bayesian predictive comparisons from withheld clades are distinct from the fixed-predictor bootstrap tests here.

The extension's [validation record](https://github.com/eaton-lab/toytree/blob/master/validation/pcm_inference/pgls_nonlinear/README.md) separates numerical agreement, frequentist calibration, sampler calibration, and biological discrimination. A new 100-dataset, 199-bootstrap strong-linear pilot had 0 rejections (95% binomial interval 0–3.62%). That result indicates conservatism in this setting and does **not** pass the predeclared nominal-calibration gate. Other new shape/location comparisons and the hierarchical sampler remain experimental.

## Applying this to flower expression and pigments

Use one column per comparable gene or predefined pathway score and one row per species, plus the chosen TF and a small set of justified nuisance covariates. Choose response definitions, TF candidates, group size, and covariates before examining the cutoff profile. Replacing `responses` with `["log_anthocyanin", "log_carotenoid"]` asks about pigment abundance instead of pathway expression. This changes the biological estimand; include pathway scores as covariates only if the intended question is conditional on them.

For empirical RNA means, first use independent replicates to quantify uncertainty. Refit threshold partitions across a prespecified range of plausible TF errors and report unstable species allocations. These perturbations assess sensitivity; they are not posterior inference or an automatically calibrated errors-in-variables test. The experimental `pgls_nonlinear_hierarchical()` backend jointly fits uncertain means and a nonlinear relationship; see its separate Cookbook and validation gates. Avoid interpreting assembly absence as zero expression, or converting censored pigments to Gaussian measurements with an arbitrary pseudocount.

Searching many TFs introduces another selection step. This bootstrap accounts for cutoff selection **within one prespecified TF**, not selecting the best TF. Correct across the full tested candidate family, or develop a bootstrap that reproduces the whole TF search. Likewise, choosing the best group-size rule or covariate set after looking at p-values requires accounting for that search.

Repeated contrasts across clades strengthen interpretation. Analyze sensitivity to influential clades and tree uncertainty, and retain any outcome-based species-selection scheme in future validation. Whole-bud chemistry cannot establish whether pigments coexist in the same cells. Observational expression associations do not establish regulatory direction.

## Validation and scope

Deterministic checks compare every enumerated partition to an independently constructed dense Gaussian likelihood, reproduce fixed-cutoff multivariate PGLS, and replay bootstrap draws with an independent exhaustive search. They also check tied predictors, exact cutoff inequalities, label ordering, free-lambda refitting, negative statistics, nuisance confounding, one-clade flags, and failure retention.

A predeclared development study uses an independent branch-incidence generator for continuous nulls, strong and phylogenetic predictors, and one-clade separation. Additional scenarios examine genuine steps, asymmetric groups, noisy predictors, and smooth sigmoids. See the [threshold validation record](https://github.com/eaton-lab/toytree/blob/master/validation/pcm_inference/pgls_threshold/README.md) for completed results, failure denominators, and reproduction commands. Numerical agreement is distinct from bootstrap calibration; this first low-dimensional implementation remains experimental while calibration scope is expanded.

The completed study comprises **800 datasets**, each with 99 full-search bootstrap replicates; 0 datasets had incomplete fits. In the six matched-null scenarios (100 datasets each), rejection rates were 5%, 1%, 1%, 1%, 1%, 1%, respectively: no association, strong linear, phylogenetic linear, one-clade linear, estimated-lambda no association, and estimated-lambda phylogenetic linear. No scenario showed significant excess rejection under the predeclared multiple-scenario screen, but several rates were conservative. These small studies do not establish uniformly nominal 5% behavior.

In 50 datasets per scenario, rejection was 100% for the true step and 100% for the asymmetric step. The exact generating tip partitions were recovered in 100% and 100%, respectively. The smooth sigmoid favored a step over a line in 98% of datasets—an explicit demonstration that this test does not establish a discontinuity. With noisy observed TF values, 5 of 50 datasets favored a step even though the generating latent relationship was linear. This misspecified scenario shows why uncertain expression means need separate treatment. Exact binomial intervals are in the linked validation record.

## References

- Felsenstein (1985), [Phylogenies and the comparative method](https://doi.org/10.1086/284325), for comparative inference with shared ancestry.
- Felsenstein (2012), [A comparative method for both discrete and continuous characters using the threshold model](https://doi.org/10.1086/663681). *The American Naturalist* **179**:145–156. This is the latent-liability model distinguished from observed-predictor threshold regression above.
- Fong, Huang, Gilbert, and Permar (2017), [chngpt: threshold regression model estimation and inference](https://doi.org/10.1186/s12859-017-1863-x). *BMC Bioinformatics* **18**:454. Step and other threshold-regression models, including exact search and nuisance covariates.
- Osorio-Canadas, Arnan, Rodrigo, Torné-Noguera, Molowny, and Bosch (2016), [Body size phenology in a regional bee fauna: a temporal extension of Bergmann’s rule](https://doi.org/10.1111/ele.12687). *Ecology Letters* **19**:1395–1402. A phylogenetic piecewise-regression implementation; its methods and R code are also available in [Appendices A1.4–A1.5 of the author’s dissertation](https://ddd.uab.cat/pub/tesis/2017/hdl_10803_457746/soc1de1.pdf#page=190).
- Davies (1987), [Hypothesis testing when a nuisance parameter is present only under the alternative](https://doi.org/10.1093/biomet/74.1.33), for the general difficulty of searching an unidentified change point. Its analytic test is not the nonnested bootstrap implemented here.
- Boettiger, Coop, and Ralph (2012), [Is your phylogeny informative? Measuring the power of comparative methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3448289/), for simulation-based evaluation of phylogenetic model comparisons.
