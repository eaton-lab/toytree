<div class="nb-md-page-hook" aria-hidden="true"></div>

# Reconstruct continuous ancestral states

What body size or shape is plausible for an ancestor whose descendants we can measure? `infer_ancestral_states_continuous_ml` reconstructs a **conditional mean and variance** under Brownian motion (BM), Ornstein–Uhlenbeck (OU), or early-burst (EB) evolution. The covariance of the chosen process determines how much each observed tip informs an ancestor.

We first reconstruct a BM trait, display the means on a tree, and inspect conditional intervals. We then retain the same observations while changing the evolutionary model. This illustrates why model choice can matter to historical interpretation even when tip likelihoods are similar. See [continuous fitting](pcm-fit-continuous.md) for a fuller treatment of parameter estimation and [Felsenstein (1985) and Schluter et al. (1997)](#references) for the comparative and ancestral-inference foundations.

## Example

```python
result = tree.pcm.infer_ancestral_states_continuous_ml("size", model="BM")
```

The method fits internally and returns `model_fit` plus `data`. Input can be a tree feature or a labeled Series of complete, finite tip observations. Row order is immaterial when labels identify nodes. This single-trait method does not accept measurement error or internal fossil observations; use the [supplied-regime method](pcm-asr-continuous-regime.md) for supported Gaussian observation-error models.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## Continuous reconstruction: means and conditional uncertainty

A continuous reconstruction returns a conditional mean and variance rather than a probability for each category. We simulate a BM trait on a 24-tip tree and plot its observed tips before fitting. The diffusion rate is 0.7 trait² per time unit, and the root starts at 0.4. As before, the fitter sees only the tip observations.


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=80)
selected_nodes = [24, 45, 46]

# Retain ancestors for a later teaching comparison; fit only the tips.
truth = tree.pcm.simulate_continuous_trait(
    model="BM", params=0.7, root_state=0.4,
    tips_only=False, name="trait", seed=81,
)
y = truth.iloc[:tree.ntips].copy()
tree.set_node_data("trait", y, inplace=True)
trait_map = toyplot.color.brewer.map(
    "BlueRed", domain_min=y.min(), domain_max=y.max(),
)

# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='Observed continuous traits',
)
trait_mark = tree.annotate.add_node_markers(
    axes, color=('trait', trait_map), size=9,
    mask=(True, False, False),
)
trait_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
```


<div class="toyplot" id="t1bb1cbafff104cf8837adc0467bfe3c0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8a156881317a45a098adebfa6ac65057"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t22dbc939633a4991b384c7bf4b166d78-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t79561d6457994cc797de9159c477d950"><clipPath id="t670da65b92df463b959a1d8eeaaaac43"><rect x="34.991302668180865" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#t670da65b92df463b959a1d8eeaaaac43)"></g><g class="toyplot-coordinates-Axis" id="tb356a7b1c0f545d8a9875b634a79c842" transform="translate(34.991302668180865,340.0)rotate(-90.0)"><line x1="29.40966844857806" y1="0" x2="260.4405369752832" y2="0" style=""></line><g><line x1="29.40966844857806" y1="0" x2="29.40966844857806" y2="5.0" style=""></line><line x1="87.16738558025435" y1="0" x2="87.16738558025435" y2="5.0" style=""></line><line x1="144.9251027119306" y1="0" x2="144.9251027119306" y2="5.0" style=""></line><line x1="202.6828198436069" y1="0" x2="202.6828198436069" y2="5.0" style=""></line><line x1="260.4405369752832" y1="0" x2="260.4405369752832" y2="5.0" style=""></line></g><g><g transform="translate(29.40966844857806,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(87.16738558025435,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(144.9251027119306,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(202.6828198436069,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(260.4405369752832,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb0aea5768fe64004b85f9aa5a6be4aa6"><clipPath id="tf6d17743ac654deaa78f8d1024ef0b83"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#tf6d17743ac654deaa78f8d1024ef0b83)"><g class="toytree-mark-Toytree" id="t13585284f1294ea7a79e81f4b2286983"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 65.5 145.6 L 56.0 145.6 L 56.0 310.6" id="24,0" style=""></path><path d="M 65.5 145.6 L 75.0 145.6 L 75.0 310.6" id="24,1" style=""></path><path d="M 108.2 178.6 L 93.9 178.6 L 93.9 310.6" id="26,2" style=""></path><path d="M 122.4 211.6 L 112.9 211.6 L 112.9 310.6" id="25,3" style=""></path><path d="M 122.4 211.6 L 131.9 211.6 L 131.9 310.6" id="25,4" style=""></path><path d="M 160.4 178.6 L 150.9 178.6 L 150.9 310.6" id="27,5" style=""></path><path d="M 160.4 178.6 L 169.9 178.6 L 169.9 310.6" id="27,6" style=""></path><path d="M 198.3 145.6 L 188.8 145.6 L 188.8 310.6" id="30,7" style=""></path><path d="M 198.3 145.6 L 207.8 145.6 L 207.8 310.6" id="30,8" style=""></path><path d="M 236.3 244.6 L 226.8 244.6 L 226.8 310.6" id="31,9" style=""></path><path d="M 236.3 244.6 L 245.8 244.6 L 245.8 310.6" id="31,10" style=""></path><path d="M 274.2 244.6 L 264.7 244.6 L 264.7 310.6" id="32,11" style=""></path><path d="M 274.2 244.6 L 283.7 244.6 L 283.7 310.6" id="32,12" style=""></path><path d="M 279.0 178.6 L 302.7 178.6 L 302.7 310.6" id="34,13" style=""></path><path d="M 335.9 244.6 L 321.7 244.6 L 321.7 310.6" id="36,14" style=""></path><path d="M 350.1 277.6 L 340.6 277.6 L 340.6 310.6" id="35,15" style=""></path><path d="M 350.1 277.6 L 359.6 277.6 L 359.6 310.6" id="35,16" style=""></path><path d="M 388.1 277.6 L 378.6 277.6 L 378.6 310.6" id="37,17" style=""></path><path d="M 388.1 277.6 L 397.6 277.6 L 397.6 310.6" id="37,18" style=""></path><path d="M 402.3 244.6 L 416.5 244.6 L 416.5 310.6" id="38,19" style=""></path><path d="M 456.9 211.6 L 435.5 211.6 L 435.5 310.6" id="42,20" style=""></path><path d="M 464.0 277.6 L 454.5 277.6 L 454.5 310.6" id="40,21" style=""></path><path d="M 464.0 277.6 L 473.5 277.6 L 473.5 310.6" id="40,22" style=""></path><path d="M 478.2 244.6 L 492.5 244.6 L 492.5 310.6" id="41,23" style=""></path><path d="M 99.9 112.6 L 65.5 112.6 L 65.5 145.6" id="29,24" style=""></path><path d="M 108.2 178.6 L 122.4 178.6 L 122.4 211.6" id="26,25" style=""></path><path d="M 134.3 145.6 L 108.2 145.6 L 108.2 178.6" id="28,26" style=""></path><path d="M 134.3 145.6 L 160.4 145.6 L 160.4 178.6" id="28,27" style=""></path><path d="M 99.9 112.6 L 134.3 112.6 L 134.3 145.6" id="29,28" style=""></path><path d="M 186.0 79.6 L 99.9 79.6 L 99.9 112.6" id="46,29" style=""></path><path d="M 272.1 112.6 L 198.3 112.6 L 198.3 145.6" id="45,30" style=""></path><path d="M 255.2 211.6 L 236.3 211.6 L 236.3 244.6" id="33,31" style=""></path><path d="M 255.2 211.6 L 274.2 211.6 L 274.2 244.6" id="33,32" style=""></path><path d="M 279.0 178.6 L 255.2 178.6 L 255.2 211.6" id="34,33" style=""></path><path d="M 346.0 145.6 L 279.0 145.6 L 279.0 178.6" id="44,34" style=""></path><path d="M 335.9 244.6 L 350.1 244.6 L 350.1 277.6" id="36,35" style=""></path><path d="M 369.1 211.6 L 335.9 211.6 L 335.9 244.6" id="39,36" style=""></path><path d="M 402.3 244.6 L 388.1 244.6 L 388.1 277.6" id="38,37" style=""></path><path d="M 369.1 211.6 L 402.3 211.6 L 402.3 244.6" id="39,38" style=""></path><path d="M 413.0 178.6 L 369.1 178.6 L 369.1 211.6" id="43,39" style=""></path><path d="M 478.2 244.6 L 464.0 244.6 L 464.0 277.6" id="41,40" style=""></path><path d="M 456.9 211.6 L 478.2 211.6 L 478.2 244.6" id="42,41" style=""></path><path d="M 413.0 178.6 L 456.9 178.6 L 456.9 211.6" id="43,42" style=""></path><path d="M 346.0 145.6 L 413.0 145.6 L 413.0 178.6" id="44,43" style=""></path><path d="M 272.1 112.6 L 346.0 112.6 L 346.0 145.6" id="45,44" style=""></path><path d="M 186.0 79.6 L 272.1 79.6 L 272.1 112.6" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9913,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(74.9679,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(93.9444,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(112.921,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(131.898,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(150.874,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(169.851,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(188.827,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(207.804,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(226.78,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(245.757,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(264.733,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(283.71,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(302.687,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(321.663,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(340.64,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(359.616,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(378.593,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(397.569,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(416.546,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(435.522,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(454.499,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(473.476,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(492.452,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-Annotation-Markers" id="t9757bfbdaa1d4ae4aba2b3d1f5fbfcac" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(34.2%,62.7%,79.2%);fill-opacity:1.0" transform="translate(55.9913,310.59)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(74.9679,310.59)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(98.0%,78.7%,68.8%);fill-opacity:1.0" transform="translate(93.9444,310.59)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(93.9%,95.5%,96.3%);fill-opacity:1.0" transform="translate(112.921,310.59)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(97.1%,73.2%,61.8%);fill-opacity:1.0" transform="translate(131.898,310.59)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(97.1%,95.6%,94.8%);fill-opacity:1.0" transform="translate(150.874,310.59)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(97.8%,92.3%,89.0%);fill-opacity:1.0" transform="translate(169.851,310.59)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(91.3%,54.7%,43.3%);fill-opacity:1.0" transform="translate(188.827,310.59)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(97.5%,75.3%,64.6%);fill-opacity:1.0" transform="translate(207.804,310.59)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(77.8%,25.4%,24.4%);fill-opacity:1.0" transform="translate(226.78,310.59)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(97.5%,94.0%,91.9%);fill-opacity:1.0" transform="translate(245.757,310.59)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0" transform="translate(264.733,310.59)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0" transform="translate(283.71,310.59)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(97.9%,91.8%,88.2%);fill-opacity:1.0" transform="translate(302.687,310.59)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(76.1%,22.0%,22.8%);fill-opacity:1.0" transform="translate(321.663,310.59)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(94.2%,61.2%,48.3%);fill-opacity:1.0" transform="translate(340.64,310.59)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(98.3%,80.3%,70.9%);fill-opacity:1.0" transform="translate(359.616,310.59)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(98.1%,79.0%,69.2%);fill-opacity:1.0" transform="translate(378.593,310.59)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(98.1%,78.9%,69.1%);fill-opacity:1.0" transform="translate(397.569,310.59)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(416.546,310.59)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(79.7%,88.7%,93.5%);fill-opacity:1.0" transform="translate(435.522,310.59)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(96.0%,66.4%,53.1%);fill-opacity:1.0" transform="translate(454.499,310.59)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(98.2%,79.9%,70.4%);fill-opacity:1.0" transform="translate(473.476,310.59)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0" transform="translate(492.452,310.59)"><circle r="4.5"></circle></g></g><g id="t22dbc939633a4991b384c7bf4b166d78" class="toytree-Annotation-ColorScale" transform="translate(537.4641229043747,79.55946302471682)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t22dbc939633a4991b384c7bf4b166d78-gradient-0)" x="0" y="0.0" width="12.0" height="231.03086852670515"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="231.03086852670515" x2="17.0" y2="231.03086852670515"></line><g transform="translate(17.0,231.03086852670515)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.211</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.27315139502883" x2="17.0" y2="173.27315139502883"></line><g transform="translate(17.0,173.27315139502883)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.1509</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.51543426335257" x2="17.0" y2="115.51543426335257"></line><g transform="translate(17.0,115.51543426335257)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.9094</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.75771713167629" x2="17.0" y2="57.75771713167629"></line><g transform="translate(17.0,57.75771713167629)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.97</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.03</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-91.021" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed continuous traits</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8a156881317a45a098adebfa6ac65057";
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
        })(modules["toyplot.coordinates.Axis"],"tb356a7b1c0f545d8a9875b634a79c842",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.255891891964212, "min": -0.2545951425116905}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
continuous = tree.pcm.infer_ancestral_states_continuous_ml('trait', model='BM', inplace=True)
continuous['data'].tail()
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
      <th>trait_anc</th>
      <th>trait_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>42</th>
      <td>1.249381</td>
      <td>0.099557</td>
    </tr>
    <tr>
      <th>43</th>
      <td>1.444232</td>
      <td>0.092423</td>
    </tr>
    <tr>
      <th>44</th>
      <td>1.323315</td>
      <td>0.092108</td>
    </tr>
    <tr>
      <th>45</th>
      <td>1.226618</td>
      <td>0.077556</td>
    </tr>
    <tr>
      <th>46</th>
      <td>0.986232</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



The reconstructed means below use the same color scale as the observed traits. The following interval plot provides another view: error bars are the conditional Gaussian mean plus or minus 1.96 standard deviations. They summarize uncertainty in the unobserved node state while holding fitted parameters fixed. They do not include uncertainty in those estimated parameters.

The root is conditioned at its fitted mean, so its reported conditional variance is zero. This is a modeling convention, not proof that the ancestral root state is known. The OU default similarly conditions the root at the fitted optimum; complete finite tip observations are required for these continuous fits.

Salmon triangles in the interval plot mark the simulated ancestors, withheld from fitting. One realization illustrates uncertainty; it does not establish repeated-sampling coverage.


```python
# Draw the tree first, then add the trait and its color scale.
canvas, axes, mark = tree.draw(
    width=650, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label='Conditional ancestral means',
)
trait_mark = tree.annotate.add_node_markers(
    axes, color=('trait_anc', trait_map), size=9,
    mask=False,
)
trait_scale = tree.annotate.add_color_scale_from_annotation_marker(
    axes, trait_mark, side="height", label="Trait value",
)
```


<div class="toyplot" id="t546f8ef825db43b58dde0766c86bcaad" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="390.0px" viewBox="0 0 650.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3141320bf5884bb2a509ba6054516665"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t9737c55d6a914f24be475ad0789ea40a-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t88d68d1817e041a090c5212ef2e69c5b"><clipPath id="tfe713347415d46b69b21b5056b484e74"><rect x="34.991302668180865" y="50.0" width="550.0" height="290.0"></rect></clipPath><g clip-path="url(#tfe713347415d46b69b21b5056b484e74)"></g><g class="toyplot-coordinates-Axis" id="t8bdf1568cc124e8986276b09dff7733c" transform="translate(34.991302668180865,340.0)rotate(-90.0)"><line x1="29.40966844857806" y1="0" x2="260.4405369752832" y2="0" style=""></line><g><line x1="29.40966844857806" y1="0" x2="29.40966844857806" y2="5.0" style=""></line><line x1="87.16738558025435" y1="0" x2="87.16738558025435" y2="5.0" style=""></line><line x1="144.9251027119306" y1="0" x2="144.9251027119306" y2="5.0" style=""></line><line x1="202.6828198436069" y1="0" x2="202.6828198436069" y2="5.0" style=""></line><line x1="260.4405369752832" y1="0" x2="260.4405369752832" y2="5.0" style=""></line></g><g><g transform="translate(29.40966844857806,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(87.16738558025435,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(144.9251027119306,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(202.6828198436069,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(260.4405369752832,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7f611df6419c400991468c91a9b89b34"><clipPath id="t8f60096b00114e1f980e1a8d2b46801a"><rect x="35.0" y="35.0" width="580.0" height="320.0"></rect></clipPath><g clip-path="url(#t8f60096b00114e1f980e1a8d2b46801a)"><g class="toytree-mark-Toytree" id="tc82cc1cc5465436aa9523579fdc75381"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 65.5 145.6 L 56.0 145.6 L 56.0 310.6" id="24,0" style=""></path><path d="M 65.5 145.6 L 75.0 145.6 L 75.0 310.6" id="24,1" style=""></path><path d="M 108.2 178.6 L 93.9 178.6 L 93.9 310.6" id="26,2" style=""></path><path d="M 122.4 211.6 L 112.9 211.6 L 112.9 310.6" id="25,3" style=""></path><path d="M 122.4 211.6 L 131.9 211.6 L 131.9 310.6" id="25,4" style=""></path><path d="M 160.4 178.6 L 150.9 178.6 L 150.9 310.6" id="27,5" style=""></path><path d="M 160.4 178.6 L 169.9 178.6 L 169.9 310.6" id="27,6" style=""></path><path d="M 198.3 145.6 L 188.8 145.6 L 188.8 310.6" id="30,7" style=""></path><path d="M 198.3 145.6 L 207.8 145.6 L 207.8 310.6" id="30,8" style=""></path><path d="M 236.3 244.6 L 226.8 244.6 L 226.8 310.6" id="31,9" style=""></path><path d="M 236.3 244.6 L 245.8 244.6 L 245.8 310.6" id="31,10" style=""></path><path d="M 274.2 244.6 L 264.7 244.6 L 264.7 310.6" id="32,11" style=""></path><path d="M 274.2 244.6 L 283.7 244.6 L 283.7 310.6" id="32,12" style=""></path><path d="M 279.0 178.6 L 302.7 178.6 L 302.7 310.6" id="34,13" style=""></path><path d="M 335.9 244.6 L 321.7 244.6 L 321.7 310.6" id="36,14" style=""></path><path d="M 350.1 277.6 L 340.6 277.6 L 340.6 310.6" id="35,15" style=""></path><path d="M 350.1 277.6 L 359.6 277.6 L 359.6 310.6" id="35,16" style=""></path><path d="M 388.1 277.6 L 378.6 277.6 L 378.6 310.6" id="37,17" style=""></path><path d="M 388.1 277.6 L 397.6 277.6 L 397.6 310.6" id="37,18" style=""></path><path d="M 402.3 244.6 L 416.5 244.6 L 416.5 310.6" id="38,19" style=""></path><path d="M 456.9 211.6 L 435.5 211.6 L 435.5 310.6" id="42,20" style=""></path><path d="M 464.0 277.6 L 454.5 277.6 L 454.5 310.6" id="40,21" style=""></path><path d="M 464.0 277.6 L 473.5 277.6 L 473.5 310.6" id="40,22" style=""></path><path d="M 478.2 244.6 L 492.5 244.6 L 492.5 310.6" id="41,23" style=""></path><path d="M 99.9 112.6 L 65.5 112.6 L 65.5 145.6" id="29,24" style=""></path><path d="M 108.2 178.6 L 122.4 178.6 L 122.4 211.6" id="26,25" style=""></path><path d="M 134.3 145.6 L 108.2 145.6 L 108.2 178.6" id="28,26" style=""></path><path d="M 134.3 145.6 L 160.4 145.6 L 160.4 178.6" id="28,27" style=""></path><path d="M 99.9 112.6 L 134.3 112.6 L 134.3 145.6" id="29,28" style=""></path><path d="M 186.0 79.6 L 99.9 79.6 L 99.9 112.6" id="46,29" style=""></path><path d="M 272.1 112.6 L 198.3 112.6 L 198.3 145.6" id="45,30" style=""></path><path d="M 255.2 211.6 L 236.3 211.6 L 236.3 244.6" id="33,31" style=""></path><path d="M 255.2 211.6 L 274.2 211.6 L 274.2 244.6" id="33,32" style=""></path><path d="M 279.0 178.6 L 255.2 178.6 L 255.2 211.6" id="34,33" style=""></path><path d="M 346.0 145.6 L 279.0 145.6 L 279.0 178.6" id="44,34" style=""></path><path d="M 335.9 244.6 L 350.1 244.6 L 350.1 277.6" id="36,35" style=""></path><path d="M 369.1 211.6 L 335.9 211.6 L 335.9 244.6" id="39,36" style=""></path><path d="M 402.3 244.6 L 388.1 244.6 L 388.1 277.6" id="38,37" style=""></path><path d="M 369.1 211.6 L 402.3 211.6 L 402.3 244.6" id="39,38" style=""></path><path d="M 413.0 178.6 L 369.1 178.6 L 369.1 211.6" id="43,39" style=""></path><path d="M 478.2 244.6 L 464.0 244.6 L 464.0 277.6" id="41,40" style=""></path><path d="M 456.9 211.6 L 478.2 211.6 L 478.2 244.6" id="42,41" style=""></path><path d="M 413.0 178.6 L 456.9 178.6 L 456.9 211.6" id="43,42" style=""></path><path d="M 346.0 145.6 L 413.0 145.6 L 413.0 178.6" id="44,43" style=""></path><path d="M 272.1 112.6 L 346.0 112.6 L 346.0 145.6" id="45,44" style=""></path><path d="M 186.0 79.6 L 272.1 79.6 L 272.1 112.6" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9913,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(74.9679,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(93.9444,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(112.921,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(131.898,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(150.874,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(169.851,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(188.827,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(207.804,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(226.78,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(245.757,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(264.733,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(283.71,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(302.687,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(321.663,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(340.64,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(359.616,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(378.593,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(397.569,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(416.546,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(435.522,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(454.499,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(473.476,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(492.452,310.59)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-Annotation-Markers" id="tab9ce30e723940d08e5f79dd5d226d1b" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(34.2%,62.7%,79.2%);fill-opacity:1.0" transform="translate(55.9913,310.59)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(74.9679,310.59)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(98.0%,78.7%,68.8%);fill-opacity:1.0" transform="translate(93.9444,310.59)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(93.9%,95.5%,96.3%);fill-opacity:1.0" transform="translate(112.921,310.59)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(97.1%,73.2%,61.8%);fill-opacity:1.0" transform="translate(131.898,310.59)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(97.1%,95.6%,94.8%);fill-opacity:1.0" transform="translate(150.874,310.59)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(97.8%,92.3%,89.0%);fill-opacity:1.0" transform="translate(169.851,310.59)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(91.3%,54.7%,43.3%);fill-opacity:1.0" transform="translate(188.827,310.59)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(97.5%,75.3%,64.6%);fill-opacity:1.0" transform="translate(207.804,310.59)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(77.8%,25.4%,24.4%);fill-opacity:1.0" transform="translate(226.78,310.59)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(97.5%,94.0%,91.9%);fill-opacity:1.0" transform="translate(245.757,310.59)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0" transform="translate(264.733,310.59)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0" transform="translate(283.71,310.59)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(97.9%,91.8%,88.2%);fill-opacity:1.0" transform="translate(302.687,310.59)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(76.1%,22.0%,22.8%);fill-opacity:1.0" transform="translate(321.663,310.59)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(94.2%,61.2%,48.3%);fill-opacity:1.0" transform="translate(340.64,310.59)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(98.3%,80.3%,70.9%);fill-opacity:1.0" transform="translate(359.616,310.59)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(98.1%,79.0%,69.2%);fill-opacity:1.0" transform="translate(378.593,310.59)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(98.1%,78.9%,69.1%);fill-opacity:1.0" transform="translate(397.569,310.59)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(416.546,310.59)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(79.7%,88.7%,93.5%);fill-opacity:1.0" transform="translate(435.522,310.59)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(96.0%,66.4%,53.1%);fill-opacity:1.0" transform="translate(454.499,310.59)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(98.2%,79.9%,70.4%);fill-opacity:1.0" transform="translate(473.476,310.59)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0" transform="translate(492.452,310.59)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(72.5%,85.0%,91.4%);fill-opacity:1.0" transform="translate(65.4796,145.568)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.1%,91.2%,87.1%);fill-opacity:1.0" transform="translate(122.409,211.577)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(97.8%,92.5%,89.4%);fill-opacity:1.0" transform="translate(108.177,178.573)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(97.1%,95.6%,94.6%);fill-opacity:1.0" transform="translate(160.362,178.573)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0" transform="translate(134.27,145.568)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(91.1%,94.1%,95.8%);fill-opacity:1.0" transform="translate(99.8746,112.564)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(98.9%,84.0%,75.7%);fill-opacity:1.0" transform="translate(198.315,145.568)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(97.8%,77.1%,66.9%);fill-opacity:1.0" transform="translate(236.269,244.582)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.3%,90.3%,85.6%);fill-opacity:1.0" transform="translate(274.222,244.582)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(99.2%,86.1%,78.5%);fill-opacity:1.0" transform="translate(255.245,211.577)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(99.0%,86.8%,79.6%);fill-opacity:1.0" transform="translate(278.966,178.573)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(96.1%,67.1%,54.0%);fill-opacity:1.0" transform="translate(350.128,277.586)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(92.5%,57.5%,45.4%);fill-opacity:1.0" transform="translate(335.896,244.582)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(96.7%,70.8%,58.7%);fill-opacity:1.0" transform="translate(388.081,277.586)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(89.9%,51.5%,40.8%);fill-opacity:1.0" transform="translate(402.313,244.582)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(95.6%,64.6%,50.9%);fill-opacity:1.0" transform="translate(369.104,211.577)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(97.8%,77.6%,67.4%);fill-opacity:1.0" transform="translate(463.987,277.586)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(99.2%,86.2%,78.5%);fill-opacity:1.0" transform="translate(478.22,244.582)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(98.7%,88.1%,81.8%);fill-opacity:1.0" transform="translate(456.871,211.577)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(98.3%,80.4%,71.0%);fill-opacity:1.0" transform="translate(412.988,178.573)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(99.2%,86.1%,78.5%);fill-opacity:1.0" transform="translate(345.977,145.568)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(98.6%,88.7%,82.8%);fill-opacity:1.0" transform="translate(272.146,112.564)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(97.3%,94.9%,93.5%);fill-opacity:1.0" transform="translate(186.01,79.5595)"><circle r="4.5"></circle></g></g><g id="t9737c55d6a914f24be475ad0789ea40a" class="toytree-Annotation-ColorScale" transform="translate(537.4641229043747,79.55946302471682)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t9737c55d6a914f24be475ad0789ea40a-gradient-0)" x="0" y="0.0" width="12.0" height="231.03086852670515"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="231.03086852670515" x2="17.0" y2="231.03086852670515"></line><g transform="translate(17.0,231.03086852670515)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.211</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="173.27315139502883" x2="17.0" y2="173.27315139502883"></line><g transform="translate(17.0,173.27315139502883)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.1509</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="115.51543426335257" x2="17.0" y2="115.51543426335257"></line><g transform="translate(17.0,115.51543426335257)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.9094</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="57.75771713167629" x2="17.0" y2="57.75771713167629"></line><g transform="translate(17.0,57.75771713167629)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.97</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.03</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-95.305" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral means</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t3141320bf5884bb2a509ba6054516665";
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
        })(modules["toyplot.coordinates.Axis"],"t8bdf1568cc124e8986276b09dff7733c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.255891891964212, "min": -0.2545951425116905}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
ancestral = continuous['data'].iloc[tree.ntips:]
means = ancestral['trait_anc'].to_numpy()
sds = np.sqrt(ancestral['trait_anc_var'].to_numpy())
node_indices = ancestral.index.to_numpy()
canvas = toyplot.Canvas(width=720, height=350)
axes = canvas.cartesian(xlabel='Internal node index', ylabel='Trait value',
                        label='Conditional means and 95% Gaussian intervals')
for node_idx, mean, sd in zip(node_indices, means, sds):
    axes.plot([node_idx, node_idx], [mean - 1.96 * sd, mean + 1.96 * sd], color='#3288bd')
axes.scatterplot(node_indices, means, color='#3288bd', size=6);
# Simulated ancestors are a reference, never an inference input.
axes.scatterplot(node_indices, truth.loc[node_indices], color="salmon", marker="^", size=7);
```


<div class="toyplot" id="t0a286394baa844268ec5b82fa6d8e28a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="350.0px" viewBox="0 0 720.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t914a96f6e3724db0a03508c2b1e4dee9"><g class="toyplot-coordinates-Cartesian" id="tff1cbcc102ef4bf194791f8560f233ad"><clipPath id="ta7a8cebf4cad41faa1b95b138e7210d5"><rect x="40.0" y="40.0" width="640.0" height="270.0"></rect></clipPath><g clip-path="url(#ta7a8cebf4cad41faa1b95b138e7210d5)"><g class="toyplot-mark-Plot" style="fill:none" id="t5f17acfd7b324d17a4b3c9e31bba3622"><g class="toyplot-Series"><path d="M 53.46092503987243 300.0 L 53.46092503987243 192.83625073294908" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t826ad76f20dd41bc9b207722c5396a51"><g class="toyplot-Series"><path d="M 81.3281136726113 238.33058752306053 L 81.3281136726113 136.17617639850656" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t1090a530572a47ce9d1d47419436100d"><g class="toyplot-Series"><path d="M 109.19530230535017 241.23294781764145 L 109.19530230535017 140.74859937002998" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4272531375a444d4bbdcb3a400266c46"><g class="toyplot-Series"><path d="M 137.06249093808904 253.28135462187578 L 137.06249093808904 146.22119527682864" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf40179a8b4c64c6b8c8939f30e9941b9"><g class="toyplot-Series"><path d="M 164.92967957082791 248.9240870802618 L 164.92967957082791 155.18077029524326" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t3b8b319fae024cd9badd00d96bd35a45"><g class="toyplot-Series"><path d="M 192.7968682035668 256.1607520488413 L 192.7968682035668 174.66972299129813" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb4b6b2575c9140d8ad4c9493912ad91f"><g class="toyplot-Series"><path d="M 220.66405683630566 222.90641511229234 L 220.66405683630566 116.27532099666143" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4f75f3b73d6547dfb6ffc257b290ea13"><g class="toyplot-Series"><path d="M 248.5312454690445 203.15344810228657 L 248.5312454690445 115.72196991436948" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9c2ca4a4336c4a57a2768a86f177d431"><g class="toyplot-Series"><path d="M 276.3984341017834 228.48274781704677 L 276.3984341017834 141.05126962912973" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb85aa46521364351b70f35e991cdebc5"><g class="toyplot-Series"><path d="M 304.26562273452225 217.47195505033324 L 304.26562273452225 128.5422096816169" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="td8cb0247f8d6400983fd2c5fdc6e604e"><g class="toyplot-Series"><path d="M 332.1328113672611 222.15954507164417 L 332.1328113672611 127.47351366137374" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb1fdebd36a3a44299997eb39f3319c45"><g class="toyplot-Series"><path d="M 360.0 178.3426271467328 L 360.0 111.0338898942438" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t03a16f1969c0459ba878a96fb41b79b2"><g class="toyplot-Series"><path d="M 387.8671886327389 173.98099366776728 L 387.8671886327389 91.69269472439868" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tba8dfc96d7954ec29aba38bacfe82c1e"><g class="toyplot-Series"><path d="M 415.73437726547775 183.7128658779148 L 415.73437726547775 116.40412862542581" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb784d73282dc47d28bc5b2962223a65f"><g class="toyplot-Series"><path d="M 443.60156589821656 167.1239386920208 L 443.60156589821656 84.8356397486522" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t6264218fd83b45a993d5f44366ed6f8f"><g class="toyplot-Series"><path d="M 471.46875453095544 183.50949007215664 L 471.46875453095544 98.47895013030231" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t61f5553476c6465a80ea85b8c892ed39"><g class="toyplot-Series"><path d="M 499.33594316369437 193.82653573759995 L 499.33594316369437 126.34081400656308" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tffda2591346648b79f09fb6db540bfcd"><g class="toyplot-Series"><path d="M 527.2031317964332 214.91795399446215 L 527.2031317964332 131.33522320452994" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t5729971c792a4bef991152d8e87c5105"><g class="toyplot-Series"><path d="M 555.0703204291722 223.84672382378758 L 555.0703204291722 133.0825734669191" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="taa13eca7478c4742922221dca105dc15"><g class="toyplot-Series"><path d="M 582.937509061911 207.89189572290272 L 582.937509061911 120.44015805163525" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t784ce54222c34231a43e1467b3058fc3"><g class="toyplot-Series"><path d="M 610.8046976946498 216.6903552369808 L 610.8046976946498 129.38806859346732" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tc1722e1abb6d43f6b387265adf07d1d5"><g class="toyplot-Series"><path d="M 638.6718863273887 220.18999530910298 L 638.6718863273887 140.08016367468565" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4060626c05cb47ba94c7d8d2101bbeb3"><g class="toyplot-Series"><path d="M 666.5390749601276 197.77515850598198 L 666.5390749601276 197.77515850598198" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="teecb36163e754cb1941bd94e41fbb380"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.46092503987243, 246.41812536647456)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(81.3281136726113, 187.2533819607835)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(109.19530230535017, 190.9907735938357)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(137.06249093808904, 199.75127494935222)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(164.92967957082791, 202.05242868775252)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(192.7968682035668, 215.41523752006972)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.66405683630566, 169.5908680544769)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(248.5312454690445, 159.43770900832806)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.3984341017834, 184.76700872308822)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(304.26562273452225, 173.00708236597507)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(332.1328113672611, 174.81652936650895)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(360.0, 144.68825852048832)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(387.8671886327389, 132.83684419608298)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(415.73437726547775, 150.0584972516703)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(443.60156589821656, 125.9797892203365)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(471.46875453095544, 140.99422010122944)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(499.33594316369437, 160.08367487208153)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(527.2031317964332, 173.12658859949605)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(555.0703204291722, 178.46464864535335)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(582.937509061911, 164.166026887269)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.8046976946498, 173.0392119152241)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(638.6718863273887, 180.13507949189432)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(666.5390749601276, 197.77515850598198)"><circle r="3.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t3e0dc74e52bf4ea2a957b27c4d07753f"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.46092503987243, 272.9430726875013)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(81.3281136726113, 165.74164405914706)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(109.19530230535017, 172.1280078567511)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(137.06249093808904, 253.18179890851644)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(164.92967957082791, 216.30657907523747)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(192.7968682035668, 234.93579551031073)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.66405683630566, 199.37514127799872)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(248.5312454690445, 127.88913475115234)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.3984341017834, 200.86069414404287)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(304.26562273452225, 141.18357730318996)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(332.1328113672611, 151.70412396792256)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(360.0, 135.17424965134484)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(387.8671886327389, 154.45543564337436)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(415.73437726547775, 146.81286222118166)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(443.60156589821656, 138.68889075593233)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(471.46875453095544, 176.3883111238529)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(499.33594316369437, 162.0708396029911)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(527.2031317964332, 163.54037655854657)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(555.0703204291722, 203.9237313428335)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(582.937509061911, 220.37732454744759)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.8046976946498, 196.7808333921175)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(638.6718863273887, 222.2148013614441)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(666.5390749601276, 240.79427924259403)"><polygon points="-3.5,3.5 0,-3.5 3.5,3.5"></polygon></g></g></g></g><g class="toyplot-coordinates-Axis" id="t289502c254334358a0df7cc34836fce9" transform="translate(50.0,300.0)translate(0,10.0)"><line x1="3.4609250398724285" y1="0" x2="616.5390749601276" y2="0" style=""></line><g><g transform="translate(31.3281136726113,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">25</text></g><g transform="translate(170.66405683630566,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(310.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">35</text></g><g transform="translate(449.33594316369437,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(588.6718863273887,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">45</text></g></g><g transform="translate(310.0,22)"><text x="-55.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Internal node index</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="td7e6d6f20bf64dafa571cc9496c296f4" transform="translate(50.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="215.1643602513478" y2="0" style=""></line><g><g transform="translate(29.8527547200838,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(103.2351698133892,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(176.6175849066946,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(250.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(125.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(360.0,42.0)"><text x="-157.16400000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional means and 95% Gaussian intervals</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t0a286394baa844268ec5b82fa6d8e28a";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t914a96f6e3724db0a03508c2b1e4dee9";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5f17acfd7b324d17a4b3c9e31bba3622","data","plot data",["x", "y0"],[[24.0, 24.0], [-0.4068107418122743, 1.0535357067311906]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t826ad76f20dd41bc9b207722c5396a51","data","plot data",["x", "y0"],[[25.0, 25.0], [0.4335733256584826, 1.8256563062290343]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1090a530572a47ce9d1d47419436100d","data","plot data",["x", "y0"],[[26.0, 26.0], [0.39402215674573193, 1.7633467874470532]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4272531375a444d4bbdcb3a400266c46","data","plot data",["x", "y0"],[[27.0, 27.0], [0.2298355898561738, 1.6887703933635345]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf40179a8b4c64c6b8c8939f30e9941b9","data","plot data",["x", "y0"],[[28.0, 28.0], [0.28921313331905507, 1.5666760877043036]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3b8b319fae024cd9badd00d96bd35a45","data","plot data",["x", "y0"],[[29.0, 29.0], [0.19059734151964258, 1.3010953941379397]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb4b6b2575c9140d8ad4c9493912ad91f","data","plot data",["x", "y0"],[[30.0, 30.0], [0.643762270668761, 2.096850098046069]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4f75f3b73d6547dfb6ffc257b290ea13","data","plot data",["x", "y0"],[[31.0, 31.0], [0.9129407514381652, 2.1043907476906516]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9c2ca4a4336c4a57a2768a86f177d431","data","plot data",["x", "y0"],[[32.0, 32.0], [0.5677722300348556, 1.7592222262873405]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb85aa46521364351b70f35e991cdebc5","data","plot data",["x", "y0"],[[33.0, 33.0], [0.7178189783288894, 1.929686225483982]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td8cb0247f8d6400983fd2c5fdc6e604e","data","plot data",["x", "y0"],[[34.0, 34.0], [0.6539400501776331, 1.9442496058099676]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb1fdebd36a3a44299997eb39f3319c45","data","plot data",["x", "y0"],[[35.0, 35.0], [1.2510438368164123, 2.1682763531748104]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t03a16f1969c0459ba878a96fb41b79b2","data","plot data",["x", "y0"],[[36.0, 36.0], [1.3104808759683637, 2.4318435190312746]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tba8dfc96d7954ec29aba38bacfe82c1e","data","plot data",["x", "y0"],[[37.0, 37.0], [1.1778622888344636, 2.0950948051928617]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb784d73282dc47d28bc5b2962223a65f","data","plot data",["x", "y0"],[[38.0, 38.0], [1.4039236301626454, 2.5252862732255563]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6264218fd83b45a993d5f44366ed6f8f","data","plot data",["x", "y0"],[[39.0, 39.0], [1.1806337403531906, 2.339365567777218]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t61f5553476c6465a80ea85b8c892ed39","data","plot data",["x", "y0"],[[40.0, 40.0], [1.0400408523659903, 1.9596851792149919]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tffda2591346648b79f09fb6db540bfcd","data","plot data",["x", "y0"],[[41.0, 41.0], [0.7526229712558556, 1.8916251515964337]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5729971c792a4bef991152d8e87c5105","data","plot data",["x", "y0"],[[42.0, 42.0], [0.6309484553929945, 1.8678135850219704]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"taa13eca7478c4742922221dca105dc15","data","plot data",["x", "y0"],[[43.0, 43.0], [0.8483687744244462, 2.0400948515789388]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t784ce54222c34231a43e1467b3058fc3","data","plot data",["x", "y0"],[[44.0, 44.0], [0.7284700288885996, 1.9181595005761833]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc1722e1abb6d43f6b387265adf07d1d5","data","plot data",["x", "y0"],[[45.0, 45.0], [0.6807795833278689, 1.7724557230754927]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4060626c05cb47ba94c7d8d2101bbeb3","data","plot data",["x", "y0"],[[46.0, 46.0], [0.9862320105152361, 0.9862320105152361]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"teecb36163e754cb1941bd94e41fbb380","data","point",["x", "y0"],[[24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, 31.0, 32.0, 33.0, 34.0, 35.0, 36.0, 37.0, 38.0, 39.0, 40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0], [0.3233624824594582, 1.1296148159437585, 1.0786844720963926, 0.9593029916098541, 0.9279446105116793, 0.7458463678287912, 1.370306184357415, 1.5086657495644085, 1.163497228161098, 1.3237526019064356, 1.2990948279938004, 1.7096600949956113, 1.8711621974998192, 1.6364785470136627, 1.9646049516941009, 1.7599996540652043, 1.499863015790491, 1.3221240614261447, 1.2493810202074824, 1.4442318130016925, 1.3233147647323915, 1.2266176532016808, 0.9862320105152361]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3e0dc74e52bf4ea2a957b27c4d07753f","data","point",["x", "y0"],[[24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, 31.0, 32.0, 33.0, 34.0, 35.0, 36.0, 37.0, 38.0, 39.0, 40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0], [-0.038099419377655985, 1.4227604949771397, 1.3357319638299456, 0.23119225975089885, 0.7336998398897144, 0.479834981239501, 0.9644286565375517, 1.9385858362372421, 0.9441846666912745, 1.7574192374664903, 1.614053191917897, 1.839309805447992, 1.5765603992378867, 1.6807076041571467, 1.7914149371730974, 1.2776757760949848, 1.4727834391864378, 1.4527577020437321, 0.9024439145656328, 0.6782268022820779, 0.9997819204303056, 0.6531870592910608, 0.4]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t289502c254334358a0df7cc34836fce9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 46.1241935483871, "min": 23.875806451612902}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 620.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td7e6d6f20bf64dafa571cc9496c296f4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.4068107418122743}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### How much does the continuous model change an ancestor?

BM, OU, and EB describe different ways in which covariances accumulate through time. BM accumulates variance at a constant diffusion rate `sigma2`. OU adds attraction toward an optimum, with `alpha` controlling the strength of that attraction. EB changes the diffusion rate exponentially with time from the root: negative `r` describes deceleration, zero recovers BM, and positive `r` describes acceleration. These models build on the comparative framework and the OU/early-burst literature cited in [the references](#references).

The function `infer_ancestral_states_continuous_ml` fits any one of these models. Its default OU search is `bounds_alpha=(1e-12, 20)` and its default EB search is `bounds_r=(-20, 20)`, in inverse branch-time units. Thus the model named EB **permits acceleration by default**. To ask specifically about a decelerating early burst, use `bounds_r=(-20, 0)` with a lower bound appropriate to your time units. Rescaling a tree requires rescaling these bounds too. Use `bounds_alpha=(0, 20)` to include the exact BM boundary in an OU comparison.

Here we use those explicit OU bounds and the default two-sided EB range on the same BM-generated tip values. In all three fits `mu` is the fitted root value; for this single-optimum OU model it is also the optimum. `sigma2` has trait-squared per time units, and `alpha` and `r` have inverse-time units. The EB diffusion is `sigma2` at time zero and changes thereafter. Consequently the three `sigma2` estimates need not agree even if the models describe very similar variation at the tips.


```python
continuous_models = {'BM': continuous}
continuous_models['OU'] = tree.pcm.infer_ancestral_states_continuous_ml(
    'trait', model='OU', bounds_alpha=(0, 20))
continuous_models['EB'] = tree.pcm.infer_ancestral_states_continuous_ml(
    'trait', model='EB', bounds_r=(-20, 20))

pd.DataFrame([
    {'model': model, 'mu': result['model_fit'].mu,
     'sigma2': result['model_fit'].sigma2, 'alpha': result['model_fit'].alpha,
     'r': result['model_fit'].r, 'boundary': result['model_fit'].boundary}
    for model, result in continuous_models.items()
]).set_index('model')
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
      <th>mu</th>
      <th>sigma2</th>
      <th>alpha</th>
      <th>r</th>
      <th>boundary</th>
    </tr>
    <tr>
      <th>model</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM</th>
      <td>0.986232</td>
      <td>0.479408</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>False</td>
    </tr>
    <tr>
      <th>OU</th>
      <td>0.996770</td>
      <td>0.533605</td>
      <td>0.090776</td>
      <td>NaN</td>
      <td>False</td>
    </tr>
    <tr>
      <th>EB</th>
      <td>0.996770</td>
      <td>0.371130</td>
      <td>NaN</td>
      <td>0.181552</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>




```python
continuous_comparison = toytree.pcm.aic_table(
    [result['model_fit'] for result in continuous_models.values()],
    nobs=tree.ntips, rank_by='AIC')
continuous_comparison[['model', 'loglik', 'k', 'dAIC', 'weight_AIC', 'converged']]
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
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BM</td>
      <td>-27.610425</td>
      <td>2</td>
      <td>0.000000</td>
      <td>0.571039</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>EB</td>
      <td>-27.589663</td>
      <td>3</td>
      <td>1.958476</td>
      <td>0.214481</td>
      <td>True</td>
    </tr>
    <tr>
      <th>2</th>
      <td>OU</td>
      <td>-27.589663</td>
      <td>3</td>
      <td>1.958476</td>
      <td>0.214481</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



BM receives the greatest AIC support in this realization. The fitted EB `r` is positive, so that fit describes a slight acceleration, not evidence for an early burst. OU and EB have almost identical maximized tip likelihoods here. This is particularly instructive on this ultrametric tree: with the current fixed-root convention, an OU tip covariance can equal an accelerating EB tip covariance when `r = 2 * alpha` and the EB diffusion at the root is `sigma2_OU * exp(-2 * alpha * treeheight)`.

That equivalence at the tips does **not** make the models equivalent at ancestors. Their covariances between ancestral and observed states differ. The intervals below show the consequence at three selected internal nodes (24, 45, and root 46), with a common vertical scale. This relationship depends on ultrametricity and the root convention; it should not be assumed for every tree or another package’s default OU model.


```python
model_colors = {'BM': '#3288bd', 'OU': '#d95f02', 'EB': '#7570b3'}
intervals = []
for model, result in continuous_models.items():
    for node_idx in selected_nodes:
        row = result['data'].loc[node_idx]
        mean = row['trait_anc']
        sd = np.sqrt(row['trait_anc_var'])
        intervals.append({'model': model, 'node': node_idx, 'mean': mean,
                          'lower': mean - 1.96 * sd, 'upper': mean + 1.96 * sd})
intervals = pd.DataFrame(intervals)

canvas = toyplot.Canvas(width=820, height=320)
for panel, node_idx in enumerate(selected_nodes):
    left = 55 + panel * 270
    axes = canvas.cartesian(bounds=(left, left + 205, 45, 245), xmin=-0.5, xmax=2.5,
        ymin=intervals.lower.min() - 0.1, ymax=intervals.upper.max() + 0.1,
        ylabel='Trait value' if panel == 0 else None,
        label=f'Node {node_idx}' + (' (root)' if node_idx == 46 else ''))
    for position, model in enumerate(continuous_models):
        row = intervals[(intervals.node == node_idx) & (intervals.model == model)].iloc[0]
        axes.plot([position, position], [row.lower, row.upper], color=model_colors[model])
        axes.scatterplot([position], [row['mean']], color=model_colors[model], size=7)
    axes.x.ticks.locator = toyplot.locator.Explicit([0, 1, 2], list(continuous_models));
```


<div class="toyplot" id="t0f87c80e797a4bec8d97cb69f5bf1551" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="320.0px" viewBox="0 0 820.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t213dd2dc950c4df8a86c43f46b9b6e8c"><g class="toyplot-coordinates-Cartesian" id="t051f9acdcdfa4ad09bbc24a232d1e581"><clipPath id="t85f27e36970f4dcab9dd31e6ff93f9ef"><rect x="45.0" y="35.0" width="225.0" height="220.0"></rect></clipPath><g clip-path="url(#t85f27e36970f4dcab9dd31e6ff93f9ef)"><g class="toyplot-mark-Plot" style="fill:none" id="t2f0b5564caa948899a1a726ddb8a6ea0"><g class="toyplot-Series"><path d="M 89.16666666666666 205.45404945415163 L 89.16666666666666 108.09761955125397" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t48fc0c8cb1bb4aeb88b4b08a0fe83c9c"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(89.16666666666666, 156.77583450270282)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t54c4a7b10cfe43ac925669a503c32142"><g class="toyplot-Series"><path d="M 157.5 209.7885067411247 L 157.5 105.44440773996118" style="stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tcd5d531caec24ca4bf8ee6c2d57e2ef7"><g class="toyplot-Series"><g style="fill:rgb(85.1%,37.3%,0.8%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(157.5, 157.61645724054293)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t3414d985b77c49f59c545edf3a29dca2"><g class="toyplot-Series"><path d="M 225.83333333333334 197.88078398270923 L 225.83333333333334 106.22736863086828" style="stroke:rgb(45.9%,43.9%,70.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="taff78d84ff724c3892ebfd7894b1d7fd"><g class="toyplot-Series"><g style="fill:rgb(45.9%,43.9%,70.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(45.9%,43.9%,70.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.83333333333334, 152.05407630678877)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t1ff5fe9050e942209d3e4648ff5270ca" transform="translate(55.0,245.0)translate(0,10.0)"><line x1="34.166666666666664" y1="0" x2="170.83333333333334" y2="0" style=""></line><g><g transform="translate(34.166666666666664,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g><g transform="translate(102.5,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">OU</text></g><g transform="translate(170.83333333333334,6)"><text x="-6.670000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">EB</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t495338a648984425bf976832bee7fc2d" transform="translate(55.0,245.0)rotate(-90.0)translate(0,-10.0)"><line x1="35.2114932588753" y1="0" x2="139.55559226003882" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(66.66666666666666,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(133.33333333333331,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(200.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(100.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(157.5,37.0)"><text x="-27.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Node 24</text></g></g><g class="toyplot-coordinates-Cartesian" id="tf3545bfcb07e4cd3a1989fd57c658134"><clipPath id="tafd2346b3b4a4c659026b678b726dda7"><rect x="315.0" y="35.0" width="225.0" height="220.0"></rect></clipPath><g clip-path="url(#tafd2346b3b4a4c659026b678b726dda7)"><g class="toyplot-mark-Plot" style="fill:none" id="tf99123faaee346029e5d42d24ad46b71"><g class="toyplot-Series"><path d="M 359.1666666666667 132.9480277781421 L 359.1666666666667 60.169618461633824" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t514173501cad4d5aa4058d49522e8dec"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(359.1666666666667, 96.55882311988795)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta8d0a303b869484db09c7b038f1f362f"><g class="toyplot-Series"><path d="M 427.5 133.8689756219072 L 427.5 55.96978949258087" style="stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tc947660f77bc4259920b9cd16bd754a4"><g class="toyplot-Series"><g style="fill:rgb(85.1%,37.3%,0.8%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(427.5, 94.919382557244)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t70a43096ca984559b0a01d32c9c092db"><g class="toyplot-Series"><path d="M 495.83333333333337 130.700383983675 L 495.83333333333337 64.02740813852127" style="stroke:rgb(45.9%,43.9%,70.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t3dee0e67e5954e328432eb7815c86f06"><g class="toyplot-Series"><g style="fill:rgb(45.9%,43.9%,70.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(45.9%,43.9%,70.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(495.83333333333337, 97.36389606109813)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="te77776308db3490197c25633b0992f66" transform="translate(325.0,245.0)translate(0,10.0)"><line x1="34.166666666666664" y1="0" x2="170.83333333333334" y2="0" style=""></line><g><g transform="translate(34.166666666666664,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g><g transform="translate(102.5,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">OU</text></g><g transform="translate(170.83333333333334,6)"><text x="-6.670000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">EB</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t8dff9f9046354f5cbe53615154f43012" transform="translate(325.0,245.0)rotate(-90.0)translate(0,-10.0)"><line x1="111.13102437809282" y1="0" x2="189.03021050741913" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(66.66666666666666,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(133.33333333333331,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(200.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(427.5,37.0)"><text x="-27.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Node 45</text></g></g><g class="toyplot-coordinates-Cartesian" id="tc5686d4b8a18471f9d62a449c37f2b52"><clipPath id="t499055616e7447f2a58518dd8a837086"><rect x="585.0" y="35.0" width="225.0" height="220.0"></rect></clipPath><g clip-path="url(#t499055616e7447f2a58518dd8a837086)"><g class="toyplot-mark-Plot" style="fill:none" id="t6da054f017d84c789994437532701fed"><g class="toyplot-Series"><path d="M 629.1666666666667 112.5845326323176 L 629.1666666666667 112.5845326323176" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t634279f4e69e4ea6aef30145ce9294cb"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(629.1666666666667, 112.5845326323176)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2330a5329781439bb09395f22bef9796"><g class="toyplot-Series"><path d="M 697.5 111.8819691521411 L 697.5 111.8819691521411" style="stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t711814522bce43d3806c85486b162f3f"><g class="toyplot-Series"><g style="fill:rgb(85.1%,37.3%,0.8%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.1%,37.3%,0.8%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(697.5, 111.8819691521411)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tbc0b7734229d450fbe5a8c3ac3fc7a45"><g class="toyplot-Series"><path d="M 765.8333333333334 111.88197005184159 L 765.8333333333334 111.88197005184159" style="stroke:rgb(45.9%,43.9%,70.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t140227104fd44becb316e624ede54456"><g class="toyplot-Series"><g style="fill:rgb(45.9%,43.9%,70.2%);fill-opacity:1.0;opacity:1.0;stroke:rgb(45.9%,43.9%,70.2%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(765.8333333333334, 111.88197005184159)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tda842d5f89e242f7978f134ede87e070" transform="translate(595.0,245.0)translate(0,10.0)"><line x1="34.166666666666664" y1="0" x2="170.83333333333334" y2="0" style=""></line><g><g transform="translate(34.166666666666664,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g><g transform="translate(102.5,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">OU</text></g><g transform="translate(170.83333333333334,6)"><text x="-6.670000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">EB</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t8368291174bd46598998d6a6d2a4925b" transform="translate(595.0,245.0)rotate(-90.0)translate(0,-10.0)"><line x1="132.4154673676824" y1="0" x2="133.1180308478589" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(66.66666666666666,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(133.33333333333331,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(200.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(697.5,37.0)"><text x="-47.446000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Node 46 (root)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t0f87c80e797a4bec8d97cb69f5bf1551";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t213dd2dc950c4df8a86c43f46b9b6e8c";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2f0b5564caa948899a1a726ddb8a6ea0","data","plot data",["x", "y0"],[[0.0, 0.0], [-0.4068107418122743, 1.0535357067311906]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t48fc0c8cb1bb4aeb88b4b08a0fe83c9c","data","point",["x", "y0"],[[0.0], [0.3233624824594582]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t54c4a7b10cfe43ac925669a503c32142","data","plot data",["x", "y0"],[[1.0, 1.0], [-0.4718276011168705, 1.0933338839005826]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcd5d531caec24ca4bf8ee6c2d57e2ef7","data","point",["x", "y0"],[[1.0], [0.31075314139185606]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3414d985b77c49f59c545edf3a29dca2","data","plot data",["x", "y0"],[[2.0, 2.0], [-0.2932117597406383, 1.0815894705369755]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"taff78d84ff724c3892ebfd7894b1d7fd","data","point",["x", "y0"],[[2.0], [0.3941888553981686]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1ff5fe9050e942209d3e4648ff5270ca",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 205.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t495338a648984425bf976832bee7fc2d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf99123faaee346029e5d42d24ad46b71","data","plot data",["x", "y0"],[[0.0, 0.0], [0.6807795833278689, 1.7724557230754927]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t514173501cad4d5aa4058d49522e8dec","data","point",["x", "y0"],[[0.0], [1.2266176532016808]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta8d0a303b869484db09c7b038f1f362f","data","plot data",["x", "y0"],[[1.0, 1.0], [0.6669653656713923, 1.8354531576112871]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc947660f77bc4259920b9cd16bd754a4","data","point",["x", "y0"],[[1.0], [1.2512092616413397]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t70a43096ca984559b0a01d32c9c092db","data","plot data",["x", "y0"],[[2.0, 2.0], [0.7144942402448748, 1.7145888779221812]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3dee0e67e5954e328432eb7815c86f06","data","point",["x", "y0"],[[2.0], [1.214541559083528]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te77776308db3490197c25633b0992f66",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 205.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8dff9f9046354f5cbe53615154f43012",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6da054f017d84c789994437532701fed","data","plot data",["x", "y0"],[[0.0, 0.0], [0.9862320105152361, 0.9862320105152361]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t634279f4e69e4ea6aef30145ce9294cb","data","point",["x", "y0"],[[0.0], [0.9862320105152361]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2330a5329781439bb09395f22bef9796","data","plot data",["x", "y0"],[[1.0, 1.0], [0.9967704627178832, 0.9967704627178832]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t711814522bce43d3806c85486b162f3f","data","point",["x", "y0"],[[1.0], [0.9967704627178832]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbc0b7734229d450fbe5a8c3ac3fc7a45","data","plot data",["x", "y0"],[[2.0, 2.0], [0.9967704492223765, 0.9967704492223765]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t140227104fd44becb316e624ede54456","data","point",["x", "y0"],[[2.0], [0.9967704492223765]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tda842d5f89e242f7978f134ede87e070",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 205.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8368291174bd46598998d6a6d2a4925b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The means and interval widths change with the assumed process even when the tips give almost no likelihood preference between OU and EB. At the root, each interval collapses to its fitted `mu` because the root is conditioned at that estimate. It is not an interval for the unknown root parameter. These are conditional Gaussian intervals for each node separately, not simultaneous intervals for an entire history.

This example therefore suggests two checks for an empirical analysis: inspect whether the favored model is distinguishable from plausible alternatives, and inspect whether the biological conclusion survives their different reconstructions. AIC weights summarize support within a candidate set; they are not probabilities that a reconstructed historical value is correct.

## Validation

Independent dense Gaussian calculations verify conditional means and variances under the implemented root convention. Tests also check profiled likelihoods, BM boundaries and near-BM OU/EB kernels, branch-unit changes, labeled-data alignment, and singular-covariance diagnostics. Exact tip observations retain their values; the conditioned root has zero process variance. The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) separates these numerical checks from empirical parameter-recovery studies.

The plotted intervals are conditional, node-specific Gaussian intervals. They exclude uncertainty in estimated diffusion, attraction, rate trends, and root parameters. Model sensitivity in the example is therefore a useful part of interpretation alongside these validated conditional calculations.

For several traits jointly, see [multivariate reconstruction](pcm-asr-multivariate-continuous.md); for a response conditioned on predictors, see [PGLS reconstruction](pcm-asr-pgls.md).

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Schluter, D., Price, T., Mooers, A. Ø., & Ludwig, D. (1997). [Likelihood of ancestor states in adaptive radiation](https://pubmed.ncbi.nlm.nih.gov/28565128/). *Evolution*, 51, 1699–1711. Likelihood-based ancestral inference and uncertainty.

- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models for comparative adaptation; root and optimum conventions must be matched when comparing implementations.

- Harmon, L. J., et al. (2010). [Early bursts of body size and shape evolution are rare in comparative data](https://doi.org/10.1111/j.1558-5646.2010.01025.x). *Evolution*, 64, 2385–2396. Early-burst models and their empirical evaluation.
