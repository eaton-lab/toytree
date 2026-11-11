<div class="nb-md-page-hook" aria-hidden="true"></div>

# Design a simulation study

How accurately can we estimate a Brownian variance rate from a tree and its tip measurements? A single simulated trait shows what the model can produce. A repeated study reveals the variation in estimates, systematic error, and numerical failures that one example cannot measure.

Here we generate trees with 16 or 64 tips, simulate a BM trait with the same rate on each, and estimate that rate from tips alone. We keep the tree-generating process and crown age fixed across scenarios. This is a small teaching experiment about parameter recovery, not a general benchmark of comparative methods. The [continuous simulation tutorial](pcm-simulate-continuous.md) explains the generating model, and [continuous fitting](pcm-fit-continuous.md) describes the estimator.

## Specify the experiment before looking at results

Each replicate has a newly generated tree, a known root value of 5, and variance rate 0.7 per unit branch time. Both scenarios have crown age 3. The fitted model estimates the root and rate from tip values; it receives neither the simulated ancestors nor the generating parameters.

We use 100 replicates per scenario so the notebook stays quick to execute. The main summaries are mean error (bias), root mean squared error (RMSE), and Monte Carlo standard error of the mean estimate. We also retain the fraction of successful fits. Increasing the replicate count makes these summaries more precise; increasing the number of tips changes the information in each dataset.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
sample_sizes = [16, 64]
nreplicates = 100
true_rate = 0.7
root_value = 5.0
crown_age = 3.0

```

## Inspect a representative dataset

Before launching repeated fits, inspect the setup on a separate 16-tip example. The markers show tip observations; ancestral values remain in the returned Series as simulation truth. The color scale gives trait values, not evolutionary rates.


```python
# This preview has its own seed and is not included in the study summaries.
preview_tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=16, crown_age=crown_age, seed=810,
)
preview_truth = preview_tree.pcm.simulate_continuous_trait(
    model="BM", params=true_rate, root_state=root_value,
    name="trait", inplace=True, seed=811,
)
canvas, axes, mark = preview_tree.draw(width=650, height=460, layout="r")
tips = preview_tree.annotate.add_tip_markers(axes, color="trait", size=9)
preview_tree.annotate.add_color_scale_from_annotation_marker(
    axes, tips, label="Trait value",
);
```


<div class="toyplot" id="t78a519b8597e40bba1c03dd923fc1203" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="460.0px" viewBox="0 0 650.0 460.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t021b3c489abe455c809797d491c069e4"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="t6a836b93d6f24c978a48d5436ac90c7d-gradient-0"><stop offset="0.0%" stop-color="rgb(36.9%,31.0%,63.5%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(36.2%,31.9%,63.9%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(35.5%,32.7%,64.4%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(34.8%,33.6%,64.8%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(34.2%,34.5%,65.2%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(33.5%,35.4%,65.6%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(32.8%,36.2%,66.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(32.1%,37.1%,66.4%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(31.4%,38.0%,66.9%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(30.8%,38.9%,67.3%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(30.1%,39.7%,67.7%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(29.4%,40.6%,68.1%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(28.7%,41.5%,68.5%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(28.1%,42.4%,68.9%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(27.4%,43.3%,69.3%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(26.7%,44.1%,69.8%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(26.0%,45.0%,70.2%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(25.4%,45.9%,70.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(24.7%,46.8%,71.0%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(24.0%,47.6%,71.4%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(23.3%,48.5%,71.8%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(22.7%,49.4%,72.2%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(22.0%,50.3%,72.7%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(21.3%,51.1%,73.1%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(20.6%,52.0%,73.5%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(19.9%,52.9%,73.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(20.0%,53.8%,73.9%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(20.8%,54.7%,73.6%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(21.6%,55.6%,73.2%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(22.4%,56.5%,72.8%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(23.2%,57.3%,72.5%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(24.0%,58.2%,72.1%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(24.8%,59.1%,71.7%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(25.6%,60.0%,71.3%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(26.4%,60.9%,71.0%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(27.2%,61.8%,70.6%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(28.0%,62.7%,70.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(28.8%,63.6%,69.9%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(29.6%,64.5%,69.5%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(30.4%,65.4%,69.1%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(31.2%,66.3%,68.8%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(32.0%,67.2%,68.4%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(32.8%,68.1%,68.0%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(33.6%,68.9%,67.7%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(34.4%,69.8%,67.3%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(35.2%,70.7%,66.9%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(36.0%,71.6%,66.6%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(36.8%,72.5%,66.2%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(37.6%,73.4%,65.8%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(38.4%,74.3%,65.4%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(39.2%,75.2%,65.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(40.0%,76.1%,64.7%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(41.1%,76.5%,64.7%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(42.1%,76.9%,64.7%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(43.2%,77.3%,64.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(44.2%,77.7%,64.6%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(45.3%,78.2%,64.6%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(46.4%,78.6%,64.6%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(47.4%,79.0%,64.6%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(48.5%,79.4%,64.6%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(49.6%,79.8%,64.6%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(50.6%,80.2%,64.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(51.7%,80.6%,64.5%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(52.7%,81.1%,64.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(53.8%,81.5%,64.5%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(54.9%,81.9%,64.5%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(55.9%,82.3%,64.5%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(57.0%,82.7%,64.5%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(58.0%,83.1%,64.4%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(59.1%,83.6%,64.4%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(60.2%,84.0%,64.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(61.2%,84.4%,64.4%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(62.3%,84.8%,64.4%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(63.3%,85.2%,64.4%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(64.4%,85.6%,64.4%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(65.5%,86.0%,64.3%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(66.5%,86.5%,64.3%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(67.5%,86.9%,64.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(68.4%,87.2%,64.0%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(69.3%,87.6%,63.9%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(70.2%,88.0%,63.7%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(71.1%,88.3%,63.5%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(72.0%,88.7%,63.3%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(73.0%,89.1%,63.1%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(73.9%,89.4%,62.9%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(74.8%,89.8%,62.7%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(75.7%,90.2%,62.6%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(76.6%,90.5%,62.4%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(77.5%,90.9%,62.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(78.4%,91.3%,62.0%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(79.3%,91.6%,61.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(80.2%,92.0%,61.6%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(81.1%,92.4%,61.5%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(82.0%,92.8%,61.3%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(82.9%,93.1%,61.1%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(83.8%,93.5%,60.9%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(84.8%,93.9%,60.7%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(85.7%,94.2%,60.5%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(86.6%,94.6%,60.3%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(87.5%,95.0%,60.2%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(88.4%,95.3%,60.0%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(89.3%,95.7%,59.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(90.2%,96.1%,59.6%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(90.6%,96.2%,60.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(91.0%,96.4%,60.8%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(91.3%,96.5%,61.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(91.7%,96.7%,62.0%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(92.1%,96.8%,62.6%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(92.5%,97.0%,63.2%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(92.9%,97.2%,63.8%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(93.3%,97.3%,64.4%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(93.7%,97.5%,65.0%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(94.0%,97.6%,65.6%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(94.4%,97.8%,66.2%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(94.8%,97.9%,66.8%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(95.2%,98.1%,67.4%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(95.6%,98.2%,68.0%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(96.0%,98.4%,68.6%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(96.3%,98.5%,69.2%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(96.7%,98.7%,69.8%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(97.1%,98.8%,70.4%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(97.5%,99.0%,71.0%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(97.9%,99.2%,71.6%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(98.3%,99.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(98.7%,99.5%,72.8%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(99.0%,99.6%,73.4%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(99.4%,99.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(99.8%,99.9%,74.6%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(100.0%,99.8%,74.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(100.0%,99.3%,73.7%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(100.0%,98.8%,72.9%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(99.9%,98.3%,72.1%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(99.9%,97.9%,71.3%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(99.9%,97.4%,70.5%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(99.9%,96.9%,69.7%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(99.9%,96.4%,68.9%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(99.9%,95.9%,68.1%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(99.9%,95.5%,67.3%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(99.8%,95.0%,66.5%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(99.8%,94.5%,65.7%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(99.8%,94.0%,64.9%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(99.8%,93.6%,64.1%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(99.8%,93.1%,63.3%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(99.8%,92.6%,62.5%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(99.7%,92.1%,61.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(99.7%,91.7%,60.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(99.7%,91.2%,60.1%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(99.7%,90.7%,59.3%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(99.7%,90.2%,58.5%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(99.7%,89.8%,57.7%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(99.7%,89.3%,56.9%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.6%,88.8%,56.1%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.6%,88.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.6%,87.8%,54.5%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.6%,87.1%,53.9%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(99.6%,86.3%,53.2%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(99.6%,85.5%,52.6%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(99.5%,84.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(99.5%,84.0%,51.3%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(99.5%,83.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(99.5%,82.5%,50.0%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(99.5%,81.7%,49.3%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(99.5%,80.9%,48.7%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(99.5%,80.2%,48.1%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(99.4%,79.4%,47.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(99.4%,78.6%,46.8%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(99.4%,77.8%,46.1%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(99.4%,77.1%,45.5%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(99.4%,76.3%,44.8%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(99.4%,75.5%,44.2%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(99.3%,74.8%,43.5%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(99.3%,74.0%,42.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(99.3%,73.2%,42.2%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(99.3%,72.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(99.3%,71.7%,40.9%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(99.3%,70.9%,40.3%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(99.3%,70.2%,39.7%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(99.2%,69.4%,39.0%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(99.2%,68.6%,38.4%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(99.1%,67.7%,37.8%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(99.0%,66.7%,37.3%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(98.9%,65.7%,36.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(98.7%,64.7%,36.4%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(98.6%,63.7%,36.0%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(98.5%,62.7%,35.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(98.3%,61.7%,35.0%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(98.2%,60.7%,34.6%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(98.0%,59.7%,34.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(97.9%,58.7%,33.7%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(97.8%,57.7%,33.2%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(97.6%,56.7%,32.7%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(97.5%,55.7%,32.3%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(97.3%,54.7%,31.8%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(97.2%,53.7%,31.3%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(97.1%,52.7%,30.9%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(96.9%,51.7%,30.4%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(96.8%,50.7%,30.0%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(96.7%,49.7%,29.5%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(96.5%,48.7%,29.0%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(96.4%,47.7%,28.6%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(96.2%,46.7%,28.1%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(96.1%,45.7%,27.7%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(96.0%,44.7%,27.2%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(95.8%,43.7%,26.7%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(95.7%,42.7%,26.3%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(95.2%,42.0%,26.5%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(94.7%,41.3%,26.6%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(94.3%,40.6%,26.8%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(93.8%,39.9%,27.0%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(93.3%,39.1%,27.2%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(92.8%,38.4%,27.4%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(92.3%,37.7%,27.6%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(91.9%,37.0%,27.8%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(91.4%,36.2%,27.9%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(90.9%,35.5%,28.1%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(90.4%,34.8%,28.3%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(90.0%,34.1%,28.5%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(89.5%,33.3%,28.7%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(89.0%,32.6%,28.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(88.5%,31.9%,29.0%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(88.1%,31.2%,29.2%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(87.6%,30.5%,29.4%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(87.1%,29.7%,29.6%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(86.6%,29.0%,29.8%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(86.2%,28.3%,30.0%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(85.7%,27.6%,30.1%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(85.2%,26.8%,30.3%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(84.7%,26.1%,30.5%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(84.2%,25.4%,30.7%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(83.8%,24.7%,30.9%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(83.1%,23.8%,30.9%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(82.3%,22.9%,30.7%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(81.4%,22.0%,30.5%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(80.6%,21.0%,30.3%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(79.7%,20.1%,30.1%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(78.9%,19.2%,29.9%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(78.0%,18.2%,29.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(77.2%,17.3%,29.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(76.3%,16.3%,29.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(75.5%,15.4%,29.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(74.6%,14.5%,28.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(73.8%,13.5%,28.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(73.0%,12.6%,28.5%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(72.1%,11.6%,28.3%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(71.3%,10.7%,28.1%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(70.4%,9.8%,27.9%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(69.6%,8.8%,27.7%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(68.7%,7.9%,27.5%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(67.9%,7.0%,27.3%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(67.0%,6.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(66.2%,5.1%,26.9%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(65.3%,4.1%,26.7%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(64.5%,3.2%,26.5%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(63.7%,2.3%,26.3%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(62.8%,1.3%,26.1%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(62.0%,0.4%,25.9%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t23f526ea48a042f9b0f48e59b41e100a"><clipPath id="ta9967113b41249bc9ad60309beb0a249"><rect x="35.0" y="35.0" width="580.0" height="390.0"></rect></clipPath><g clip-path="url(#ta9967113b41249bc9ad60309beb0a249)"><g class="toytree-mark-Toytree" id="td38e0def70df484680db799d4a955b53"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 425.9 392.0 L 425.9 402.8 L 476.9 402.8" id="16,0" style=""></path><path d="M 425.9 392.0 L 425.9 381.3 L 476.9 381.3" id="16,1" style=""></path><path d="M 367.4 375.9 L 367.4 359.7 L 476.9 359.7" id="17,2" style=""></path><path d="M 427.2 311.2 L 427.2 338.2 L 476.9 338.2" id="21,3" style=""></path><path d="M 466.7 305.8 L 466.7 316.6 L 476.9 316.6" id="18,4" style=""></path><path d="M 466.7 305.8 L 466.7 295.1 L 476.9 295.1" id="18,5" style=""></path><path d="M 468.8 262.7 L 468.8 273.5 L 476.9 273.5" id="19,6" style=""></path><path d="M 468.8 262.7 L 468.8 252.0 L 476.9 252.0" id="19,7" style=""></path><path d="M 446.2 219.7 L 446.2 230.4 L 476.9 230.4" id="23,8" style=""></path><path d="M 446.2 219.7 L 446.2 208.9 L 476.9 208.9" id="23,9" style=""></path><path d="M 412.4 203.5 L 412.4 187.3 L 476.9 187.3" id="24,10" style=""></path><path d="M 354.2 132.1 L 354.2 165.8 L 476.9 165.8" id="28,11" style=""></path><path d="M 474.9 133.5 L 474.9 144.2 L 476.9 144.2" id="25,12" style=""></path><path d="M 474.9 133.5 L 474.9 122.7 L 476.9 122.7" id="25,13" style=""></path><path d="M 408.6 117.3 L 408.6 101.1 L 476.9 101.1" id="26,14" style=""></path><path d="M 406.3 98.5 L 406.3 79.6 L 476.9 79.6" id="27,15" style=""></path><path d="M 367.4 375.9 L 367.4 392.0 L 425.9 392.0" id="17,16" style=""></path><path d="M 267.5 343.5 L 267.5 375.9 L 367.4 375.9" id="22,17" style=""></path><path d="M 446.5 284.3 L 446.5 305.8 L 466.7 305.8" id="20,18" style=""></path><path d="M 446.5 284.3 L 446.5 262.7 L 468.8 262.7" id="20,19" style=""></path><path d="M 427.2 311.2 L 427.2 284.3 L 446.5 284.3" id="21,20" style=""></path><path d="M 267.5 343.5 L 267.5 311.2 L 427.2 311.2" id="22,21" style=""></path><path d="M 51.0 255.7 L 51.0 343.5 L 267.5 343.5" id="30,22" style=""></path><path d="M 412.4 203.5 L 412.4 219.7 L 446.2 219.7" id="24,23" style=""></path><path d="M 117.1 167.8 L 117.1 203.5 L 412.4 203.5" id="29,24" style=""></path><path d="M 408.6 117.3 L 408.6 133.5 L 474.9 133.5" id="26,25" style=""></path><path d="M 406.3 98.5 L 406.3 117.3 L 408.6 117.3" id="27,26" style=""></path><path d="M 354.2 132.1 L 354.2 98.5 L 406.3 98.5" id="28,27" style=""></path><path d="M 117.1 167.8 L 117.1 132.1 L 354.2 132.1" id="29,28" style=""></path><path d="M 51.0 255.7 L 51.0 167.8 L 117.1 167.8" id="30,29" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(476.874,402.801)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(476.874,381.254)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(476.874,359.707)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(476.874,338.16)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(476.874,316.613)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(476.874,295.066)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(476.874,273.519)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(476.874,251.972)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(476.874,230.425)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(476.874,208.879)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(476.874,187.332)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(476.874,165.785)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(476.874,144.238)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(476.874,122.691)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(476.874,101.144)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(476.874,79.5971)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g></g></g><g class="toytree-Annotation-Markers" id="t05c1f34ab4a04de195c5c21eba83387e" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(100.0%,98.5%,72.4%);fill-opacity:1.0" transform="translate(476.874,402.801)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(22.0%,50.2%,72.6%);fill-opacity:1.0" transform="translate(476.874,381.254)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(62.0%,0.4%,25.9%);fill-opacity:1.0" transform="translate(476.874,359.707)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(36.9%,31.0%,63.5%);fill-opacity:1.0" transform="translate(476.874,338.16)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(95.3%,98.1%,67.6%);fill-opacity:1.0" transform="translate(476.874,316.613)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(79.8%,91.8%,61.7%);fill-opacity:1.0" transform="translate(476.874,295.066)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(81.6%,92.6%,61.4%);fill-opacity:1.0" transform="translate(476.874,273.519)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(87.8%,95.1%,60.1%);fill-opacity:1.0" transform="translate(476.874,251.972)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(93.7%,97.5%,65.1%);fill-opacity:1.0" transform="translate(476.874,230.425)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(97.8%,58.2%,33.4%);fill-opacity:1.0" transform="translate(476.874,208.879)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(99.3%,70.9%,40.3%);fill-opacity:1.0" transform="translate(476.874,187.332)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(96.5%,98.6%,69.4%);fill-opacity:1.0" transform="translate(476.874,165.785)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(99.9%,97.8%,71.3%);fill-opacity:1.0" transform="translate(476.874,144.238)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(99.7%,90.2%,58.5%);fill-opacity:1.0" transform="translate(476.874,122.691)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(91.7%,96.7%,61.9%);fill-opacity:1.0" transform="translate(476.874,101.144)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(97.7%,57.1%,32.9%);fill-opacity:1.0" transform="translate(476.874,79.5971)"><circle r="4.5"></circle></g></g><g id="t6a836b93d6f24c978a48d5436ac90c7d" class="toytree-Annotation-ColorScale" transform="translate(548.2258311575155,79.59709833894081)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t6a836b93d6f24c978a48d5436ac90c7d-gradient-0)" x="0" y="0.0" width="12.0" height="323.2036074705061"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="323.2036074705061" x2="17.0" y2="323.2036074705061"></line><g transform="translate(17.0,323.2036074705061)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.918</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="242.40270560287954" x2="17.0" y2="242.40270560287954"></line><g transform="translate(17.0,242.40270560287954)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.537</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="161.60180373525304" x2="17.0" y2="161.60180373525304"></line><g transform="translate(17.0,161.60180373525304)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.156</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="80.80090186762641" x2="17.0" y2="80.80090186762641"></line><g transform="translate(17.0,80.80090186762641)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4.775</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5.394</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Generate independent replicates

A master `SeedSequence` creates a separate stream for each replicate. Within a replicate, separate child seeds control the tree and trait. This makes the whole study reproducible without repeating the same dataset. The compact loop below varies sample size; the model and numerical fitting method remain unchanged.

Save a row even when fitting fails. Otherwise a method that fails on difficult datasets could appear more accurate simply because those datasets vanished from the summary. Here a successful fit must both report convergence and return a finite rate estimate.


```python
# Preallocate reproducible streams independently of the fitter's outcomes.
scenario_seeds = np.random.SeedSequence(812).spawn(len(sample_sizes))
records = []
for ntips, scenario_seed in zip(sample_sizes, scenario_seeds):
    for replicate, replicate_seed in enumerate(scenario_seed.spawn(nreplicates)):
        tree_seed, trait_seed = replicate_seed.spawn(2)
        tree = toytree.rtree.birth_death_conditioned_tree(
            ntips=ntips, crown_age=crown_age,
            seed=int(tree_seed.generate_state(1)[0]),
        )
        truth = tree.pcm.simulate_continuous_trait(
            model="BM", params=true_rate, root_state=root_value, seed=trait_seed,
        )
        record = {
            "ntips": ntips, "replicate": replicate, "true_rate": true_rate,
            "estimate": np.nan, "success": False, "message": "",
        }
        try:
            fit = tree.pcm.fit_continuous_ml(truth.iloc[:ntips], model="BM")
            record.update(
                estimate=fit.sigma2,
                success=bool(fit.converged and np.isfinite(fit.sigma2)),
                message=fit.optimizer_message,
            )
        except Exception as error:
            # Keep the failure visible and retain its explanation for inspection.
            record["message"] = f"{type(error).__name__}: {error}"
        records.append(record)

results = pd.DataFrame(records)
results.head()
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
      <th>ntips</th>
      <th>replicate</th>
      <th>true_rate</th>
      <th>estimate</th>
      <th>success</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>16</td>
      <td>0</td>
      <td>0.7</td>
      <td>0.809905</td>
      <td>True</td>
      <td>closed-form</td>
    </tr>
    <tr>
      <th>1</th>
      <td>16</td>
      <td>1</td>
      <td>0.7</td>
      <td>0.890192</td>
      <td>True</td>
      <td>closed-form</td>
    </tr>
    <tr>
      <th>2</th>
      <td>16</td>
      <td>2</td>
      <td>0.7</td>
      <td>0.268659</td>
      <td>True</td>
      <td>closed-form</td>
    </tr>
    <tr>
      <th>3</th>
      <td>16</td>
      <td>3</td>
      <td>0.7</td>
      <td>0.658871</td>
      <td>True</td>
      <td>closed-form</td>
    </tr>
    <tr>
      <th>4</th>
      <td>16</td>
      <td>4</td>
      <td>0.7</td>
      <td>0.780856</td>
      <td>True</td>
      <td>closed-form</td>
    </tr>
  </tbody>
</table>
</div>



The seed schedule regenerates the trees and observations from the saved settings. For a larger study, also save those settings, software versions, and the per-replicate table to disk. Inspect any failures before increasing the run size; unexpected errors may indicate a problem in the study setup.


```python
# Every attempted fit remains in the denominator.
results.groupby("ntips").agg(
    attempted=("success", "size"),
    successful=("success", "sum"),
    success_fraction=("success", "mean"),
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
      <th>attempted</th>
      <th>successful</th>
      <th>success_fraction</th>
    </tr>
    <tr>
      <th>ntips</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>16</th>
      <td>100</td>
      <td>100</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>64</th>
      <td>100</td>
      <td>100</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
# An empty table means there were no fitting failures in this run.
results.loc[~results.success, ["ntips", "replicate", "message"]]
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
      <th>ntips</th>
      <th>replicate</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
  </tbody>
</table>
</div>



## Compare recovery across sample sizes

Compute recovery only for successful fits, and read it alongside the success counts above. Bias is the mean estimated rate minus 0.7. RMSE measures the typical error relative to that generating value. The Monte Carlo standard error describes uncertainty in our estimated mean across repeated datasets; it is not uncertainty in a rate estimate from one dataset.


```python
rows = []
for ntips, group in results.groupby("ntips"):
    estimates = group.loc[group.success, "estimate"]
    errors = estimates - true_rate
    rows.append({
        "Tips": ntips,
        "Successful fits": estimates.size,
        "Mean rate": estimates.mean(),
        "Bias": errors.mean(),
        "RMSE": np.sqrt((errors ** 2).mean()),
        "MCSE of mean": estimates.std(ddof=1) / np.sqrt(estimates.size)
        if estimates.size > 1 else np.nan,
    })
summary = pd.DataFrame(rows).set_index("Tips")
summary.round(3)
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
      <th>Successful fits</th>
      <th>Mean rate</th>
      <th>Bias</th>
      <th>RMSE</th>
      <th>MCSE of mean</th>
    </tr>
    <tr>
      <th>Tips</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>16</th>
      <td>100</td>
      <td>0.682</td>
      <td>-0.018</td>
      <td>0.295</td>
      <td>0.030</td>
    </tr>
    <tr>
      <th>64</th>
      <td>100</td>
      <td>0.678</td>
      <td>-0.022</td>
      <td>0.115</td>
      <td>0.011</td>
    </tr>
  </tbody>
</table>
</div>



Under a correctly specified BM model with an estimated root and nonsingular tip covariance, this maximum-likelihood rate estimator has expectation `sigma2 * (n - 1) / n`. Some downward bias is therefore expected even when the simulator and fitter are correct. For 16 and 64 tips, those expectations are about 0.656 and 0.689. Sampling variation means the realized averages need not equal them exactly.

The histograms show the full spread of successful estimates. Both panels use the same bins and horizontal range; the vertical line marks the generating rate.


```python
# Share bins and axes so changes in spread remain visible.
successful = results.loc[results.success]
upper = max(1.2, float(successful.estimate.max()) * 1.05)
bins = np.linspace(0, upper, 19)
max_count = max(
    (np.histogram(group.estimate, bins=bins)[0].max()
     for _, group in successful.groupby("ntips")),
    default=1,
)
canvas = toyplot.Canvas(width=700, height=330)
for panel, ntips in enumerate(sample_sizes):
    axes = canvas.cartesian(
        bounds=(60 + panel * 350, 315 + panel * 350, 45, 255),
        xlabel="Estimated BM variance rate", ylabel="Replicates",
        xmin=0, xmax=upper, ymin=0, ymax=max_count * 1.1,
        label=f"{ntips} tips",
    )
    estimates = successful.loc[successful.ntips == ntips, "estimate"]
    axes.bars(np.histogram(estimates, bins=bins), color="#4477AA", opacity=0.7)
    axes.vlines(true_rate, color="#CC6677", style={"stroke-dasharray": "4,4"});
```


<div class="toyplot" id="t290cec7c9d70480ab7ce84337f6e5f56" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="330.0px" viewBox="0 0 700.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t51ec07340d5c41ef92f8c01d94af7447"><g class="toyplot-coordinates-Cartesian" id="t6971be96457a4716a5b5317540cd6945"><clipPath id="tda0b98f3dc0840a18ce7d83a2bc68f21"><rect x="50.0" y="35.0" width="275.0" height="230.0"></rect></clipPath><g clip-path="url(#tda0b98f3dc0840a18ce7d83a2bc68f21)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="t9ec69e763c4d4ec68e570b72a607b670"><g class="toyplot-Series"><rect class="toyplot-Datum" x="60.0" y="255.0" width="12.86354151394032" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="72.86354151394032" y="255.0" width="12.863541513940305" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="85.72708302788062" y="226.36363636363635" width="12.86354151394032" height="28.636363636363654" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="98.59062454182094" y="202.5" width="12.863541513940334" height="52.5" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="111.45416605576128" y="216.8181818181818" width="12.863541513940305" height="38.18181818181819" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="124.31770756970158" y="150.0" width="12.863541513940305" height="105.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="137.1812490836419" y="192.95454545454544" width="12.863541513940334" height="62.04545454545456" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="150.04479059758222" y="188.1818181818182" width="12.863541513940305" height="66.81818181818181" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="162.90833211152253" y="216.8181818181818" width="12.863541513940334" height="38.18181818181819" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="175.77187362546286" y="216.8181818181818" width="12.863541513940305" height="38.18181818181819" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="188.63541513940316" y="250.22727272727275" width="12.863541513940305" height="4.772727272727252" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="201.49895665334347" y="250.22727272727275" width="12.863541513940334" height="4.772727272727252" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="214.3624981672838" y="235.9090909090909" width="12.863541513940305" height="19.090909090909093" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="227.2260396812241" y="250.22727272727275" width="12.863541513940305" height="4.772727272727252" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="240.0895811951644" y="250.22727272727275" width="12.863541513940334" height="4.772727272727252" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="252.95312270910475" y="250.22727272727275" width="12.863541513940305" height="4.772727272727252" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="265.81666422304505" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="278.68020573698533" y="250.22727272727275" width="12.86354151394039" height="4.772727272727252" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t9238501a07cc4d2288f5ab98545c027c"><g class="toyplot-Series"><line class="toyplot-Datum" x1="149.25" x2="149.25" y1="45.0" y2="255.0" style="opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g></g><g class="toyplot-coordinates-Axis" id="t65e04dcb31cd4913843a9a887b56cb46" transform="translate(60.0,255.0)translate(0,10.0)"><line x1="0" y1="0" x2="231.54374725092572" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(63.75,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(127.5,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(191.25,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(255.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g></g><g transform="translate(127.5,22)"><text x="-78.36" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated BM variance rate</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t7da51cf9527147d0837019dca48e3888" transform="translate(60.0,255.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="105.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(47.72727272727273,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(95.45454545454545,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(143.18181818181816,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(190.9090909090909,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g></g><g transform="translate(105.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Replicates</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(187.5,37.0)"><text x="-22.176000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">16 tips</text></g></g><g class="toyplot-coordinates-Cartesian" id="t14d92b373f894021a5051b95f74cee58"><clipPath id="td7d5c9f9bd7944808c871cfb23a58faa"><rect x="400.0" y="35.0" width="275.0" height="230.0"></rect></clipPath><g clip-path="url(#td7d5c9f9bd7944808c871cfb23a58faa)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="tf75e13c7447f467188f674cef9126170"><g class="toyplot-Series"><rect class="toyplot-Datum" x="410.0" y="255.0" width="12.863541513940334" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="422.86354151394033" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="435.7270830278806" y="255.0" width="12.863541513940334" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="448.59062454182094" y="255.0" width="12.86354151394039" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="461.45416605576133" y="231.13636363636365" width="12.863541513940163" height="23.863636363636346" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="474.3177075697015" y="154.77272727272725" width="12.86354151394039" height="100.22727272727275" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="487.1812490836419" y="64.0909090909091" width="12.863541513940334" height="190.9090909090909" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="500.0447905975822" y="169.09090909090907" width="12.863541513940334" height="85.90909090909093" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="512.9083321115226" y="197.72727272727275" width="12.863541513940277" height="57.27272727272725" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="525.7718736254628" y="235.9090909090909" width="12.86354151394039" height="19.090909090909093" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="538.6354151394032" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="551.4989566533435" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="564.3624981672838" y="255.0" width="12.86354151394039" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="577.2260396812242" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="590.0895811951644" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="602.9531227091047" y="255.0" width="12.86354151394039" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="615.8166642230451" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="628.6802057369854" y="255.0" width="12.863541513940277" height="0.0" style="fill:rgb(26.7%,46.7%,66.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g><g class="toyplot-mark-AxisLines" style="stroke-dasharray:4,4" id="t6e0506d54a2e4afc8355766bb31b312a"><g class="toyplot-Series"><line class="toyplot-Datum" x1="499.25" x2="499.25" y1="45.0" y2="255.0" style="opacity:1.0;stroke:rgb(80%,40%,46.7%);stroke-dasharray:4,4;stroke-opacity:1.0"></line></g></g></g><g class="toyplot-coordinates-Axis" id="t0a57b5d313734a1aab78fd771dc970d7" transform="translate(410.0,255.0)translate(0,10.0)"><line x1="0" y1="0" x2="231.54374725092572" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(63.75,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(127.5,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(191.25,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(255.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g></g><g transform="translate(127.5,22)"><text x="-78.36" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated BM variance rate</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t8652ec97294b4d6cae90ed1fb7622d60" transform="translate(410.0,255.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="190.9090909090909" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(47.72727272727273,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(95.45454545454545,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(143.18181818181816,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(190.9090909090909,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g></g><g transform="translate(105.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Replicates</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(537.5,37.0)"><text x="-22.176000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">64 tips</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t290cec7c9d70480ab7ce84337f6e5f56";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t51ec07340d5c41ef92f8c01d94af7447";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9ec69e763c4d4ec68e570b72a607b670","data","bar data",["left", "right", "baseline", "magnitude0"],[[0.0, 0.10089052167796327, 0.20178104335592653, 0.3026715650338898, 0.40356208671185306, 0.5044526083898163, 0.6053431300677796, 0.7062336517457428, 0.8071241734237061, 0.9080146951016694, 1.0089052167796326, 1.1097957384575958, 1.2106862601355592, 1.3115767818135224, 1.4124673034914856, 1.513357825169449, 1.6142483468474123, 1.7151388685253754], [0.10089052167796327, 0.20178104335592653, 0.3026715650338898, 0.40356208671185306, 0.5044526083898163, 0.6053431300677796, 0.7062336517457428, 0.8071241734237061, 0.9080146951016694, 1.0089052167796326, 1.1097957384575958, 1.2106862601355592, 1.3115767818135224, 1.4124673034914856, 1.513357825169449, 1.6142483468474123, 1.7151388685253754, 1.8160293902033389], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 6.0, 11.0, 8.0, 22.0, 13.0, 14.0, 8.0, 8.0, 1.0, 1.0, 4.0, 1.0, 1.0, 1.0, 0.0, 1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t65e04dcb31cd4913843a9a887b56cb46",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 255.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7da51cf9527147d0837019dca48e3888",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 44.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf75e13c7447f467188f674cef9126170","data","bar data",["left", "right", "baseline", "magnitude0"],[[0.0, 0.10089052167796327, 0.20178104335592653, 0.3026715650338898, 0.40356208671185306, 0.5044526083898163, 0.6053431300677796, 0.7062336517457428, 0.8071241734237061, 0.9080146951016694, 1.0089052167796326, 1.1097957384575958, 1.2106862601355592, 1.3115767818135224, 1.4124673034914856, 1.513357825169449, 1.6142483468474123, 1.7151388685253754], [0.10089052167796327, 0.20178104335592653, 0.3026715650338898, 0.40356208671185306, 0.5044526083898163, 0.6053431300677796, 0.7062336517457428, 0.8071241734237061, 0.9080146951016694, 1.0089052167796326, 1.1097957384575958, 1.2106862601355592, 1.3115767818135224, 1.4124673034914856, 1.513357825169449, 1.6142483468474123, 1.7151388685253754, 1.8160293902033389], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 5.0, 21.0, 40.0, 18.0, 12.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0a57b5d313734a1aab78fd771dc970d7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 255.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8652ec97294b4d6cae90ed1fb7622d60",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 44.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


All 200 fits succeeded in this run. Increasing the number of tips from 16 to 64 reduced RMSE from about 0.295 to 0.115. The corresponding mean estimates were about 0.682 and 0.678: the larger sample had tighter recovery even though its average happened to be slightly farther from 0.7. Read the spread and Monte Carlo standard errors alongside the means.

This experiment conditions each fit on its correctly known tree. It does not include tree-estimation error, measurement error, or a mismatch between the generating and fitted evolutionary models.

## Change the experiment to match the biological question

Keep the same record-and-summary structure, but choose a target suited to the analysis:

| Question | What to vary | What to measure |
| --- | --- | --- |
| Can tips reveal hidden evolutionary rate differences? | Rate contrast, regime switching, sample size | Support for ordinary versus [hidden-rate models](pcm-simulate-discrete-hidden.md), convergence and boundaries |
| Can we detect dependence between two characters? | Independent or dependent generating rates | Detection and false-positive rates under a prespecified comparison rule; see [paired characters](pcm-simulate-discrete-correlated.md) |
| How much do coarse categories obscure liability evolution? | Cut locations and category counts | Posterior interval coverage and category reconstruction under [threshold models](pcm-simulate-discrete-threshold.md), after matching liability scales |
| Can a predictor effect be recovered? | Effect size, residual signal, predictor balance | Coefficient bias, interval coverage, or power under [PGLS](pcm-simulate-pgls.md) and [PGLM](pcm-simulate-pglm.md) |
| How accurately are ancestral traits reconstructed? | Tree shape, observation density, evolutionary process | Error and interval coverage against saved ancestors; see [ancestral reconstruction](pcm-ancestral-state-reconstruction.md) |

Define a detection rule before measuring power. For a probability estimated as a fraction p of N independent replicates, an approximate Monte Carlo standard error is `sqrt(p * (1 - p) / N)`; near zero or one, report binomial uncertainty rather than interpreting a zero plug-in standard error as certainty. A power study also needs null simulations to assess false-positive behavior.

Forward replicates generate new datasets. Repeated [stochastic maps](pcm-simulate-stochastic-map.md) instead explore histories conditional on one dataset and fitted model. Increasing the number of maps does not substitute for repeating the data-generation and fitting experiment.

## Validation and reproducibility

The [continuous simulator](pcm-simulate-continuous.md#validation) and [continuous fitter](pcm-fit-continuous.md) document their underlying validation. The expected BM rate bias above supplies an additional analytic reference for interpreting this particular study. The notebook retains all fitting attempts, uses independent seed streams, and can be rerun with a larger replicate count to reduce Monte Carlo error.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. The comparative Gaussian framework underlying this BM experiment.
