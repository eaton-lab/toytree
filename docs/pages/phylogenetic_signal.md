<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic signal

Do closely related species resemble one another in a continuous trait? **Phylogenetic signal** describes that pattern. It does not identify the evolutionary process that produced it: resemblance alone cannot establish stabilizing selection, constraint, or an evolutionary rate.

This tutorial visualizes one trait on a tree, measures its signal in two ways, and accounts for uncertainty in species means. The two tests answer different questions ([Blomberg et al., 2003; Pagel, 1999](#references)).

| Method | What it estimates | What its test asks |
| --- | --- | --- |
| **Blomberg’s K** | Resemblance relative to a Brownian motion (BM) reference, with expectation K = 1 under BM | Is K unusually high compared with random assignments of the observations to species? |
| **Pagel’s lambda (λ)** | A multiplier of shared BM covariance, with λ = 1 retaining the tree’s original covariance | Does estimating λ improve the likelihood over λ = 0, which removes shared covariance? |

Neither test asks whether BM is the correct evolutionary model. The examples below show how to read the estimated statistic alongside its test result.

## See the pattern before testing it

Our first goal is to see how the placement of trait values creates a phylogenetic pattern. We simulate a BM trait and shuffle its values among species. Both columns therefore have exactly the same distribution. Their difference is where the values occur on the tree. The simulation is introduced in [Simulate continuous traits](pcm-simulate-continuous.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
# Create a tree and simulate a Brownian trait at its tips.
tree = toytree.rtree.unittree(24, treeheight=2, seed=60)
y = tree.pcm.simulate_continuous_trait(
    "BM", params=0.7, tips_only=True, seed=61,
)

# Reassign the same values to species, keeping their tip labels.
shuffled = pd.Series(np.random.default_rng(64).permutation(y), index=y.index)
tree = tree.set_node_data("BM", y).set_node_data("shuffled", shuffled)

# Map the same trait value to the same color in both columns.
trait_map = toyplot.color.brewer.map(
    "BlueRed", domain_min=y.min(), domain_max=y.max(),
)

# Draw the tree facing right, with branch lengths shown below.
c, a, m = tree.draw(width=600, height=600, layout="r", scale_bar=True)

# Place BM values in the inner column and shuffled values in the outer one.
tile_style = {"stroke": "#262626", "stroke-width": 1}
bm_tiles = tree.annotate.add_tip_tiles(
    a, offset=45, depth=18, color=("BM", trait_map), style=tile_style,
    label="BM", label_angle=90,
)
tree.annotate.add_tip_tiles(
    a, offset=70, depth=18, color=("shuffled", trait_map), style=tile_style,
    label="Shuffled", label_angle=90,
)

# Build a shared color key directly from the BM tile annotation.
tree.annotate.add_color_scale_from_annotation_marker(
    a, bm_tiles, side="right", length=180, label="Trait value",
);

```


<div class="toyplot" id="t348d6e18acbc43ae8672395398ab3307" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="600.0px" viewBox="0 0 600.0 600.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1d3c053b9935444ab597e8fda96a27ac"><defs><linearGradient x1="0%" y1="100%" x2="0%" y2="0%" id="tdf3590224749476a81d8ade6523192e6-gradient-0"><stop offset="0.0%" stop-color="rgb(2.0%,18.8%,38.0%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(2.4%,19.7%,39.2%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(2.8%,20.5%,40.3%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(3.3%,21.3%,41.5%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(3.7%,22.1%,42.7%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(4.1%,23.0%,43.8%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(4.5%,23.8%,45.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(5.0%,24.6%,46.1%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(5.4%,25.5%,47.3%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(5.8%,26.3%,48.4%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(6.3%,27.1%,49.6%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(6.7%,28.0%,50.7%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(7.1%,28.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(7.6%,29.6%,53.0%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(8.0%,30.4%,54.2%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(8.4%,31.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(8.9%,32.1%,56.5%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(9.3%,32.9%,57.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(9.7%,33.8%,58.8%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(10.1%,34.6%,60.0%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(10.6%,35.4%,61.1%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(11.0%,36.3%,62.3%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(11.4%,37.1%,63.4%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(11.9%,37.9%,64.6%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(12.3%,38.8%,65.7%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(12.7%,39.6%,66.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(13.2%,40.3%,67.6%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(13.7%,41.0%,68.0%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(14.2%,41.7%,68.3%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(14.8%,42.4%,68.7%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(15.3%,43.1%,69.0%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(15.8%,43.8%,69.4%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(16.3%,44.5%,69.8%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(16.9%,45.2%,70.1%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(17.4%,45.9%,70.5%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(17.9%,46.6%,70.8%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(18.4%,47.3%,71.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(19.0%,48.0%,71.5%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(19.5%,48.7%,71.9%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(20.0%,49.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(20.5%,50.0%,72.6%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(21.0%,50.7%,72.9%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(21.6%,51.4%,73.3%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(22.1%,52.1%,73.6%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(22.6%,52.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(23.1%,53.5%,74.3%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(23.7%,54.2%,74.7%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(24.2%,54.9%,75.1%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(24.7%,55.6%,75.4%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(25.2%,56.3%,75.8%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(25.8%,57.0%,76.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(26.3%,57.6%,76.5%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(27.5%,58.4%,76.9%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(28.7%,59.2%,77.3%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(29.9%,60.0%,77.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(31.1%,60.7%,78.1%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(32.3%,61.5%,78.5%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(33.6%,62.3%,79.0%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(34.8%,63.0%,79.4%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(36.0%,63.8%,79.8%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(37.2%,64.6%,80.2%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(38.4%,65.3%,80.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(39.6%,66.1%,81.0%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(40.9%,66.9%,81.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(42.1%,67.6%,81.9%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(43.3%,68.4%,82.3%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(44.5%,69.2%,82.7%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(45.7%,70.0%,83.1%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(46.9%,70.7%,83.5%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(48.1%,71.5%,83.9%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(49.4%,72.3%,84.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(50.6%,73.0%,84.8%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(51.8%,73.8%,85.2%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(53.0%,74.6%,85.6%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(54.2%,75.3%,86.0%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(55.4%,76.1%,86.4%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(56.6%,76.9%,86.9%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(57.7%,77.5%,87.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(58.7%,78.0%,87.5%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(59.7%,78.5%,87.8%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(60.6%,79.0%,88.0%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(61.6%,79.5%,88.3%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(62.6%,80.0%,88.6%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(63.6%,80.5%,88.9%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(64.5%,80.9%,89.1%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(66.5%,81.9%,89.7%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(67.4%,82.4%,90.0%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(68.4%,82.9%,90.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(70.3%,83.9%,90.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(71.3%,84.4%,91.1%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(72.3%,84.9%,91.3%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(73.2%,85.4%,91.6%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(74.2%,85.9%,91.9%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(75.2%,86.4%,92.2%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(76.1%,86.9%,92.5%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(77.1%,87.3%,92.7%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(78.1%,87.8%,93.0%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(79.1%,88.3%,93.3%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(80.0%,88.8%,93.6%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(81.0%,89.3%,93.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(82.0%,89.8%,94.1%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(82.5%,90.1%,94.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(83.1%,90.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(83.7%,90.6%,94.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(84.3%,90.9%,94.5%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(84.9%,91.2%,94.7%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(85.5%,91.5%,94.8%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(86.1%,91.7%,94.9%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(86.6%,92.0%,95.0%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(87.2%,92.3%,95.1%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(87.8%,92.6%,95.2%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(88.4%,92.8%,95.3%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(89.0%,93.1%,95.4%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(89.6%,93.4%,95.5%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(90.1%,93.7%,95.6%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(90.7%,94.0%,95.7%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(91.3%,94.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(91.9%,94.5%,95.9%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(92.5%,94.8%,96.1%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(93.1%,95.1%,96.2%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(93.6%,95.3%,96.3%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(94.2%,95.6%,96.4%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(94.8%,95.9%,96.5%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(95.4%,96.2%,96.6%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(96.0%,96.4%,96.7%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(96.6%,96.7%,96.8%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(96.9%,96.6%,96.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(97.0%,96.2%,95.8%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(97.1%,95.8%,95.0%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(97.2%,95.4%,94.3%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(97.3%,94.9%,93.5%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(97.4%,94.5%,92.8%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(97.5%,94.1%,92.1%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(97.6%,93.6%,91.3%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(97.6%,93.2%,90.6%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(97.7%,92.8%,89.9%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(97.8%,92.3%,89.1%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(97.9%,91.9%,88.4%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(98.0%,91.5%,87.6%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(98.1%,91.0%,86.9%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(98.2%,90.6%,86.2%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(98.3%,90.2%,85.4%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(98.4%,89.8%,84.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(98.5%,89.3%,83.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(98.6%,88.9%,83.2%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(98.7%,88.5%,82.5%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(98.8%,88.0%,81.7%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(98.8%,87.6%,81.0%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(98.9%,87.2%,80.3%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.0%,86.7%,79.5%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.1%,86.3%,78.8%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.2%,85.9%,78.0%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.1%,85.1%,77.0%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(98.9%,84.2%,75.9%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(98.8%,83.4%,74.9%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(98.7%,82.6%,73.8%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(98.5%,81.7%,72.7%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(98.4%,80.9%,71.7%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(98.2%,80.1%,70.6%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(98.1%,79.2%,69.6%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(98.0%,78.4%,68.5%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(97.8%,77.6%,67.4%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(97.7%,76.7%,66.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(97.6%,75.9%,65.3%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(97.4%,75.1%,64.2%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(97.3%,74.3%,63.2%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(97.1%,73.4%,62.1%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(97.0%,72.6%,61.1%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(96.9%,71.8%,60.0%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(96.7%,70.9%,58.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(96.6%,70.1%,57.9%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(96.4%,69.3%,56.8%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(96.3%,68.4%,55.8%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(96.2%,67.6%,54.7%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(96.0%,66.8%,53.6%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(95.9%,66.0%,52.6%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(95.8%,65.1%,51.5%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(95.5%,64.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(95.0%,63.1%,49.8%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(94.5%,62.1%,48.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(94.1%,61.0%,48.1%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(93.6%,59.9%,47.3%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(93.1%,58.9%,46.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(92.7%,57.8%,45.7%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(92.2%,56.7%,44.9%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(91.8%,55.7%,44.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(91.3%,54.6%,43.2%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(90.8%,53.6%,42.4%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(90.4%,52.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(89.9%,51.4%,40.8%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(89.5%,50.4%,40.0%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(89.0%,49.3%,39.2%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(88.5%,48.3%,38.3%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(88.1%,47.2%,37.5%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(87.6%,46.1%,36.7%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(87.2%,45.1%,35.9%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(86.7%,44.0%,35.1%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(86.2%,43.0%,34.3%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(85.8%,41.9%,33.5%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(85.3%,40.8%,32.6%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(84.8%,39.8%,31.8%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(84.4%,38.7%,31.0%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(83.9%,37.6%,30.2%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(83.4%,36.5%,29.7%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(82.8%,35.4%,29.2%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(82.3%,34.3%,28.6%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(81.7%,33.2%,28.1%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(81.2%,32.1%,27.6%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(80.6%,31.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(80.0%,29.9%,26.5%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(79.5%,28.8%,26.0%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(78.9%,27.7%,25.5%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(78.4%,26.6%,25.0%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(77.8%,25.5%,24.4%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(77.3%,24.4%,23.9%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(76.7%,23.3%,23.4%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(76.2%,22.1%,22.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(75.6%,21.0%,22.4%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(75.1%,19.9%,21.8%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(74.5%,18.8%,21.3%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(74.0%,17.7%,20.8%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(73.4%,16.6%,20.3%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(72.8%,15.5%,19.7%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(72.3%,14.4%,19.2%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(71.7%,13.3%,18.7%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(71.2%,12.2%,18.2%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(70.6%,11.1%,17.6%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(70.1%,10.0%,17.1%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(69.2%,9.2%,16.8%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(68.1%,8.9%,16.6%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(66.9%,8.5%,16.4%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(65.8%,8.1%,16.2%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(64.6%,7.8%,16.0%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(63.5%,7.4%,15.8%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(62.3%,7.0%,15.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(61.2%,6.6%,15.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(60.0%,6.3%,15.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(58.8%,5.9%,15.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(57.7%,5.5%,14.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(56.5%,5.2%,14.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(55.4%,4.8%,14.6%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(54.2%,4.4%,14.4%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(53.1%,4.1%,14.2%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(51.9%,3.7%,14.0%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(50.8%,3.3%,13.8%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(49.6%,3.0%,13.6%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(48.5%,2.6%,13.4%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(47.3%,2.2%,13.3%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(46.2%,1.8%,13.1%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(45.0%,1.5%,12.9%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(43.9%,1.1%,12.7%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(42.7%,0.7%,12.5%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(41.5%,0.4%,12.3%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(40.4%,0.0%,12.2%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="td9997e13fd5044828f02f6dee04e4c75"><clipPath id="t9771ceeda4cc4ba9965366d34e6f2d8f"><rect x="50.0" y="61.908916488362024" width="500.0" height="500.0"></rect></clipPath><g clip-path="url(#t9771ceeda4cc4ba9965366d34e6f2d8f)"></g><g class="toyplot-coordinates-Axis" id="tc4f1db702dce4886b74e48223299bd9b" transform="translate(50.0,561.908916488362)"><line x1="0.9980389251145747" y1="0" x2="309.6699848249412" y2="0" style=""></line><g><line x1="0.9980389251145747" y1="0" x2="0.9980389251145747" y2="-5.0" style=""></line><line x1="78.16602540007122" y1="0" x2="78.16602540007122" y2="-5.0" style=""></line><line x1="155.33401187502787" y1="0" x2="155.33401187502787" y2="-5.0" style=""></line><line x1="232.50199834998452" y1="0" x2="232.50199834998452" y2="-5.0" style=""></line><line x1="309.6699848249412" y1="0" x2="309.6699848249412" y2="-5.0" style=""></line></g><g><g transform="translate(0.9980389251145747,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(78.16602540007122,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(155.33401187502787,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.50199834998452,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(309.6699848249412,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0a8a3cebfa9942e3b3a35eded61bd516"><clipPath id="tbb8a108fc1864c549b13c68d1ac052da"><rect x="35.0" y="35.0" width="530.0" height="530.0"></rect></clipPath><g clip-path="url(#tbb8a108fc1864c549b13c68d1ac052da)"><g class="toytree-Annotation-TipTiles" id="tec14fd7aa62c4dbba83b3bf78966a037" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"><path id="TipTile-0" d="M 404.66998 530.41783 L 422.66998 530.41783 L 422.66998 549 L 404.66998 549 Z" style="fill:rgb(37.2%,64.6%,80.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-1" d="M 404.66998 511.83566 L 422.66998 511.83566 L 422.66998 530.41783 L 404.66998 530.41783 Z" style="fill:rgb(87.5%,46.0%,36.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-2" d="M 404.66998 493.25349 L 422.66998 493.25349 L 422.66998 511.83566 L 404.66998 511.83566 Z" style="fill:rgb(79.0%,27.8%,25.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-3" d="M 404.66998 474.67132 L 422.66998 474.67132 L 422.66998 493.25349 L 404.66998 493.25349 Z" style="fill:rgb(95.7%,65.0%,51.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-4" d="M 404.66998 456.08915 L 422.66998 456.08915 L 422.66998 474.67132 L 404.66998 474.67132 Z" style="fill:rgb(98.9%,87.3%,80.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-5" d="M 404.66998 437.50698 L 422.66998 437.50698 L 422.66998 456.08915 L 404.66998 456.08915 Z" style="fill:rgb(98.7%,82.9%,74.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-6" d="M 404.66998 418.92481 L 422.66998 418.92481 L 422.66998 437.50698 L 404.66998 437.50698 Z" style="fill:rgb(91.5%,55.0%,43.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-7" d="M 404.66998 400.34264 L 422.66998 400.34264 L 422.66998 418.92481 L 404.66998 418.92481 Z" style="fill:rgb(84.9%,39.9%,32.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-8" d="M 404.66998 381.76047 L 422.66998 381.76047 L 422.66998 400.34264 L 404.66998 400.34264 Z" style="fill:rgb(85.1%,40.3%,32.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-9" d="M 404.66998 363.1783 L 422.66998 363.1783 L 422.66998 381.76047 L 404.66998 381.76047 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-10" d="M 404.66998 344.59613 L 422.66998 344.59613 L 422.66998 363.1783 L 404.66998 363.1783 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-11" d="M 404.66998 326.01396 L 422.66998 326.01396 L 422.66998 344.59613 L 404.66998 344.59613 Z" style="fill:rgb(98.1%,79.0%,69.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-12" d="M 404.66998 307.43179 L 422.66998 307.43179 L 422.66998 326.01396 L 404.66998 326.01396 Z" style="fill:rgb(93.5%,59.7%,47.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-13" d="M 404.66998 288.84962 L 422.66998 288.84962 L 422.66998 307.43179 L 404.66998 307.43179 Z" style="fill:rgb(90.6%,52.9%,41.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-14" d="M 404.66998 270.26745 L 422.66998 270.26745 L 422.66998 288.84962 L 404.66998 288.84962 Z" style="fill:rgb(97.8%,92.4%,89.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-15" d="M 404.66998 251.68528 L 422.66998 251.68528 L 422.66998 270.26745 L 404.66998 270.26745 Z" style="fill:rgb(65.9%,8.2%,16.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-16" d="M 404.66998 233.10311 L 422.66998 233.10311 L 422.66998 251.68528 L 404.66998 251.68528 Z" style="fill:rgb(96.6%,70.4%,58.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-17" d="M 404.66998 214.52094 L 422.66998 214.52094 L 422.66998 233.10311 L 404.66998 233.10311 Z" style="fill:rgb(64.3%,7.6%,16.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-18" d="M 404.66998 195.93877 L 422.66998 195.93877 L 422.66998 214.52094 L 404.66998 214.52094 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-19" d="M 404.66998 177.3566 L 422.66998 177.3566 L 422.66998 195.93877 L 404.66998 195.93877 Z" style="fill:rgb(97.7%,76.5%,66.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-20" d="M 404.66998 158.77443 L 422.66998 158.77443 L 422.66998 177.3566 L 404.66998 177.3566 Z" style="fill:rgb(63.1%,80.2%,88.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-21" d="M 404.66998 140.19226 L 422.66998 140.19226 L 422.66998 158.77443 L 404.66998 158.77443 Z" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-22" d="M 404.66998 121.61009 L 422.66998 121.61009 L 422.66998 140.19226 L 404.66998 140.19226 Z" style="fill:rgb(81.7%,89.7%,94.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-23" d="M 404.66998 103.02792 L 422.66998 103.02792 L 422.66998 121.61009 L 404.66998 121.61009 Z" style="fill:rgb(88.5%,48.2%,38.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><g class="toytree-Annotation-TileLabel" transform="translate(413.67,85.0279)rotate(-90)"><text x="-9.0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:12.0px;font-weight:normal;vertical-align:baseline;white-space:pre">BM</text></g></g><g class="toytree-Annotation-TipTiles" id="tfaeecb4bbfdc4f2fadf5685acc9d691e" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"><path id="TipTile-0" d="M 429.66998 530.41783 L 447.66998 530.41783 L 447.66998 549 L 429.66998 549 Z" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-1" d="M 429.66998 511.83566 L 447.66998 511.83566 L 447.66998 530.41783 L 429.66998 530.41783 Z" style="fill:rgb(87.5%,46.0%,36.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-2" d="M 429.66998 493.25349 L 447.66998 493.25349 L 447.66998 511.83566 L 429.66998 511.83566 Z" style="fill:rgb(98.9%,87.3%,80.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-3" d="M 429.66998 474.67132 L 447.66998 474.67132 L 447.66998 493.25349 L 429.66998 493.25349 Z" style="fill:rgb(93.5%,59.7%,47.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-4" d="M 429.66998 456.08915 L 447.66998 456.08915 L 447.66998 474.67132 L 429.66998 474.67132 Z" style="fill:rgb(90.6%,52.9%,41.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-5" d="M 429.66998 437.50698 L 447.66998 437.50698 L 447.66998 456.08915 L 429.66998 456.08915 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-6" d="M 429.66998 418.92481 L 447.66998 418.92481 L 447.66998 437.50698 L 429.66998 437.50698 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-7" d="M 429.66998 400.34264 L 447.66998 400.34264 L 447.66998 418.92481 L 429.66998 418.92481 Z" style="fill:rgb(81.7%,89.7%,94.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-8" d="M 429.66998 381.76047 L 447.66998 381.76047 L 447.66998 400.34264 L 429.66998 400.34264 Z" style="fill:rgb(84.9%,39.9%,32.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-9" d="M 429.66998 363.1783 L 447.66998 363.1783 L 447.66998 381.76047 L 429.66998 381.76047 Z" style="fill:rgb(96.6%,70.4%,58.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-10" d="M 429.66998 344.59613 L 447.66998 344.59613 L 447.66998 363.1783 L 429.66998 363.1783 Z" style="fill:rgb(37.2%,64.6%,80.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-11" d="M 429.66998 326.01396 L 447.66998 326.01396 L 447.66998 344.59613 L 429.66998 344.59613 Z" style="fill:rgb(91.5%,55.0%,43.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-12" d="M 429.66998 307.43179 L 447.66998 307.43179 L 447.66998 326.01396 L 429.66998 326.01396 Z" style="fill:rgb(79.0%,27.8%,25.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-13" d="M 429.66998 288.84962 L 447.66998 288.84962 L 447.66998 307.43179 L 429.66998 307.43179 Z" style="fill:rgb(63.1%,80.2%,88.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-14" d="M 429.66998 270.26745 L 447.66998 270.26745 L 447.66998 288.84962 L 429.66998 288.84962 Z" style="fill:rgb(98.7%,82.9%,74.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-15" d="M 429.66998 251.68528 L 447.66998 251.68528 L 447.66998 270.26745 L 429.66998 270.26745 Z" style="fill:rgb(98.1%,79.0%,69.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-16" d="M 429.66998 233.10311 L 447.66998 233.10311 L 447.66998 251.68528 L 429.66998 251.68528 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-17" d="M 429.66998 214.52094 L 447.66998 214.52094 L 447.66998 233.10311 L 429.66998 233.10311 Z" style="fill:rgb(95.7%,65.0%,51.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-18" d="M 429.66998 195.93877 L 447.66998 195.93877 L 447.66998 214.52094 L 429.66998 214.52094 Z" style="fill:rgb(88.5%,48.2%,38.3%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-19" d="M 429.66998 177.3566 L 447.66998 177.3566 L 447.66998 195.93877 L 429.66998 195.93877 Z" style="fill:rgb(85.1%,40.3%,32.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-20" d="M 429.66998 158.77443 L 447.66998 158.77443 L 447.66998 177.3566 L 429.66998 177.3566 Z" style="fill:rgb(64.3%,7.6%,16.0%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-21" d="M 429.66998 140.19226 L 447.66998 140.19226 L 447.66998 158.77443 L 429.66998 158.77443 Z" style="fill:rgb(65.9%,8.2%,16.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-22" d="M 429.66998 121.61009 L 447.66998 121.61009 L 447.66998 140.19226 L 429.66998 140.19226 Z" style="fill:rgb(97.7%,76.5%,66.1%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><path id="TipTile-23" d="M 429.66998 103.02792 L 447.66998 103.02792 L 447.66998 121.61009 L 429.66998 121.61009 Z" style="fill:rgb(97.8%,92.4%,89.2%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1"></path><g class="toytree-Annotation-TileLabel" transform="translate(438.67,72.0139)rotate(-90)"><text x="-22.014" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:12.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Shuffled</text></g></g><g class="toytree-mark-Toytree" id="t580482e17f9644a8b2711af591db4c44"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 143.6 504.9 L 143.6 539.7 L 359.7 539.7" id="28,0" style=""></path><path d="M 236.2 511.8 L 236.2 521.1 L 359.7 521.1" id="24,1" style=""></path><path d="M 236.2 511.8 L 236.2 502.5 L 359.7 502.5" id="24,2" style=""></path><path d="M 236.2 474.7 L 236.2 484.0 L 359.7 484.0" id="25,3" style=""></path><path d="M 236.2 474.7 L 236.2 465.4 L 359.7 465.4" id="25,4" style=""></path><path d="M 174.5 470.0 L 174.5 446.8 L 359.7 446.8" id="27,5" style=""></path><path d="M 205.3 418.9 L 205.3 428.2 L 359.7 428.2" id="29,6" style=""></path><path d="M 205.3 418.9 L 205.3 409.6 L 359.7 409.6" id="29,7" style=""></path><path d="M 174.5 405.0 L 174.5 391.1 L 359.7 391.1" id="30,8" style=""></path><path d="M 205.3 363.2 L 205.3 372.5 L 359.7 372.5" id="31,9" style=""></path><path d="M 205.3 363.2 L 205.3 353.9 L 359.7 353.9" id="31,10" style=""></path><path d="M 205.3 295.2 L 205.3 335.3 L 359.7 335.3" id="37,11" style=""></path><path d="M 297.9 307.4 L 297.9 316.7 L 359.7 316.7" id="32,12" style=""></path><path d="M 297.9 307.4 L 297.9 298.1 L 359.7 298.1" id="32,13" style=""></path><path d="M 297.9 265.6 L 297.9 279.6 L 359.7 279.6" id="34,14" style=""></path><path d="M 328.8 251.7 L 328.8 261.0 L 359.7 261.0" id="33,15" style=""></path><path d="M 328.8 251.7 L 328.8 242.4 L 359.7 242.4" id="33,16" style=""></path><path d="M 236.2 255.2 L 236.2 223.8 L 359.7 223.8" id="36,17" style=""></path><path d="M 112.7 189.0 L 112.7 205.2 L 359.7 205.2" id="43,18" style=""></path><path d="M 143.6 172.7 L 143.6 186.6 L 359.7 186.6" id="42,19" style=""></path><path d="M 174.5 158.8 L 174.5 168.1 L 359.7 168.1" id="41,20" style=""></path><path d="M 174.5 158.8 L 174.5 149.5 L 359.7 149.5" id="41,21" style=""></path><path d="M 81.9 121.6 L 81.9 130.9 L 359.7 130.9" id="45,22" style=""></path><path d="M 81.9 121.6 L 81.9 112.3 L 359.7 112.3" id="45,23" style=""></path><path d="M 205.3 493.3 L 205.3 511.8 L 236.2 511.8" id="26,24" style=""></path><path d="M 205.3 493.3 L 205.3 474.7 L 236.2 474.7" id="26,25" style=""></path><path d="M 174.5 470.0 L 174.5 493.3 L 205.3 493.3" id="27,26" style=""></path><path d="M 143.6 504.9 L 143.6 470.0 L 174.5 470.0" id="28,27" style=""></path><path d="M 112.7 436.0 L 112.7 504.9 L 143.6 504.9" id="40,28" style=""></path><path d="M 174.5 405.0 L 174.5 418.9 L 205.3 418.9" id="30,29" style=""></path><path d="M 143.6 367.1 L 143.6 405.0 L 174.5 405.0" id="39,30" style=""></path><path d="M 174.5 329.2 L 174.5 363.2 L 205.3 363.2" id="38,31" style=""></path><path d="M 267.1 286.5 L 267.1 307.4 L 297.9 307.4" id="35,32" style=""></path><path d="M 297.9 265.6 L 297.9 251.7 L 328.8 251.7" id="34,33" style=""></path><path d="M 267.1 286.5 L 267.1 265.6 L 297.9 265.6" id="35,34" style=""></path><path d="M 236.2 255.2 L 236.2 286.5 L 267.1 286.5" id="36,35" style=""></path><path d="M 205.3 295.2 L 205.3 255.2 L 236.2 255.2" id="37,36" style=""></path><path d="M 174.5 329.2 L 174.5 295.2 L 205.3 295.2" id="38,37" style=""></path><path d="M 143.6 367.1 L 143.6 329.2 L 174.5 329.2" id="39,38" style=""></path><path d="M 112.7 436.0 L 112.7 367.1 L 143.6 367.1" id="40,39" style=""></path><path d="M 81.9 312.5 L 81.9 436.0 L 112.7 436.0" id="44,40" style=""></path><path d="M 143.6 172.7 L 143.6 158.8 L 174.5 158.8" id="42,41" style=""></path><path d="M 112.7 189.0 L 112.7 172.7 L 143.6 172.7" id="43,42" style=""></path><path d="M 81.9 312.5 L 81.9 189.0 L 112.7 189.0" id="44,43" style=""></path><path d="M 51.0 217.0 L 51.0 312.5 L 81.9 312.5" id="46,44" style=""></path><path d="M 51.0 217.0 L 51.0 121.6 L 81.9 121.6" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(359.67,539.709)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(359.67,521.127)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(359.67,502.545)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(359.67,483.962)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(359.67,465.38)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(359.67,446.798)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(359.67,428.216)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(359.67,409.634)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(359.67,391.052)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(359.67,372.469)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(359.67,353.887)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(359.67,335.305)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(359.67,316.723)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(359.67,298.141)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(359.67,279.559)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(359.67,260.976)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(359.67,242.394)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(359.67,223.812)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(359.67,205.23)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(359.67,186.648)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(359.67,168.066)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(359.67,149.483)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(359.67,130.901)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(359.67,112.319)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g id="tdf3590224749476a81d8ade6523192e6" class="toytree-Annotation-ColorScale" transform="translate(487.68198482494114,236.01396306499862)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#tdf3590224749476a81d8ade6523192e6-gradient-0)" x="0" y="0" width="12.0" height="180.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="180.0" x2="17.0" y2="180.0"></line><g transform="translate(17.0,180.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2.745</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="135.0" x2="17.0" y2="135.0"></line><g transform="translate(17.0,135.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.734</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="90.0" x2="17.0" y2="90.0"></line><g transform="translate(17.0,90.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.7231</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="45.0" x2="17.0" y2="45.0"></line><g transform="translate(17.0,45.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2878</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="12.0" y1="0.0" x2="17.0" y2="0.0"></line><g transform="translate(17.0,0.0)"><text x="5.0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.299</text></g><g transform="translate(6.0,-22.4)"><text x="-30.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1d3c053b9935444ab597e8fda96a27ac";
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
        })(modules["toyplot.coordinates.Axis"],"tc4f1db702dce4886b74e48223299bd9b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.2332187469788827, "min": -2.0064666642911466}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The inner tile column shows the BM trait; the outer column shows the shuffled values. In this example, neighboring tips more often share similar colors in the BM column, while the shuffled column breaks up many of those groups. Random assignments can also form blocks by chance. We use [tip tiles](anno-add-tip-tiles.md) to display the observations and a permutation test to assess their arrangement.

## Measure resemblance with Blomberg’s K

We now ask whether the visible resemblance is stronger than we would expect from random species assignments. K compares the observed pattern with a Brownian reference on this tree. K below one means less resemblance among relatives than that reference; K above one means more. The **permutation test** instead compares the observed K with values obtained by shuffling species assignments. A trait can have K below one and still show evidence of signal.

Use `nsims=0` to calculate K alone. Here, 999 permutations give a smallest possible p-value of 0.001. The seed makes the randomization reproducible.


```python
# Apply the same test to the original and shuffled assignments.
bm_signal = tree.pcm.phylogenetic_signal_k(y, nsims=999, seed=62)
shuffled_signal = tree.pcm.phylogenetic_signal_k(shuffled, nsims=999, seed=62)
```


```python
# Show one row per assignment, rounded for easier comparison.
k_results = pd.DataFrame({"BM": bm_signal, "Shuffled": shuffled_signal}).T
k_results.round(3)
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
      <th>K</th>
      <th>P-value</th>
      <th>permutations</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM</th>
      <td>1.032</td>
      <td>0.017</td>
      <td>999.0</td>
    </tr>
    <tr>
      <th>Shuffled</th>
      <td>0.586</td>
      <td>0.529</td>
      <td>999.0</td>
    </tr>
  </tbody>
</table>
</div>



Here the BM realization has K = 1.032 and permutation p = 0.017, while the shuffled values have K = 0.586 and p = 0.529. The original assignment provides evidence of signal; this shuffle does not.

Read each row in two steps: use K to describe resemblance relative to BM, then use the p-value to assess evidence against random species assignments. This is one simulated trait and one shuffle, so their contrast illustrates the method rather than estimating its power. The finite-permutation calculation includes the observed assignment and cannot return a p-value of zero.

### Keep species identities attached

Before using your own observations, check that each value stays attached to the correct species. A labeled Series or single-column DataFrame is matched to the tree by tip name or index. Sorting its rows does not change the result. An unlabeled array must already follow `tree.get_tip_labels()` order. Both methods require complete, finite observations and reject a constant trait.


```python
# Reverse the row order but retain each observation's species label.
reordered = tree.pcm.phylogenetic_signal_k(y.iloc[::-1], nsims=0)

# This check passes silently when the original and reordered K agree.
assert np.isclose(reordered["K"], k_results.loc["BM", "K"])
```

The check passes: reversing the labeled rows leaves K unchanged. This lets you sort a data table without accidentally changing which value belongs to which tip.

## Estimate shared covariance with Pagel’s lambda

Next we estimate how much shared covariance the original and shuffled traits support, and compare each fitted model with no shared covariance. Lambda scales the off-diagonal entries of the tree’s Brownian covariance matrix while preserving each tip variance. At λ = 0, species have no shared covariance; at λ = 1, they retain the original BM covariance. See [Phylogenetic covariance](pcm-covariance.md) for how shared branch paths define that matrix.

The estimate is found by maximum likelihood. Its likelihood-ratio test compares the fitted model with λ = 0. The reported p-value uses a conventional chi-square reference with one degree of freedom; it is an approximation, particularly at the boundary and with small samples. Lambda is neither a transition rate nor the proportion of trait variation explained.


```python
# Fit lambda to the same two trait assignments.
lambda_fits = {
    "BM": tree.pcm.phylogenetic_signal_lambda(y, intervals=8),
    "Shuffled": tree.pcm.phylogenetic_signal_lambda(shuffled, intervals=8),
}

# Display the estimate, test, and optimizer diagnostics together.
columns = ["lambda", "P-value", "LR_test", "converged", "boundary"]
pd.DataFrame(lambda_fits).T[columns]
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
      <th>lambda</th>
      <th>P-value</th>
      <th>LR_test</th>
      <th>converged</th>
      <th>boundary</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM</th>
      <td>0.845414</td>
      <td>0.030553</td>
      <td>4.677893</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>Shuffled</th>
      <td>0.0</td>
      <td>1.0</td>
      <td>0.0</td>
      <td>True</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



The BM realization favors λ ≈ 0.845 (p ≈ 0.031). The shuffled trait reaches λ = 0, with no likelihood improvement over the null. These results support the visual contrast without showing that BM is uniquely responsible for it.

The estimate summarizes shared covariance, while `LR_test` measures the likelihood improvement over λ = 0. Check `converged` before interpreting the fit. A `boundary` result means the best value was an endpoint of the supported search range, rather than an interior optimum.

The upper bound depends on the tree and can exceed one. toytree limits it to values that preserve nonnegative transformed branch lengths. `intervals` controls deterministic search points, not random replicates or a confidence interval.


```python
# Inspect the actual bounds instead of assuming lambda is restricted to [0, 1].
lambda_fits["BM"]["lambda_bounds"]
```




    (0.0, 1.1111111111111112)



For this tree, the search runs from zero to about 1.111. The BM estimate of 0.845 lies inside that range, while the shuffled estimate reaches its lower boundary.

### Recognize an uninformative tree

This example shows when a numerical estimate cannot answer the biological question. On a star tree there are no shared internal paths, so changing lambda cannot change covariance. The following example returns `identifiable=False` and no p-value. Its reported lambda of zero is only a representative value, not evidence that zero fits better than other lambdas.


```python
# Give four species separate branches with no shared internal path.
star = toytree.tree("(a:1,b:1,c:1,d:1);")
star_fit = star.pcm.phylogenetic_signal_lambda([0.2, -0.3, 0.5, 1.2])

# Check whether lambda can affect the model before reading its estimate.
{k: star_fit[k] for k in ["lambda", "identifiable", "P-value"]}
```




    {'lambda': 0.0, 'identifiable': False, 'P-value': nan}



Here `P-value: nan` means that no test result is reported. Because every lambda gives the same covariance on this star, there is no preferred value to interpret.

The same diagnostic applies when an error-aware fit estimates zero process variance. `identifiable=True` only rules out these structural cases; it does not guarantee a precise estimate. Near-star trees and weakly informative traits can still leave lambda poorly determined.

## Account for uncertainty in species means

Here we ask how allowing for uncertainty in species means changes the signal inferred from a noisy version of our BM trait. Species means estimated from a few individuals can be noisy. Both methods accept known **standard errors** through `error`, in the same units as the trait. Supply uncertainty in the species means, not the standard deviation among individuals ([Ives et al., 2007](#references)).

To make that distinction concrete, we add independent observation noise to the simulated trait and analyze the same noisy observations twice. One fit treats them as exact; the other includes their known standard errors.


```python
# Assign a known standard error to each species mean.
se = pd.Series(np.linspace(0.1, 0.6, tree.ntips), index=y.index)

# Add independent noise of that size to the simulated values.
observed = y + np.random.default_rng(65).normal(0, se)

# Compare assumptions about these same observations.
error_fits = {
    "Treat observations as exact": tree.pcm.phylogenetic_signal_lambda(
        observed, intervals=8,
    ),
    "Include known error": tree.pcm.phylogenetic_signal_lambda(
        observed, error=se, intervals=8,
    ),
}

# Use the same columns as the earlier lambda comparison.
pd.DataFrame(error_fits).T[columns]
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
      <th>lambda</th>
      <th>P-value</th>
      <th>LR_test</th>
      <th>converged</th>
      <th>boundary</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Treat observations as exact</th>
      <td>1.093309</td>
      <td>0.009276</td>
      <td>6.768988</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>Include known error</th>
      <td>1.111111</td>
      <td>0.019775</td>
      <td>5.431663</td>
      <td>True</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



Both fits favor positive shared covariance in these noisy observations. Treating them as exact gives λ ≈ 1.093 (p ≈ 0.009), while including their known errors moves lambda to the upper bound, about 1.111 (p ≈ 0.020). The error-aware fit therefore reaches the strongest covariance allowed by this tree transformation. It does not establish that the underlying trait evolved with lambda above one.

The error-aware model adds each SE² to that species’ observation variance. It estimates evolutionary variance separately, so measurement error is not multiplied by the process rate. Accounting for known error changes what variation the model attributes to evolution; a single realization need not move the estimate closer to the generating value.

K uses the same `error` argument. Its randomization moves each observation together with its standard error.


```python
# Estimate error-aware K and run its paired permutation test.
k_error = tree.pcm.phylogenetic_signal_k(observed, error=se, nsims=199, seed=63)

# Inspect the statistic and test only after confirming convergence.
{k: k_error[k] for k in ["K", "P-value", "permutations", "convergence"]}
```




    {'K': 1.1895966419237542,
     'P-value': 0.005,
     'permutations': 199,
     'convergence': True}



The error-aware K is about 1.190, with permutation p = 0.005 and a successful variance fit. These noisy observations still provide evidence of resemblance among relatives after including their known errors. With 199 permutations, 0.005 is the smallest possible reported p-value, so more permutations would be needed to resolve a smaller tail probability.

Use the errors from the sampling design when they are available. Supplying arbitrary errors changes the model and does not correct an unknown source of noise. The returned `sig2` for error-aware K retains the conventional n/(n−1) rate correction; its log-likelihood is evaluated at the ML rate before that correction.

## Choose the next analysis from the biological question

The original BM trait showed signal by both methods, whereas its shuffled assignment did not. Use that result to describe the pattern, then choose a follow-up model for the question you want to answer. K and lambda describe resemblance in this trait, and their tests assess different null hypotheses. Neither establishes a particular evolutionary mechanism. To compare diffusion, attraction toward an optimum, or a temporal rate trend, continue to [Fit continuous-trait models](pcm-fit-continuous.md).

For a relationship between traits, fit [phylogenetic generalized least squares (PGLS)](pgls.md). The relevant covariance is then in the residuals after accounting for predictors. A signal test on the response alone should not decide whether to account for phylogeny in regression. To investigate test performance for your tree and sampling design, use repeated datasets as described in [Design a simulation study](pcm-simulation-study.md).

## Validation and comparison with R

These checks establish what supports the calculations used above and where their interpretation remains limited. Agreement on numerical examples does not by itself establish how often a test will reject a null hypothesis across repeated studies.

**Exact checks.** The [signal hardening record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-signal.md) covers permutation ties on star trees, an error-aware variance optimum beyond the former search limit, invalid likelihoods, and structural nonidentification. Tests also verify labeled-data reordering, deterministic permutations, the finite-permutation correction, absolute observation-error variance, and lambda endpoint handling. Independent Gaussian likelihood calculations supplement the shared simulator/fitter paths.

**R comparison.** Stored phytools 2.4.4 results cover K with and without known SE on two four-tip trees, preserving the conventional n/(n−1) error-aware rate correction. Lambda comparisons evaluate likelihoods at fixed lambda 0, 0.7, and 1, with and without absolute error; the error case fixes diffusion at 0.7. The matched values agree within the recorded numerical tolerances. They do not establish matching optimized lambdas, permutation p-values across software RNGs, or a general advantage over R.

**Recovery and limits.** The confirmation study evaluates generating covariance lambdas 0, 0.5, and 1 over varied shapes and branch units. Its signal fits converged, but K is a descriptive statistic with no artificial target of equality to generating lambda. The study is not a complete Type I error or power calibration of the tests. In particular, a conventional likelihood-ratio reference does not guarantee calibration at a boundary or on a small, weakly informative tree.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Blomberg, S. P., Garland, T., Jr., & Ives, A. R. (2003). [Testing for phylogenetic signal in comparative data: behavioral traits are more labile](https://doi.org/10.1111/j.0014-3820.2003.tb00285.x). *Evolution*, 57, 717–745. Introduces K and a randomization test of phylogenetic signal.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Ives, A. R., Midford, P. E., & Garland, T., Jr. (2007). [Within-species variation and measurement error in phylogenetic comparative methods](https://doi.org/10.1080/10635150701313830). *Systematic Biology*, 56, 252–270. Why uncertainty in species means belongs in a comparative model.

- Revell, L. J. [phytools: `phylosig` documentation](https://rdrr.io/cran/phytools/man/phylosig.html). The R implementation used for the stored K and lambda reference evaluations.
