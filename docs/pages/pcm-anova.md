<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic ANOVA with PGLS

Do species in different habitats differ in body size, after accounting for their shared ancestry? An analysis of variance (ANOVA) asks whether a set of group effects improves a model of a continuous response. A **phylogenetic ANOVA** accounts for dependence among species as well. Here that dependence enters a Gaussian regression through the phylogenetic covariance matrix, following [Felsenstein (1985) and Grafen (1989)](#references).

`pgls_anova` builds on [PGLS](pgls.md). It adds tests of entire formula terms and comparisons of nested models. A three-level habitat factor has two contrast coefficients: testing those coefficients jointly answers whether any adjusted group means differ. Reading two individual coefficient p-values does not replace that overall question.

We first simulate habitat, temperature, and size, display them on a tree, and test the habitat effect while accounting for temperature. Smaller examples compare an unadjusted analysis, test interactions, and use a parametric bootstrap when lambda is estimated. This is a Gaussian-response method; a categorical predictor does not require [PGLM](pcm-pglm.md), whereas a binary or count response requires a different response model.

Related tutorials: [simulate observations](pcm-simulate-pgls.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

```


```python
# Branch lengths describe elapsed time; regression uses root-height-one covariance.
tree = toytree.rtree.unittree(32, treeheight=3.0, seed=123)
habitat = tree.pcm.simulate_discrete_trait(
    nstates=3, model="ER", rate_scalar=0.8, state_labels=["A", "B", "C"],
    name="habitat", tips_only=True, inplace=True, seed=234,
)
temperature = tree.pcm.simulate_continuous_trait(
    model="bm", params=0.4, name="temperature", tips_only=True, inplace=True, seed=345,
)
data = pd.DataFrame(
    {"habitat": habitat.to_numpy(), "temperature": temperature.to_numpy()},
    index=tree.get_tip_labels(),
)
data["size"] = tree.pcm.simulate_pgls_trait(
    "size ~ C(habitat) + temperature", data=data,
    betas={"Intercept": 5.0, "C(habitat)[T.B]": 1.0,
           "C(habitat)[T.C]": -0.8, "temperature": 0.6},
    lambda_=0.7, sigma2=0.5, seed=456,
)
tree.set_node_data("size", data["size"], inplace=True)

palette = {"A": "#66c2a5", "B": "#fc8d62", "C": "#8da0cb"}
canvas, axes, mark = tree.draw(
    width=900, height=630, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Habitat tiles: A green, B orange, C purple; bars show size",
)
tree.annotate.add_tip_tiles(
    axes, offset=45, depth=18, color=[palette[state] for state in data.habitat],
)
tree.annotate.add_tip_tiles(axes, offset=70, depth=18, color=("temperature", "BlueRed"))
bars = tree.annotate.add_tip_bars(
    axes, data="size", offset=100, depth=130, color="steelblue",
)
tree.annotate.add_axes_scale_bar_to_mark(axes, mark=bars, label="Size (trait units)")
label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
for label, shift in [("Habitat", 55), ("Temperature", 80)]:
    axes.text(0, 0, label, style={"baseline-shift": -shift, **label_style});

```


<div class="toyplot" id="t360c5de195ac4b6893bd4db48c1a8936" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="900.0px" height="630.0px" viewBox="0 0 900.0 630.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t382973ebd2f8461381cb84ef3fd26761"><g class="toyplot-coordinates-Cartesian" id="t99d8348681d245b1841d8b50c9298990"><clipPath id="t986c3570e503430eb049052754f8a403"><rect x="109.51689825552128" y="50.0" width="800.0" height="530.0"></rect></clipPath><g clip-path="url(#t986c3570e503430eb049052754f8a403)"></g><g class="toyplot-coordinates-Axis" id="t6b4f2c924c3a494dbe9f1495f121a602" transform="translate(109.51689825552128,580.0)rotate(-90.0)"><line x1="229.96789807427416" y1="0" x2="529.00013957359" y2="0" style=""></line><g><line x1="229.96789807427416" y1="0" x2="229.96789807427416" y2="5.0" style=""></line><line x1="279.80660499082677" y1="0" x2="279.80660499082677" y2="5.0" style=""></line><line x1="329.64531190737944" y1="0" x2="329.64531190737944" y2="5.0" style=""></line><line x1="379.4840188239321" y1="0" x2="379.4840188239321" y2="5.0" style=""></line><line x1="429.3227257404847" y1="0" x2="429.3227257404847" y2="5.0" style=""></line><line x1="479.1614326570374" y1="0" x2="479.1614326570374" y2="5.0" style=""></line><line x1="529.00013957359" y1="0" x2="529.00013957359" y2="5.0" style=""></line></g><g><g transform="translate(229.96789807427416,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(279.80660499082677,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(329.64531190737944,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(379.4840188239321,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(429.3227257404847,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(479.1614326570374,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(529.00013957359,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb121fe1bda6442e5be1c8f8960635bd2"><clipPath id="t618ecb5450e74bbebfda574d4d646ac3"><rect x="109.51689825552128" y="450.03210192572584" width="723.2088600462201" height="129.99999999999994"></rect></clipPath><g clip-path="url(#t618ecb5450e74bbebfda574d4d646ac3)"></g><g class="toyplot-coordinates-Axis" id="tc1c15f5bad29462aaa0ba7966b4b44d6" transform="translate(109.51689825552128,580.0321019257258)rotate(-90.0)"><line x1="0" y1="0" x2="129.99999999999994" y2="0" style=""></line><g><line x1="129.99999999999994" y1="0" x2="129.99999999999994" y2="5.0" style=""></line><line x1="94.39549335553897" y1="0" x2="94.39549335553897" y2="5.0" style=""></line><line x1="58.790986711078" y1="0" x2="58.790986711078" y2="5.0" style=""></line><line x1="23.186480066617033" y1="0" x2="23.186480066617033" y2="5.0" style=""></line></g><g><g transform="translate(129.99999999999994,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(94.39549335553897,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(58.790986711078,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(23.186480066617033,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g></g><g transform="translate(64.99999999999997,-22)"><text x="-45.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size (trait units)</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t091423a50a0c4d9a8838c0a3a5e5dd85"><clipPath id="tf15714e95eb34b09be369ba5f3f325d4"><rect x="35.0" y="35.0" width="830.0" height="560.0"></rect></clipPath><g clip-path="url(#tf15714e95eb34b09be369ba5f3f325d4)"><g class="toytree-Annotation-TipTiles" id="t40728cd159c44b0984629cc56ba37e9d" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 122.24266 395.0321 L 144.98507 395.0321 L 144.98507 413.0321 L 122.24266 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 144.98507 395.0321 L 167.72749 395.0321 L 167.72749 413.0321 L 144.98507 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 167.72749 395.0321 L 190.46991 395.0321 L 190.46991 413.0321 L 167.72749 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 190.46991 395.0321 L 213.21232 395.0321 L 213.21232 413.0321 L 190.46991 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 213.21232 395.0321 L 235.95474 395.0321 L 235.95474 413.0321 L 213.21232 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 235.95474 395.0321 L 258.69716 395.0321 L 258.69716 413.0321 L 235.95474 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 258.69716 395.0321 L 281.43958 395.0321 L 281.43958 413.0321 L 258.69716 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 281.43958 395.0321 L 304.18199 395.0321 L 304.18199 413.0321 L 281.43958 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 304.18199 395.0321 L 326.92441 395.0321 L 326.92441 413.0321 L 304.18199 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 326.92441 395.0321 L 349.66683 395.0321 L 349.66683 413.0321 L 326.92441 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 349.66683 395.0321 L 372.40924 395.0321 L 372.40924 413.0321 L 349.66683 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 372.40924 395.0321 L 395.15166 395.0321 L 395.15166 413.0321 L 372.40924 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 395.15166 395.0321 L 417.89408 395.0321 L 417.89408 413.0321 L 395.15166 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 417.89408 395.0321 L 440.63649 395.0321 L 440.63649 413.0321 L 417.89408 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 440.63649 395.0321 L 463.37891 395.0321 L 463.37891 413.0321 L 440.63649 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 463.37891 395.0321 L 486.12133 395.0321 L 486.12133 413.0321 L 463.37891 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 486.12133 395.0321 L 508.86375 395.0321 L 508.86375 413.0321 L 486.12133 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 508.86375 395.0321 L 531.60616 395.0321 L 531.60616 413.0321 L 508.86375 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 531.60616 395.0321 L 554.34858 395.0321 L 554.34858 413.0321 L 531.60616 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 554.34858 395.0321 L 577.091 395.0321 L 577.091 413.0321 L 554.34858 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 577.091 395.0321 L 599.83341 395.0321 L 599.83341 413.0321 L 577.091 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.83341 395.0321 L 622.57583 395.0321 L 622.57583 413.0321 L 599.83341 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 622.57583 395.0321 L 645.31825 395.0321 L 645.31825 413.0321 L 622.57583 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 645.31825 395.0321 L 668.06066 395.0321 L 668.06066 413.0321 L 645.31825 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 668.06066 395.0321 L 690.80308 395.0321 L 690.80308 413.0321 L 668.06066 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 690.80308 395.0321 L 713.5455 395.0321 L 713.5455 413.0321 L 690.80308 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 713.5455 395.0321 L 736.28792 395.0321 L 736.28792 413.0321 L 713.5455 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 736.28792 395.0321 L 759.03033 395.0321 L 759.03033 413.0321 L 736.28792 413.0321 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 759.03033 395.0321 L 781.77275 395.0321 L 781.77275 413.0321 L 759.03033 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 781.77275 395.0321 L 804.51517 395.0321 L 804.51517 413.0321 L 781.77275 413.0321 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 804.51517 395.0321 L 827.25758 395.0321 L 827.25758 413.0321 L 804.51517 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 827.25758 395.0321 L 850 395.0321 L 850 413.0321 L 827.25758 413.0321 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t329998267c064152a0174bc0f669026c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 122.24266 420.0321 L 144.98507 420.0321 L 144.98507 438.0321 L 122.24266 438.0321 Z" style="fill:rgb(53.2%,4.1%,14.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 144.98507 420.0321 L 167.72749 420.0321 L 167.72749 438.0321 L 144.98507 438.0321 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 167.72749 420.0321 L 190.46991 420.0321 L 190.46991 438.0321 L 167.72749 438.0321 Z" style="fill:rgb(67.4%,8.6%,16.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 190.46991 420.0321 L 213.21232 420.0321 L 213.21232 438.0321 L 190.46991 438.0321 Z" style="fill:rgb(97.9%,78.3%,68.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 213.21232 420.0321 L 235.95474 420.0321 L 235.95474 438.0321 L 213.21232 438.0321 Z" style="fill:rgb(69.7%,83.6%,90.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 235.95474 420.0321 L 258.69716 420.0321 L 258.69716 438.0321 L 235.95474 438.0321 Z" style="fill:rgb(99.1%,85.1%,77.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 258.69716 420.0321 L 281.43958 420.0321 L 281.43958 438.0321 L 258.69716 438.0321 Z" style="fill:rgb(98.8%,87.8%,81.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 281.43958 420.0321 L 304.18199 420.0321 L 304.18199 438.0321 L 281.43958 438.0321 Z" style="fill:rgb(76.0%,86.8%,92.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 304.18199 420.0321 L 326.92441 420.0321 L 326.92441 438.0321 L 304.18199 438.0321 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 326.92441 420.0321 L 349.66683 420.0321 L 349.66683 438.0321 L 326.92441 438.0321 Z" style="fill:rgb(98.6%,88.6%,82.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 349.66683 420.0321 L 372.40924 420.0321 L 372.40924 438.0321 L 349.66683 438.0321 Z" style="fill:rgb(94.1%,61.0%,48.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 372.40924 420.0321 L 395.15166 420.0321 L 395.15166 438.0321 L 372.40924 438.0321 Z" style="fill:rgb(99.1%,86.6%,79.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 395.15166 420.0321 L 417.89408 420.0321 L 417.89408 438.0321 L 395.15166 438.0321 Z" style="fill:rgb(52.4%,74.2%,85.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 417.89408 420.0321 L 440.63649 420.0321 L 440.63649 438.0321 L 417.89408 438.0321 Z" style="fill:rgb(93.2%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 440.63649 420.0321 L 463.37891 420.0321 L 463.37891 438.0321 L 440.63649 438.0321 Z" style="fill:rgb(97.9%,78.0%,68.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 463.37891 420.0321 L 486.12133 420.0321 L 486.12133 438.0321 L 463.37891 438.0321 Z" style="fill:rgb(85.2%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 486.12133 420.0321 L 508.86375 420.0321 L 508.86375 438.0321 L 486.12133 438.0321 Z" style="fill:rgb(95.3%,63.9%,50.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 508.86375 420.0321 L 531.60616 420.0321 L 531.60616 438.0321 L 508.86375 438.0321 Z" style="fill:rgb(95.8%,96.4%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 531.60616 420.0321 L 554.34858 420.0321 L 554.34858 438.0321 L 531.60616 438.0321 Z" style="fill:rgb(96.8%,71.4%,59.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 554.34858 420.0321 L 577.091 420.0321 L 577.091 438.0321 L 554.34858 438.0321 Z" style="fill:rgb(94.3%,95.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 577.091 420.0321 L 599.83341 420.0321 L 599.83341 438.0321 L 577.091 438.0321 Z" style="fill:rgb(87.0%,92.2%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.83341 420.0321 L 622.57583 420.0321 L 622.57583 438.0321 L 599.83341 438.0321 Z" style="fill:rgb(99.1%,86.5%,79.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 622.57583 420.0321 L 645.31825 420.0321 L 645.31825 438.0321 L 622.57583 438.0321 Z" style="fill:rgb(63.3%,80.3%,88.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 645.31825 420.0321 L 668.06066 420.0321 L 668.06066 438.0321 L 645.31825 438.0321 Z" style="fill:rgb(76.5%,87.0%,92.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 668.06066 420.0321 L 690.80308 420.0321 L 690.80308 438.0321 L 668.06066 438.0321 Z" style="fill:rgb(87.5%,45.9%,36.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 690.80308 420.0321 L 713.5455 420.0321 L 713.5455 438.0321 L 690.80308 438.0321 Z" style="fill:rgb(59.7%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 713.5455 420.0321 L 736.28792 420.0321 L 736.28792 438.0321 L 713.5455 438.0321 Z" style="fill:rgb(96.9%,96.5%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 736.28792 420.0321 L 759.03033 420.0321 L 759.03033 438.0321 L 736.28792 438.0321 Z" style="fill:rgb(97.2%,95.1%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 759.03033 420.0321 L 781.77275 420.0321 L 781.77275 438.0321 L 759.03033 438.0321 Z" style="fill:rgb(91.6%,55.2%,43.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 781.77275 420.0321 L 804.51517 420.0321 L 804.51517 438.0321 L 781.77275 438.0321 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 804.51517 420.0321 L 827.25758 420.0321 L 827.25758 438.0321 L 804.51517 438.0321 Z" style="fill:rgb(88.7%,48.7%,38.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 827.25758 420.0321 L 850 420.0321 L 850 438.0321 L 827.25758 438.0321 Z" style="fill:rgb(97.0%,96.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipBars" id="t36dffb752c354c6885986a7a9b550540" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 124.5169 450.0321 L 142.71083 450.0321 L 142.71083 551.5848 L 124.5169 551.5848 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 5.70448549213</title></path><path id="TipBar-1" d="M 147.25932 450.0321 L 165.45325 450.0321 L 165.45325 578.47842 L 147.25932 578.47842 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 7.21517218363</title></path><path id="TipBar-2" d="M 170.00173 450.0321 L 188.19567 450.0321 L 188.19567 580.0321 L 170.00173 580.0321 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 7.30244636153</title></path><path id="TipBar-3" d="M 192.74415 450.0321 L 210.93808 450.0321 L 210.93808 522.92178 L 192.74415 522.92178 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 4.09440719195</title></path><path id="TipBar-4" d="M 215.48657 450.0321 L 233.6805 450.0321 L 233.6805 540.92605 L 215.48657 540.92605 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 5.10575512125</title></path><path id="TipBar-5" d="M 238.22898 450.0321 L 256.42292 450.0321 L 256.42292 557.57288 L 238.22898 557.57288 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 6.04085175213</title></path><path id="TipBar-6" d="M 260.9714 450.0321 L 279.16533 450.0321 L 279.16533 548.40035 L 260.9714 548.40035 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 5.52560677015</title></path><path id="TipBar-7" d="M 283.71382 450.0321 L 301.90775 450.0321 L 301.90775 552.01672 L 283.71382 552.01672 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 5.72874792389</title></path><path id="TipBar-8" d="M 306.45623 450.0321 L 324.65017 450.0321 L 324.65017 515.50387 L 306.45623 515.50387 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 3.67772390913</title></path><path id="TipBar-9" d="M 329.19865 450.0321 L 347.39258 450.0321 L 347.39258 530.55529 L 329.19865 530.55529 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 4.52320210474</title></path><path id="TipBar-10" d="M 351.94107 450.0321 L 370.135 450.0321 L 370.135 559.45475 L 351.94107 559.45475 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 6.1465614348</title></path><path id="TipBar-11" d="M 374.68349 450.0321 L 392.87742 450.0321 L 392.87742 577.17337 L 374.68349 577.17337 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 7.14186373412</title></path><path id="TipBar-12" d="M 397.4259 450.0321 L 415.61984 450.0321 L 415.61984 543.19287 L 397.4259 543.19287 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 5.2330888165</title></path><path id="TipBar-13" d="M 420.16832 450.0321 L 438.36225 450.0321 L 438.36225 532.27188 L 420.16832 532.27188 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 4.61962771778</title></path><path id="TipBar-14" d="M 442.91074 450.0321 L 461.10467 450.0321 L 461.10467 565.91564 L 442.91074 565.91564 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 6.50948694309</title></path><path id="TipBar-15" d="M 465.65315 450.0321 L 483.84709 450.0321 L 483.84709 576.85005 L 465.65315 576.85005 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 7.12370214291</title></path><path id="TipBar-16" d="M 488.39557 450.0321 L 506.5895 450.0321 L 506.5895 565.38977 L 488.39557 565.38977 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 6.4799473766</title></path><path id="TipBar-17" d="M 511.13799 450.0321 L 529.33192 450.0321 L 529.33192 547.85612 L 511.13799 547.85612 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 5.495035703</title></path><path id="TipBar-18" d="M 533.8804 450.0321 L 552.07434 450.0321 L 552.07434 536.04995 L 533.8804 536.04995 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 4.83185162814</title></path><path id="TipBar-19" d="M 556.62282 450.0321 L 574.81675 450.0321 L 574.81675 537.96836 L 556.62282 537.96836 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 4.93961370939</title></path><path id="TipBar-20" d="M 579.36524 450.0321 L 597.55917 450.0321 L 597.55917 534.17264 L 579.36524 534.17264 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 4.72639825662</title></path><path id="TipBar-21" d="M 602.10765 450.0321 L 620.30159 450.0321 L 620.30159 552.38289 L 602.10765 552.38289 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 5.74931621455</title></path><path id="TipBar-22" d="M 624.85007 450.0321 L 643.04401 450.0321 L 643.04401 492.36371 L 624.85007 492.36371 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 2.37787928191</title></path><path id="TipBar-23" d="M 647.59249 450.0321 L 665.78642 450.0321 L 665.78642 537.58946 L 647.59249 537.58946 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 4.91832988972</title></path><path id="TipBar-24" d="M 670.33491 450.0321 L 688.52884 450.0321 L 688.52884 519.33986 L 670.33491 519.33986 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 3.89320117452</title></path><path id="TipBar-25" d="M 693.07732 450.0321 L 711.27126 450.0321 L 711.27126 538.0855 L 693.07732 538.0855 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 4.94619374525</title></path><path id="TipBar-26" d="M 715.81974 450.0321 L 734.01367 450.0321 L 734.01367 508.58288 L 715.81974 508.58288 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 3.2889532802</title></path><path id="TipBar-27" d="M 738.56216 450.0321 L 756.75609 450.0321 L 756.75609 516.91733 L 738.56216 516.91733 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 3.75712133097</title></path><path id="TipBar-28" d="M 761.30457 450.0321 L 779.49851 450.0321 L 779.49851 532.83559 L 761.30457 532.83559 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r28: 4.65129260455</title></path><path id="TipBar-29" d="M 784.04699 450.0321 L 802.24092 450.0321 L 802.24092 507.50812 L 784.04699 507.50812 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r29: 3.22858105119</title></path><path id="TipBar-30" d="M 806.78941 450.0321 L 824.98334 450.0321 L 824.98334 563.307 L 806.78941 563.307 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r30: 6.36295298732</title></path><path id="TipBar-31" d="M 829.53182 450.0321 L 847.72576 450.0321 L 847.72576 566.91758 L 829.53182 566.91758 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r31: 6.56576862923</title></path></g><g class="toytree-mark-Toytree" id="tf57727410b3d43e99d4ccb42f162280c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 145.0 250.4 L 133.6 250.4 L 133.6 350.0" id="32,0" style=""></path><path d="M 145.0 250.4 L 156.4 250.4 L 156.4 350.0" id="32,1" style=""></path><path d="M 162.0 217.1 L 179.1 217.1 L 179.1 350.0" id="33,2" style=""></path><path d="M 181.9 183.9 L 201.8 183.9 L 201.8 350.0" id="34,3" style=""></path><path d="M 203.3 150.7 L 224.6 150.7 L 224.6 350.0" id="35,4" style=""></path><path d="M 225.3 117.5 L 247.3 117.5 L 247.3 350.0" id="36,5" style=""></path><path d="M 281.4 183.9 L 270.1 183.9 L 270.1 350.0" id="37,6" style=""></path><path d="M 281.4 183.9 L 292.8 183.9 L 292.8 350.0" id="37,7" style=""></path><path d="M 326.9 183.9 L 315.6 183.9 L 315.6 350.0" id="38,8" style=""></path><path d="M 326.9 183.9 L 338.3 183.9 L 338.3 350.0" id="38,9" style=""></path><path d="M 372.4 250.4 L 361.0 250.4 L 361.0 350.0" id="40,10" style=""></path><path d="M 372.4 250.4 L 383.8 250.4 L 383.8 350.0" id="40,11" style=""></path><path d="M 389.5 217.1 L 406.5 217.1 L 406.5 350.0" id="41,12" style=""></path><path d="M 409.4 183.9 L 429.3 183.9 L 429.3 350.0" id="42,13" style=""></path><path d="M 463.4 250.4 L 452.0 250.4 L 452.0 350.0" id="43,14" style=""></path><path d="M 463.4 250.4 L 474.8 250.4 L 474.8 350.0" id="43,15" style=""></path><path d="M 517.4 250.4 L 497.5 250.4 L 497.5 350.0" id="46,16" style=""></path><path d="M 537.3 283.6 L 520.2 283.6 L 520.2 350.0" id="45,17" style=""></path><path d="M 554.3 316.8 L 543.0 316.8 L 543.0 350.0" id="44,18" style=""></path><path d="M 554.3 316.8 L 565.7 316.8 L 565.7 350.0" id="44,19" style=""></path><path d="M 599.8 217.1 L 588.5 217.1 L 588.5 350.0" id="48,20" style=""></path><path d="M 599.8 217.1 L 611.2 217.1 L 611.2 350.0" id="48,21" style=""></path><path d="M 651.0 183.9 L 633.9 183.9 L 633.9 350.0" id="54,22" style=""></path><path d="M 668.1 217.1 L 656.7 217.1 L 656.7 350.0" id="53,23" style=""></path><path d="M 668.1 217.1 L 679.4 217.1 L 679.4 350.0" id="53,24" style=""></path><path d="M 719.2 183.9 L 702.2 183.9 L 702.2 350.0" id="56,25" style=""></path><path d="M 736.3 217.1 L 724.9 217.1 L 724.9 350.0" id="55,26" style=""></path><path d="M 736.3 217.1 L 747.7 217.1 L 747.7 350.0" id="55,27" style=""></path><path d="M 727.8 117.5 L 770.4 117.5 L 770.4 350.0" id="58,28" style=""></path><path d="M 810.2 117.5 L 793.1 117.5 L 793.1 350.0" id="60,29" style=""></path><path d="M 827.3 150.7 L 815.9 150.7 L 815.9 350.0" id="59,30" style=""></path><path d="M 827.3 150.7 L 838.6 150.7 L 838.6 350.0" id="59,31" style=""></path><path d="M 162.0 217.1 L 145.0 217.1 L 145.0 250.4" id="33,32" style=""></path><path d="M 181.9 183.9 L 162.0 183.9 L 162.0 217.1" id="34,33" style=""></path><path d="M 203.3 150.7 L 181.9 150.7 L 181.9 183.9" id="35,34" style=""></path><path d="M 225.3 117.5 L 203.3 117.5 L 203.3 150.7" id="36,35" style=""></path><path d="M 308.0 84.2 L 225.3 84.2 L 225.3 117.5" id="52,36" style=""></path><path d="M 304.2 150.7 L 281.4 150.7 L 281.4 183.9" id="39,37" style=""></path><path d="M 304.2 150.7 L 326.9 150.7 L 326.9 183.9" id="39,38" style=""></path><path d="M 390.7 117.5 L 304.2 117.5 L 304.2 150.7" id="51,39" style=""></path><path d="M 389.5 217.1 L 372.4 217.1 L 372.4 250.4" id="41,40" style=""></path><path d="M 409.4 183.9 L 389.5 183.9 L 389.5 217.1" id="42,41" style=""></path><path d="M 477.2 150.7 L 409.4 150.7 L 409.4 183.9" id="50,42" style=""></path><path d="M 490.4 217.1 L 463.4 217.1 L 463.4 250.4" id="47,43" style=""></path><path d="M 537.3 283.6 L 554.3 283.6 L 554.3 316.8" id="45,44" style=""></path><path d="M 517.4 250.4 L 537.3 250.4 L 537.3 283.6" id="46,45" style=""></path><path d="M 490.4 217.1 L 517.4 217.1 L 517.4 250.4" id="47,46" style=""></path><path d="M 545.1 183.9 L 490.4 183.9 L 490.4 217.1" id="49,47" style=""></path><path d="M 545.1 183.9 L 599.8 183.9 L 599.8 217.1" id="49,48" style=""></path><path d="M 477.2 150.7 L 545.1 150.7 L 545.1 183.9" id="50,49" style=""></path><path d="M 390.7 117.5 L 477.2 117.5 L 477.2 150.7" id="51,50" style=""></path><path d="M 308.0 84.2 L 390.7 84.2 L 390.7 117.5" id="52,51" style=""></path><path d="M 538.5 51.0 L 308.0 51.0 L 308.0 84.2" id="62,52" style=""></path><path d="M 651.0 183.9 L 668.1 183.9 L 668.1 217.1" id="54,53" style=""></path><path d="M 685.1 150.7 L 651.0 150.7 L 651.0 183.9" id="57,54" style=""></path><path d="M 719.2 183.9 L 736.3 183.9 L 736.3 217.1" id="56,55" style=""></path><path d="M 685.1 150.7 L 719.2 150.7 L 719.2 183.9" id="57,56" style=""></path><path d="M 727.8 117.5 L 685.1 117.5 L 685.1 150.7" id="58,57" style=""></path><path d="M 769.0 84.2 L 727.8 84.2 L 727.8 117.5" id="61,58" style=""></path><path d="M 810.2 117.5 L 827.3 117.5 L 827.3 150.7" id="60,59" style=""></path><path d="M 769.0 84.2 L 810.2 84.2 L 810.2 117.5" id="61,60" style=""></path><path d="M 538.5 51.0 L 769.0 51.0 L 769.0 84.2" id="62,61" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(133.614,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(156.356,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(179.099,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(201.841,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.584,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(247.326,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(270.068,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(292.811,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(315.553,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(338.296,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(361.038,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(383.78,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(406.523,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(429.265,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(452.008,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(474.75,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(497.493,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(520.235,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(542.977,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(565.72,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(588.462,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(611.205,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(633.947,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(656.689,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(679.432,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(702.174,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(724.917,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(747.659,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(770.402,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(793.144,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(815.886,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(838.629,350.032)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g></g></g><g class="toyplot-mark-Text" id="t0756ea05c16b433cbd32913f1ce3e6f9"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(133.6138650485555,350.03210192572584)"><text x="-53.016" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g><g class="toyplot-mark-Text" id="t19090a0163d0441184b25b9d3d79b9a1"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(133.6138650485555,350.03210192572584)"><text x="-83.688" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Temperature</text></g></g></g></g><g transform="translate(450.0,42.0)"><text x="-190.60299999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat tiles: A green, B orange, C purple; bars show size</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t382973ebd2f8461381cb84ef3fd26761";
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
        })(modules["toyplot.coordinates.Axis"],"t6b4f2c924c3a494dbe9f1495f121a602",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0100309627623774, "min": -2.307121435346633}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 530.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc1c15f5bad29462aaa0ba7966b4b44d6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -7.302446361532392}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 129.99999999999994, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Main demonstration: adjusted differences among habitats

The simulation assigns habitat B an expected size 1 unit above habitat A, and habitat C an expected size 0.8 units below A, at the same temperature. Each temperature unit adds 0.6 size units. The displayed observations also contain phylogenetically correlated Gaussian residual variation, so species do not sit exactly at those expectations. See [PGLS simulation](pcm-simulate-pgls.md) for the generator and its options.

The full model is `size ~ C(habitat) + temperature`. With no `reduced_formula`, the method drops each complete non-intercept term in turn. The habitat row compares the full model against `size ~ temperature`; the temperature row compares it against `size ~ C(habitat)`. Thus each test accounts for the other predictor. These are adjusted, Type II-equivalent tests for an additive model, not sequential tests that depend on the order in which terms are entered.

Here we explicitly fix `lambda_=0.7` at the generating value to demonstrate the analytic test under a correctly specified covariance shape. Pagel's lambda scales shared residual covariance while retaining tip variances; it is unrelated to the smoothing penalty used in tree dating [Pagel (1999)](#references). In an empirical application this fixed value would need scientific justification; knowing the simulation's value is a teaching convenience.


```python
adjusted = tree.pcm.pgls_anova(
    "size ~ C(habitat) + temperature", data=data, lambda_=0.7,
)
adjusted.table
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
      <th>df</th>
      <th>df_resid</th>
      <th>statistic</th>
      <th>pvalue</th>
      <th>method</th>
      <th>status</th>
    </tr>
    <tr>
      <th>test</th>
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
      <th>C(habitat)</th>
      <td>2</td>
      <td>28</td>
      <td>41.619913</td>
      <td>4.097965e-09</td>
      <td>f</td>
      <td>ok</td>
    </tr>
    <tr>
      <th>temperature</th>
      <td>1</td>
      <td>28</td>
      <td>17.300141</td>
      <td>2.737164e-04</td>
      <td>f</td>
      <td>ok</td>
    </tr>
  </tbody>
</table>
</div>



### Read the test alongside the effects

`df` is the number of additional regression dimensions: two for the three habitat groups and one for temperature. `df_resid` is the number of retained species minus the number of coefficients in the full model. The analytic statistic compares the reduction in phylogenetically weighted residual variation with the remaining variation per residual degree of freedom:

$$F = \frac{(RSS_R-RSS_F)/(p_F-p_R)}{RSS_F/(n-p_F)}.$$

The p-value is the upper-tail probability under the stated null and Gaussian covariance assumptions. It is not the probability that the null is true. A significant habitat row says that the adjusted group means are not all equal; it does not establish which pairs differ or imply that habitat caused the differences. Report the coefficients as well as the test. P-values across rows are unadjusted; post-hoc pairwise tests and multiplicity corrections are not supplied by this method.

The PGLS coefficient display uses a normal-reference z-test. Its individual p-values can therefore differ from this finite-degrees-of-freedom F-test, even for a two-group comparison. With fixed covariance and two groups, the ANOVA statistic equals the square of the corresponding t statistic.


```python
pd.DataFrame({
    "estimated effect": adjusted.full_fit.params,
    "conditional SE": adjusted.full_fit.bse,
})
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
      <th>estimated effect</th>
      <th>conditional SE</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>5.399650</td>
      <td>0.238116</td>
    </tr>
    <tr>
      <th>C(habitat)[T.B]</th>
      <td>1.170701</td>
      <td>0.248300</td>
    </tr>
    <tr>
      <th>C(habitat)[T.C]</th>
      <td>-1.140092</td>
      <td>0.214316</td>
    </tr>
    <tr>
      <th>temperature</th>
      <td>0.669198</td>
      <td>0.160890</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller example: unadjusted and adjusted questions

Removing temperature changes the scientific question. A one-way model compares mean sizes among habitats without adjusting for temperature. Its result need not match the habitat row above, especially if the habitats differ in their temperatures. Both analyses use the same simulated dataset here; the point is to specify the question before interpreting a p-value.


```python
one_way = tree.pcm.pgls_anova("size ~ C(habitat)", data=data, lambda_=0.7)
pd.DataFrame({
    "without temperature": one_way.table.loc["C(habitat)", ["statistic", "pvalue"]],
    "adjusted for temperature": adjusted.table.loc["C(habitat)", ["statistic", "pvalue"]],
})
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
      <th>without temperature</th>
      <th>adjusted for temperature</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>statistic</th>
      <td>27.813459</td>
      <td>41.619913</td>
    </tr>
    <tr>
      <th>pvalue</th>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller example: test an interaction explicitly

An interaction asks whether the relationship between temperature and size differs among habitats. Compare a model with habitat-specific slopes against the additive model with a shared slope. Here the simulation used a shared slope; this is a null interaction example, not an instruction to search for a significant interaction.

Supply both full and reduced formulas to define the hypothesis. They must describe the same response and have nested design spaces. Automatic term tables reject interactions because “the main effect” has different meanings under different ANOVA conventions and contrast choices. An explicit comparison makes the tested hypothesis visible.


```python
interaction = tree.pcm.pgls_anova(
    "size ~ C(habitat) * temperature", data=data,
    reduced_formula="size ~ C(habitat) + temperature", lambda_=0.7,
)
interaction.table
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
      <th>df</th>
      <th>df_resid</th>
      <th>statistic</th>
      <th>pvalue</th>
      <th>method</th>
      <th>status</th>
    </tr>
    <tr>
      <th>test</th>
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
      <th>comparison</th>
      <td>2</td>
      <td>26</td>
      <td>0.00742</td>
      <td>0.992609</td>
      <td>f</td>
      <td>ok</td>
    </tr>
  </tbody>
</table>
</div>



## Estimate lambda and calibrate by parametric bootstrap

When lambda is estimated from the response, plugging it into an ordinary F reference does not make that reference exact. The default `method="auto"` therefore uses the analytic F-test only when lambda is explicitly fixed and measurement-error variances are zero. Otherwise it uses a **parametric bootstrap**. You can explicitly request `method="f"` or `method="bootstrap"`; an inadmissible F request raises an explanatory error.

For the habitat test below, the null model retains temperature. Each bootstrap dataset is generated from that fitted null mean and covariance. Both models are then refitted, including their lambda estimates. Predictors stay fixed. The statistic is the **ML likelihood ratio**, `2 * (loglik_full - loglik_null)`, rather than the analytic F statistic; their numerical sizes should not be compared directly.

`nsims=199` keeps this demonstration short. The default is 999; more replicates improve Monte Carlo precision but require more fits. Integer seeds repeat a stream, a NumPy Generator is consumed in place, and a SeedSequence is also accepted. The observed response is not counted as one of the requested replicates. With ties included, the p-value is `(exceedances + 1) / (nsims + 1)`, so a finite simulation does not report a zero p-value.


```python
bootstrap = tree.pcm.pgls_anova(
    "size ~ C(habitat) + temperature", data=data,
    reduced_formula="size ~ temperature", method="bootstrap",
    nsims=199, seed=567,
)
bootstrap.table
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
      <th>df</th>
      <th>df_resid</th>
      <th>statistic</th>
      <th>pvalue</th>
      <th>method</th>
      <th>status</th>
    </tr>
    <tr>
      <th>test</th>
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
      <th>comparison</th>
      <td>2</td>
      <td>28</td>
      <td>45.453627</td>
      <td>0.005</td>
      <td>bootstrap</td>
      <td>ok</td>
    </tr>
  </tbody>
</table>
</div>




```python
values = bootstrap.null_statistics["comparison"].dropna()
counts, edges = np.histogram(values, bins=16)
canvas = toyplot.Canvas(width=680, height=340)
axes = canvas.cartesian(
    xlabel="Likelihood-ratio statistic", ylabel="Bootstrap datasets",
    label="Null habitat effect; observed statistic in salmon",
)
axes.bars(edges[:-1], edges[1:], counts, color="steelblue")
axes.vlines(bootstrap.table.loc["comparison", "statistic"], color="salmon", style={"stroke-width": 2});
```


<div class="toyplot" id="t1096fb69c14a43d78ba4bdd879de8877" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="340.0px" viewBox="0 0 680.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4503645912cf432f979706a6fd03c129"><g class="toyplot-coordinates-Cartesian" id="tac81f75a8854447eb2e93bef4e150d83"><clipPath id="t486d0fcce82649bab0cb4d92342bd0b7"><rect x="40.0" y="40.0" width="600.0" height="260.0"></rect></clipPath><g clip-path="url(#t486d0fcce82649bab0cb4d92342bd0b7)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="t66e10f007448471ab9d14e2de9216931"><g class="toyplot-Series"><rect class="toyplot-Datum" x="50.147540670578266" y="50.0" width="8.835229957437988" height="240.0" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="58.982770628016254" y="111.1764705882353" width="8.835229957437988" height="178.8235294117647" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="67.81800058545424" y="167.64705882352942" width="8.835229957437988" height="122.35294117647058" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="76.65323054289223" y="172.35294117647058" width="8.835229957437988" height="117.64705882352942" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="85.48846050033022" y="200.58823529411765" width="8.835229957437988" height="89.41176470588235" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="94.32369045776821" y="233.52941176470586" width="8.835229957437988" height="56.470588235294144" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="103.1589204152062" y="257.05882352941177" width="8.835229957437988" height="32.94117647058823" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="111.99415037264419" y="271.1764705882353" width="8.835229957437974" height="18.823529411764696" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="120.82938033008216" y="271.1764705882353" width="8.835229957438003" height="18.823529411764696" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="129.66461028752016" y="280.5882352941176" width="8.835229957437974" height="9.411764705882376" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="138.49984024495814" y="271.1764705882353" width="8.835229957438003" height="18.823529411764696" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="147.33507020239614" y="285.29411764705884" width="8.835229957438003" height="4.70588235294116" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="156.17030015983414" y="275.88235294117646" width="8.835229957437946" height="14.117647058823536" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="165.0055301172721" y="285.29411764705884" width="8.835229957438003" height="4.70588235294116" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="173.8407600747101" y="285.29411764705884" width="8.835229957438031" height="4.70588235294116" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="182.67599003214812" y="285.29411764705884" width="8.835229957437946" height="4.70588235294116" style="fill:rgb(27.5%,51%,70.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g><g class="toyplot-mark-AxisLines" style="stroke-width:2" id="te71c4940acea46e5863736cd0e064435"><g class="toyplot-Series"><line class="toyplot-Datum" x1="630.0" x2="630.0" y1="50.0" y2="290.0" style="opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2"></line></g></g></g><g class="toyplot-coordinates-Axis" id="tbb990b27f20d4e4aa653f32bdd9e41e9" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="0.14754067057827075" y1="0" x2="141.51121998958607" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(127.60257858212316,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(255.20515716424632,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(382.8077357463695,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(510.41031432849263,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g></g><g transform="translate(290.0,22)"><text x="-69.348" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Likelihood-ratio statistic</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t3ce49e3213e4480cb1952d609b932596" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="240.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(47.05882352941176,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(94.11764705882352,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(141.1764705882353,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(188.23529411764704,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(235.2941176470588,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">50</text></g></g><g transform="translate(120.0,-22)"><text x="-54.342000000000006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Bootstrap datasets</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(340.0,42.0)"><text x="-157.15" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Null habitat effect; observed statistic in salmon</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t1096fb69c14a43d78ba4bdd879de8877";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t4503645912cf432f979706a6fd03c129";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t66e10f007448471ab9d14e2de9216931","data","bar data",["left", "right", "baseline", "magnitude0"],[[0.011562514818876934, 0.7039646633970706, 1.3963668119752644, 2.088768960553458, 2.7811711091316518, 3.4735732577098455, 4.165975406288039, 4.858377554866233, 5.550779703444427, 6.24318185202262, 6.935584000600814, 7.627986149179008, 8.320388297757201, 9.012790446335394, 9.705192594913589, 10.397594743491783], [0.7039646633970706, 1.3963668119752644, 2.088768960553458, 2.7811711091316518, 3.4735732577098455, 4.165975406288039, 4.858377554866233, 5.550779703444427, 6.24318185202262, 6.935584000600814, 7.627986149179008, 8.320388297757201, 9.012790446335394, 9.705192594913589, 10.397594743491783, 11.089996892069976], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [51.0, 38.0, 26.0, 25.0, 19.0, 12.0, 7.0, 4.0, 4.0, 2.0, 4.0, 1.0, 3.0, 1.0, 1.0, 1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tbb990b27f20d4e4aa653f32bdd9e41e9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 45.45362691293268, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 580.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3ce49e3213e4480cb1952d609b932596",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 51.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Inspect convergence and Monte Carlo uncertainty

`diagnostics` reports fitted lambda values, the null model's ML process variance used for generation, replicate counts, and an approximate Monte Carlo standard error (`mc_se`). This Monte Carlo quantity describes simulation precision; it does not capture every source of model or sampling uncertainty. The existing PGLS fit's no-error `sigma2` uses residual degrees of freedom, so it differs from the ML scale used by the null generator.

A failed required replicate remains in `null_statistics` as a missing value, with its message in `bootstrap_failures`. The method neither drops failed draws from the p-value denominator nor quietly replaces them. Instead it marks the test `bootstrap_failed` and leaves its p-value unavailable. Even a finite observed statistic is insufficient to claim a completed bootstrap test. The displayed histogram contains completed draws only; check the counts before interpreting it.


```python
bootstrap.diagnostics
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
      <th>nobs</th>
      <th>lambda_full</th>
      <th>lambda_null</th>
      <th>sigma2_null_ml</th>
      <th>nsims</th>
      <th>completed</th>
      <th>failed</th>
      <th>mc_se</th>
      <th>full_message</th>
      <th>null_message</th>
    </tr>
    <tr>
      <th>test</th>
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
      <th>comparison</th>
      <td>32</td>
      <td>0.925397</td>
      <td>0.724711</td>
      <td>1.328553</td>
      <td>199</td>
      <td>199</td>
      <td>0</td>
      <td>0.004987</td>
      <td>Profile grid and bounded local searches comple...</td>
      <td>Profile grid and bounded local searches comple...</td>
    </tr>
  </tbody>
</table>
</div>



## Observation error, alignment, and model limits

Use `y_stderr` for known response standard errors, supplied as a feature name or a labeled Series/mapping. They are squared and added as absolute observation variances; missing standard errors mean zero. Nonzero observation error selects bootstrap calibration even when lambda is fixed, because the process variance also determines the total covariance shape. The small example below supplies varying SEs to illustrate this interface; it does not claim that these SEs were present in the earlier simulation.


```python
standard_errors = pd.Series(np.linspace(0.1, 0.3, tree.ntips), index=data.index)
with_error = tree.pcm.pgls_anova(
    "size ~ C(habitat) + temperature", data=data,
    reduced_formula="size ~ temperature", lambda_=0.7,
    y_stderr=standard_errors, nsims=99, seed=678,
)
with_error.table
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
      <th>df</th>
      <th>df_resid</th>
      <th>statistic</th>
      <th>pvalue</th>
      <th>method</th>
      <th>status</th>
    </tr>
    <tr>
      <th>test</th>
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
      <th>comparison</th>
      <td>2</td>
      <td>28</td>
      <td>43.82049</td>
      <td>0.01</td>
      <td>bootstrap</td>
      <td>ok</td>
    </tr>
  </tbody>
</table>
</div>



Labeled data align by explicit tip identity. Numeric tip indices also work; duplicate or ambiguous identities are rejected. Patsy filters missing formula variables, and compared models use their common retained rows. Inspect `retained_tips` and `dropped_tips` to see which species contributed. A group level absent after filtering can make a design rank deficient, which requires revising the model rather than accepting an unidentified contrast.

Branches must be finite and nonnegative. The working tree is normalized to root height one; `epsilon` is the documented numerical approximation for zero paths. Constant responses, deterministic perfect fits, singular covariance, and insufficient residual degrees of freedom do not provide an ordinary ANOVA test. The analysis conditions on the supplied tree and does not estimate ancestral states or uncertainty in the phylogeny.

Groups concentrated in a few clades may contain far fewer independent evolutionary comparisons than their species counts suggest. A group test cannot manufacture replication. Strong grouping, weakly identified lambda, and boundary fits therefore need attention when interpreting empirical results.

This interface is also distinct from the Garland-style procedure in `phytools::phylANOVA`, which calibrates an OLS ANOVA statistic using phylogenetic simulation. Here GLS is used to estimate effects, and bootstrap comparisons use a refitted likelihood ratio. Residual-randomization procedures such as those discussed by [Adams and Collyer (2018)](#references) are another approach and are not implemented here.

## Validation and comparison with R

Independent tests compare the fitted coefficients, weighted sums of squares, F statistics, degrees of freedom, and p-values with dense Cholesky/QR calculations. On ultrametric trees with lambda zero, the one-way test agrees with ordinary ANOVA. Additional tests cover coding and row-order invariance, nested interactions, non-ultrametric trees, polytomies, zero branches, bootstrap null moments, RNG behavior, and explicit failure handling.

Stored R fixtures were generated by **ape 5.8.1 and nlme 3.1.164**. The comparisons cover three tree shapes, fixed lambda values 0, 0.6, and 1, and both a categorical term and a continuous covariate. F-tests use REML residual scaling; likelihood ratios use separate ML fits. The matching is numerical agreement under those specific conventions, not evidence of identical optimization or bootstrap calibration in R, and not a claim of superior statistical performance.

The [ANOVA validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference#phylogenetic-anova-validation) reports replicated null rejection rates, power, failed tests, boundary frequency, and runtime. It separates dispersed and clade-associated groups and includes estimated covariance and measurement error. Read the recorded design and Monte Carlo intervals: exact algebraic checks and empirical calibration answer different questions.

The completed confirmation study contains 512 datasets and 191,616 bootstrap replicates, with no failed fits or bootstrap draws. Across four null scenarios, the 5% rejection counts were 3/64, 1/64, 1/64, and 0/64. Estimated-lambda fits often reached boundaries in this design, which includes true boundary values and star trees with unidentifiable lambda. These results support numerical reliability for the tested cases; the broad Monte Carlo intervals and heterogeneous designs do not establish universal calibration. The validation record gives the corresponding power, grouping, boundary, and runtime summaries.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15.
- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884.
- Garland, T., Jr., et al. (1993). [Phylogenetic analysis of covariance by computer simulation](https://doi.org/10.1093/sysbio/42.3.265). *Systematic Biology*, 42, 265–292. The simulation-based OLS procedure differs from the GLS likelihood-ratio bootstrap used here.
- Adams, D. C., and Collyer, M. L. (2018). [Phylogenetic ANOVA: group-clade aggregation, biological challenges, and a refined permutation procedure](https://doi.org/10.1111/evo.13492). *Evolution*, 72, 1204–1215. Background on grouping and residual randomization; RRPP is not implemented here.
- Pinheiro, J. C., and Bates, D. M. (2000). *Mixed-Effects Models in S and S-PLUS*. See the [nlme ANOVA documentation](https://stat.ethz.ch/R-manual/R-devel/library/nlme/html/anova.gls.html) for the external GLS comparison interface and its scaling options.
- Revell, L. J. [phytools phylANOVA documentation](https://www.phytools.org/static.help/phylANOVA.html). Reference for the distinct Garland-style simulation and post-hoc procedure.
