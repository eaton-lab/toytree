<div class="nb-md-page-hook" aria-hidden="true"></div>

# Ordered traits from a continuous liability

Use `fit_discrete_threshold_mcmc` when an ordered character has a plausible **underlying continuous propensity**. For example, low, intermediate and high expression may reflect intervals of a physiological variable that was not measured. The threshold model evolves that unobserved variable, called a *liability*, along the tree and turns its value into a category at each node.

This page demonstrates **Brownian liability evolution with binary or ordered categories**, using three paired methods: `simulate_discrete_threshold_trait`, `fit_discrete_threshold_mcmc`, and `infer_ancestral_states_discrete_threshold`. We begin with simulated categories and liabilities, fit only the categories, inspect posterior sampling, and reconstruct ancestors. Smaller examples show fixed cuts, a binary simplification, prior sensitivity and posterior predictive simulation. [Revell (2014)](#references) provides the phylogenetic threshold-model context.

A category is an interval, not an arbitrary continuous score. A species near a threshold can readily cross it; a species deep inside the same interval is less likely to do so over a short branch. Consequently the observed category alone does not determine the future transition law. This differs from the memoryless rate matrix of a [discrete CTMC](pcm-fit-discrete.md). Use CTMC models for hypotheses stated directly in terms of category-to-category transition rates; use a threshold model when a latent continuous mechanism is scientifically meaningful.

For a step-by-step introduction to generating these data, see [simulate threshold characters](pcm-simulate-discrete-threshold.md). That page explains the generating parameters and visualizes simulation truth before analysis.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## See the categories and their underlying liabilities

Brownian motion adds independent Normal changes along each branch: a branch of duration $t$ has liability increment variance $\sigma^2t$. There is no attraction toward an optimum. With cuts at 0 and 0.9, our three categories are **low** ($L<0$), **middle** ($0\le L<0.9$), and **high** ($L\ge0.9$). Equality belongs to the higher category.

The simulator returns both the category and its generating liability. We keep all-node truth for illustration, but the observations passed to fitting below contain **tip categories only**. The numeric liabilities and simulated internal categories are withheld. In an empirical analysis those liabilities would usually be unknown.


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=28, crown_age=1.5, seed=921,
)
state_names = ["low", "middle", "high"]
state_colors = ["darkcyan", "goldenrod", "salmon"]
color_by_state = dict(zip(state_names, state_colors))
truth = tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9], root_state=0.35, sigma2=1.0,
    state_names=state_names, name="expression", seed=922,
)
observed = truth.loc[:tree.ntips - 1, "expression"].copy()
tree.set_node_data("expression", observed, inplace=True)
tree.set_node_data("simulated_liability", truth.expression_liability, inplace=True)

canvas, axes, mark = tree.draw(
    width=820, height=480, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 9},
    label="Tip categories and simulated liability before fitting",
)
tree.annotate.add_tip_tiles(
    axes, offset=42, depth=20,
    color=[color_by_state[value] for value in observed],
)
tree.annotate.add_tip_tiles(
    axes, offset=68, depth=20, color=("simulated_liability", "BlueRed"),
)
label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
axes.text(0, 0, "Category", style={"baseline-shift": -52, **label_style})
axes.text(0, 0, "Liability", style={"baseline-shift": -78, **label_style})
canvas.text(410, 455, "Categories: teal = low; gold = middle; salmon = high. Liability: blue to red = lower to higher.");
```


<div class="toyplot" id="t24a3b2ca02154278b62f8360c8495060" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="480.0px" viewBox="0 0 820.0 480.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t72ff75db94714aa984b54bebba6c99e4"><g class="toyplot-coordinates-Cartesian" id="t403802bf24164a0d83ff798992ed4ba6"><clipPath id="t58a17fdcfee84de1b7c869afbfb8af32"><rect x="93.28111269708987" y="50.0" width="720.0" height="380.0"></rect></clipPath><g clip-path="url(#t58a17fdcfee84de1b7c869afbfb8af32)"></g><g class="toyplot-coordinates-Axis" id="t873aab84940e42b2bac4cd3c8417670c" transform="translate(93.28111269708987,430.0)rotate(-90.0)"><line x1="87.7970804551926" y1="0" x2="379.0023059039182" y2="0" style=""></line><g><line x1="87.7970804551926" y1="0" x2="87.7970804551926" y2="5.0" style=""></line><line x1="184.86548893810112" y1="0" x2="184.86548893810112" y2="5.0" style=""></line><line x1="281.93389742100965" y1="0" x2="281.93389742100965" y2="5.0" style=""></line><line x1="379.0023059039182" y1="0" x2="379.0023059039182" y2="5.0" style=""></line></g><g><g transform="translate(87.7970804551926,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(184.86548893810112,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(281.93389742100965,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(379.0023059039182,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb8ae3a4d6fc7441a8c5bc6408804c8b7"><clipPath id="t71a1e3a34655427fa9084f35f51d25e5"><rect x="35.0" y="35.0" width="750.0" height="410.0"></rect></clipPath><g clip-path="url(#t71a1e3a34655427fa9084f35f51d25e5)"><g class="toytree-Annotation-TipTiles" id="t5431cab0525a4fc19552b94564bf724d" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 101.74804 384.20292 L 125.61418 384.20292 L 125.61418 404.20292 L 101.74804 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 125.61418 384.20292 L 149.48032 384.20292 L 149.48032 404.20292 L 125.61418 404.20292 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 149.48032 384.20292 L 173.34647 384.20292 L 173.34647 404.20292 L 149.48032 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 173.34647 384.20292 L 197.21261 384.20292 L 197.21261 404.20292 L 173.34647 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 197.21261 384.20292 L 221.07875 384.20292 L 221.07875 404.20292 L 197.21261 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 221.07875 384.20292 L 244.94489 384.20292 L 244.94489 404.20292 L 221.07875 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 244.94489 384.20292 L 268.81103 384.20292 L 268.81103 404.20292 L 244.94489 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 268.81103 384.20292 L 292.67717 384.20292 L 292.67717 404.20292 L 268.81103 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 292.67717 384.20292 L 316.54331 384.20292 L 316.54331 404.20292 L 292.67717 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 316.54331 384.20292 L 340.40946 384.20292 L 340.40946 404.20292 L 316.54331 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 340.40946 384.20292 L 364.2756 384.20292 L 364.2756 404.20292 L 340.40946 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 364.2756 384.20292 L 388.14174 384.20292 L 388.14174 404.20292 L 364.2756 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 388.14174 384.20292 L 412.00788 384.20292 L 412.00788 404.20292 L 388.14174 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 412.00788 384.20292 L 435.87402 384.20292 L 435.87402 404.20292 L 412.00788 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 435.87402 384.20292 L 459.74016 384.20292 L 459.74016 404.20292 L 435.87402 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 459.74016 384.20292 L 483.6063 384.20292 L 483.6063 404.20292 L 459.74016 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 483.6063 384.20292 L 507.47245 384.20292 L 507.47245 404.20292 L 483.6063 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 507.47245 384.20292 L 531.33859 384.20292 L 531.33859 404.20292 L 507.47245 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 531.33859 384.20292 L 555.20473 384.20292 L 555.20473 404.20292 L 531.33859 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 555.20473 384.20292 L 579.07087 384.20292 L 579.07087 404.20292 L 555.20473 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 579.07087 384.20292 L 602.93701 384.20292 L 602.93701 404.20292 L 579.07087 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 602.93701 384.20292 L 626.80315 384.20292 L 626.80315 404.20292 L 602.93701 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 626.80315 384.20292 L 650.66929 384.20292 L 650.66929 404.20292 L 626.80315 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 650.66929 384.20292 L 674.53543 384.20292 L 674.53543 404.20292 L 650.66929 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 674.53543 384.20292 L 698.40158 384.20292 L 698.40158 404.20292 L 674.53543 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 698.40158 384.20292 L 722.26772 384.20292 L 722.26772 404.20292 L 698.40158 404.20292 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 722.26772 384.20292 L 746.13386 384.20292 L 746.13386 404.20292 L 722.26772 404.20292 Z" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 746.13386 384.20292 L 770 384.20292 L 770 404.20292 L 746.13386 404.20292 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="tfb583bd514924fd6b5b7ff319c1f318f" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 101.74804 410.20292 L 125.61418 410.20292 L 125.61418 430.20292 L 101.74804 430.20292 Z" style="fill:rgb(75.2%,20.2%,21.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 125.61418 410.20292 L 149.48032 410.20292 L 149.48032 430.20292 L 125.61418 430.20292 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 149.48032 410.20292 L 173.34647 410.20292 L 173.34647 430.20292 L 149.48032 430.20292 Z" style="fill:rgb(89.9%,51.3%,40.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 173.34647 410.20292 L 197.21261 410.20292 L 197.21261 430.20292 L 173.34647 430.20292 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 197.21261 410.20292 L 221.07875 410.20292 L 221.07875 430.20292 L 197.21261 430.20292 Z" style="fill:rgb(99.1%,86.6%,79.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 221.07875 410.20292 L 244.94489 410.20292 L 244.94489 430.20292 L 221.07875 430.20292 Z" style="fill:rgb(95.1%,63.3%,49.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 244.94489 410.20292 L 268.81103 410.20292 L 268.81103 430.20292 L 244.94489 430.20292 Z" style="fill:rgb(49.4%,72.3%,84.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 268.81103 410.20292 L 292.67717 410.20292 L 292.67717 430.20292 L 268.81103 430.20292 Z" style="fill:rgb(71.5%,12.9%,18.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 292.67717 410.20292 L 316.54331 410.20292 L 316.54331 430.20292 L 292.67717 430.20292 Z" style="fill:rgb(94.4%,61.7%,48.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 316.54331 410.20292 L 340.40946 410.20292 L 340.40946 430.20292 L 316.54331 430.20292 Z" style="fill:rgb(89.5%,50.5%,40.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 340.40946 410.20292 L 364.2756 410.20292 L 364.2756 430.20292 L 340.40946 430.20292 Z" style="fill:rgb(92.5%,57.4%,45.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 364.2756 410.20292 L 388.14174 410.20292 L 388.14174 430.20292 L 364.2756 430.20292 Z" style="fill:rgb(71.5%,12.8%,18.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 388.14174 410.20292 L 412.00788 410.20292 L 412.00788 430.20292 L 388.14174 430.20292 Z" style="fill:rgb(87.5%,45.9%,36.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 412.00788 410.20292 L 435.87402 410.20292 L 435.87402 430.20292 L 412.00788 430.20292 Z" style="fill:rgb(61.7%,79.5%,88.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 435.87402 410.20292 L 459.74016 410.20292 L 459.74016 430.20292 L 435.87402 430.20292 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 459.74016 410.20292 L 483.6063 410.20292 L 483.6063 430.20292 L 459.74016 430.20292 Z" style="fill:rgb(41.9%,67.5%,81.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 483.6063 410.20292 L 507.47245 410.20292 L 507.47245 430.20292 L 483.6063 430.20292 Z" style="fill:rgb(79.7%,88.6%,93.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 507.47245 410.20292 L 531.33859 410.20292 L 531.33859 430.20292 L 507.47245 430.20292 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 531.33859 410.20292 L 555.20473 410.20292 L 555.20473 430.20292 L 531.33859 430.20292 Z" style="fill:rgb(8.9%,32.2%,56.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 555.20473 410.20292 L 579.07087 410.20292 L 579.07087 430.20292 L 555.20473 430.20292 Z" style="fill:rgb(22.1%,52.1%,73.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 579.07087 410.20292 L 602.93701 410.20292 L 602.93701 430.20292 L 579.07087 430.20292 Z" style="fill:rgb(96.3%,68.3%,55.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 602.93701 410.20292 L 626.80315 410.20292 L 626.80315 430.20292 L 602.93701 430.20292 Z" style="fill:rgb(85.3%,40.9%,32.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 626.80315 410.20292 L 650.66929 410.20292 L 650.66929 430.20292 L 626.80315 430.20292 Z" style="fill:rgb(88.3%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 650.66929 410.20292 L 674.53543 410.20292 L 674.53543 430.20292 L 650.66929 430.20292 Z" style="fill:rgb(84.0%,37.9%,30.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 674.53543 410.20292 L 698.40158 410.20292 L 698.40158 430.20292 L 674.53543 430.20292 Z" style="fill:rgb(99.2%,85.5%,77.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 698.40158 410.20292 L 722.26772 410.20292 L 722.26772 430.20292 L 698.40158 430.20292 Z" style="fill:rgb(42.7%,0.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 722.26772 410.20292 L 746.13386 410.20292 L 746.13386 430.20292 L 722.26772 430.20292 Z" style="fill:rgb(70.6%,11.0%,17.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 746.13386 410.20292 L 770 410.20292 L 770 430.20292 L 746.13386 430.20292 Z" style="fill:rgb(97.0%,72.6%,61.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t1018c4842211435db8c9f693341badfc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 125.6 295.4 L 113.7 295.4 L 113.7 342.2" id="28,0" style=""></path><path d="M 125.6 295.4 L 137.5 295.4 L 137.5 342.2" id="28,1" style=""></path><path d="M 195.7 167.9 L 161.4 167.9 L 161.4 342.2" id="32,2" style=""></path><path d="M 203.2 232.9 L 185.3 232.9 L 185.3 342.2" id="30,3" style=""></path><path d="M 221.1 269.7 L 209.1 269.7 L 209.1 342.2" id="29,4" style=""></path><path d="M 221.1 269.7 L 233.0 269.7 L 233.0 342.2" id="29,5" style=""></path><path d="M 230.0 183.2 L 256.9 183.2 L 256.9 342.2" id="31,6" style=""></path><path d="M 292.7 206.2 L 280.7 206.2 L 280.7 342.2" id="33,7" style=""></path><path d="M 292.7 206.2 L 304.6 206.2 L 304.6 342.2" id="33,8" style=""></path><path d="M 340.4 335.9 L 328.5 335.9 L 328.5 342.2" id="35,9" style=""></path><path d="M 340.4 335.9 L 352.3 335.9 L 352.3 342.2" id="35,10" style=""></path><path d="M 388.1 296.7 L 376.2 296.7 L 376.2 342.2" id="36,11" style=""></path><path d="M 388.1 296.7 L 400.1 296.7 L 400.1 342.2" id="36,12" style=""></path><path d="M 435.9 337.9 L 423.9 337.9 L 423.9 342.2" id="39,13" style=""></path><path d="M 435.9 337.9 L 447.8 337.9 L 447.8 342.2" id="39,14" style=""></path><path d="M 483.6 291.7 L 471.7 291.7 L 471.7 342.2" id="40,15" style=""></path><path d="M 483.6 291.7 L 495.5 291.7 L 495.5 342.2" id="40,16" style=""></path><path d="M 531.3 326.2 L 519.4 326.2 L 519.4 342.2" id="41,17" style=""></path><path d="M 531.3 326.2 L 543.3 326.2 L 543.3 342.2" id="41,18" style=""></path><path d="M 549.2 310.6 L 567.1 310.6 L 567.1 342.2" id="42,19" style=""></path><path d="M 602.9 278.7 L 591.0 278.7 L 591.0 342.2" id="44,20" style=""></path><path d="M 602.9 278.7 L 614.9 278.7 L 614.9 342.2" id="44,21" style=""></path><path d="M 679.0 197.9 L 638.7 197.9 L 638.7 342.2" id="50,22" style=""></path><path d="M 674.5 247.9 L 662.6 247.9 L 662.6 342.2" id="46,23" style=""></path><path d="M 674.5 247.9 L 686.5 247.9 L 686.5 342.2" id="46,24" style=""></path><path d="M 692.4 245.8 L 710.3 245.8 L 710.3 342.2" id="47,25" style=""></path><path d="M 746.1 234.9 L 734.2 234.9 L 734.2 342.2" id="48,26" style=""></path><path d="M 746.1 234.9 L 758.1 234.9 L 758.1 342.2" id="48,27" style=""></path><path d="M 270.8 51.0 L 125.6 51.0 L 125.6 295.4" id="54,28" style=""></path><path d="M 203.2 232.9 L 221.1 232.9 L 221.1 269.7" id="30,29" style=""></path><path d="M 230.0 183.2 L 203.2 183.2 L 203.2 232.9" id="31,30" style=""></path><path d="M 195.7 167.9 L 230.0 167.9 L 230.0 183.2" id="32,31" style=""></path><path d="M 244.2 140.5 L 195.7 140.5 L 195.7 167.9" id="34,32" style=""></path><path d="M 244.2 140.5 L 292.7 140.5 L 292.7 206.2" id="34,33" style=""></path><path d="M 304.2 138.7 L 244.2 138.7 L 244.2 140.5" id="38,34" style=""></path><path d="M 364.3 192.8 L 340.4 192.8 L 340.4 335.9" id="37,35" style=""></path><path d="M 364.3 192.8 L 388.1 192.8 L 388.1 296.7" id="37,36" style=""></path><path d="M 304.2 138.7 L 364.3 138.7 L 364.3 192.8" id="38,37" style=""></path><path d="M 415.9 100.4 L 304.2 100.4 L 304.2 138.7" id="53,38" style=""></path><path d="M 527.6 106.2 L 435.9 106.2 L 435.9 337.9" id="52,39" style=""></path><path d="M 516.4 284.9 L 483.6 284.9 L 483.6 291.7" id="43,40" style=""></path><path d="M 549.2 310.6 L 531.3 310.6 L 531.3 326.2" id="42,41" style=""></path><path d="M 516.4 284.9 L 549.2 284.9 L 549.2 310.6" id="43,42" style=""></path><path d="M 559.7 185.3 L 516.4 185.3 L 516.4 284.9" id="45,43" style=""></path><path d="M 559.7 185.3 L 602.9 185.3 L 602.9 278.7" id="45,44" style=""></path><path d="M 619.3 146.7 L 559.7 146.7 L 559.7 185.3" id="51,45" style=""></path><path d="M 692.4 245.8 L 674.5 245.8 L 674.5 247.9" id="47,46" style=""></path><path d="M 719.3 207.8 L 692.4 207.8 L 692.4 245.8" id="49,47" style=""></path><path d="M 719.3 207.8 L 746.1 207.8 L 746.1 234.9" id="49,48" style=""></path><path d="M 679.0 197.9 L 719.3 197.9 L 719.3 207.8" id="50,49" style=""></path><path d="M 619.3 146.7 L 679.0 146.7 L 679.0 197.9" id="51,50" style=""></path><path d="M 527.6 106.2 L 619.3 106.2 L 619.3 146.7" id="52,51" style=""></path><path d="M 415.9 100.4 L 527.6 100.4 L 527.6 106.2" id="53,52" style=""></path><path d="M 270.8 51.0 L 415.9 51.0 L 415.9 100.4" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(113.681,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(137.547,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(161.413,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(185.28,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(209.146,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(233.012,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(256.878,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(280.744,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(304.61,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(328.476,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(352.343,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(376.209,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(400.075,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(423.941,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(447.807,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(471.673,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(495.539,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(519.406,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(543.272,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(567.138,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(591.004,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(614.87,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(638.736,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(662.602,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(686.469,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(710.335,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(734.201,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(758.067,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toyplot-mark-Text" id="td224a75dfb774f93a22f484c759a9cd0"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(113.68111269708986,342.2029195448074)"><text x="-63.684000000000005" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Category</text></g></g></g><g class="toyplot-mark-Text" id="tea5e95c736174b87a7f6cf68da980e18"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(113.68111269708986,342.2029195448074)"><text x="-55.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Liability</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-167.26500000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip categories and simulated liability before fitting</text></g></g><g class="toyplot-mark-Text" id="taeacfa64ab91498e9f4caec56b465dde"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,455.0)"><text x="-240.78" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Categories: teal = low; gold = middle; salmon = high. Liability: blue to red = lower to higher.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t72ff75db94714aa984b54bebba6c99e4";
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
        })(modules["toyplot.coordinates.Axis"],"t873aab84940e42b2bac4cd3c8417670c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5051391287426819, "min": -0.4522433293559747}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 380.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The category row preserves only interval membership. Within the continuous row, tips with the same category can still have quite different liabilities. These differences matter to the generative model, even though they are unavailable to the fitter. The two rows use different color meanings: category colors are fixed labels, while the liability colors form a continuous gradient.

### State order, alignment and missing observations

Always declare `state_names` in increasing liability order. It is not inferred alphabetically or from whichever categories happen to appear. With no labels, the declared order is the integers `0, ..., nstates-1`; an absent category still belongs in that count. Do not remove a rare category simply to make a fit easier.

A feature name, labeled Series, or one-column DataFrame supplies observations. Rows align by exact node identity, so reversing their order is safe. Duplicate aliases and ambiguous identities are rejected. Missing tips or internal nodes impose no interval constraint. A known fossil category can be supplied at an internal node; it constrains an interval and is not treated as a point measurement of liability. Zero-length edges share one liability exactly, and conflicting categories on such nodes are errors.

## Identify the scale before fitting

Categories alone cannot identify an arbitrary liability origin and diffusion scale. This implementation therefore fixes **diffusion to one and the first cut to zero**. The root liability is estimated unless supplied as a fixed value. For three or more categories, `thresholds=None` estimates positive gaps between successive cuts. In the binary case the only cut is fixed at zero.

The simulation above already uses these identifying conventions. For a simulation with arbitrary positive `sigma2` and first cut $c_0$, convert liabilities, cuts and the root using $(L-c_0)/\sqrt{\sigma^2}$ before comparing them with fitted quantities. A simulator may also use `sigma2=0` for deterministic evolution, but that case cannot be standardized by this transformation.

The default priors are a root liability $\operatorname{Normal}(0,2^2)$ and independent $\log(\mathrm{gap})\sim\operatorname{Normal}(0,1)$. Thus the default gap prior has median one and a substantial right tail. These are assumptions in identified liability units, not information supplied by the categories. The fit records their values and version so that they remain inspectable.

The root prior is a distribution over a continuous liability. Its category probabilities follow from where the cuts divide that distribution; it does not specify equal probabilities for all categories. For example, the default centered Normal prior puts half its mass below the fixed first cut at zero. In a three-category model, the other half is divided between the middle and upper categories according to the second cut.


```python
fit = tree.pcm.fit_discrete_threshold_mcmc(
    observed.iloc[::-1], nstates=3, state_names=state_names,
    nchains=4, nsteps=12000, burnin=3000, thin=1, seed=923,
)
fit
```




    PCMDiscreteThresholdMCMCFitResult(nstates=3, nobs=28, complete=True, converged=True)



## Check the chains before interpreting estimates

`nsteps` counts all sweeps, including `burnin`. The example retains 9,000 draws from each of four independent chains. `thin=1` saves every post-burnin sweep; thinning reduces storage, but does not make the underlying computation more efficient or replace a mixing check.

There are two separate outcomes. **`complete`** means all requested sweeps finished. **`converged`** additionally requires the implementation's sampling checks to pass for every nonfixed unique liability, cut and log gap: rank-normalized split/folded R-hat at most 1.01 and bulk/tail effective sample sizes at least 400. These are useful checks, not proof that the chains have explored the whole posterior. Trace plots can reveal drift or separation that a rounded summary hides. [Vehtari et al. (2021)](#references) develops the rank-normalized diagnostics.

The summary's `sd` describes posterior uncertainty in a quantity. `mcse_mean` describes numerical uncertainty in its estimated posterior mean due to finite correlated sampling. Longer adequate sampling can reduce the latter; it need not reduce the former.

`root_liability` describes the root's position on the identified scale. `threshold[1]` locates the middle/high boundary; because the first cut is zero, it is also the positive gap. `log_gap[0]` is a log coordinate for that same gap, not an additional biological parameter. A larger gap broadens the middle interval; it is not a category-transition rate.

In this realization the posterior mean of the second cut is about 1.45, compared with its generating value 0.9, and its 95% interval is approximately 0.83–2.22. Only two tips have the high category. The fit retains considerable uncertainty about that boundary; this single difference from the generating value is not, by itself, a bias study.


```python
fit.parameter_summary[
    ["mean", "sd", "lower", "upper", "rhat", "ess_bulk", "ess_tail", "mcse_mean", "status"]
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
      <th>mean</th>
      <th>sd</th>
      <th>lower</th>
      <th>upper</th>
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
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root_liability</th>
      <td>0.328438</td>
      <td>0.586975</td>
      <td>-0.809990</td>
      <td>1.486445</td>
      <td>1.000971</td>
      <td>3490.387627</td>
      <td>9462.96292</td>
      <td>0.009938</td>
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
      <td>NaN</td>
      <td>0.000000</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.454396</td>
      <td>0.357833</td>
      <td>0.826284</td>
      <td>2.221599</td>
      <td>1.002266</td>
      <td>1721.259482</td>
      <td>3310.61129</td>
      <td>0.008630</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.343723</td>
      <td>0.251584</td>
      <td>-0.190816</td>
      <td>0.798227</td>
      <td>1.002266</td>
      <td>1721.259482</td>
      <td>3310.61129</td>
      <td>0.006043</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Plot a subset only for legibility; all retained draws remain in the fit.
chain_colors = ["darkcyan", "salmon", "steelblue", "goldenrod"]
canvas = toyplot.Canvas(width=820, height=470)
for bounds, draws, title in [
    ((65, 755, 45, 185), fit.root_draws, "Root liability"),
    ((65, 755, 250, 390), fit.threshold_draws[:, :, 1], "Second cut (the positive gap)"),
]:
    axes = canvas.cartesian(bounds=bounds, xlabel="MCMC sweep", ylabel=title)
    for chain, color in enumerate(chain_colors):
        axes.plot(fit.sample_steps[::30], draws[chain, ::30], color=color, opacity=0.7);
```


<div class="toyplot" id="t59686cc9d7b648219f779992261ccba8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="470.0px" viewBox="0 0 820.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t70b6cf52d3a343999b294c0e4aebbdca"><g class="toyplot-coordinates-Cartesian" id="taf5e3ca3a88f41efa3951755c66dc813"><clipPath id="t2487872e16444b389e68d8a0b18531cd"><rect x="55.0" y="35.0" width="710.0" height="160.0"></rect></clipPath><g clip-path="url(#t2487872e16444b389e68d8a0b18531cd)"><g class="toyplot-mark-Plot" style="fill:none" id="tcdbc81fc62524fccb4d3fff4a8f14ff5"><g class="toyplot-Series"><path d="M 65.07666666666667 104.08296345384105 L 67.37666666666667 136.7904233548443 L 69.67666666666666 112.91490662879828 L 71.97666666666667 106.17163665709181 L 74.27666666666667 106.9452456369718 L 76.57666666666667 124.25241060058721 L 78.87666666666667 136.22464040683076 L 81.17666666666666 107.46575720558133 L 83.47666666666666 126.55551483573893 L 85.77666666666667 122.69193131427096 L 88.07666666666667 103.3887499252383 L 90.37666666666667 97.0701753327736 L 92.67666666666668 93.99195708645809 L 94.97666666666666 130.82654964915582 L 97.27666666666667 161.48510286648317 L 99.57666666666667 146.63766185022217 L 101.87666666666667 100.47667139002198 L 104.17666666666668 111.20470721179831 L 106.47666666666666 136.44330420869326 L 108.77666666666667 136.87575464948168 L 111.07666666666667 113.52539992436003 L 113.37666666666667 88.83256909841646 L 115.67666666666668 132.43600587306275 L 117.97666666666666 127.08716159592039 L 120.27666666666667 127.92380001862813 L 122.57666666666667 98.25477162019911 L 124.87666666666667 118.13881874294776 L 127.17666666666668 106.53038535339459 L 129.47666666666666 113.19251420902528 L 131.77666666666667 119.58717922835282 L 134.07666666666665 94.08315163489223 L 136.37666666666667 53.38700503490615 L 138.67666666666668 139.9422371414133 L 140.97666666666666 105.44362581606406 L 143.27666666666667 120.63758462644941 L 145.57666666666665 99.29699934811126 L 147.87666666666667 125.08134911445795 L 150.17666666666668 103.8534850584657 L 152.47666666666666 134.76339471268005 L 154.77666666666667 160.66529625909058 L 157.07666666666668 113.47321634727066 L 159.37666666666667 98.84560185953302 L 161.67666666666668 92.58282477054917 L 163.9766666666667 122.21140233071043 L 166.27666666666667 130.2051760419783 L 168.57666666666668 146.8403849754793 L 170.87666666666667 133.81149286877513 L 173.17666666666665 116.02094860489171 L 175.47666666666666 130.19913315739052 L 177.77666666666667 114.75134640478743 L 180.07666666666665 130.92183643894793 L 182.37666666666667 138.99276771792765 L 184.67666666666668 113.21170117024677 L 186.9766666666667 117.59058881709068 L 189.27666666666667 74.48311369993388 L 191.57666666666668 115.89363563663554 L 193.87666666666667 89.79083258003475 L 196.17666666666668 120.0973725710793 L 198.47666666666666 104.95120945968651 L 200.77666666666667 92.57976419482486 L 203.07666666666665 131.0083067181618 L 205.37666666666667 125.9461758076571 L 207.67666666666668 110.59905772841557 L 209.97666666666666 116.16601925555378 L 212.27666666666664 64.03898274902063 L 214.57666666666665 114.97649036576888 L 216.87666666666667 91.66943710987246 L 219.17666666666668 87.13052175532019 L 221.47666666666666 73.43470142459859 L 223.77666666666664 113.18311544207391 L 226.07666666666668 80.53024103386456 L 228.37666666666667 138.23402787974848 L 230.67666666666668 128.67275082786634 L 232.97666666666666 125.5614683457839 L 235.27666666666667 106.76683386443833 L 237.57666666666668 94.41835332776603 L 239.8766666666667 129.9327751672446 L 242.17666666666665 102.35135936024905 L 244.47666666666666 98.48388164003424 L 246.77666666666664 101.51354437491194 L 249.07666666666665 88.22038460076817 L 251.37666666666667 145.08785712277734 L 253.67666666666668 109.66081901327377 L 255.9766666666667 95.41076063776472 L 258.27666666666664 102.40035878460489 L 260.5766666666667 95.1983854743679 L 262.87666666666667 142.4498776222328 L 265.1766666666666 127.81606083386436 L 267.4766666666667 128.14564746825994 L 269.77666666666664 97.32234233957055 L 272.07666666666665 126.06031787096414 L 274.37666666666667 112.28421904236876 L 276.6766666666667 90.8895851062043 L 278.9766666666667 127.57916711580259 L 281.2766666666667 108.24676001371202 L 283.57666666666665 123.27980645675424 L 285.87666666666667 113.03404212579518 L 288.1766666666667 111.46432591137238 L 290.4766666666667 91.17189443785698 L 292.7766666666667 94.595172471277 L 295.07666666666665 88.34900141610356 L 297.37666666666667 122.4555270797937 L 299.6766666666667 135.86038943281483 L 301.9766666666667 92.45496782768176 L 304.2766666666667 114.96490705670746 L 306.57666666666665 108.96903545153393 L 308.87666666666667 111.3794997450388 L 311.17666666666673 103.05652150701519 L 313.47666666666663 91.26553314440321 L 315.7766666666667 80.36006048450876 L 318.07666666666665 111.27648543031887 L 320.37666666666667 140.44849468937682 L 322.6766666666667 107.99432577491865 L 324.9766666666667 89.90765976386746 L 327.27666666666664 84.65930249359394 L 329.57666666666665 97.47487729181397 L 331.87666666666667 86.74969646350507 L 334.1766666666667 111.35326211399358 L 336.4766666666667 117.55529040326905 L 338.7766666666667 94.7624960731747 L 341.07666666666665 116.30972224041545 L 343.37666666666667 107.91877370142232 L 345.6766666666667 124.81122504179379 L 347.97666666666663 135.00337354006788 L 350.2766666666667 121.12538205584423 L 352.57666666666665 117.77266196391213 L 354.87666666666667 137.95671152162757 L 357.1766666666667 100.63646742709045 L 359.4766666666667 106.4582650286288 L 361.77666666666664 133.53564806242403 L 364.0766666666667 100.98039467566433 L 366.37666666666667 132.45183129431774 L 368.6766666666667 109.86719462774099 L 370.9766666666667 115.36720297712854 L 373.27666666666664 96.41117049128864 L 375.5766666666667 82.25653920579573 L 377.87666666666667 91.03039355260087 L 380.1766666666667 120.95672053309022 L 382.4766666666667 110.3700139703283 L 384.7766666666667 109.20217755536851 L 387.07666666666665 76.66521269600125 L 389.37666666666667 97.6528517570439 L 391.6766666666667 127.57989536895408 L 393.9766666666667 111.33949203483158 L 396.27666666666664 116.29361908298236 L 398.57666666666665 118.73577882956539 L 400.87666666666667 129.96278383770746 L 403.1766666666667 105.13757110759636 L 405.4766666666667 75.02379329894083 L 407.77666666666664 114.09619833674554 L 410.07666666666665 83.56958984031579 L 412.37666666666667 124.18038614874945 L 414.6766666666667 117.08008677912069 L 416.97666666666663 139.65513157994855 L 419.2766666666667 110.25766775249245 L 421.57666666666665 108.81342236590297 L 423.87666666666667 101.9168900443396 L 426.1766666666667 94.29185638846917 L 428.4766666666667 135.64103811529708 L 430.77666666666664 109.0024118175778 L 433.0766666666667 143.49387808714616 L 435.37666666666667 121.61022968738664 L 437.6766666666667 136.5369625610538 L 439.9766666666667 128.41725435100747 L 442.2766666666667 134.48729139568482 L 444.5766666666667 124.48313305850306 L 446.8766666666666 99.43812905409727 L 449.17666666666673 97.70868090766287 L 451.4766666666667 107.02341203688738 L 453.77666666666664 174.67275538128595 L 456.0766666666667 152.36146497732904 L 458.37666666666667 88.06835931956655 L 460.6766666666666 114.43411394320599 L 462.97666666666663 114.26989565536398 L 465.27666666666664 144.63759899592156 L 467.57666666666665 109.52542660355178 L 469.87666666666667 133.22362638654775 L 472.1766666666667 121.26887939888023 L 474.4766666666667 127.1069034229327 L 476.77666666666664 88.2503469907268 L 479.0766666666667 125.11179170685324 L 481.37666666666667 133.67571847505968 L 483.6766666666667 106.00476608578494 L 485.9766666666667 105.82058589373432 L 488.2766666666667 117.52590159648163 L 490.57666666666665 103.83750905215155 L 492.87666666666667 114.21650182749909 L 495.1766666666667 139.90068794605864 L 497.4766666666667 127.1075960435403 L 499.7766666666666 104.93906035394264 L 502.0766666666667 133.4316830562107 L 504.37666666666667 100.26166011320436 L 506.6766666666666 71.49855020551325 L 508.9766666666667 109.08073073698748 L 511.2766666666667 126.39932566658229 L 513.5766666666666 110.76559600956689 L 515.8766666666668 111.12001362602982 L 518.1766666666666 103.72871551767625 L 520.4766666666667 116.9820637814132 L 522.7766666666666 104.70135751708207 L 525.0766666666667 90.73840208942725 L 527.3766666666667 131.0755360474152 L 529.6766666666666 102.86677877750317 L 531.9766666666667 104.03607183922705 L 534.2766666666668 138.88926208693775 L 536.5766666666666 135.96049859006064 L 538.8766666666667 140.99808321081474 L 541.1766666666666 168.38138990953328 L 543.4766666666667 85.3548195685316 L 545.7766666666668 132.25495046476746 L 548.0766666666666 121.87716368532392 L 550.3766666666667 136.56397972215683 L 552.6766666666666 117.55256332433261 L 554.9766666666667 93.79787088679814 L 557.2766666666666 122.22619186235907 L 559.5766666666667 112.3291454314022 L 561.8766666666667 102.50536211931033 L 564.1766666666666 133.94705492803135 L 566.4766666666666 105.20874765075656 L 568.7766666666668 109.50290305217518 L 571.0766666666667 106.6197511392887 L 573.3766666666667 89.74646241777782 L 575.6766666666666 80.36041169510949 L 577.9766666666667 101.65541884842 L 580.2766666666666 104.08689744135233 L 582.5766666666666 114.66714153435383 L 584.8766666666668 116.72739257340713 L 587.1766666666667 123.90077098831557 L 589.4766666666666 104.98829112355874 L 591.7766666666666 98.73191317982048 L 594.0766666666667 106.35995849734358 L 596.3766666666667 122.11683673466892 L 598.6766666666667 110.95160075517884 L 600.9766666666666 95.85885366670863 L 603.2766666666666 111.9384265411631 L 605.5766666666667 115.38883922827779 L 607.8766666666667 97.47602718339846 L 610.1766666666666 129.4386954089074 L 612.4766666666667 119.52762661648555 L 614.7766666666666 119.26518000097954 L 617.0766666666666 117.3236485258275 L 619.3766666666667 99.01554741614072 L 621.6766666666667 125.71851692509595 L 623.9766666666667 101.06583773904292 L 626.2766666666666 104.95658626928865 L 628.5766666666667 107.83672746084807 L 630.8766666666667 136.97597213712802 L 633.1766666666666 107.53925185036674 L 635.4766666666666 75.973362867684 L 637.7766666666668 133.80701241398708 L 640.0766666666667 142.64259540823926 L 642.3766666666666 115.51729490371217 L 644.6766666666666 116.96814437782844 L 646.9766666666667 118.83280234665328 L 649.2766666666666 117.69191396522885 L 651.5766666666667 127.8520601463446 L 653.8766666666668 96.24970886833968 L 656.1766666666666 118.3003208883433 L 658.4766666666667 140.87523702598116 L 660.7766666666666 118.98115680803878 L 663.0766666666667 106.9192857506155 L 665.3766666666667 84.43225960347432 L 667.6766666666666 119.47915927607343 L 669.9766666666666 131.4143529198083 L 672.2766666666666 109.7867139796788 L 674.5766666666667 82.49539396384854 L 676.8766666666667 99.38021845187582 L 679.1766666666667 94.42243811528758 L 681.4766666666667 101.97816220594875 L 683.7766666666666 127.89518212001357 L 686.0766666666666 73.05083750013016 L 688.3766666666668 92.2727129655895 L 690.6766666666667 133.98348156925977 L 692.9766666666667 96.24990903990323 L 695.2766666666666 138.80682952107696 L 697.5766666666667 129.6888912164432 L 699.8766666666667 141.95911457175066 L 702.1766666666666 110.1734177558015 L 704.4766666666667 134.07207461214645 L 706.7766666666668 111.0568560806869 L 709.0766666666666 112.26165709914083 L 711.3766666666667 102.14148090034787 L 713.6766666666666 104.45804895544883 L 715.9766666666667 119.39421056461413 L 718.2766666666668 112.48046095271103 L 720.5766666666666 122.01774253835794 L 722.8766666666667 81.31488916013173 L 725.1766666666666 91.33390541058557 L 727.4766666666667 84.32552001070232 L 729.7766666666666 128.08231088077508 L 732.0766666666667 106.40825617341469 L 734.3766666666667 121.2952915772076 L 736.6766666666666 128.57338297299123 L 738.9766666666666 98.21403888043747 L 741.2766666666668 101.2778575828334 L 743.5766666666667 95.55581984967091 L 745.8766666666667 135.9651034343804 L 748.1766666666666 140.48439037066103 L 750.4766666666667 67.03023994696083 L 752.7766666666666 114.44606676523813" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t918155bac585484dac8473bf57b2bade"><g class="toyplot-Series"><path d="M 65.07666666666667 114.83071697100613 L 67.37666666666667 114.49662866547625 L 69.67666666666666 115.49387912038824 L 71.97666666666667 122.61212699538746 L 74.27666666666667 96.82937698166555 L 76.57666666666667 106.70219020711075 L 78.87666666666667 140.9084040008255 L 81.17666666666666 119.95199945098858 L 83.47666666666666 118.58261406720476 L 85.77666666666667 114.81281635545612 L 88.07666666666667 133.24595848093594 L 90.37666666666667 112.8659163192282 L 92.67666666666668 103.0816063437652 L 94.97666666666666 137.4561601132806 L 97.27666666666667 113.50672896472216 L 99.57666666666667 98.70500995446861 L 101.87666666666667 111.73130198983733 L 104.17666666666668 146.00985235456952 L 106.47666666666666 139.88908348895097 L 108.77666666666667 102.04795798826257 L 111.07666666666667 153.41557826653133 L 113.37666666666667 128.58859237272512 L 115.67666666666668 99.82471170012057 L 117.97666666666666 103.06522556416051 L 120.27666666666667 156.97986710373866 L 122.57666666666667 124.8440868854012 L 124.87666666666667 151.111269262239 L 127.17666666666668 95.41812880812691 L 129.47666666666666 121.39464375399945 L 131.77666666666667 111.57990480988413 L 134.07666666666665 67.55609151296383 L 136.37666666666667 117.70370966137777 L 138.67666666666668 86.45646099031187 L 140.97666666666666 99.1086841592491 L 143.27666666666667 74.63338135846976 L 145.57666666666665 127.55861366815873 L 147.87666666666667 115.83603241912772 L 150.17666666666668 107.30442645419024 L 152.47666666666666 129.7595209074381 L 154.77666666666667 94.46941531870311 L 157.07666666666668 93.5573592952532 L 159.37666666666667 88.51768551451902 L 161.67666666666668 101.85854487990756 L 163.9766666666667 114.49129753619904 L 166.27666666666667 102.9376404548939 L 168.57666666666668 126.54839908128436 L 170.87666666666667 101.12012492246946 L 173.17666666666665 106.01895277188689 L 175.47666666666666 114.91875725973074 L 177.77666666666667 108.36886445544661 L 180.07666666666665 118.4891775494381 L 182.37666666666667 76.42605381517737 L 184.67666666666668 116.96762595847449 L 186.9766666666667 98.42353469041704 L 189.27666666666667 122.86808789438858 L 191.57666666666668 138.51614857409007 L 193.87666666666667 100.19669583676702 L 196.17666666666668 127.89178020886868 L 198.47666666666666 101.89452043927398 L 200.77666666666667 93.98436990394961 L 203.07666666666665 107.34775642728388 L 205.37666666666667 101.99829521232343 L 207.67666666666668 106.9381366185508 L 209.97666666666666 95.8000812683357 L 212.27666666666664 115.354172331716 L 214.57666666666665 102.53705535215146 L 216.87666666666667 88.31501335210143 L 219.17666666666668 109.00652541537531 L 221.47666666666666 129.6827902975973 L 223.77666666666664 111.0574406801326 L 226.07666666666668 130.33706784767304 L 228.37666666666667 136.9774503861632 L 230.67666666666668 118.70152881833312 L 232.97666666666666 139.25212028188366 L 235.27666666666667 90.60003659345121 L 237.57666666666668 79.20427385036203 L 239.8766666666667 95.53591770685816 L 242.17666666666665 107.25322743988494 L 244.47666666666666 88.22750348619023 L 246.77666666666664 95.93936254952806 L 249.07666666666665 79.22729395735834 L 251.37666666666667 89.74585879340603 L 253.67666666666668 130.76999786243624 L 255.9766666666667 107.33685509208183 L 258.27666666666664 103.17466249144542 L 260.5766666666667 102.8504285248307 L 262.87666666666667 88.93023364780026 L 265.1766666666666 91.07886773102594 L 267.4766666666667 119.08039031539899 L 269.77666666666664 59.48349974144376 L 272.07666666666665 105.14301836039965 L 274.37666666666667 130.62520653706503 L 276.6766666666667 120.4884583722529 L 278.9766666666667 112.71140622365914 L 281.2766666666667 95.34447122523326 L 283.57666666666665 88.53700599192815 L 285.87666666666667 104.77636946376884 L 288.1766666666667 122.21376830998796 L 290.4766666666667 73.60265605916811 L 292.7766666666667 134.36824457086877 L 295.07666666666665 133.19987751260365 L 297.37666666666667 110.4718511069033 L 299.6766666666667 89.29344502134214 L 301.9766666666667 105.9368154586207 L 304.2766666666667 116.919360835876 L 306.57666666666665 160.0737555718395 L 308.87666666666667 148.11783330183798 L 311.17666666666673 122.3754572941952 L 313.47666666666663 65.17574052583466 L 315.7766666666667 120.2942723626675 L 318.07666666666665 89.62020502571104 L 320.37666666666667 108.36736447221304 L 322.6766666666667 142.8691351195501 L 324.9766666666667 153.83387211170523 L 327.27666666666664 74.80785715239364 L 329.57666666666665 122.18529240174988 L 331.87666666666667 95.74625000836835 L 334.1766666666667 99.41929286592978 L 336.4766666666667 148.93268729242322 L 338.7766666666667 112.16478308080747 L 341.07666666666665 105.10321502773056 L 343.37666666666667 127.77660618233588 L 345.6766666666667 88.934692383065 L 347.97666666666663 135.81301322282556 L 350.2766666666667 114.34962837391 L 352.57666666666665 120.39101076720996 L 354.87666666666667 93.5512824999725 L 357.1766666666667 131.50529810669306 L 359.4766666666667 132.27924413758896 L 361.77666666666664 121.79442981654091 L 364.0766666666667 130.06536785174026 L 366.37666666666667 123.59226278960931 L 368.6766666666667 45.0 L 370.9766666666667 97.0354373787533 L 373.27666666666664 133.96677771353848 L 375.5766666666667 135.4185267180006 L 377.87666666666667 124.0870276931116 L 380.1766666666667 129.18114739903942 L 382.4766666666667 110.32292886476577 L 384.7766666666667 91.13408042807725 L 387.07666666666665 123.71363100934336 L 389.37666666666667 108.23766904619302 L 391.6766666666667 128.99557223506108 L 393.9766666666667 84.5220387061764 L 396.27666666666664 102.53160175611275 L 398.57666666666665 102.89822122644325 L 400.87666666666667 104.11738548561391 L 403.1766666666667 118.87699381964264 L 405.4766666666667 121.40163578275366 L 407.77666666666664 95.90000042337525 L 410.07666666666665 83.87845461134128 L 412.37666666666667 92.18816486913386 L 414.6766666666667 113.96098459440194 L 416.97666666666663 95.900698925121 L 419.2766666666667 126.88040060081617 L 421.57666666666665 103.66894762335124 L 423.87666666666667 111.5959028132841 L 426.1766666666667 141.38298114361527 L 428.4766666666667 138.55849291608823 L 430.77666666666664 93.41297099006171 L 433.0766666666667 125.94074793675702 L 435.37666666666667 119.38164002904432 L 437.6766666666667 123.79846780648109 L 439.9766666666667 126.42635485846054 L 442.2766666666667 108.85486770101217 L 444.5766666666667 115.7406532006097 L 446.8766666666666 94.37645191645929 L 449.17666666666673 114.0283106162137 L 451.4766666666667 82.57489976311408 L 453.77666666666664 87.60161720067143 L 456.0766666666667 88.46058347744018 L 458.37666666666667 118.34038085331183 L 460.6766666666666 86.821814158266 L 462.97666666666663 86.30313198304532 L 465.27666666666664 110.70941370991868 L 467.57666666666665 95.38141512190822 L 469.87666666666667 84.27083457214547 L 472.1766666666667 120.47193316200634 L 474.4766666666667 110.86882316619833 L 476.77666666666664 104.97510574506805 L 479.0766666666667 104.39501196843855 L 481.37666666666667 114.54183276833434 L 483.6766666666667 78.90119867785835 L 485.9766666666667 78.34560610333442 L 488.2766666666667 93.78123441984789 L 490.57666666666665 104.2813020223767 L 492.87666666666667 111.08775555637354 L 495.1766666666667 121.7222021441685 L 497.4766666666667 105.06341727286568 L 499.7766666666666 150.09337929235278 L 502.0766666666667 139.99078047691137 L 504.37666666666667 64.30199439431401 L 506.6766666666666 141.77307159767935 L 508.9766666666667 106.42791564162057 L 511.2766666666667 95.20200254149711 L 513.5766666666666 93.58872332506388 L 515.8766666666668 115.0304051827035 L 518.1766666666666 99.89359192889412 L 520.4766666666667 117.8008909353062 L 522.7766666666666 109.01287445467541 L 525.0766666666667 123.42245441725709 L 527.3766666666667 135.6095974166611 L 529.6766666666666 98.37420516769248 L 531.9766666666667 90.27941205286362 L 534.2766666666668 100.31303630262519 L 536.5766666666666 117.95718411621439 L 538.8766666666667 118.94057354980976 L 541.1766666666666 116.69373747601034 L 543.4766666666667 104.51454945304451 L 545.7766666666668 118.54090857110918 L 548.0766666666666 136.72761639460677 L 550.3766666666667 125.93728264515975 L 552.6766666666666 61.6539303686986 L 554.9766666666667 87.32844237012273 L 557.2766666666666 137.09154471972371 L 559.5766666666667 114.67956784946543 L 561.8766666666667 120.95557564163965 L 564.1766666666666 106.92023904765435 L 566.4766666666666 170.79419189019697 L 568.7766666666668 119.85510159218873 L 571.0766666666667 107.4531465828698 L 573.3766666666667 85.23893215199703 L 575.6766666666666 69.22767067444207 L 577.9766666666667 113.95846295097603 L 580.2766666666666 124.13816072896576 L 582.5766666666666 112.33984459481493 L 584.8766666666668 108.75381304567692 L 587.1766666666667 124.582416208044 L 589.4766666666666 111.29313858339181 L 591.7766666666666 125.22420779003926 L 594.0766666666667 139.975100195637 L 596.3766666666667 120.2595951564798 L 598.6766666666667 100.70898474525497 L 600.9766666666666 117.97008173358367 L 603.2766666666666 99.55336819852967 L 605.5766666666667 74.80744477207654 L 607.8766666666667 110.72552545932453 L 610.1766666666666 102.1471042196925 L 612.4766666666667 100.61350758939903 L 614.7766666666666 119.7559541013614 L 617.0766666666666 88.46952226430913 L 619.3766666666667 115.01436394029619 L 621.6766666666667 122.8565862446336 L 623.9766666666667 140.22185030381922 L 626.2766666666666 93.49112706762524 L 628.5766666666667 88.84537222768604 L 630.8766666666667 118.33772894228659 L 633.1766666666666 120.14567624944796 L 635.4766666666666 89.8305787645205 L 637.7766666666668 98.31855578838851 L 640.0766666666667 126.5864755213089 L 642.3766666666666 118.00166412154601 L 644.6766666666666 61.09099873213685 L 646.9766666666667 99.26159821033659 L 649.2766666666666 93.82165697426589 L 651.5766666666667 139.56589059915154 L 653.8766666666668 109.63929605269655 L 656.1766666666666 114.60481522523938 L 658.4766666666667 113.26039230812341 L 660.7766666666666 90.43845035346234 L 663.0766666666667 112.07339729026917 L 665.3766666666667 109.87573724873913 L 667.6766666666666 120.17285052982575 L 669.9766666666666 128.66776295610154 L 672.2766666666666 90.99720156583074 L 674.5766666666667 115.25721880511061 L 676.8766666666667 109.8947101878166 L 679.1766666666667 98.61499497755872 L 681.4766666666667 75.00282785095351 L 683.7766666666666 173.74162430139663 L 686.0766666666666 86.9041609012458 L 688.3766666666668 106.8115041573867 L 690.6766666666667 122.2305663452072 L 692.9766666666667 119.90696450880323 L 695.2766666666666 93.98223957787084 L 697.5766666666667 121.42919254672532 L 699.8766666666667 116.81240083469126 L 702.1766666666666 125.0054201094975 L 704.4766666666667 129.9567885269219 L 706.7766666666668 136.65148267571598 L 709.0766666666666 78.96855695331533 L 711.3766666666667 108.82945029313767 L 713.6766666666666 116.46427818224353 L 715.9766666666667 136.60350534702624 L 718.2766666666668 95.77272329655965 L 720.5766666666666 126.94660986665018 L 722.8766666666667 120.24973543135718 L 725.1766666666666 85.15057714354555 L 727.4766666666667 122.56862145836371 L 729.7766666666666 81.47837845964253 L 732.0766666666667 90.21902403886347 L 734.3766666666667 115.17636731047193 L 736.6766666666666 116.57388710885301 L 738.9766666666666 129.58814946709447 L 741.2766666666668 110.22396100054091 L 743.5766666666667 95.10524104081782 L 745.8766666666667 143.7831209985216 L 748.1766666666666 121.07828681570322 L 750.4766666666667 117.27851659451639 L 752.7766666666666 131.02154235029542" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t94d4b1abd41d4409b59f66ff48eb03f6"><g class="toyplot-Series"><path d="M 65.07666666666667 93.63275789695447 L 67.37666666666667 72.94925702037915 L 69.67666666666666 95.87291900083065 L 71.97666666666667 106.64196160819657 L 74.27666666666667 96.01283924152882 L 76.57666666666667 97.23112587987225 L 78.87666666666667 123.78609745912885 L 81.17666666666666 74.49526042331067 L 83.47666666666666 101.41748395938424 L 85.77666666666667 99.05247382288506 L 88.07666666666667 89.04010344476396 L 90.37666666666667 112.74223374881029 L 92.67666666666668 114.4399227145358 L 94.97666666666666 104.15845474872961 L 97.27666666666667 124.66534107996748 L 99.57666666666667 100.09695741916204 L 101.87666666666667 126.23135628564305 L 104.17666666666668 137.18804338048218 L 106.47666666666666 109.1198154599072 L 108.77666666666667 82.78760264476134 L 111.07666666666667 102.1732483045939 L 113.37666666666667 90.17104229691884 L 115.67666666666668 114.18591542121327 L 117.97666666666666 110.82800077129399 L 120.27666666666667 106.67480256051316 L 122.57666666666667 102.50643366825857 L 124.87666666666667 108.00462227496813 L 127.17666666666668 124.000363855872 L 129.47666666666666 125.75486128423975 L 131.77666666666667 97.81861087815402 L 134.07666666666665 126.41181231798424 L 136.37666666666667 100.15831171056286 L 138.67666666666668 102.25223058268404 L 140.97666666666666 147.15356875652617 L 143.27666666666667 99.46491284575272 L 145.57666666666665 105.16661483418683 L 147.87666666666667 155.79567344030002 L 150.17666666666668 121.09742687088567 L 152.47666666666666 104.77317770027048 L 154.77666666666667 109.92957727804713 L 157.07666666666668 107.36512101943377 L 159.37666666666667 91.6841087421639 L 161.67666666666668 123.33476441240119 L 163.9766666666667 124.46865823251373 L 166.27666666666667 97.41695429549884 L 168.57666666666668 84.83742620562677 L 170.87666666666667 124.789121966739 L 173.17666666666665 114.36363121639835 L 175.47666666666666 105.271926107441 L 177.77666666666667 65.9670143680924 L 180.07666666666665 107.06587423357009 L 182.37666666666667 110.12553747714907 L 184.67666666666668 122.858797184241 L 186.9766666666667 96.36531649102675 L 189.27666666666667 101.7174735575382 L 191.57666666666668 126.31115719168616 L 193.87666666666667 121.70621422090497 L 196.17666666666668 124.76216662736323 L 198.47666666666666 98.97005467378574 L 200.77666666666667 102.9821394002471 L 203.07666666666665 91.68096545597056 L 205.37666666666667 76.88430359016093 L 207.67666666666668 128.32364543463578 L 209.97666666666666 154.8545933205687 L 212.27666666666664 99.66264239856864 L 214.57666666666665 90.38542875728893 L 216.87666666666667 109.19089810318539 L 219.17666666666668 145.39152434663168 L 221.47666666666666 110.1435855693301 L 223.77666666666664 79.85999202048852 L 226.07666666666668 124.19840202069521 L 228.37666666666667 123.02847347652093 L 230.67666666666668 138.54823532470775 L 232.97666666666666 96.1784026770934 L 235.27666666666667 107.73254514420567 L 237.57666666666668 118.41244971616541 L 239.8766666666667 96.0920623844011 L 242.17666666666665 123.46596270642394 L 244.47666666666666 115.25914814684849 L 246.77666666666664 140.69299490096893 L 249.07666666666665 122.21274132147471 L 251.37666666666667 122.89619835509991 L 253.67666666666668 145.52546466503483 L 255.9766666666667 135.72894206524253 L 258.27666666666664 95.24762572869042 L 260.5766666666667 100.67098496199198 L 262.87666666666667 101.72680738950223 L 265.1766666666666 93.92770582395626 L 267.4766666666667 121.80506595624466 L 269.77666666666664 125.9175058494132 L 272.07666666666665 118.16022385226451 L 274.37666666666667 91.50398933576984 L 276.6766666666667 68.37498142103627 L 278.9766666666667 87.20114757225868 L 281.2766666666667 106.6304439220354 L 283.57666666666665 99.747956155662 L 285.87666666666667 142.16415266192067 L 288.1766666666667 107.08277582004743 L 290.4766666666667 99.28105052906417 L 292.7766666666667 70.00279785359396 L 295.07666666666665 97.38040433820893 L 297.37666666666667 107.42999970047632 L 299.6766666666667 117.52274312789314 L 301.9766666666667 128.0942908328526 L 304.2766666666667 112.25740317565754 L 306.57666666666665 143.0926593454937 L 308.87666666666667 129.3155030670673 L 311.17666666666673 121.23887810121359 L 313.47666666666663 122.69191461609961 L 315.7766666666667 103.66158035187908 L 318.07666666666665 98.10618336982462 L 320.37666666666667 119.3876356038042 L 322.6766666666667 132.9033467229003 L 324.9766666666667 89.54097039397875 L 327.27666666666664 123.36352493507547 L 329.57666666666665 103.78188977502418 L 331.87666666666667 112.84029408178361 L 334.1766666666667 135.02013333810547 L 336.4766666666667 111.46539971654718 L 338.7766666666667 109.37271473404809 L 341.07666666666665 91.44201518904819 L 343.37666666666667 96.90892268523362 L 345.6766666666667 118.55200883059537 L 347.97666666666663 101.91397644816666 L 350.2766666666667 120.77019105282933 L 352.57666666666665 110.4529503264456 L 354.87666666666667 127.59214281778894 L 357.1766666666667 121.12771748210578 L 359.4766666666667 144.3353532113194 L 361.77666666666664 99.88546026632643 L 364.0766666666667 119.24254225360114 L 366.37666666666667 84.90037753195728 L 368.6766666666667 97.64528677700643 L 370.9766666666667 142.68747474902509 L 373.27666666666664 101.09512674073511 L 375.5766666666667 124.78151387041996 L 377.87666666666667 123.06147308056565 L 380.1766666666667 85.04339942278963 L 382.4766666666667 115.00586851135623 L 384.7766666666667 74.65913696851877 L 387.07666666666665 107.97063861823588 L 389.37666666666667 120.81524495171683 L 391.6766666666667 107.38952003389056 L 393.9766666666667 117.84751620541016 L 396.27666666666664 127.60322220169574 L 398.57666666666665 123.85300208058652 L 400.87666666666667 108.84015781960824 L 403.1766666666667 78.44158348274821 L 405.4766666666667 98.40673838306623 L 407.77666666666664 135.04660441183864 L 410.07666666666665 108.62635441714177 L 412.37666666666667 106.93929812160128 L 414.6766666666667 96.61765536194068 L 416.97666666666663 89.05577366337293 L 419.2766666666667 81.37935699889678 L 421.57666666666665 99.68642813311392 L 423.87666666666667 96.60093438626639 L 426.1766666666667 119.7972538546476 L 428.4766666666667 99.48219741373349 L 430.77666666666664 102.86807623728401 L 433.0766666666667 100.0180856853844 L 435.37666666666667 117.95283732771384 L 437.6766666666667 130.8216507275878 L 439.9766666666667 121.18346686968516 L 442.2766666666667 89.64042414133601 L 444.5766666666667 111.78777080582901 L 446.8766666666666 98.31160471502473 L 449.17666666666673 110.46403580270831 L 451.4766666666667 80.49065880900758 L 453.77666666666664 108.60206472976388 L 456.0766666666667 114.70489523013796 L 458.37666666666667 85.13057058497265 L 460.6766666666666 108.06996868951038 L 462.97666666666663 88.58342595089721 L 465.27666666666664 134.66383291267502 L 467.57666666666665 85.52262679133361 L 469.87666666666667 99.34646136863157 L 472.1766666666667 131.49220596339848 L 474.4766666666667 115.48587767430583 L 476.77666666666664 126.74018644226989 L 479.0766666666667 143.02083332659308 L 481.37666666666667 90.15543299772685 L 483.6766666666667 132.41452542108863 L 485.9766666666667 83.73990305150109 L 488.2766666666667 113.48339306637284 L 490.57666666666665 130.15231354518164 L 492.87666666666667 141.46576277139832 L 495.1766666666667 123.14639805665152 L 497.4766666666667 106.80032576606493 L 499.7766666666666 124.63404345554954 L 502.0766666666667 117.6521998305539 L 504.37666666666667 106.27830052415223 L 506.6766666666666 122.51831711147265 L 508.9766666666667 59.39170909016992 L 511.2766666666667 137.92091118556095 L 513.5766666666666 112.09092930369295 L 515.8766666666668 118.81632384821793 L 518.1766666666666 117.27777913212344 L 520.4766666666667 107.95728097268466 L 522.7766666666666 107.34490325298458 L 525.0766666666667 109.6436515884634 L 527.3766666666667 79.05644083529276 L 529.6766666666666 80.22613814814366 L 531.9766666666667 110.16007741193785 L 534.2766666666668 113.6486915724087 L 536.5766666666666 127.61007492281247 L 538.8766666666667 132.9738849225612 L 541.1766666666666 107.50171682012643 L 543.4766666666667 167.22696614434838 L 545.7766666666668 122.97707552786459 L 548.0766666666666 111.07117207536098 L 550.3766666666667 105.3347907530394 L 552.6766666666666 118.58887592167336 L 554.9766666666667 110.07442615466957 L 557.2766666666666 97.69838233322673 L 559.5766666666667 141.4525202819468 L 561.8766666666667 108.35240085388429 L 564.1766666666666 121.7020984254016 L 566.4766666666666 88.50151550158682 L 568.7766666666668 100.44832981355952 L 571.0766666666667 116.02267134680199 L 573.3766666666667 124.45160170957797 L 575.6766666666666 126.29045953209939 L 577.9766666666667 102.44310001849942 L 580.2766666666666 130.59700425761892 L 582.5766666666666 111.59003560563912 L 584.8766666666668 108.32949025713668 L 587.1766666666667 113.2155361382785 L 589.4766666666666 112.45668498868184 L 591.7766666666666 106.30261584245889 L 594.0766666666667 88.27821832384721 L 596.3766666666667 108.25462961811053 L 598.6766666666667 103.34625964994757 L 600.9766666666666 87.17635866759207 L 603.2766666666666 124.34777405870155 L 605.5766666666667 97.91269342652632 L 607.8766666666667 123.9770166035878 L 610.1766666666666 131.01647347993108 L 612.4766666666667 132.11812492811129 L 614.7766666666666 123.18629401266467 L 617.0766666666666 111.87442142287748 L 619.3766666666667 127.56358580088208 L 621.6766666666667 107.15006870038482 L 623.9766666666667 105.65496011622625 L 626.2766666666666 127.03963001472378 L 628.5766666666667 134.84605982225983 L 630.8766666666667 106.8747173088107 L 633.1766666666666 123.87833090448409 L 635.4766666666666 84.5805523417 L 637.7766666666668 78.76718525273962 L 640.0766666666667 119.1297865073632 L 642.3766666666666 143.99947571832232 L 644.6766666666666 134.97157657330024 L 646.9766666666667 118.92067857348947 L 649.2766666666666 123.18778065750848 L 651.5766666666667 128.65251980810964 L 653.8766666666668 112.14347880939991 L 656.1766666666666 114.24807577886963 L 658.4766666666667 119.941859837055 L 660.7766666666666 100.23901908360656 L 663.0766666666667 118.49785148386479 L 665.3766666666667 117.94166765052509 L 667.6766666666666 133.2080482573612 L 669.9766666666666 147.5205269112012 L 672.2766666666666 99.23097003236342 L 674.5766666666667 64.68423640589525 L 676.8766666666667 144.68639571932968 L 679.1766666666667 109.70767624777986 L 681.4766666666667 90.02776662528625 L 683.7766666666666 90.50554631470798 L 686.0766666666666 102.26541727865964 L 688.3766666666668 129.19142785261062 L 690.6766666666667 129.3819875411575 L 692.9766666666667 109.77039082720819 L 695.2766666666666 97.46932783175619 L 697.5766666666667 97.74326184623246 L 699.8766666666667 95.66535134538395 L 702.1766666666666 134.13193608794 L 704.4766666666667 101.66525117244805 L 706.7766666666668 107.35930807291838 L 709.0766666666666 93.38313644998627 L 711.3766666666667 77.87416417830198 L 713.6766666666666 104.86672979686264 L 715.9766666666667 108.92666706482291 L 718.2766666666668 137.77203114485985 L 720.5766666666666 132.91219144111795 L 722.8766666666667 77.36898588040073 L 725.1766666666666 135.26012237138747 L 727.4766666666667 140.74704219739223 L 729.7766666666666 102.5908005600823 L 732.0766666666667 110.37680266315779 L 734.3766666666667 104.2172519237283 L 736.6766666666666 112.57120044414205 L 738.9766666666666 116.13880393391037 L 741.2766666666668 76.73178390264621 L 743.5766666666667 125.34752739393451 L 745.8766666666667 106.93811179248632 L 748.1766666666666 130.37827035666348 L 750.4766666666667 145.88269368821338 L 752.7766666666666 112.37516284182398" style="stroke:rgb(27.5%,51%,70.6%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="te4b1fcbc0b3546dc8f7bf43758a2516c"><g class="toyplot-Series"><path d="M 65.07666666666667 125.3040387839502 L 67.37666666666667 79.976875068772 L 69.67666666666666 133.5811341150203 L 71.97666666666667 110.30501600073796 L 74.27666666666667 114.62934456413348 L 76.57666666666667 130.70368508774393 L 78.87666666666667 130.1873594246107 L 81.17666666666666 124.6893196005121 L 83.47666666666666 84.06939613511321 L 85.77666666666667 117.48839558885088 L 88.07666666666667 114.28926136146104 L 90.37666666666667 98.22851683690617 L 92.67666666666668 112.48638973248072 L 94.97666666666666 82.46385548775987 L 97.27666666666667 76.04440844075741 L 99.57666666666667 124.83914465096156 L 101.87666666666667 122.64359805058683 L 104.17666666666668 111.84348588099073 L 106.47666666666666 95.7089945284876 L 108.77666666666667 121.29923132199974 L 111.07666666666667 79.60090246557903 L 113.37666666666667 97.73847059948883 L 115.67666666666668 121.6531479964548 L 117.97666666666666 99.22708827710373 L 120.27666666666667 105.34229976837139 L 122.57666666666667 98.1027847400655 L 124.87666666666667 85.89471242425628 L 127.17666666666668 116.28350103951907 L 129.47666666666666 129.27475246614097 L 131.77666666666667 111.31373776452797 L 134.07666666666665 124.17469302031961 L 136.37666666666667 121.20643390729013 L 138.67666666666668 133.09213355447838 L 140.97666666666666 108.17577488344631 L 143.27666666666667 119.55196310010459 L 145.57666666666665 125.69777890422293 L 147.87666666666667 129.45367476137747 L 150.17666666666668 102.1762568632941 L 152.47666666666666 130.21518567721475 L 154.77666666666667 161.12348559474265 L 157.07666666666668 119.88046280312109 L 159.37666666666667 116.83284434727678 L 161.67666666666668 106.59430178028941 L 163.9766666666667 99.12167301158394 L 166.27666666666667 117.52672348431616 L 168.57666666666668 127.04932728672746 L 170.87666666666667 143.67606541733863 L 173.17666666666665 116.8540772002253 L 175.47666666666666 133.31663465201274 L 177.77666666666667 106.67898320601564 L 180.07666666666665 130.16093309016009 L 182.37666666666667 108.80893149765608 L 184.67666666666668 114.31146733277711 L 186.9766666666667 101.88691298239505 L 189.27666666666667 123.46875966547935 L 191.57666666666668 111.60593926824879 L 193.87666666666667 55.74502144163705 L 196.17666666666668 121.68718047728798 L 198.47666666666666 112.54788665581178 L 200.77666666666667 73.0387623439089 L 203.07666666666665 99.57299476449778 L 205.37666666666667 112.71500477406359 L 207.67666666666668 136.12982100445018 L 209.97666666666666 118.40106070046704 L 212.27666666666664 106.96824138071987 L 214.57666666666665 117.92318636956176 L 216.87666666666667 118.66394883848886 L 219.17666666666668 84.83004441022831 L 221.47666666666666 59.59316321671045 L 223.77666666666664 93.22171260638471 L 226.07666666666668 117.47183464628293 L 228.37666666666667 115.50239155135525 L 230.67666666666668 104.51234636248441 L 232.97666666666666 119.42226413358529 L 235.27666666666667 108.79774943994175 L 237.57666666666668 69.70156951565059 L 239.8766666666667 121.57701454280635 L 242.17666666666665 132.8952303529145 L 244.47666666666666 136.54679995343923 L 246.77666666666664 113.73276766607621 L 249.07666666666665 126.80670690332175 L 251.37666666666667 119.52612185348464 L 253.67666666666668 120.35144708675122 L 255.9766666666667 116.77848763809205 L 258.27666666666664 102.61840261146774 L 260.5766666666667 86.97675124699906 L 262.87666666666667 80.69551226532671 L 265.1766666666666 128.3357210780089 L 267.4766666666667 154.52913361905624 L 269.77666666666664 96.7743706930482 L 272.07666666666665 135.52013827457006 L 274.37666666666667 107.35094364185653 L 276.6766666666667 114.14193701579376 L 278.9766666666667 109.7727318575968 L 281.2766666666667 106.68872408896873 L 283.57666666666665 131.47508990846475 L 285.87666666666667 102.49843474845214 L 288.1766666666667 98.10414115940793 L 290.4766666666667 120.6880029429233 L 292.7766666666667 91.10716252812819 L 295.07666666666665 112.05890864508885 L 297.37666666666667 144.29676511472618 L 299.6766666666667 128.29784906492551 L 301.9766666666667 111.97451388631478 L 304.2766666666667 90.45219889065724 L 306.57666666666665 97.73346359551624 L 308.87666666666667 96.77244200669728 L 311.17666666666673 135.32915084077916 L 313.47666666666663 126.33923611694122 L 315.7766666666667 102.76626553377623 L 318.07666666666665 89.7109201532395 L 320.37666666666667 79.83863332161944 L 322.6766666666667 106.22651050031543 L 324.9766666666667 106.74476615883974 L 327.27666666666664 134.37630290387028 L 329.57666666666665 113.31109302246938 L 331.87666666666667 107.55303157907119 L 334.1766666666667 137.50547048510307 L 336.4766666666667 125.71193466570108 L 338.7766666666667 132.4367619063741 L 341.07666666666665 111.21509639331667 L 343.37666666666667 126.4380857151495 L 345.6766666666667 95.10836693870559 L 347.97666666666663 84.92446764512565 L 350.2766666666667 134.57341763754638 L 352.57666666666665 125.30717738629149 L 354.87666666666667 120.32483210072985 L 357.1766666666667 134.0072334208718 L 359.4766666666667 123.09528297868115 L 361.77666666666664 83.66644523303316 L 364.0766666666667 119.51370071895404 L 366.37666666666667 107.44392206350885 L 368.6766666666667 92.53807023046326 L 370.9766666666667 135.26925934456017 L 373.27666666666664 134.6815369319561 L 375.5766666666667 137.38883635282883 L 377.87666666666667 133.75393924946383 L 380.1766666666667 120.89840351233397 L 382.4766666666667 107.80702504008414 L 384.7766666666667 155.52306029373585 L 387.07666666666665 99.04079010514538 L 389.37666666666667 127.32559207256816 L 391.6766666666667 131.27520619873772 L 393.9766666666667 104.74859301341532 L 396.27666666666664 111.62523330129991 L 398.57666666666665 116.49626610323159 L 400.87666666666667 88.46783993647074 L 403.1766666666667 102.22619206620135 L 405.4766666666667 101.7062903598372 L 407.77666666666664 122.47913998699194 L 410.07666666666665 115.8066431756312 L 412.37666666666667 160.85927480803676 L 414.6766666666667 116.79489051432506 L 416.97666666666663 102.2537388464918 L 419.2766666666667 97.15237973862878 L 421.57666666666665 117.00875712839073 L 423.87666666666667 141.04579046829028 L 426.1766666666667 101.80605069201597 L 428.4766666666667 140.49162490335 L 430.77666666666664 109.63344497559333 L 433.0766666666667 123.4683997422143 L 435.37666666666667 115.65716491998592 L 437.6766666666667 111.60623147408837 L 439.9766666666667 111.14428014082576 L 442.2766666666667 104.5503367622821 L 444.5766666666667 124.88333737227649 L 446.8766666666666 116.2582654404151 L 449.17666666666673 82.13910170612697 L 451.4766666666667 92.38831104226966 L 453.77666666666664 106.14546179003332 L 456.0766666666667 96.55582832709707 L 458.37666666666667 82.0836292338727 L 460.6766666666666 126.41571998528846 L 462.97666666666663 72.20042943071424 L 465.27666666666664 93.08448026128255 L 467.57666666666665 95.63187711581932 L 469.87666666666667 79.91947474305853 L 472.1766666666667 114.40266621441795 L 474.4766666666667 84.84328852881835 L 476.77666666666664 106.65812107970379 L 479.0766666666667 92.45659288627286 L 481.37666666666667 116.55171293273372 L 483.6766666666667 93.03818130946799 L 485.9766666666667 89.4801595097678 L 488.2766666666667 103.77002378346675 L 490.57666666666665 70.52507377249503 L 492.87666666666667 121.30536100502508 L 495.1766666666667 125.53565844391989 L 497.4766666666667 91.82704981093693 L 499.7766666666666 106.75443351656094 L 502.0766666666667 105.21642138317183 L 504.37666666666667 123.89507598870327 L 506.6766666666666 130.06537534769447 L 508.9766666666667 121.75610965603587 L 511.2766666666667 104.07387081898389 L 513.5766666666666 98.27372390707534 L 515.8766666666668 106.08360947801202 L 518.1766666666666 157.9167199640706 L 520.4766666666667 88.43120319841489 L 522.7766666666666 104.58648836664364 L 525.0766666666667 68.92333174021775 L 527.3766666666667 155.83638510421596 L 529.6766666666666 133.69416808322882 L 531.9766666666667 114.64678230194662 L 534.2766666666668 127.56904487701463 L 536.5766666666666 108.47742073556833 L 538.8766666666667 118.06848601845117 L 541.1766666666666 77.69293057322786 L 543.4766666666667 116.7296135666526 L 545.7766666666668 117.61040587084233 L 548.0766666666666 105.1968091046281 L 550.3766666666667 89.64632416861438 L 552.6766666666666 111.78543810068156 L 554.9766666666667 141.44133898005123 L 557.2766666666666 100.80247550562686 L 559.5766666666667 111.85924642456497 L 561.8766666666667 99.9895944786758 L 564.1766666666666 119.02784176078711 L 566.4766666666666 100.66025958820383 L 568.7766666666668 107.92506320892497 L 571.0766666666667 108.32876703678691 L 573.3766666666667 112.88828813057083 L 575.6766666666666 104.94511121273854 L 577.9766666666667 148.33367763028784 L 580.2766666666666 82.94851728046785 L 582.5766666666666 100.49775721229113 L 584.8766666666668 77.14506253911492 L 587.1766666666667 111.46887057973308 L 589.4766666666666 137.04699754140867 L 591.7766666666666 88.67501068588935 L 594.0766666666667 96.91719455105437 L 596.3766666666667 99.0639362766342 L 598.6766666666667 129.3966560505381 L 600.9766666666666 109.73512778462398 L 603.2766666666666 121.82671049506246 L 605.5766666666667 106.03250223057488 L 607.8766666666667 112.89105637930174 L 610.1766666666666 87.8336303528749 L 612.4766666666667 123.81893156706724 L 614.7766666666666 115.74009273839073 L 617.0766666666666 127.76167905334836 L 619.3766666666667 101.69614532876071 L 621.6766666666667 107.68806327508527 L 623.9766666666667 101.26000560024602 L 626.2766666666666 110.41484964985459 L 628.5766666666667 116.5226675782499 L 630.8766666666667 92.34326929131026 L 633.1766666666666 112.46773589483499 L 635.4766666666666 123.29504485156819 L 637.7766666666668 99.51675959412883 L 640.0766666666667 94.02887670348424 L 642.3766666666666 84.77090642917958 L 644.6766666666666 61.517476336459296 L 646.9766666666667 118.7901930725826 L 649.2766666666666 128.26095900382364 L 651.5766666666667 107.40783699848875 L 653.8766666666668 106.08946339603237 L 656.1766666666666 103.62490791729981 L 658.4766666666667 119.97935761016917 L 660.7766666666666 144.23324473710733 L 663.0766666666667 112.65908473344291 L 665.3766666666667 121.88666538968687 L 667.6766666666666 142.4448906712267 L 669.9766666666666 52.67095075458731 L 672.2766666666666 116.5903845501521 L 674.5766666666667 130.0618285458775 L 676.8766666666667 114.47026654137127 L 679.1766666666667 112.00410358448664 L 681.4766666666667 117.3219143921491 L 683.7766666666666 103.97476557203589 L 686.0766666666666 85.1794116289976 L 688.3766666666668 126.23353499053151 L 690.6766666666667 115.39217708664627 L 692.9766666666667 119.46871254516924 L 695.2766666666666 106.04263056153752 L 697.5766666666667 119.75592370775034 L 699.8766666666667 118.23652308704553 L 702.1766666666666 124.07421486329727 L 704.4766666666667 128.20465047867265 L 706.7766666666668 104.34409308467596 L 709.0766666666666 113.79009016542076 L 711.3766666666667 90.0923946384843 L 713.6766666666666 95.81998113781299 L 715.9766666666667 89.31518618405167 L 718.2766666666668 107.19240191470811 L 720.5766666666666 96.0595391925917 L 722.8766666666667 79.0364302224512 L 725.1766666666666 99.41150315967461 L 727.4766666666667 111.23457811493384 L 729.7766666666666 94.00124269453747 L 732.0766666666667 91.85632193228068 L 734.3766666666667 150.20869057413307 L 736.6766666666666 129.27058642816507 L 738.9766666666666 116.91955555295709 L 741.2766666666668 126.16213861990381 L 743.5766666666667 139.89311053240098 L 745.8766666666667 90.12754059170864 L 748.1766666666666 113.87966657885158 L 750.4766666666667 117.39709743991196 L 752.7766666666666 104.88976545222357" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t58b6e53088244ff498f5ca23103fc98e" transform="translate(65.0,185.0)translate(0,10.0)"><line x1="0.07666666666666667" y1="0" x2="687.7766666666666" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3000</text></g><g transform="translate(230.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6000</text></g><g transform="translate(460.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9000</text></g><g transform="translate(690.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12000</text></g></g><g transform="translate(345.0,22)"><text x="-38.67" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">MCMC sweep</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tf5652044391746c4b10d1c04b050fb2e" transform="translate(65.0,185.0)rotate(-90.0)translate(0,-10.0)"><line x1="10.32724461871405" y1="0" x2="140.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(31.69910942080738,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(63.39821884161476,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(95.09732826242212,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(126.79643768322951,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(70.0,-22)"><text x="-36.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root liability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="td0217941c9b1461ab2e0d49020500f22"><clipPath id="t2dea5c02ced842ea927a80248fe47fbf"><rect x="55.0" y="240.0" width="710.0" height="160.0"></rect></clipPath><g clip-path="url(#t2dea5c02ced842ea927a80248fe47fbf)"><g class="toyplot-mark-Plot" style="fill:none" id="t111c6bc595b34fb8953af1a881084322"><g class="toyplot-Series"><path d="M 65.07666666666667 331.47662054183655 L 67.37666666666667 357.74182693059356 L 69.67666666666666 333.63542338280865 L 71.97666666666667 312.135300428373 L 74.27666666666667 317.77524794953456 L 76.57666666666667 327.3001095492964 L 78.87666666666667 343.3022365046408 L 81.17666666666666 351.08946029244953 L 83.47666666666666 346.1340755664872 L 85.77666666666667 318.8816794270564 L 88.07666666666667 353.55200763588863 L 90.37666666666667 310.9552804965987 L 92.67666666666668 348.59767235358004 L 94.97666666666666 341.5775428493223 L 97.27666666666667 327.5159422071673 L 99.57666666666667 318.36610453528425 L 101.87666666666667 360.4036824348808 L 104.17666666666668 315.6551074307166 L 106.47666666666666 346.6550437458216 L 108.77666666666667 326.3780347394932 L 111.07666666666667 319.4678056886449 L 113.37666666666667 322.85789751733273 L 115.67666666666668 359.08080087037104 L 117.97666666666666 325.7417325973594 L 120.27666666666667 343.4702893279362 L 122.57666666666667 305.7160845822481 L 124.87666666666667 341.95986913737903 L 127.17666666666668 326.0894318472955 L 129.47666666666666 339.7433915472967 L 131.77666666666667 351.8126470549321 L 134.07666666666665 337.7239076612157 L 136.37666666666667 298.44740775699177 L 138.67666666666668 347.5217902665414 L 140.97666666666666 300.42623036121154 L 143.27666666666667 353.8022894419307 L 145.57666666666665 305.5245252128656 L 147.87666666666667 383.5753552529225 L 150.17666666666668 349.94627641970345 L 152.47666666666666 373.48933890605673 L 154.77666666666667 357.12737624329867 L 157.07666666666668 349.8382340856471 L 159.37666666666667 347.8767268651544 L 161.67666666666668 349.7660373090305 L 163.9766666666667 356.62967657125563 L 166.27666666666667 356.092753334947 L 168.57666666666668 321.2741187155041 L 170.87666666666667 298.80914132281384 L 173.17666666666665 348.90506169948185 L 175.47666666666666 344.0359636133973 L 177.77666666666667 339.69737711582115 L 180.07666666666665 345.0951320768586 L 182.37666666666667 326.36298445706365 L 184.67666666666668 321.72005381308185 L 186.9766666666667 292.0921128641878 L 189.27666666666667 328.50317022610636 L 191.57666666666668 341.91737987929974 L 193.87666666666667 335.0932554303355 L 196.17666666666668 333.4716027897039 L 198.47666666666666 313.088154521262 L 200.77666666666667 327.2103170567566 L 203.07666666666665 347.76327101130516 L 205.37666666666667 345.60198686546386 L 207.67666666666668 336.705684667814 L 209.97666666666666 333.78571493145836 L 212.27666666666664 330.71961990679307 L 214.57666666666665 303.74254909551746 L 216.87666666666667 344.14617004526747 L 219.17666666666668 295.3596340035874 L 221.47666666666666 338.47120359553423 L 223.77666666666664 353.6745005188924 L 226.07666666666668 327.8657780568907 L 228.37666666666667 366.14629549151965 L 230.67666666666668 369.5468139300546 L 232.97666666666666 356.1005791119972 L 235.27666666666667 304.8378101749596 L 237.57666666666668 284.83586935921477 L 239.8766666666667 319.4122122670311 L 242.17666666666665 335.7446061619916 L 244.47666666666666 347.3663018636367 L 246.77666666666664 342.4629798626189 L 249.07666666666665 335.8894351816738 L 251.37666666666667 304.2482139656971 L 253.67666666666668 348.40861668367165 L 255.9766666666667 353.9523030236807 L 258.27666666666664 313.46174953222294 L 260.5766666666667 316.6546986486562 L 262.87666666666667 351.373803676336 L 265.1766666666666 348.36528822654986 L 267.4766666666667 356.83033825507266 L 269.77666666666664 359.2354332893489 L 272.07666666666665 356.0679619970386 L 274.37666666666667 339.49406362013525 L 276.6766666666667 323.00535357868387 L 278.9766666666667 346.8809236287625 L 281.2766666666667 337.36587349449997 L 283.57666666666665 339.54117638052713 L 285.87666666666667 347.9256504995495 L 288.1766666666667 335.7792637912136 L 290.4766666666667 304.4434872903115 L 292.7766666666667 286.50315883111404 L 295.07666666666665 343.8693234015436 L 297.37666666666667 344.9483233477182 L 299.6766666666667 350.01479559024597 L 301.9766666666667 320.2254949931567 L 304.2766666666667 323.36117435882295 L 306.57666666666665 345.705429766458 L 308.87666666666667 334.7956483612455 L 311.17666666666673 340.2007594374855 L 313.47666666666663 325.89545962130416 L 315.7766666666667 325.2578680005257 L 318.07666666666665 341.51273248760674 L 320.37666666666667 345.9284001857252 L 322.6766666666667 343.79635974108294 L 324.9766666666667 331.90395378633633 L 327.27666666666664 325.6276761631683 L 329.57666666666665 317.91728370026084 L 331.87666666666667 309.2822425021063 L 334.1766666666667 332.66489385748804 L 336.4766666666667 348.31864524189837 L 338.7766666666667 282.6556128590511 L 341.07666666666665 340.79940407609115 L 343.37666666666667 291.4035569233731 L 345.6766666666667 303.41270545736745 L 347.97666666666663 364.76382347554926 L 350.2766666666667 368.39593436321474 L 352.57666666666665 365.28173434479856 L 354.87666666666667 333.0204680177092 L 357.1766666666667 369.545377902693 L 359.4766666666667 308.2665047147182 L 361.77666666666664 332.28572150865034 L 364.0766666666667 371.4084630499023 L 366.37666666666667 351.37367509966816 L 368.6766666666667 352.8638768665746 L 370.9766666666667 346.7721196576394 L 373.27666666666664 343.13370062353596 L 375.5766666666667 344.8007612641211 L 377.87666666666667 337.35288409290314 L 380.1766666666667 316.42272698796785 L 382.4766666666667 331.2718731168223 L 384.7766666666667 328.0137553427783 L 387.07666666666665 305.6495405741895 L 389.37666666666667 320.46324134576935 L 391.6766666666667 339.7993033295853 L 393.9766666666667 322.199370098121 L 396.27666666666664 325.8199674198861 L 398.57666666666665 318.3590387041585 L 400.87666666666667 336.9009117063002 L 403.1766666666667 339.003322250509 L 405.4766666666667 344.1970644387069 L 407.77666666666664 329.6479346966528 L 410.07666666666665 356.2780193347636 L 412.37666666666667 356.46986544425846 L 414.6766666666667 355.7620480742298 L 416.97666666666663 325.5631747418681 L 419.2766666666667 352.5756506597483 L 421.57666666666665 358.8647036365034 L 423.87666666666667 364.7361326073139 L 426.1766666666667 348.74223180713585 L 428.4766666666667 348.4998886991144 L 430.77666666666664 349.18886237403575 L 433.0766666666667 339.3854735837085 L 435.37666666666667 355.44232592782174 L 437.6766666666667 342.4981444826884 L 439.9766666666667 306.9844278225969 L 442.2766666666667 350.49558889192576 L 444.5766666666667 331.2197375546994 L 446.8766666666666 332.08206933029726 L 449.17666666666673 340.55848231732915 L 451.4766666666667 328.63394619422394 L 453.77666666666664 359.8641292867567 L 456.0766666666667 337.71582397029846 L 458.37666666666667 310.3643879471399 L 460.6766666666666 327.6310163871808 L 462.97666666666663 323.21870834851745 L 465.27666666666664 355.1680871970021 L 467.57666666666665 329.2658787341657 L 469.87666666666667 361.87255605525985 L 472.1766666666667 332.08760917829653 L 474.4766666666667 342.33679293956385 L 476.77666666666664 352.6427875607899 L 479.0766666666667 316.89401414833617 L 481.37666666666667 331.5460100892436 L 483.6766666666667 317.4141677342402 L 485.9766666666667 299.14685670317425 L 488.2766666666667 365.47659089855694 L 490.57666666666665 330.78841555113183 L 492.87666666666667 293.4047526366532 L 495.1766666666667 350.4039840642897 L 497.4766666666667 340.1525016070444 L 499.7766666666666 323.4996050153537 L 502.0766666666667 349.19065373832615 L 504.37666666666667 350.8136289944249 L 506.6766666666666 301.62047698646285 L 508.9766666666667 332.94970625727206 L 511.2766666666667 318.3045724645775 L 513.5766666666666 337.5347309008563 L 515.8766666666668 327.9942459152519 L 518.1766666666666 332.3787178403172 L 520.4766666666667 326.89693158683485 L 522.7766666666666 333.09947846502934 L 525.0766666666667 364.3454711457584 L 527.3766666666667 334.6184626042352 L 529.6766666666666 363.64196562231444 L 531.9766666666667 350.2231246252733 L 534.2766666666668 333.5477637779406 L 536.5766666666666 330.6137346619263 L 538.8766666666667 340.73740699672385 L 541.1766666666666 361.6909175196437 L 543.4766666666667 337.9758277043536 L 545.7766666666668 365.89985200240426 L 548.0766666666666 354.5876747732725 L 550.3766666666667 335.54771196134675 L 552.6766666666666 338.3577967132257 L 554.9766666666667 360.46307908134395 L 557.2766666666666 354.78005594631054 L 559.5766666666667 335.80196847460286 L 561.8766666666667 339.2304248280322 L 564.1766666666666 343.5125701614154 L 566.4766666666666 309.7159162112555 L 568.7766666666668 368.755464527707 L 571.0766666666667 339.2875240886738 L 573.3766666666667 304.1208506792044 L 575.6766666666666 321.26819313190964 L 577.9766666666667 340.7216357344393 L 580.2766666666666 330.56136258812523 L 582.5766666666666 331.4017780514852 L 584.8766666666668 352.5462621952224 L 587.1766666666667 328.4527788156265 L 589.4766666666666 347.0419006089167 L 591.7766666666666 341.2571464994294 L 594.0766666666667 313.3185004521406 L 596.3766666666667 313.0896618928592 L 598.6766666666667 341.1446570971978 L 600.9766666666666 338.56199967097524 L 603.2766666666666 369.4776692899825 L 605.5766666666667 350.26241136022077 L 607.8766666666667 324.79970152880105 L 610.1766666666666 290.841385370842 L 612.4766666666667 358.80998473200066 L 614.7766666666666 327.5564095632751 L 617.0766666666666 326.0464006982369 L 619.3766666666667 319.3159244086821 L 621.6766666666667 332.62767507811884 L 623.9766666666667 348.05601365748186 L 626.2766666666666 319.8421825757511 L 628.5766666666667 343.88115675561346 L 630.8766666666667 339.3065732082539 L 633.1766666666666 353.96153666525083 L 635.4766666666666 333.0114105619235 L 637.7766666666668 348.5880495836796 L 640.0766666666667 329.3546117357542 L 642.3766666666666 343.226326804089 L 644.6766666666666 333.02077300432995 L 646.9766666666667 374.70693951963045 L 649.2766666666666 325.00858782238595 L 651.5766666666667 359.8239178723471 L 653.8766666666668 337.4870154285791 L 656.1766666666666 291.42141315772346 L 658.4766666666667 312.12698429234786 L 660.7766666666666 327.1649742608481 L 663.0766666666667 361.18000487989457 L 665.3766666666667 327.07525136247347 L 667.6766666666666 305.2615609134217 L 669.9766666666666 378.40338433394646 L 672.2766666666666 365.540436075374 L 674.5766666666667 324.95745840065183 L 676.8766666666667 349.53861347484985 L 679.1766666666667 311.0516297952786 L 681.4766666666667 344.20006878087287 L 683.7766666666666 344.8774553462828 L 686.0766666666666 326.6051908401905 L 688.3766666666668 325.3882100763743 L 690.6766666666667 341.32060437754103 L 692.9766666666667 327.0534942101272 L 695.2766666666666 341.07486920129617 L 697.5766666666667 363.7540083286524 L 699.8766666666667 369.02815145918237 L 702.1766666666666 323.67765639955513 L 704.4766666666667 328.23037646535397 L 706.7766666666668 361.5147211335578 L 709.0766666666666 337.95686668509694 L 711.3766666666667 338.04886736772374 L 713.6766666666666 348.264547828014 L 715.9766666666667 345.9113357171125 L 718.2766666666668 301.2928369582189 L 720.5766666666666 342.1076734102 L 722.8766666666667 303.3992628837317 L 725.1766666666666 333.4615851856676 L 727.4766666666667 327.4177868931329 L 729.7766666666666 347.8071075685386 L 732.0766666666667 334.0114380497896 L 734.3766666666667 285.6648204549597 L 736.6766666666666 349.5843336904217 L 738.9766666666666 313.94058341931316 L 741.2766666666668 275.74448406432157 L 743.5766666666667 337.1229421189413 L 745.8766666666667 353.7243922492196 L 748.1766666666666 309.3859157663916 L 750.4766666666667 316.4926851712619 L 752.7766666666666 331.45146329172667" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb8fb64908bde4c09b5bcb7cfaf9067aa"><g class="toyplot-Series"><path d="M 65.07666666666667 344.44874283903863 L 67.37666666666667 330.46746082305145 L 69.67666666666666 335.45523403367383 L 71.97666666666667 337.4080341278885 L 74.27666666666667 339.2150795365716 L 76.57666666666667 357.2711561076063 L 78.87666666666667 342.7623759371668 L 81.17666666666666 347.34803735799267 L 83.47666666666666 372.3754546246746 L 85.77666666666667 348.2961168697416 L 88.07666666666667 351.8853195593689 L 90.37666666666667 326.82931846083414 L 92.67666666666668 315.2801537467844 L 94.97666666666666 340.7831041455014 L 97.27666666666667 335.6541406175273 L 99.57666666666667 372.915890026113 L 101.87666666666667 375.19346912387493 L 104.17666666666668 331.56468664172195 L 106.47666666666666 342.58797943884963 L 108.77666666666667 321.29588296897776 L 111.07666666666667 365.7348722909207 L 113.37666666666667 328.23487393779965 L 115.67666666666668 358.87987466512817 L 117.97666666666666 355.7208239184725 L 120.27666666666667 345.137557905053 L 122.57666666666667 332.8718431111142 L 124.87666666666667 327.5754339727231 L 127.17666666666668 334.963408821416 L 129.47666666666666 336.06670369530593 L 131.77666666666667 344.948229956938 L 134.07666666666665 309.4347587096895 L 136.37666666666667 319.6606028723904 L 138.67666666666668 337.67144216793633 L 140.97666666666666 320.609238931326 L 143.27666666666667 318.3501687466611 L 145.57666666666665 355.7679177615585 L 147.87666666666667 329.15805801729596 L 150.17666666666668 317.9455269863645 L 152.47666666666666 345.9503944428862 L 154.77666666666667 338.83001469211615 L 157.07666666666668 319.501010065081 L 159.37666666666667 293.7241938773448 L 161.67666666666668 325.08080427055194 L 163.9766666666667 360.80767598671076 L 166.27666666666667 359.69789797630966 L 168.57666666666668 369.70795398538297 L 170.87666666666667 338.63368542865555 L 173.17666666666665 313.06194324740557 L 175.47666666666666 323.56473512120436 L 177.77666666666667 314.69131294002796 L 180.07666666666665 334.7784615800825 L 182.37666666666667 371.6835213651384 L 184.67666666666668 330.86305009183286 L 186.9766666666667 347.2674081448698 L 189.27666666666667 359.0570890164497 L 191.57666666666668 351.2389554869077 L 193.87666666666667 321.5247807055071 L 196.17666666666668 340.8028112229634 L 198.47666666666666 308.01476166443376 L 200.77666666666667 346.7109019035047 L 203.07666666666665 341.6570885466199 L 205.37666666666667 330.57856081976894 L 207.67666666666668 355.5950631824958 L 209.97666666666666 347.73381272838986 L 212.27666666666664 355.61644421157985 L 214.57666666666665 343.0714757703094 L 216.87666666666667 318.6852127438248 L 219.17666666666668 332.9907308822 L 221.47666666666666 327.786331526171 L 223.77666666666664 342.2084643013086 L 226.07666666666668 344.47533791958716 L 228.37666666666667 343.9997035260028 L 230.67666666666668 350.1100353267755 L 232.97666666666666 303.8820873777921 L 235.27666666666667 303.30559519701995 L 237.57666666666668 341.04838102762847 L 239.8766666666667 350.68002708545237 L 242.17666666666665 335.6838795452984 L 244.47666666666666 294.0972469913221 L 246.77666666666664 314.94823678378543 L 249.07666666666665 342.158271652031 L 251.37666666666667 355.17536422458414 L 253.67666666666668 328.03187474330497 L 255.9766666666667 357.431019686509 L 258.27666666666664 353.2649479845064 L 260.5766666666667 324.8327169056414 L 262.87666666666667 264.0092673641158 L 265.1766666666666 300.9817084230657 L 267.4766666666667 303.526461374625 L 269.77666666666664 314.5109282568504 L 272.07666666666665 335.9878484661718 L 274.37666666666667 324.23707943757813 L 276.6766666666667 343.93112045070484 L 278.9766666666667 326.49143631445736 L 281.2766666666667 345.00312420322524 L 283.57666666666665 324.06695727335534 L 285.87666666666667 354.5534215877508 L 288.1766666666667 328.70592829072723 L 290.4766666666667 279.27429020249406 L 292.7766666666667 369.40533842313243 L 295.07666666666665 340.7131018257645 L 297.37666666666667 323.5834182841923 L 299.6766666666667 339.24162329316295 L 301.9766666666667 348.94521476148856 L 304.2766666666667 358.66840847167265 L 306.57666666666665 325.03350590946053 L 308.87666666666667 344.3713346051219 L 311.17666666666673 307.881680629119 L 313.47666666666663 328.4602594608996 L 315.7766666666667 352.7868097928347 L 318.07666666666665 353.71233514829623 L 320.37666666666667 340.6354515476605 L 322.6766666666667 357.8746150483694 L 324.9766666666667 331.41342789660445 L 327.27666666666664 339.16217667882927 L 329.57666666666665 348.0207007460766 L 331.87666666666667 306.18993949866535 L 334.1766666666667 323.415912755538 L 336.4766666666667 353.8523629075447 L 338.7766666666667 303.47348706522405 L 341.07666666666665 337.27462675011725 L 343.37666666666667 304.3104702462646 L 345.6766666666667 368.1582057950876 L 347.97666666666663 310.7239710941367 L 350.2766666666667 321.6272733807741 L 352.57666666666665 337.08359485481776 L 354.87666666666667 325.6633645485042 L 357.1766666666667 346.5663670831532 L 359.4766666666667 336.30087134115126 L 361.77666666666664 331.95320312522404 L 364.0766666666667 337.68230374052473 L 366.37666666666667 322.09228390264684 L 368.6766666666667 330.33207710410943 L 370.9766666666667 364.2930350489276 L 373.27666666666664 348.9044391351171 L 375.5766666666667 348.157309298896 L 377.87666666666667 345.31933948988694 L 380.1766666666667 317.10226083050316 L 382.4766666666667 340.35782562585916 L 384.7766666666667 362.6665435558646 L 387.07666666666665 376.5165741441594 L 389.37666666666667 305.72885954781725 L 391.6766666666667 338.99223487662493 L 393.9766666666667 310.6449405360862 L 396.27666666666664 329.35511451918177 L 398.57666666666665 343.9417594002864 L 400.87666666666667 322.71201082996697 L 403.1766666666667 363.8105193355642 L 405.4766666666667 345.8782634408641 L 407.77666666666664 312.43924661194353 L 410.07666666666665 329.1142729802716 L 412.37666666666667 330.257071668908 L 414.6766666666667 334.5015427969408 L 416.97666666666663 359.14150074641236 L 419.2766666666667 337.5579990330307 L 421.57666666666665 312.1143002194391 L 423.87666666666667 349.4464520791046 L 426.1766666666667 370.80471930003006 L 428.4766666666667 340.513117790789 L 430.77666666666664 346.51498296618075 L 433.0766666666667 341.792261243486 L 435.37666666666667 362.7026670527405 L 437.6766666666667 348.6268454628384 L 439.9766666666667 337.84909774855305 L 442.2766666666667 327.13821686248775 L 444.5766666666667 342.2441588513804 L 446.8766666666666 344.7578439430416 L 449.17666666666673 350.3116806515382 L 451.4766666666667 314.4072701589739 L 453.77666666666664 331.5338446515028 L 456.0766666666667 333.46229292825615 L 458.37666666666667 341.5702998463079 L 460.6766666666666 312.6048064429855 L 462.97666666666663 338.6812635849406 L 465.27666666666664 340.0723524646221 L 467.57666666666665 333.1564642108692 L 469.87666666666667 359.81957226842593 L 472.1766666666667 322.70496268432356 L 474.4766666666667 353.767353070025 L 476.77666666666664 352.34183029901436 L 479.0766666666667 333.13818442050206 L 481.37666666666667 329.0482781599096 L 483.6766666666667 348.75008828626824 L 485.9766666666667 371.11363455039543 L 488.2766666666667 340.0102887972588 L 490.57666666666665 331.23741666132815 L 492.87666666666667 318.45783745056457 L 495.1766666666667 345.17029872534863 L 497.4766666666667 321.9453234378583 L 499.7766666666666 327.8542244436659 L 502.0766666666667 330.65626541314185 L 504.37666666666667 303.0992291292721 L 506.6766666666666 321.96102188556443 L 508.9766666666667 345.7167757896845 L 511.2766666666667 315.4471244030956 L 513.5766666666666 368.0144166259359 L 515.8766666666668 333.0168126669044 L 518.1766666666666 375.40486084995086 L 520.4766666666667 332.09408262601283 L 522.7766666666666 327.2231589660854 L 525.0766666666667 346.22664687668 L 527.3766666666667 304.0883529542706 L 529.6766666666666 294.75083069669404 L 531.9766666666667 308.5858956813322 L 534.2766666666668 347.30984138847134 L 536.5766666666666 312.95254158325304 L 538.8766666666667 333.85820168663645 L 541.1766666666666 339.0213880474531 L 543.4766666666667 359.02033273752664 L 545.7766666666668 326.8451488085575 L 548.0766666666666 320.2869586675872 L 550.3766666666667 324.5293779891829 L 552.6766666666666 307.0234161615238 L 554.9766666666667 321.9459270185082 L 557.2766666666666 340.3846388786611 L 559.5766666666667 349.1368608451075 L 561.8766666666667 279.1493236840947 L 564.1766666666666 345.24751723046444 L 566.4766666666666 368.83889116090313 L 568.7766666666668 343.0434109014284 L 571.0766666666667 346.8595290671121 L 573.3766666666667 312.731119346851 L 575.6766666666666 341.62517372397605 L 577.9766666666667 347.4922415414576 L 580.2766666666666 354.19831479950557 L 582.5766666666666 320.197227642015 L 584.8766666666668 362.4261431801626 L 587.1766666666667 353.69871792170716 L 589.4766666666666 328.1421500434928 L 591.7766666666666 336.10459995533114 L 594.0766666666667 360.7948527494129 L 596.3766666666667 346.3357707276855 L 598.6766666666667 333.39259863574193 L 600.9766666666666 318.93464682908467 L 603.2766666666666 366.8561273616148 L 605.5766666666667 336.87538543494196 L 607.8766666666667 293.8946008255468 L 610.1766666666666 300.32434008808895 L 612.4766666666667 358.63364416431455 L 614.7766666666666 345.67873559253576 L 617.0766666666666 344.02698040345956 L 619.3766666666667 339.2509746989292 L 621.6766666666667 324.7890861995409 L 623.9766666666667 293.4963747218747 L 626.2766666666666 309.2263135195233 L 628.5766666666667 327.67784842168186 L 630.8766666666667 321.0976534694585 L 633.1766666666666 318.54719306143227 L 635.4766666666666 363.02508797442727 L 637.7766666666668 311.2560350868107 L 640.0766666666667 358.2827812321557 L 642.3766666666666 350.70181463201754 L 644.6766666666666 328.77605557080716 L 646.9766666666667 323.6310722992637 L 649.2766666666666 319.6350940403177 L 651.5766666666667 366.27911153395576 L 653.8766666666668 340.37530329787637 L 656.1766666666666 358.34792139555015 L 658.4766666666667 353.43118731387574 L 660.7766666666666 336.6829585538297 L 663.0766666666667 326.1598203712774 L 665.3766666666667 359.51622542609397 L 667.6766666666666 325.4891601898387 L 669.9766666666666 333.19865613571653 L 672.2766666666666 345.61110438822817 L 674.5766666666667 333.60331325875285 L 676.8766666666667 353.16418943491044 L 679.1766666666667 329.4113337679577 L 681.4766666666667 331.8704251590757 L 683.7766666666666 363.41371622269725 L 686.0766666666666 363.71630490854284 L 688.3766666666668 308.13456912854406 L 690.6766666666667 313.01630684883 L 692.9766666666667 363.23094614330523 L 695.2766666666666 327.7852132560713 L 697.5766666666667 338.6356030750276 L 699.8766666666667 300.46936115065074 L 702.1766666666666 318.944621895521 L 704.4766666666667 328.4361146741793 L 706.7766666666668 350.6498591851943 L 709.0766666666666 335.17315782814376 L 711.3766666666667 337.3497968568217 L 713.6766666666666 327.8097237173168 L 715.9766666666667 334.6898684021986 L 718.2766666666668 337.0807715858496 L 720.5766666666666 356.2699049614398 L 722.8766666666667 369.9234190066429 L 725.1766666666666 332.33456461170647 L 727.4766666666667 338.64203218502377 L 729.7766666666666 351.3517382919824 L 732.0766666666667 370.94839165317853 L 734.3766666666667 324.2565552988784 L 736.6766666666666 348.4903267093556 L 738.9766666666666 332.4220636633116 L 741.2766666666668 365.25140884364197 L 743.5766666666667 318.94247817331484 L 745.8766666666667 318.0710936140749 L 748.1766666666666 330.9356412934669 L 750.4766666666667 338.2653217969722 L 752.7766666666666 343.5078433516694" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t5d76425a01fa494bb5710c8ffe22c965"><g class="toyplot-Series"><path d="M 65.07666666666667 316.4942008603798 L 67.37666666666667 375.4318807529089 L 69.67666666666666 342.54523276357486 L 71.97666666666667 360.7160084743359 L 74.27666666666667 345.8243284244515 L 76.57666666666667 338.822334448526 L 78.87666666666667 323.2695385149703 L 81.17666666666666 320.6903457328702 L 83.47666666666666 326.7108367034626 L 85.77666666666667 311.0666356625362 L 88.07666666666667 329.030591836121 L 90.37666666666667 321.86881324561756 L 92.67666666666668 359.30207947424253 L 94.97666666666666 368.95974843712634 L 97.27666666666667 315.15111680241205 L 99.57666666666667 347.7321240499678 L 101.87666666666667 328.19008309066356 L 104.17666666666668 345.97406846555776 L 106.47666666666666 364.3814986491376 L 108.77666666666667 289.0563285330794 L 111.07666666666667 311.29426040414967 L 113.37666666666667 345.1359106082102 L 115.67666666666668 337.8292631967674 L 117.97666666666666 349.0205198696992 L 120.27666666666667 351.3418125258296 L 122.57666666666667 326.1213527985601 L 124.87666666666667 309.52212600437053 L 127.17666666666668 356.4951187998313 L 129.47666666666666 311.4650370528152 L 131.77666666666667 331.0391869792818 L 134.07666666666665 355.050280548876 L 136.37666666666667 340.86356853368534 L 138.67666666666668 341.2773604472552 L 140.97666666666666 373.99741023109675 L 143.27666666666667 340.4668136337516 L 145.57666666666665 352.78987816795734 L 147.87666666666667 327.97376516400647 L 150.17666666666668 361.5494303068642 L 152.47666666666666 313.5626840007618 L 154.77666666666667 341.86575323402997 L 157.07666666666668 308.6424110111126 L 159.37666666666667 332.12070036404435 L 161.67666666666668 338.998772564325 L 163.9766666666667 355.99199355368717 L 166.27666666666667 344.11153869033217 L 168.57666666666668 327.75256077879504 L 170.87666666666667 340.48991567286953 L 173.17666666666665 333.2006504826555 L 175.47666666666666 355.6480760615926 L 177.77666666666667 335.9881850952727 L 180.07666666666665 324.6608615332968 L 182.37666666666667 347.64925005707755 L 184.67666666666668 345.76227480769023 L 186.9766666666667 368.2557281572675 L 189.27666666666667 316.6724482531307 L 191.57666666666668 364.06355336981966 L 193.87666666666667 310.52371967938564 L 196.17666666666668 339.68861321424515 L 198.47666666666666 354.5760130561665 L 200.77666666666667 350.98353887984325 L 203.07666666666665 334.29236340535215 L 205.37666666666667 312.8379695219487 L 207.67666666666668 317.2378054674348 L 209.97666666666666 362.0376645807591 L 212.27666666666664 350.7572724500444 L 214.57666666666665 294.9049283875675 L 216.87666666666667 352.7581294131533 L 219.17666666666668 371.19180900308845 L 221.47666666666666 329.9491094374999 L 223.77666666666664 359.87644128039125 L 226.07666666666668 342.42114124277384 L 228.37666666666667 350.0799907751261 L 230.67666666666668 323.38625460319395 L 232.97666666666666 308.0830651688598 L 235.27666666666667 336.0732358228452 L 237.57666666666668 354.77496711729265 L 239.8766666666667 339.07022521615784 L 242.17666666666665 355.59832458035606 L 244.47666666666666 345.17870617949006 L 246.77666666666664 359.0726533887315 L 249.07666666666665 363.02788726589483 L 251.37666666666667 342.87710167450837 L 253.67666666666668 341.74209668955683 L 255.9766666666667 355.862373963324 L 258.27666666666664 357.6160525343966 L 260.5766666666667 300.31407068699593 L 262.87666666666667 351.3563251569304 L 265.1766666666666 368.7095231296517 L 267.4766666666667 321.4244642500915 L 269.77666666666664 353.49237609774957 L 272.07666666666665 352.9096841517502 L 274.37666666666667 332.305600432639 L 276.6766666666667 345.9778765770806 L 278.9766666666667 357.1213140504823 L 281.2766666666667 350.3153540242084 L 283.57666666666665 334.07075898963876 L 285.87666666666667 322.31926990532014 L 288.1766666666667 321.5826582783012 L 290.4766666666667 317.69491297493346 L 292.7766666666667 313.1445402612436 L 295.07666666666665 370.2804290296777 L 297.37666666666667 347.5075279432077 L 299.6766666666667 333.3360361730867 L 301.9766666666667 332.7885044272896 L 304.2766666666667 344.6321815729914 L 306.57666666666665 329.28131141952963 L 308.87666666666667 364.29760500702236 L 311.17666666666673 342.8846207237394 L 313.47666666666663 330.6434685476239 L 315.7766666666667 355.59062012337876 L 318.07666666666665 327.07004700648713 L 320.37666666666667 314.5299321050826 L 322.6766666666667 348.9145360993622 L 324.9766666666667 314.1246809954631 L 327.27666666666664 360.0757753301574 L 329.57666666666665 335.6627680250569 L 331.87666666666667 334.0343263422072 L 334.1766666666667 323.74076571319847 L 336.4766666666667 340.38333302072505 L 338.7766666666667 364.0063990385857 L 341.07666666666665 350.3763395004487 L 343.37666666666667 366.09198010542457 L 345.6766666666667 371.79604746085175 L 347.97666666666663 319.1069114930586 L 350.2766666666667 367.13900914537805 L 352.57666666666665 311.3867190841801 L 354.87666666666667 331.7626044390868 L 357.1766666666667 349.67551926428814 L 359.4766666666667 350.40632692026645 L 361.77666666666664 357.8896794424089 L 364.0766666666667 326.58235979246626 L 366.37666666666667 317.30904804773 L 368.6766666666667 359.502332054121 L 370.9766666666667 375.26208586567594 L 373.27666666666664 385.21403755422955 L 375.5766666666667 351.3010291991917 L 377.87666666666667 299.9076900265052 L 380.1766666666667 329.1578506644648 L 382.4766666666667 311.990668201611 L 384.7766666666667 319.3437405010917 L 387.07666666666665 346.23030013851655 L 389.37666666666667 358.52093219836974 L 391.6766666666667 348.5318536810499 L 393.9766666666667 341.2592762478155 L 396.27666666666664 323.06343675275787 L 398.57666666666665 339.27344343913126 L 400.87666666666667 320.5768752207757 L 403.1766666666667 330.4832454786217 L 405.4766666666667 322.628791246603 L 407.77666666666664 326.0775594537773 L 410.07666666666665 362.5910875521401 L 412.37666666666667 325.4687204953607 L 414.6766666666667 354.30343419227785 L 416.97666666666663 325.34996433757004 L 419.2766666666667 350.7009528916555 L 421.57666666666665 324.2696735038314 L 423.87666666666667 330.9205852033039 L 426.1766666666667 377.97294350464074 L 428.4766666666667 332.7021827558793 L 430.77666666666664 340.6045997066015 L 433.0766666666667 323.31874106025833 L 435.37666666666667 356.2710873211206 L 437.6766666666667 336.3833960470685 L 439.9766666666667 327.3918475796657 L 442.2766666666667 328.16610335805746 L 444.5766666666667 367.5714879200856 L 446.8766666666666 346.63265332853297 L 449.17666666666673 367.09195187699606 L 451.4766666666667 342.3264142704478 L 453.77666666666664 347.7650206373131 L 456.0766666666667 342.17592175348926 L 458.37666666666667 364.36080767488886 L 460.6766666666666 358.3387025411296 L 462.97666666666663 359.8463545120029 L 465.27666666666664 362.00638045612004 L 467.57666666666665 347.87967941997005 L 469.87666666666667 325.61271216777214 L 472.1766666666667 373.2917137234 L 474.4766666666667 314.56998053286566 L 476.77666666666664 327.53198059994196 L 479.0766666666667 346.8332963486141 L 481.37666666666667 292.199773823745 L 483.6766666666667 315.0690180312551 L 485.9766666666667 301.8367963615457 L 488.2766666666667 309.6333091345555 L 490.57666666666665 344.5700322660447 L 492.87666666666667 344.6024055445208 L 495.1766666666667 367.56020922329606 L 497.4766666666667 333.39577811635354 L 499.7766666666666 330.53545420372706 L 502.0766666666667 376.8232103431687 L 504.37666666666667 363.20901152944725 L 506.6766666666666 326.9441256645807 L 508.9766666666667 314.91516690900676 L 511.2766666666667 320.24937572733535 L 513.5766666666666 358.36523679063106 L 515.8766666666668 364.188628613536 L 518.1766666666666 363.09270185511025 L 520.4766666666667 357.31654933042074 L 522.7766666666666 274.1187109904688 L 525.0766666666667 341.1114205654977 L 527.3766666666667 312.6345352166427 L 529.6766666666666 260.1315639356126 L 531.9766666666667 323.24643410732796 L 534.2766666666668 356.2021504527293 L 536.5766666666666 335.9124569163406 L 538.8766666666667 370.5614352681745 L 541.1766666666666 347.88926818678294 L 543.4766666666667 353.8958217704127 L 545.7766666666668 314.0830465195539 L 548.0766666666666 334.20522566226214 L 550.3766666666667 334.42741460582414 L 552.6766666666666 337.3404693074459 L 554.9766666666667 340.346369677372 L 557.2766666666666 338.24869985126907 L 559.5766666666667 357.25872070929444 L 561.8766666666667 324.58361751682094 L 564.1766666666666 354.3605606285844 L 566.4766666666666 322.46230405725044 L 568.7766666666668 328.0627501415107 L 571.0766666666667 313.129379428681 L 573.3766666666667 339.6336694341402 L 575.6766666666666 354.3424824241441 L 577.9766666666667 342.4640677226345 L 580.2766666666666 359.64183105971085 L 582.5766666666666 327.1115051325518 L 584.8766666666668 349.169480534605 L 587.1766666666667 359.2228160679458 L 589.4766666666666 326.20802817327336 L 591.7766666666666 302.83452365209774 L 594.0766666666667 363.73865481183486 L 596.3766666666667 348.4959956965854 L 598.6766666666667 356.38625519769164 L 600.9766666666666 313.57815358825087 L 603.2766666666666 349.94348236886646 L 605.5766666666667 324.98401081409366 L 607.8766666666667 333.2715545332326 L 610.1766666666666 347.06265473614354 L 612.4766666666667 309.563715952749 L 614.7766666666666 349.01732265981656 L 617.0766666666666 344.7074260322321 L 619.3766666666667 357.25392542798625 L 621.6766666666667 268.99051113636705 L 623.9766666666667 361.0984153368529 L 626.2766666666666 338.0118357317971 L 628.5766666666667 351.9123791111048 L 630.8766666666667 314.3766992007211 L 633.1766666666666 372.9849634678836 L 635.4766666666666 334.4714304039378 L 637.7766666666668 360.876942468836 L 640.0766666666667 321.9978949766688 L 642.3766666666666 322.0249868546468 L 644.6766666666666 333.2503007412279 L 646.9766666666667 370.6770814056718 L 649.2766666666666 355.5334907973063 L 651.5766666666667 343.634960260552 L 653.8766666666668 312.777420510041 L 656.1766666666666 371.93493068254645 L 658.4766666666667 335.3789164972443 L 660.7766666666666 332.6157462080056 L 663.0766666666667 319.2242981026004 L 665.3766666666667 354.35042496145354 L 667.6766666666666 352.38175795064643 L 669.9766666666666 349.02083605555515 L 672.2766666666666 365.20242427726214 L 674.5766666666667 317.2781599903615 L 676.8766666666667 369.12759194834683 L 679.1766666666667 355.4806595890488 L 681.4766666666667 299.3564831427068 L 683.7766666666666 276.09529102511993 L 686.0766666666666 274.42692296348423 L 688.3766666666668 345.8582566694245 L 690.6766666666667 324.9872675842531 L 692.9766666666667 281.8583656277504 L 695.2766666666666 372.7349186578137 L 697.5766666666667 314.21203957519435 L 699.8766666666667 277.366418969222 L 702.1766666666666 332.1005850563529 L 704.4766666666667 333.0700074739748 L 706.7766666666668 321.3153635555098 L 709.0766666666666 352.39339277392446 L 711.3766666666667 310.3592080722624 L 713.6766666666666 336.17718955619483 L 715.9766666666667 337.63194596997823 L 718.2766666666668 317.85141099594057 L 720.5766666666666 318.86763885826895 L 722.8766666666667 331.298258252717 L 725.1766666666666 375.7974549306352 L 727.4766666666667 375.5205314191002 L 729.7766666666666 318.4548683398196 L 732.0766666666667 318.453299310835 L 734.3766666666667 346.2278401409543 L 736.6766666666666 317.70729489238346 L 738.9766666666666 322.77044781668235 L 741.2766666666668 316.6995945367172 L 743.5766666666667 343.3534742486685 L 745.8766666666667 359.0674172579046 L 748.1766666666666 319.7924897421312 L 750.4766666666667 352.3276342073824 L 752.7766666666666 312.84775918899425" style="stroke:rgb(27.5%,51%,70.6%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t3c7da48aabb8470d89d142bd4ca0b398"><g class="toyplot-Series"><path d="M 65.07666666666667 332.1752432290016 L 67.37666666666667 302.41666212552195 L 69.67666666666666 350.66091931017525 L 71.97666666666667 310.60277084785935 L 74.27666666666667 315.75619743378763 L 76.57666666666667 327.1207907366539 L 78.87666666666667 352.3349969360523 L 81.17666666666666 344.6701222592129 L 83.47666666666666 350.90211952212576 L 85.77666666666667 340.77262136882604 L 88.07666666666667 352.2353320730844 L 90.37666666666667 328.9214311602981 L 92.67666666666668 314.5317609875632 L 94.97666666666666 327.8148116601817 L 97.27666666666667 351.19511227877894 L 99.57666666666667 316.9990598078473 L 101.87666666666667 336.232879171454 L 104.17666666666668 359.46178924641885 L 106.47666666666666 375.6832304675679 L 108.77666666666667 356.34337093392503 L 111.07666666666667 364.25511475802864 L 113.37666666666667 328.2396095717563 L 115.67666666666668 336.36898691539494 L 117.97666666666666 362.5179169132446 L 120.27666666666667 315.6679857455266 L 122.57666666666667 291.80817017727367 L 124.87666666666667 302.8266437764195 L 127.17666666666668 327.56468526566925 L 129.47666666666666 365.53953999071126 L 131.77666666666667 350.1642222016278 L 134.07666666666665 354.53155382878936 L 136.37666666666667 332.0485439504977 L 138.67666666666668 314.3385967709921 L 140.97666666666666 342.61411788470537 L 143.27666666666667 302.78278552927407 L 145.57666666666665 362.8036773681753 L 147.87666666666667 340.87405444146 L 150.17666666666668 326.1635984456275 L 152.47666666666666 315.8691163929135 L 154.77666666666667 355.45843137961407 L 157.07666666666668 360.552376350318 L 159.37666666666667 354.19198922315934 L 161.67666666666668 330.63839481645687 L 163.9766666666667 317.54753590955437 L 166.27666666666667 280.6649197467503 L 168.57666666666668 352.36471892156237 L 170.87666666666667 363.492031033861 L 173.17666666666665 328.8372304047696 L 175.47666666666666 341.114133083261 L 177.77666666666667 313.1377034708351 L 180.07666666666665 291.75032881884647 L 182.37666666666667 350.2415815513526 L 184.67666666666668 332.234280557705 L 186.9766666666667 330.7355077344385 L 189.27666666666667 346.3650447296791 L 191.57666666666668 339.605102952351 L 193.87666666666667 336.4229273665944 L 196.17666666666668 325.67521808396816 L 198.47666666666666 327.8831168964794 L 200.77666666666667 321.875833936775 L 203.07666666666665 352.8392200420527 L 205.37666666666667 326.5972880975728 L 207.67666666666668 347.31835911159 L 209.97666666666666 326.76159992718453 L 212.27666666666664 351.21137106882554 L 214.57666666666665 320.53642183622816 L 216.87666666666667 309.6525051057589 L 219.17666666666668 296.60957090206057 L 221.47666666666666 344.7350508175773 L 223.77666666666664 343.8648436375679 L 226.07666666666668 357.7359535190346 L 228.37666666666667 359.23100099882527 L 230.67666666666668 323.51167618246734 L 232.97666666666666 289.7467275751925 L 235.27666666666667 345.3799083483547 L 237.57666666666668 298.6593336051875 L 239.8766666666667 357.6283709456593 L 242.17666666666665 333.0264240985571 L 244.47666666666666 377.0891463992137 L 246.77666666666664 354.59686809966195 L 249.07666666666665 333.85167923359006 L 251.37666666666667 350.696221390998 L 253.67666666666668 348.9451733523964 L 255.9766666666667 323.94689120733403 L 258.27666666666664 355.2056280167776 L 260.5766666666667 360.4238707480237 L 262.87666666666667 322.86124005149554 L 265.1766666666666 304.24848543179405 L 267.4766666666667 326.3206290373437 L 269.77666666666664 323.2295456827393 L 272.07666666666665 334.123374994872 L 274.37666666666667 312.99202898067125 L 276.6766666666667 364.9665880464693 L 278.9766666666667 308.3947060165583 L 281.2766666666667 335.92653208100273 L 283.57666666666665 307.69013744367885 L 285.87666666666667 304.92161001840043 L 288.1766666666667 297.455610296094 L 290.4766666666667 357.5001374734218 L 292.7766666666667 354.8188848948697 L 295.07666666666665 358.2307234405695 L 297.37666666666667 325.8632424963685 L 299.6766666666667 365.4862004304646 L 301.9766666666667 325.19797409809127 L 304.2766666666667 352.07086655349553 L 306.57666666666665 305.85703870990363 L 308.87666666666667 343.88522831262605 L 311.17666666666673 314.6642593128629 L 313.47666666666663 362.3501956590068 L 315.7766666666667 346.04592638835413 L 318.07666666666665 343.55355257123495 L 320.37666666666667 350.08582507008657 L 322.6766666666667 330.8676432491148 L 324.9766666666667 342.71740451066694 L 327.27666666666664 344.1773060990593 L 329.57666666666665 332.9313632347101 L 331.87666666666667 342.91349300316915 L 334.1766666666667 374.0325618047282 L 336.4766666666667 335.1971622867531 L 338.7766666666667 344.0419506491263 L 341.07666666666665 352.83988524419146 L 343.37666666666667 292.6570941971777 L 345.6766666666667 338.5199069621596 L 347.97666666666663 350.51408624579193 L 350.2766666666667 360.4366776216343 L 352.57666666666665 338.1772612677909 L 354.87666666666667 328.777609471309 L 357.1766666666667 375.9535151684148 L 359.4766666666667 359.9614815250877 L 361.77666666666664 328.6191337013588 L 364.0766666666667 325.45961077541256 L 366.37666666666667 332.31046222665327 L 368.6766666666667 339.09031534010455 L 370.9766666666667 335.4881268371923 L 373.27666666666664 363.2094082174198 L 375.5766666666667 356.38378275317393 L 377.87666666666667 347.00046049164905 L 380.1766666666667 356.39357001743474 L 382.4766666666667 378.22224682829744 L 384.7766666666667 316.57359986854806 L 387.07666666666665 310.9455038845158 L 389.37666666666667 345.5080297050418 L 391.6766666666667 326.90439023617836 L 393.9766666666667 313.69650428550847 L 396.27666666666664 345.6576117852863 L 398.57666666666665 347.5252018174159 L 400.87666666666667 326.4267812785907 L 403.1766666666667 346.52629712373925 L 405.4766666666667 309.7494742317183 L 407.77666666666664 360.66685646612535 L 410.07666666666665 344.290696911926 L 412.37666666666667 352.72122001548684 L 414.6766666666667 346.0764441198911 L 416.97666666666663 319.277068545933 L 419.2766666666667 309.6121696160252 L 421.57666666666665 350.5345132263718 L 423.87666666666667 334.27907578660637 L 426.1766666666667 327.02345245692146 L 428.4766666666667 313.1312401321286 L 430.77666666666664 353.3251908719945 L 433.0766666666667 319.58818240928696 L 435.37666666666667 320.87278956010374 L 437.6766666666667 304.8811002581858 L 439.9766666666667 354.38041743824346 L 442.2766666666667 352.9976774893564 L 444.5766666666667 315.8964592382207 L 446.8766666666666 342.47197925764635 L 449.17666666666673 349.10441960199444 L 451.4766666666667 345.8826353763109 L 453.77666666666664 295.33457212167104 L 456.0766666666667 332.982386839039 L 458.37666666666667 344.8969802121133 L 460.6766666666666 348.50045719932234 L 462.97666666666663 319.2632441498871 L 465.27666666666664 295.93704571906244 L 467.57666666666665 319.56671700823176 L 469.87666666666667 338.4946072796655 L 472.1766666666667 361.54528375458597 L 474.4766666666667 301.5025375955328 L 476.77666666666664 315.1383181544087 L 479.0766666666667 285.588765718635 L 481.37666666666667 361.0536896829957 L 483.6766666666667 344.0415511663529 L 485.9766666666667 309.04308717876165 L 488.2766666666667 269.01946395033985 L 490.57666666666665 313.4100806649925 L 492.87666666666667 331.4146700333576 L 495.1766666666667 350.8250759848786 L 497.4766666666667 305.05688431928513 L 499.7766666666666 318.35511811143067 L 502.0766666666667 372.86332812614046 L 504.37666666666667 342.70031699426085 L 506.6766666666666 314.88988961193706 L 508.9766666666667 325.8568774621023 L 511.2766666666667 315.2251270794809 L 513.5766666666666 361.7233744176593 L 515.8766666666668 369.6524343226995 L 518.1766666666666 343.4205759565505 L 520.4766666666667 330.46016097596384 L 522.7766666666666 320.7800834475193 L 525.0766666666667 367.2138451338368 L 527.3766666666667 318.4613214539563 L 529.6766666666666 352.79143583573784 L 531.9766666666667 334.01920335064426 L 534.2766666666668 319.06309833840805 L 536.5766666666666 325.22933346928403 L 538.8766666666667 350.5527710219541 L 541.1766666666666 296.9542316909899 L 543.4766666666667 333.166540630448 L 545.7766666666668 347.76637177300466 L 548.0766666666666 320.39899504539324 L 550.3766666666667 329.2492804858509 L 552.6766666666666 346.57244620080803 L 554.9766666666667 358.3567644074087 L 557.2766666666666 333.6925793934738 L 559.5766666666667 360.71191109444123 L 561.8766666666667 299.90418549393326 L 564.1766666666666 309.60378451386686 L 566.4766666666666 350.6306637037222 L 568.7766666666668 338.28171246509277 L 571.0766666666667 327.1927505190914 L 573.3766666666667 334.6131716382928 L 575.6766666666666 345.5415755379599 L 577.9766666666667 350.3777132526179 L 580.2766666666666 330.5545958485364 L 582.5766666666666 342.99638854704517 L 584.8766666666668 327.9313847671842 L 587.1766666666667 363.0907003601956 L 589.4766666666666 379.7500800329548 L 591.7766666666666 325.7861336558059 L 594.0766666666667 340.4999263443091 L 596.3766666666667 309.9001656792185 L 598.6766666666667 350.137139643218 L 600.9766666666666 353.77899483710456 L 603.2766666666666 362.6952774280836 L 605.5766666666667 339.93607736353346 L 607.8766666666667 322.14674126778294 L 610.1766666666666 343.68621544231513 L 612.4766666666667 331.1495399609885 L 614.7766666666666 333.42783663893437 L 617.0766666666666 358.2824672210347 L 619.3766666666667 350.8758041752951 L 621.6766666666667 302.6963016156126 L 623.9766666666667 337.4125718257433 L 626.2766666666666 327.43881846671394 L 628.5766666666667 330.59790793409826 L 630.8766666666667 362.922246453146 L 633.1766666666666 331.54832007726316 L 635.4766666666666 335.15940653163 L 637.7766666666668 330.7782881571435 L 640.0766666666667 309.2700782156169 L 642.3766666666666 337.1488180147554 L 644.6766666666666 315.5536678360081 L 646.9766666666667 359.4960632613564 L 649.2766666666666 352.98569200256316 L 651.5766666666667 325.1310691483301 L 653.8766666666668 325.0914598717125 L 656.1766666666666 380.8145073076999 L 658.4766666666667 309.6389914688747 L 660.7766666666666 341.46429972163855 L 663.0766666666667 338.2401141118399 L 665.3766666666667 312.0548252697587 L 667.6766666666666 305.9820398246802 L 669.9766666666666 343.34543825333526 L 672.2766666666666 322.79238818180545 L 674.5766666666667 360.5085150723142 L 676.8766666666667 332.51317953875576 L 679.1766666666667 287.4613507381781 L 681.4766666666667 335.6791708484903 L 683.7766666666666 353.44201228590447 L 686.0766666666666 330.7420833260471 L 688.3766666666668 348.52925730960794 L 690.6766666666667 322.12221556903074 L 692.9766666666667 334.86824167821277 L 695.2766666666666 350.789871383554 L 697.5766666666667 324.9626140248061 L 699.8766666666667 307.14871108359426 L 702.1766666666666 338.9952493373505 L 704.4766666666667 345.4383541684407 L 706.7766666666668 313.857569397974 L 709.0766666666666 330.66897754438634 L 711.3766666666667 364.0265197136945 L 713.6766666666666 301.431953799378 L 715.9766666666667 326.8508287990914 L 718.2766666666668 351.49105485805984 L 720.5766666666666 310.75322418752614 L 722.8766666666667 310.12948062387636 L 725.1766666666666 313.36733916507995 L 727.4766666666667 327.95059073258835 L 729.7766666666666 372.33664957203086 L 732.0766666666667 383.03498810522933 L 734.3766666666667 328.05343426754735 L 736.6766666666666 352.981614927004 L 738.9766666666666 333.25118010755676 L 741.2766666666668 339.3766256928969 L 743.5766666666667 354.8554961175009 L 745.8766666666667 351.1296987969798 L 748.1766666666666 358.53882540041116 L 750.4766666666667 331.9330709976073 L 752.7766666666666 334.84883991602067" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:0.7;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t72e48af3bc4141b095a2c9b8b2225c69" transform="translate(65.0,390.0)translate(0,10.0)"><line x1="0.07666666666666667" y1="0" x2="687.7766666666666" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3000</text></g><g transform="translate(230.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6000</text></g><g transform="translate(460.0,6)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9000</text></g><g transform="translate(690.0,6)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12000</text></g></g><g transform="translate(345.0,22)"><text x="-38.67" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">MCMC sweep</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="te4008a3bea374208b40d4934f73ab5f2" transform="translate(65.0,390.0)rotate(-90.0)translate(0,-10.0)"><line x1="4.785962445770409" y1="0" x2="129.8684360643874" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(28.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(56.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(84.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g><g transform="translate(112.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(140.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3.0</text></g></g><g transform="translate(70.0,-22)"><text x="-83.682" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second cut (the positive gap)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t59686cc9d7b648219f779992261ccba8";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t70b6cf52d3a343999b294c0e4aebbdca";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcdbc81fc62524fccb4d3fff4a8f14ff5","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [0.5526596180347199, -0.4791504390495333, 0.2740415957517369, 0.48676902232354363, 0.46236426793091073, -0.08361841990620958, -0.46130189508879504, 0.44594388331695506, -0.1562735915256355, -0.034390560990654545, 0.5745597136931502, 0.7738894332945844, 0.8709968379680716, -0.29101033623094164, -1.2581842971878072, -0.7897976047050496, 0.6664259707718061, 0.3279926198734867, -0.46820000061471745, -0.48184235362368066, 0.25478259110723966, 1.0337581294463434, -0.3417832523574274, -0.17304525388131334, -0.19943837463437125, 0.7365194153644294, 0.109244785696231, 0.47545171080099025, 0.2652840128006911, 0.06355389683944969, 0.8681199575099007, 2.151946138862271, -0.5785795348240714, 0.509735309210767, 0.030417148921633136, 0.7036406453625186, -0.10976863450266902, 0.5598988875147864, -0.41520452135022745, -1.2323221634442503, 0.2564288069802671, 0.7178807138321374, 0.9154502103705147, -0.01923149209753562, -0.2714080944477807, -0.7961928356424861, -0.3851752283733053, 0.17605644623663355, -0.2712174618180896, 0.21610811403746133, -0.2940163131032625, -0.5486269765082704, 0.2646787288803517, 0.12653959100382836, 1.4864350550972434, 0.18007274103426013, 1.0035281482535818, 0.04745901745486987, 0.5252693846272297, 0.9155467612131167, -0.29674415879968147, -0.13705100012747298, 0.34709881857903063, 0.17147995644519326, 1.8159121647619616, 0.20900558134505515, 0.9442645107520001, 1.087451983128524, 1.5195089267135584, 0.26558051220156076, 1.2956685810725403, -0.5246912933915359, -0.22306524690058627, -0.12491477709463654, 0.46799255767763653, 0.8575454745355072, -0.262814765495931, 0.6072858875177158, 0.7292917668903456, 0.633716124853884, 1.053070485813253, -0.7409064921229542, 0.3766970859210761, 0.8262383707041522, 0.6057401209251789, 0.8329380908943167, -0.6576871352153135, -0.19603956669520994, -0.2064369135108668, 0.7659344146393468, -0.14065179729157662, 0.2939376621697898, 0.9688662114911468, -0.18856636879185584, 0.42130587857799456, -0.052936039183092254, 0.270283272594598, 0.31980252544125476, 0.9599603041388289, 0.8519674268634515, 1.0490130590373772, -0.02693280464365528, -0.449811005260299, 0.9194836657326234, 0.2093709956823368, 0.3985205243198148, 0.3224785049209147, 0.5850403998794015, 0.9570063187349122, 1.3010372034870263, 0.3257282591443662, -0.5945502531569712, 0.4292693275015048, 0.9998426445922074, 1.1654106168844656, 0.7611224513056606, 1.099465736788276, 0.32330621369648027, 0.12765313691936325, 0.8466889315064846, 0.16694661189743287, 0.4316527406281437, -0.1012471309778135, -0.4227750440485814, 0.015028785074583047, 0.12079579724595238, -0.515942897515818, 0.6613849446992066, 0.477726863828426, -0.3764732549932571, 0.65053519986858, -0.34228249102829633, 0.3701866312667338, 0.19667991609771596, 0.7946788136123921, 1.2412096955242278, 0.9644241798704051, 0.020349487322556217, 0.3543243767184318, 0.3911656771933665, 1.4175971906922884, 0.7555079571295846, -0.1885893427228203, 0.32374061325576114, 0.16745461220808244, 0.09041270815446331, -0.26376143784765244, 0.5193903031225776, 1.4693784371390102, 0.23677582615974116, 1.1997873761432878, -0.08134629134633092, 0.14264420868229477, -0.5695223225960099, 0.35786852101423694, 0.403429592381166, 0.6209919292282843, 0.8615360263714466, -0.4428912109340344, 0.3974676125297444, -0.6906218290912265, -0.0002665225981345887, -0.4711546057778224, -0.21500519469321494, -0.40649439283115985, -0.09089693536394676, 0.6991884790851474, 0.7537467357060473, 0.45989838162231095, -1.6742102599281474, -0.9703642903845439, 1.0578663707443865, 0.22611572836410318, 0.23129626153498795, -0.7267023666732907, 0.3809682598498022, -0.3666300233827355, 0.010501927832915245, -0.1736680419461211, 1.0521252734553634, -0.11072899562799685, -0.38089200413779056, 0.49203322609317146, 0.49784349002221845, 0.1285802546625548, 0.5604028766364387, 0.23298065673852764, -0.5772687978313342, -0.17368989179049366, 0.5256526479417482, -0.37319350965930453, 0.6732088514503565, 1.5805879681901758, 0.39499691474546367, -0.15134634997183524, 0.34184509744319325, 0.3306644168834333, 0.5638349457533052, 0.14573650368674562, 0.5331513708145279, 0.9736355258201416, -0.2988650174131189, 0.5910261431062279, 0.5541388903382882, -0.5453617229134192, -0.4529691115628086, -0.6118879175734102, -1.475738896325011, 1.1434693987352544, -0.3360715648178257, -0.008687390023579468, -0.4720069060978203, 0.12773916706299454, 0.8771196030301261, -0.019698051944763942, 0.29252038610575126, 0.6024276198289652, -0.3894517541727092, 0.5171449232219831, 0.3816788019372027, 0.4726325216336299, 1.004927877238643, 1.3010261239769978, 0.6292404636728499, 0.5525355139957375, 0.21876449372673856, 0.15377052144495115, -0.07252537601013032, 0.52409958318644, 0.7214672082728267, 0.4808281033610645, -0.01624826645589003, 0.33597727500242025, 0.812102546792021, 0.30484624943056293, 0.19599736534015294, 0.7610861761040695, -0.247228215357305, 0.06543258090835266, 0.0737118865513608, 0.1349606569624816, 0.7125195046463627, -0.1298691301405606, 0.647839759367576, 0.525099764417061, 0.434241022825132, -0.4850038773849942, 0.4436253751276626, 1.4394227195780658, -0.38503388513464937, -0.6637667314414444, 0.1919450219847254, 0.14617561392798256, 0.08735194339290761, 0.12334312428947805, -0.1971752235997099, 0.7997723833024911, 0.10414993765960004, -0.6080125347289655, 0.08267186044748248, 0.46318321479820884, 1.1725730543872235, 0.06696156204686707, -0.30955354710949834, 0.3727255242997776, 1.2336746334225772, 0.7010153632872452, 0.8574166132647592, 0.6190589991640424, -0.19853557644421832, 1.5316185389860235, 0.9252331919944745, -0.39060089185808866, 0.799766068564721, -0.5427612534564861, -0.25512104932353574, -0.6422052160242339, 0.3605263242847496, -0.3933957035895671, 0.332656824446198, 0.2946494153906269, 0.6139068451324876, 0.5408269353991133, 0.06964140741197206, 0.28774689170563744, -0.013122178748013719, 1.270915578839862, 0.954849404315812, 1.1759403285700731, -0.20443885777232654, 0.47930447456033287, 0.009668712679241988, -0.2199305261878997, 0.7378043959366253, 0.6411512483127098, 0.8216622417668837, -0.45311437887169925, -0.5956826408467236, 1.721548087896864, 0.2257386571387422]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t918155bac585484dac8473bf57b2bade","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [0.21360424034293476, 0.22414359970142092, 0.1926837109810963, -0.03187300386234228, 0.781485809202546, 0.47003184706174606, -0.609058840932841, 0.05204504913673559, 0.09524453987337211, 0.21416894439541703, -0.3673345256478221, 0.2755870748035211, 0.5842490578761608, -0.5001521886444072, 0.2553715969177821, 0.722315914304114, 0.3113803305170746, -0.7699923323449188, -0.5769027163445136, 0.6168571776116676, -1.0036180097622378, -0.22041033145725197, 0.6869931003162552, 0.5847658162300702, -1.1160593023516026, -0.10228381132019122, -0.9309248317393938, 0.8260059297776772, 0.006534486557210187, 0.316156400972033, 1.7049592443737764, 0.12297100985583997, 1.1087163270588258, 0.7095813544960865, 1.4816946172337984, -0.1879179768332362, 0.18188992828526793, 0.45103332445075534, -0.2573491778825209, 0.8559346409231414, 0.8847069326409407, 1.0436916446034201, 0.6228325224026068, 0.22431177885139159, 0.5887906961588062, -0.15604911346979794, 0.6461271818088228, 0.4915856839899022, 0.2108268661411586, 0.41745389522686427, 0.09819214690315689, 1.4251418468417418, 0.14619196831027967, 0.7311955096364298, -0.03994770702208162, -0.5335912498728493, 0.6752582552861209, -0.19842825762021815, 0.6216976148287425, 0.8712361879891646, 0.4496664099258576, 0.6184238707095678, 0.46258853348760626, 0.8139566177563728, 0.19709098901587102, 0.601427805215236, 1.0500852678351364, 0.39733784239194975, -0.2549285859087151, 0.33263838230519205, -0.27556883612490224, -0.48505051115680076, 0.09149318050394185, -0.5568086752592697, 0.9780004905937331, 1.3374983740140463, 0.8222900872545456, 0.45264848068828945, 1.0528459089859497, 0.8095627630476053, 1.3367721672714312, 1.0049469195519067, -0.2892263180754526, 0.4500103102877674, 0.5813134502398423, 0.5915419384383749, 1.030677142277672, 0.9628949830156426, 0.07954137794581703, 1.95962229071858, 0.5192184606669744, -0.28465864005494046, 0.03512157932744859, 0.2804613472481482, 0.8283295781147914, 1.0430821486976314, 0.530784996867204, -0.019306130764702126, 1.5142105244038933, -0.4027388669822879, -0.3658808265006145, 0.3511117584955312, 1.0192190483381796, 0.4941768392231867, 0.14771457015873418, -1.2136610496760885, -0.8364920222663262, -0.024406872935746005, 1.7800512905107804, 0.04124749305605111, 1.008910872167324, 0.41750121463933326, -0.6709132953497082, -1.0168137699213329, 1.4761904943384927, -0.01840781189207852, 0.8156548124675471, 0.6997826972985813, -0.8621979176518411, 0.2977054639706471, 0.5204741215797366, -0.19479490549653955, 1.0305364842167297, -0.4483164456068926, 0.22878096315585858, 0.03819572263378883, 0.8848986350386334, -0.3124225610517343, -0.33683794826724656, -0.006077415475565187, -0.266997617535573, -0.06279298275545614, 2.41652786333813, 0.7749852985934841, -0.3900739415422445, -0.43587172674781843, -0.07840114691345355, -0.2391034442020969, 0.3558097530088966, 0.9611532086232337, -0.06662174078530722, 0.421592667944797, -0.23324917361314043, 1.1697408264684435, 0.6015998477785239, 0.5900342398788316, 0.5515737190173086, 0.08595785145162618, 0.006313911629965245, 0.8108045053827058, 1.1900437342344476, 0.9279003993072507, 0.24104136373521842, 0.8107824700082578, -0.16652264176753245, 0.5657204212577289, 0.3156517179165055, -0.6240301493216579, -0.534927071060632, 0.889261896733929, -0.13687976910555322, 0.07003796541626565, -0.0692980556309865, -0.1521990298222209, 0.40212213182891393, 0.18489882097218358, 0.858867322753717, 0.2389174547976506, 1.231166493581483, 1.0725905105521991, 1.0454930213020779, 0.10288618086325829, 1.0971906667286238, 1.1135533401506168, 0.3436174595276419, 0.8271641227644682, 1.1776654697351097, 0.03564289398102963, 0.3385886287752236, 0.5245155374113882, 0.5428155397530547, 0.22271756270277832, 1.347059373614393, 1.364586445657598, 0.8776444274575063, 0.5464027050753463, 0.33168205019382246, -0.003798875993159867, 0.5217296065315877, -0.8988138359264306, -0.5801109133512607, 1.807615034334671, -0.6363361876044882, 0.47868428463812007, 0.8328239846246042, 0.8837175032726161, 0.20730475069335125, 0.6848201613904583, 0.11990526839798604, 0.39713755161356157, -0.05743610127030063, -0.4418993629228303, 0.7327516897192741, 0.988115113573555, 0.6715881059354329, 0.11497474562419452, 0.08395212538143591, 0.1548322262692099, 0.539044535242515, 0.09656020762737616, -0.47716909126452894, -0.1367704508420254, 1.8911525239991984, 1.0812082551999211, -0.48864980260836377, 0.21837248539153137, 0.020385604786783862, 0.4631531414915364, -1.5518546618701439, 0.055101849803073276, 0.44634170593538014, 1.147125255907649, 1.6522265590706047, 0.24112091308130293, -0.08001422175336027, 0.2921828635819886, 0.4053100654075439, -0.09402898390900032, 0.32520290832608717, -0.1142753439399865, -0.5796162533573085, 0.04234144196569872, 0.6590972678688632, 0.11456786929218024, 0.6955530727113409, 1.4762035035467835, 0.34310918816922675, 0.6137294483712733, 0.6621092501485066, 0.05822961877320876, 1.0452110327215693, 0.20781079779374062, -0.039584868760530745, -0.5874003871292279, 0.8867963360607258, 1.0333542338952217, 0.10296983971278806, 0.04593519930189233, 1.0022742901732768, 0.7345072399640844, -0.1572502967434059, 0.11357155146056241, 1.9089111186994094, 0.704757431872345, 0.8763692321868323, -0.5667070706085712, 0.37737606274315366, 0.22073067858976, 0.2631426876865669, 0.9830979915311817, 0.3005883774722586, 0.36991714038341755, 0.04507794239864475, -0.222907896367529, 0.9654712751161896, 0.20014954581373975, 0.3693186081399522, 0.7251555832586873, 1.470039826319034, -1.6448362145084952, 1.0945929046941567, 0.4665833605814235, -0.01983605212609602, 0.05346574968663052, 0.8713033925926273, 0.005444588659220467, 0.15108879748369936, -0.10737333045950219, -0.26357230601098325, -0.4747673291872385, 1.3449344471830917, 0.40292396532956765, 0.16207089315794643, -0.4732538062660464, 0.8148196695037541, -0.16861132082015484, 0.042652483042333725, 1.1499125584554446, -0.030500550887522307, 1.265758042792383, 0.9900201517624361, 0.2027001378056275, 0.1586131011690795, -0.251942986873535, 0.35893185536549843, 0.8358764836520935, -0.69974646750096, 0.016514481076821616, 0.13638441719220842, -0.297161698357589]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t94d4b1abd41d4409b59f66ff48eb03f6","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [0.8823283610318668, 1.5348230605516773, 0.8116588329344706, 0.47193185624227696, 0.8072448212081247, 0.7688119863240082, -0.06890781288984146, 1.4860518669383735, 0.6367465070091838, 0.7113546010443675, 1.0272111207088903, 0.279488842792521, 0.22593248121817538, 0.5502781222681854, -0.0966449839619569, 0.678404666003247, -0.14604748246393756, -0.49169400992275425, 0.3937639235468507, 1.2244564349857154, 0.6129046906610701, 0.9915338139069354, 0.2339455547071045, 0.3398764376648171, 0.47089583494967124, 0.6023938160733453, 0.42894450764890935, -0.07566719511407874, -0.1310156721036586, 0.7502788158654037, -0.15174026171352556, 0.6764691450210535, 0.6104130661475344, -0.8060727277520507, 0.6983435407842037, 0.5184740714958486, -1.0787019858504232, 0.015910676883828523, 0.5308856862416591, 0.36821866902911926, 0.44911861560396027, 0.9438016702318869, -0.054669777343283904, -0.09044030341895579, 0.7629497264996161, 1.1597914144750783, -0.10054985350035035, 0.22833922069860235, 0.5151518559769152, 1.755089269283195, 0.4585588425166846, 0.3620367856045549, -0.039654616448960706, 0.7961253526824075, 0.6272828468737661, -0.1485649319286449, -0.0032945109319434604, -0.09969950344735859, 0.7139546472477234, 0.5873869045013662, 0.9439008303108535, 1.4106856118447175, -0.21205214906884104, -1.0490140817759455, 0.69210584021694, 0.9847706440801717, 0.391521505870866, -0.7504861689467774, 0.36146742916171487, 1.3168126770936128, -0.08191463134940748, -0.04500733125326243, -0.5346034786453274, 0.8020218531629748, 0.43752762357026237, 0.10061265128560161, 0.8047455982230053, -0.05880864106595445, 0.20008868158843104, -0.6022634102790336, -0.019273732740530108, -0.04083449725767372, -0.7547115342914335, -0.44566428410711667, 0.8313847269285074, 0.6602960328801614, 0.6269883959527593, 0.8730237486187439, -0.0064129498138508975, -0.1361465596315813, 0.10856952668397984, 0.9494838300680819, 1.6791260294022883, 1.0852239767829537, 0.4722952003983629, 0.6894144788931623, -0.6486734762976726, 0.4580256544623144, 0.7041437768175811, 1.6277739106109268, 0.7641027543908647, 0.44707191201423885, 0.1286798936948875, -0.2048167848591244, 0.29478361233057304, -0.6779647308640727, -0.2433419124266863, 0.01144836759777998, -0.0343900342196608, 0.5659528338272545, 0.7412068735640269, 0.06984882525209589, -0.35652628010731047, 1.0114104575872311, -0.055577074841535616, 0.5621574772590946, 0.2763953699863433, -0.42330375915584484, 0.319768650509295, 0.3857858043264132, 0.9514389053952444, 0.7789764105152798, 0.09621003187515423, 0.6210838433617147, 0.026233863371885303, 0.35170801437789057, -0.18897570843020622, 0.014955110252033582, -0.7171675314642044, 0.685076687921212, 0.07442603113750203, 1.1578055124267017, 0.7557466067375919, -0.6651825232919367, 0.6469157901385552, -0.1003098437190651, -0.046048357472852415, 1.1532936540986416, 0.20807879992677142, 1.4808821145950932, 0.43001657741216687, 0.024812564801966586, 0.4483489089812008, 0.1184343983654873, -0.1893252256282994, -0.07101842806736906, 0.40258617897953447, 1.3615586830116608, 0.7317253764894015, -0.4241388322609529, 0.40933095529574615, 0.4625518919834217, 0.7881649122938738, 1.0267167781580961, 1.2688818359384684, 0.6913554805071596, 0.7886924026865004, 0.05692675083651283, 0.697798270954969, 0.590985212625702, 0.6808928032165236, 0.11511187214225674, -0.29085579177661736, 0.013196405083402182, 1.0082730272563973, 0.30959892980823905, 0.7347265228868791, 0.3513583049865149, 1.2969172667794955, 0.4100972130178625, 0.21757349194549108, 1.1505436979082064, 0.42688304864465837, 1.041617755539047, -0.4120636823227537, 1.1381756467697222, 0.7020802854210542, -0.3120095480827962, 0.19293612962088214, -0.16209935792428892, -0.6756988621941632, 0.9920262346555683, -0.34110561653842153, 1.1944145686954706, 0.2561077658126095, -0.2697404609475821, -0.6266416305050613, -0.04872745406697125, 0.466936001129565, -0.09565764945982738, 0.12459597130633701, 0.4834041370315164, -0.028913618389726448, 1.9625179762110438, -0.5148135176461389, 0.30003530157378405, 0.08787178444637733, 0.13640768164368441, 0.4304379660819206, 0.449756417952941, 0.3772386602783389, 1.3421620070867235, 1.3052620015590253, 0.3609471671446089, 0.2508931554006414, -0.1895414058693825, -0.35875152242325486, 0.4448094787484316, -1.4393207197175903, -0.04338589930783917, 0.3322052030935588, 0.5131686884133144, 0.09504699948239655, 0.36364917546071807, 0.7540716209985466, -0.6262238746218998, 0.4179732663342279, -0.003164671463940387, 1.044201753979603, 0.6673200519299304, 0.1760020995391475, -0.08990222764183045, -0.14791199056956683, 0.6043917791365458, -0.28376895324791607, 0.315836808531107, 0.41869601839780957, 0.26455774857201486, 0.2884969431885842, 0.48263707074003614, 1.0512460268888295, 0.4210576190987122, 0.5759001385841684, 1.086005983126966, -0.08662681540554007, 0.7473108287486884, -0.07493066804089593, -0.2970017925918773, -0.3317551805674101, -0.04998603693387543, 0.30686539506131094, -0.18807483085261317, 0.45590279102649733, 0.503068424745443, -0.17154579279028995, -0.4178123267772628, 0.464589198834326, -0.07181746704229224, 1.1678949185993346, 1.3512870452293804, 0.07798309467329685, -0.7065717292749925, -0.421771956979303, 0.08457974479042904, -0.05003293556512887, -0.2224270264544488, 0.29837754188693, 0.2319846050529297, 0.05236491976145685, 0.6739230995794513, 0.09791851352401137, 0.1154642377888905, -0.366138585942657, -0.8176490200006318, 0.7057236475967862, 1.79555658794405, -0.7282417387345164, 0.3752188981939678, 0.9960536781633909, 0.9809813402286189, 0.6099970703603796, -0.2394277578424186, -0.2454392733716771, 0.37324046471194877, 0.7612975180554583, 0.752655823715098, 0.8182068924616706, -0.3952841312737305, 0.6289302870083415, 0.4493019944629125, 0.8902030758591652, 1.379458848499395, 0.527934433089709, 0.3998571040371991, -0.5101168544457724, -0.3568053011391077, 1.395395520132499, -0.4308746038157426, -0.6039684202118305, 0.5997323251556113, 0.35411021635388096, 0.5484232696848486, 0.2848843667612792, 0.17233850806196366, 1.4154970936276914, -0.11816566155926597, 0.46258931666621717, -0.27686863633201353, -0.7659809052518697, 0.291068691996277]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te4b1fcbc0b3546dc8f7bf43758a2516c","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [-0.11679374257545559, 1.3131254110972135, -0.37790818655529, 0.35637484345954723, 0.2199568606705098, -0.28713437366742484, -0.2708460402546782, -0.09740142541986341, 1.1840201730915403, 0.12976344271786816, 0.2306853388166242, 0.7373476652355666, 0.287559858698149, 1.234669565982669, 1.4371814713420266, -0.10212790049083492, -0.03286580952074797, 0.30784130708067026, 0.8168300972172283, 0.00954442701746433, 1.3249860787961676, 0.7528069713918357, -0.0016204505113273718, 0.7058461038843795, 0.5129318043030282, 0.7413140888713718, 1.126437599874359, 0.16777380235721173, -0.24205636839497977, 0.3245530736300173, -0.08116669234390164, 0.012471872501112539, -0.3624818679779962, 0.4235452200472884, 0.06466484692264414, -0.12921491551901654, -0.24770076341129632, 0.6128097807801561, -0.27172386468295046, -1.2467764917841904, 0.054301789126425345, 0.1504438736054243, 0.47343536308451933, 0.7091716000085891, 0.12855432687311402, -0.17185170901887975, -0.696369224949385, 0.1497740487006724, -0.3695641204966419, 0.47076394968289703, -0.27001237852305704, 0.4035712641293292, 0.22998481530912496, 0.6219376044378493, -0.058896875691676134, 0.31533510160935785, 2.0775586734155898, -0.0026940605103148024, 0.2856198381595685, 1.5319994694424903, 0.6949339207437707, 0.2803478251186564, -0.4583106627130886, 0.10097193632251496, 0.4616388297666141, 0.11604725987692455, 0.09267870213312643, 1.1600242852254983, 1.9561627779035387, 0.8952954537382614, 0.13028588460568585, 0.1924151724914499, 0.5391140353199728, 0.06875641191891985, 0.40392402033979213, 1.6372766488091692, 0.0007813031984628717, -0.35627023600594254, -0.4714649423319133, 0.24824083818404624, -0.16419785413655794, 0.06548005110636068, 0.03944382332751953, 0.15215864446738014, 0.5988615735196889, 1.092302924089666, 1.2904548310813917, -0.21243309489330509, -1.0387469257750626, 0.7832210721049554, -0.43907722868229127, 0.4495658640546671, 0.23533292508510747, 0.37316661309808996, 0.4704566576759265, -0.3114695942719027, 0.6026461550176431, 0.7412712984155133, 0.028826621067850583, 0.9620023775885743, 0.30104544536612227, -0.7159502071513688, -0.2112383606002815, 0.3037078153921602, 0.9826642715483147, 0.7529649254815276, 0.7832819156550159, -0.4330522192331141, -0.14945072732694198, 0.5941969969744748, 1.0060491158219265, 1.3174864720127553, 0.48503793762664693, 0.46868871936803763, -0.40299308021252545, 0.2615432511322803, 0.44319067115785976, -0.5017077645808747, -0.1296614820546948, -0.34180710265875014, 0.3276648762331072, -0.1525690987895599, 0.8357778721155275, 1.157045550597851, -0.40921138530934675, -0.11689275489468509, 0.040283436379989185, -0.391350182675593, -0.04711494573773674, 1.1967319151386389, 0.06587189601170906, 0.4466327084124052, 0.9168620651798032, -0.43116284450576864, -0.412622184425952, -0.4980283510451219, -0.3833596057781321, 0.022189192658818732, 0.4351780340316499, -1.0701019604381885, 0.7117231829368297, -0.18056693133548338, -0.30516393731878216, 0.531661250202425, 0.3147264399338834, 0.16106178212698924, 1.0452641044913804, 0.6112344935301466, 0.6276356390469631, -0.02767771223347986, 0.18281705980515967, -1.2384415324893263, 0.1516411890393658, 0.6103654855108751, 0.7712961615163806, 0.14489441861037372, -0.613392920658583, 0.6244885369989386, -0.5959108659552875, 0.37756064449356014, -0.0588855213264697, 0.1875325946695922, 0.31532588350055535, 0.32989889017813073, 0.53791556632536, -0.10352203181257855, 0.16856990040428912, 1.2449144525919986, 0.9215864625187161, 0.48759475110699335, 0.7901153467374051, 1.2466644220159928, -0.15186353543873776, 1.5584460456559022, 0.8996246714232252, 0.8192628915157859, 1.3149361977963436, 0.22710779815289647, 1.1596064779485107, 0.4714220794125022, 0.9194324006144293, 0.15931262164534665, 0.9010852472141706, 1.013328835905173, 0.5625318092758052, 1.6112978666953752, 0.009351056189787245, -0.1241005617322623, 0.939292361567234, 0.46838374683417694, 0.5169028428432129, -0.07234571797820652, -0.2669978540076484, -0.004868543642722094, 0.5529464600004186, 0.7359215346282666, 0.4895459829602361, -1.1456138506480609, 1.046419870023134, 0.5367751051255951, 1.661827426091322, -1.0799863015507638, -0.3814740270559812, 0.21940675884961497, -0.18824704629438116, 0.41402931068473636, 0.11146354596368618, 1.385176157546417, 0.15370045659814455, 0.1259144297890894, 0.517521544090727, 1.0080869012930447, 0.3096725187888151, -0.6258711422549698, 0.6561479496678123, 0.30734411508183385, 0.6817916047042993, 0.08119910762882804, 0.6606343822528766, 0.4314543278772007, 0.4187188335608537, 0.27488131960246315, 0.5254617637526824, -0.8433011829144857, 1.2193801208984532, 0.6657607841891414, 1.4024595463899316, 0.31965915648093546, -0.4872444893636392, 1.038728566010838, 0.7787154610447149, 0.7109929992846156, -0.2459020153744846, 0.37435289478422895, -0.0070957620194077725, 0.49115824426255494, 0.27479399069065835, 1.065271278042431, -0.06994361826539636, 0.18491650166508802, -0.1943240049173039, 0.627955680564275, 0.43893087653014545, 0.6417144181592321, 0.35290996223343524, 0.16022890462662084, 0.9230073778624717, 0.28814832436758153, -0.05341675914943861, 0.6967079507211563, 0.8698321485587877, 1.1618898890903786, 1.8954571885381253, 0.08869612229412085, -0.21007460358073424, 0.44777107052034604, 0.48936131158847496, 0.5671097254639388, 0.051181991477373075, -0.7139463534539163, 0.2821119138152292, -0.008987136752637376, -0.657529813729088, 2.174535236581491, 0.15809266253214227, -0.2668859643715751, 0.2249752358131812, 0.3027743602032765, 0.1350153630318344, 0.5560728963186247, 1.1490029276809877, -0.14611621325569413, 0.1958920671652359, 0.06729112117628924, 0.4908387295775149, 0.058230577589138244, 0.10616254313853948, -0.07799694534285957, -0.20829825950735611, 0.54442185881668, 0.24643250664439348, 0.99401488229881, 0.8133288439847781, 1.0185331879746935, 0.45456732087932966, 0.8057715952432264, 1.342793274437989, 0.70002843626089, 0.32705029361633575, 0.8707039083479967, 0.9383689248562792, -0.9024515179902873, -0.24192494394640657, 0.14770842749148977, -0.14386389853984802, -0.5770297559845406, 0.9929061460009614, 0.2436066728885713, 0.13264359142258128, 0.5272077358486249]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t58b6e53088244ff498f5ca23103fc98e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12000.0, "min": 3000.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 690.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf5652044391746c4b10d1c04b050fb2e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.41652786333813, "min": -2.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 140.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t111c6bc595b34fb8953af1a881084322","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [1.545060347467204, 1.0760388048108291, 1.50651029673556, 1.8904410637790532, 1.789727715186882, 1.6196409009054213, 1.3338886338456997, 1.1948310662062593, 1.2833200791698725, 1.7699700102311366, 1.1508570065019892, 1.9115128482750232, 1.2393272794003563, 1.3646867348335308, 1.6157867463005837, 1.7791767047270668, 1.028505670805699, 1.827587367308632, 1.2740170759674714, 1.63610652250905, 1.7595034698456267, 1.6989661157619158, 1.0521285558862319, 1.6474690607614395, 1.330887690572568, 2.005069918174141, 1.3578594796896601, 1.6412601455840081, 1.397439436655416, 1.1819170168762125, 1.4335016489068624, 2.1348677186251463, 1.2585394595260457, 2.099531600692651, 1.1463876885369522, 2.008490621198828, 0.6147257990549544, 1.2152450639338668, 0.7948332338204155, 1.0870111385125243, 1.2171743913277304, 1.252201305979386, 1.2184636194815985, 1.0958986326561495, 1.1054865475902327, 1.7272478800802842, 2.128408190664038, 1.2338381839378232, 1.3207863640464768, 1.398261122931765, 1.301872641484668, 1.6363752775524356, 1.7192847533378244, 2.2483551274252176, 1.5981576745338149, 1.3586182164410758, 1.4804775816011524, 1.509435664469573, 1.8734258121203204, 1.621244338272204, 1.2542273033695501, 1.2928216631167173, 1.4516842023604644, 1.5038265190811004, 1.558578215950124, 2.0403116232943317, 1.3188183920487946, 2.190006535650224, 1.4201570786511748, 1.1486696335912072, 1.609539677555523, 0.925959009080007, 0.8652354655347392, 1.1053468015714778, 2.0207533897328633, 2.377930904299736, 1.7604962095173018, 1.468846318535865, 1.2613160381493447, 1.3488753595960907, 1.4662600860415393, 2.031281893469694, 1.2427032735058643, 1.1437088745771296, 1.8667544726388765, 1.8097375241311393, 1.1897535057797133, 1.2434769959544665, 1.0923153883022738, 1.0493672626901973, 1.1059292500528817, 1.4018917210690134, 1.6963329718092166, 1.2699835066292406, 1.4398951161696436, 1.4010504217763013, 1.2513276696509026, 1.4682274322997564, 2.027794869815865, 2.3481578780158205, 1.3237620821152927, 1.3044942259336036, 1.2140215073170353, 1.7459733036936298, 1.6899790293067334, 1.2909744684561075, 1.4857919935491868, 1.3892721529020453, 1.6447239353338539, 1.6561094999906127, 1.3658440627213082, 1.2869928538263355, 1.3250650046235184, 1.5374293966725656, 1.6495057828005655, 1.7871913624953424, 1.9413885267481013, 1.5238411811162844, 1.244309906394673, 2.416864056088373, 1.3785820700698002, 2.2606507692254807, 2.0462016882612954, 0.9506460093651908, 0.8857868863711655, 0.9413976009857404, 1.5174916425409066, 0.865261108880481, 1.9595267015228885, 1.5306121159169588, 0.8319917312517451, 1.1897558017916396, 1.1631450559540246, 1.2719264346850114, 1.336898203151143, 1.3071292631406948, 1.4401270697695865, 1.8138798752148604, 1.548716551485316, 1.6068972260218157, 2.0062582040323305, 1.7417278331112607, 1.3964410119716906, 1.7107255339621248, 1.6460720103591773, 1.779302880282885, 1.4481980052446395, 1.41065495981234, 1.31790956359452, 1.5777154518454861, 1.1021782261649362, 1.0987524027810986, 1.1113919986744674, 1.650657593895213, 1.1682919525044941, 1.0559874350624392, 0.9511404891551097, 1.2367458605868593, 1.2410734160872416, 1.2287703147493618, 1.4038308288623476, 1.1171013227174689, 1.348247419951993, 1.9824209317393415, 1.2054359126441825, 1.5496475436660824, 1.5342487619589777, 1.3828842443334075, 1.5958223893888583, 1.0381405484507737, 1.4336460005303846, 1.9220645009439308, 1.613731850228914, 1.6925230652050458, 1.1219984429106769, 1.5845378797470409, 1.0022757847275028, 1.5341498361018475, 1.3511286975077883, 1.16709307927161, 1.805464033065426, 1.5438212484063636, 1.7961755761742826, 2.122377558871888, 0.937918019668626, 1.5573497223012172, 2.224915131488336, 1.2070717131376834, 1.390133899874207, 1.687507053297256, 1.228738326101318, 1.199756625099555, 2.078205768098878, 1.518755245405855, 1.7802754917039734, 1.4368798053418521, 1.6072456086562164, 1.5289514671371927, 1.6268405073779495, 1.5160807416959048, 0.958116586682886, 1.488956024924371, 0.9706791853158137, 1.2103013459772627, 1.5080756468224896, 1.560469023894173, 1.3796891607727877, 1.0055193300063623, 1.4290030767079707, 0.9303597856713525, 1.132362950477277, 1.4723622864045216, 1.422182201549541, 1.027445016404572, 1.1289275723873113, 1.467821991524949, 1.4065995566422822, 1.330132675689011, 1.9336443533704384, 0.8793667048623752, 1.4055799269879672, 2.033556237871349, 1.7273536940730416, 1.3799707904564413, 1.5614042394977647, 1.546396820509193, 1.1688167465138855, 1.5990575211495275, 1.2671089176979164, 1.3704080982244762, 1.8693124919260606, 1.8733988947703704, 1.3724168375500387, 1.418535720161156, 0.866470191250313, 1.2095997971389147, 1.6642910441285532, 2.27068954694925, 1.0569645583571314, 1.6150641149415164, 1.6420285589600558, 1.762215635559248, 1.5245058021764488, 1.2489997561163955, 1.7528181682901585, 1.3235507722211879, 1.4052397641383227, 1.1435439881205214, 1.5176533828227947, 1.2394991145771501, 1.5829533618615321, 1.3352441642126953, 1.5174861963512505, 0.7730903657208843, 1.6605609317431076, 1.0388586094223726, 1.437731867346801, 2.2603319078977946, 1.8905895662080745, 1.6220540310562832, 1.0146427700018825, 1.623656225670116, 2.0131864122603265, 0.7070824226080983, 0.9367779272254658, 1.661473957131217, 1.2225247593776813, 1.9097923250843105, 1.3178559146272704, 1.3057597259592355, 1.6320501635680262, 1.653781962921887, 1.369274921829624, 1.6240447462477279, 1.3736630499768545, 0.9686784227026358, 0.8744972953717431, 1.6843275642936586, 1.6030289916901075, 1.0086656940436098, 1.4293416663375542, 1.4276987970049333, 1.245275931642607, 1.287297576480134, 2.084056482888948, 1.3552201176750007, 2.0464417342190777, 1.509614550255936, 1.617539519765483, 1.2534445077046688, 1.4997957491108993, 2.3631282061614347, 1.221708326956755, 1.8582038675122652, 2.540277070279972, 1.4442331764474774, 1.1477787098353642, 1.9395372184572934, 1.8126306219417525, 1.5455095840763102]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb8fb64908bde4c09b5bcb7cfaf9067aa","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [1.3134153064457386, 1.5630810567312243, 1.4740136779701094, 1.439142247716276, 1.4068735797040792, 1.0844436409356015, 1.343529001122021, 1.2616421900358454, 0.8147240245593816, 1.2447121987546146, 1.1806192935826991, 1.6280478846279611, 1.834282968807422, 1.3788731402589027, 1.4704617746870134, 0.8050733923908387, 0.7644023370736615, 1.54348773854068, 1.3466432243062578, 1.7268592326968253, 0.9333058519478457, 1.6029486796821493, 1.0557165238369968, 1.1121281443129905, 1.3011150374097675, 1.5201456587301045, 1.6147243933442306, 1.482796271046143, 1.4630945768695367, 1.3044958936261064, 1.9386650230412596, 1.7560606629930287, 1.4344385327154232, 1.739120733369178, 1.7794612723810523, 1.1112871828293123, 1.5864632496911435, 1.7866870181006336, 1.2866000992341753, 1.4137497376407833, 1.7589105345521248, 2.2192108236188424, 1.659271352311572, 1.0212915002373075, 1.0411089647087557, 0.862357964546733, 1.4172556173454367, 1.8738938705820436, 1.6863440156927787, 1.8447979832137873, 1.48609890035567, 0.8270799756225283, 1.5560169626458424, 1.2630819974130394, 1.0525519818491127, 1.1921615091623616, 1.7227717731159442, 1.3785212281613684, 1.9640221131351108, 1.2730196088659875, 1.363266275953216, 1.5610971282184116, 1.1143738717411469, 1.2547533441358951, 1.1139920676503599, 1.338009361244475, 1.773478343860271, 1.518022662817857, 1.6109583656040882, 1.353420280333776, 1.3129403942930857, 1.3214338656070932, 1.2123207977361514, 2.0378198682537128, 2.0481143714817867, 1.374136053078063, 1.2021423734740653, 1.4699307224053864, 2.2125491608692482, 1.840210057432403, 1.354316577642304, 1.1218684959895688, 1.606573665298126, 1.0815889341694824, 1.1559830717052424, 1.6637014838278317, 2.749834511355076, 2.0896123495881125, 2.0441703325959817, 1.8480191382705287, 1.464502705961218, 1.674337867186105, 1.3226585633802714, 1.6340814943846893, 1.30351563922812, 1.6773757629757968, 1.1329746145044495, 1.5945369948084427, 2.4772448178126054, 0.8677618138726352, 1.3801231816827777, 1.6860103877822796, 1.406399584050662, 1.2331211649734184, 1.0594927058629884, 1.6601159659024904, 1.3147975963371088, 1.966398560194304, 1.5989239381982219, 1.1645212536993808, 1.1479940152089958, 1.3815097937917762, 1.073667588421975, 1.5461887875606353, 1.4078182735923352, 1.2496303438200604, 1.9966082232381177, 1.689001557936822, 1.1454935195081295, 2.0451163024067136, 1.4415245223193347, 2.0301701741738465, 0.8900320393734351, 1.9156433733189877, 1.7209415467718907, 1.4449358061639688, 1.6488684902052821, 1.2756005878008354, 1.458913011765155, 1.5365499441924275, 1.4342445760620584, 1.7126377874527356, 1.5654986231409032, 0.9590529455548633, 1.2338493011586225, 1.247190905376857, 1.2978689376805905, 1.8017453423124443, 1.3864673995382282, 0.9880974365024182, 0.7407754617114387, 2.004841793788977, 1.410852948631698, 1.9170546332841751, 1.5829443835860404, 1.322468582137743, 1.701571235179161, 0.9676692975792104, 1.2878881528417125, 1.8850134533581513, 1.5872451253522937, 1.566838005912357, 1.491043878626057, 1.05104462952835, 1.4364643029815944, 1.8908160675100159, 1.2241704985874184, 0.8427728696423206, 1.3836943251644818, 1.276518161318201, 1.3608524777948927, 0.9874523740582055, 1.238806331020743, 1.431266111632982, 1.6225318417412906, 1.3527828776539221, 1.3078956438742562, 1.2087199883653896, 1.849870175732609, 1.5440384883660205, 1.5096019119954258, 1.3648160741730744, 1.8820570278038309, 1.4164060074117744, 1.3915651345603193, 1.5150631390916216, 1.0389362094923944, 1.701697094922794, 1.1470115523209812, 1.172467316089029, 1.5153895639196058, 1.5884236042873277, 1.2366055663166375, 0.8372565258857962, 1.3926734143346648, 1.5493318453334262, 1.7775386169542038, 1.300530379904488, 1.7152620814668162, 1.6097459920773947, 1.5597095461938961, 2.0517994798344277, 1.7149817520434925, 1.2907718608984908, 1.8313013499447206, 0.8925997031082871, 1.5175569166624217, 0.7606274848223052, 1.5340342388211992, 1.621015018462761, 1.2816670200592861, 2.034136554388024, 2.200878023273321, 1.9538232914047815, 1.2623242609201544, 1.875847471727625, 1.5025321127386344, 1.4103323562954801, 1.0532083439727378, 1.6277651998471878, 1.7448757380788, 1.669118250193163, 1.981724711401361, 1.7152513032409245, 1.3859885914524792, 1.229698913480224, 2.4794763627840224, 1.2991514780274211, 0.877876943555302, 1.3385105196173512, 1.270365552372999, 1.8798014402348033, 1.3638361835004273, 1.2590671153311146, 1.139315807151686, 1.7464780778211606, 0.9923903003542397, 1.1482371799695146, 1.6046044635090577, 1.4624178579405158, 1.021520486617627, 1.279718379862759, 1.5108464529331793, 1.769024163766345, 0.9132834399711636, 1.448653831518894, 2.2161678424009503, 2.1013510698555544, 1.0601134970658124, 1.2914511501332893, 1.3209467785096505, 1.406232594661978, 1.6644806035796265, 2.223279022823666, 1.942387258579942, 1.6128955638985383, 1.73039904518824, 1.7759429810458516, 0.9816948575995131, 1.906142230592666, 1.0663789065686489, 1.201753310142544, 1.5932847219498714, 1.6851594232274345, 1.7565161778514697, 0.9235872940365044, 1.3861552982522078, 1.0652156893651752, 1.153014512252219, 1.4520900258244709, 1.6400032076557602, 1.0443531173911798, 1.6519792823243091, 1.5143097118622053, 1.2926588502102117, 1.5070836918079844, 1.1577823315194573, 1.5819404684293277, 1.5380281221593626, 0.974755067451834, 0.9693516980617353, 1.961882694133141, 1.874708806270892, 0.9780188188695494, 1.6109783347130122, 1.4172213736602217, 2.098761408024094, 1.7688460375799817, 1.5993550951039417, 1.2026810859786727, 1.4790507530688617, 1.440182198985327, 1.610540647905058, 1.4876809213893107, 1.4449862216812572, 1.1023231256885748, 0.858510374881377, 1.5297399176480986, 1.4171065681245754, 1.1901475305003153, 0.8402072919075266, 1.6739900839486002, 1.2412441659043638, 1.5281774345837216, 0.9419391277921078, 1.7688843183336633, 1.78444475689152, 1.5547206911880906, 1.4238335393397819, 1.3302170830059035]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5d76425a01fa494bb5710c8ffe22c965","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [1.812603556064646, 0.7601449865551984, 1.347406557793306, 1.0229284201011435, 1.2888512781347952, 1.413886884847749, 1.6916153836612446, 1.7376723976273178, 1.6301636302953117, 1.9095243631689958, 1.5887394314978387, 1.7166283348996865, 1.0481771522456689, 0.8757187779084578, 1.8365871999569279, 1.2547834991077174, 1.6037485162381508, 1.286177348829326, 0.9574732384082568, 2.302565561909297, 1.9054596356401843, 1.3011444534248175, 1.4316203000577252, 1.2317764308982277, 1.1903247763244715, 1.6406901285971405, 1.937104892779098, 1.098301450003012, 1.9024100526282997, 1.5528716610842535, 1.1241021330557859, 1.377436276184191, 1.3700471348704422, 0.7857605315875581, 1.3845211851115793, 1.1644664612864761, 1.607611336357028, 1.0080458873774247, 1.8649520714149674, 1.3595401208208924, 1.9528140890872745, 1.5335589220706372, 1.4107362042084812, 1.1072858293984433, 1.3194368091012119, 1.6115614146643746, 1.384108648698759, 1.5142740985240095, 1.1134272131858463, 1.4644966947272737, 1.666770329762557, 1.2562633918378996, 1.2899593784341037, 0.888290568620222, 1.8094205669083794, 0.9631508326817918, 1.9192192914395427, 1.3984176211741937, 1.1325711954255981, 1.1967225200027987, 1.4947792249044254, 1.8778934013937731, 1.7993249023672355, 0.9993274182007305, 1.200762991963492, 2.1981262787934375, 1.1650334033365481, 0.8358605535162785, 1.5723373314732163, 1.0379206914215853, 1.3496224778076091, 1.212857307587034, 1.6895311678001086, 1.9628024076989319, 1.462977931734907, 1.1290184443340594, 1.4094602639971816, 1.1143156324936425, 1.3003802467948204, 1.0522740466297944, 0.9816448702518782, 1.3414803272409224, 1.3617482734007709, 1.1096004649406437, 1.078284776171489, 2.1015344520179298, 1.1900656221976713, 0.8801870869705054, 1.724563138391223, 1.1519218553973296, 1.1623270687187457, 1.5302571351314471, 1.2861093468378455, 1.0871193919556745, 1.2086543924248503, 1.498736446613593, 1.7085844659764264, 1.7217382450303353, 1.79116226830476, 1.8724189239063644, 0.8521351958986133, 1.2587941438712917, 1.5118564969091657, 1.521633849512686, 1.3101396147680107, 1.5842622960798276, 0.9589713391603157, 1.3413460585046546, 1.5599380616495728, 1.1144532120825226, 1.6237491605984449, 1.8476797838378103, 1.2336689982256754, 1.854916410795301, 1.034361154818618, 1.4703077138382696, 1.4993870296034433, 1.6832006122643128, 1.3860119103441957, 0.9641714457395409, 1.2075653660634165, 0.9269289266888475, 0.8250705810562186, 1.7659480090525255, 0.908231979546821, 1.903808587782499, 1.5399534921591644, 1.2200800131377108, 1.2070298764238143, 1.0733985813855553, 1.6324578608488167, 1.7980527134333923, 1.044601213319269, 0.7631770381129288, 0.585463615103043, 1.1910530500144336, 2.1087912495266927, 1.5864669524202712, 1.8930237821140883, 1.7617189196233627, 1.2816017832407764, 1.0621262107433977, 1.2405026128383951, 1.3703700670032946, 1.6952957722721804, 1.4058313671583698, 1.7396986567718622, 1.5627991878817546, 1.7030572991678035, 1.6414721526111193, 0.9894448651403558, 1.652344276868559, 1.137438675137896, 1.6544649225433916, 1.201768698363295, 1.673755830288725, 1.554989549941002, 0.7147688659885579, 1.5231753079307264, 1.3820607195249732, 1.690736766781101, 1.102302012122847, 1.4574393563023478, 1.6180027217916841, 1.6041767257489736, 0.9005091442841868, 1.274416904847626, 0.9090722879107855, 1.3513140308848604, 1.2541960600479793, 1.3540013972591207, 0.9578427200912698, 1.0653803117655438, 1.038457955142806, 0.9998860632835699, 1.2521485817862492, 1.6497729970040687, 0.7983622549392855, 1.846964633341685, 1.6155003464296083, 1.2708339937747484, 2.2464326102902676, 1.8380532494418729, 2.0743429221152563, 1.935119479740082, 1.311249423820631, 1.310671329562128, 0.9007105495839989, 1.5107896764936872, 1.5618668892191596, 0.7352998153005591, 0.9784105084027286, 1.6259977559896304, 1.8408005909105942, 1.7455468620118693, 1.0649064858815878, 0.9609173461868571, 0.9804874668730312, 1.0836330476710576, 2.5693087323130572, 1.3730103470446835, 1.8815261568456656, 2.8190792154354893, 1.6920279623691432, 1.103533027629834, 1.4658489836367752, 0.8471172273540266, 1.2519773538074475, 1.1447174683854877, 1.8556598835793954, 1.4963352560310332, 1.492367596324569, 1.440348762367037, 1.3866719700469283, 1.4241303597987665, 1.0846657016197427, 1.6681496871996262, 1.1364185602038508, 1.7060302846919564, 1.606022318901594, 1.8726896530592687, 1.3993987601046396, 1.1367413852831398, 1.3488559335243833, 1.0421101596480207, 1.6230088369187172, 1.2291164190249104, 1.0495925702152535, 1.6391423540486907, 2.056526363355397, 0.9689525926458064, 1.241142933989547, 1.1002454428983635, 1.8646758287812344, 1.2152949576988126, 1.6609998068911844, 1.5130079547637039, 1.2667383082831511, 1.9363622151294815, 1.2318335239318468, 1.3087959637101418, 1.084751331643103, 2.6608837297077312, 1.0160997261276261, 1.4283600762179092, 1.1801360873017, 1.850416085701409, 0.8038399380735077, 1.491581599929681, 1.0200545987707859, 1.7143233039880563, 1.7138395204527364, 1.5133874867637882, 0.8450521177558616, 1.1154733786195306, 1.3279471382044281, 1.8789746337492688, 0.8225905235259554, 1.4753764911206377, 1.524718817714186, 1.7638518195964206, 1.136599554259759, 1.1717543223098847, 1.2317707847222292, 0.9428138521917477, 1.7986042858864026, 0.8727215723509495, 1.1164167930527005, 2.1186342295945217, 2.5340126602657156, 2.563804947080638, 1.2882454166174198, 1.6609416502811942, 2.4311006137901714, 0.8083050239676124, 1.853356436157243, 2.511313946978178, 1.5339181239936988, 1.5166070093933077, 1.7265113650801818, 1.171546557608492, 1.9221569987096006, 1.4611216150679491, 1.4351438219646746, 1.7883676607867753, 1.7702207346737686, 1.5482453883443397, 0.7536168762386569, 0.7585619389446385, 1.7775916367889357, 1.777619655163661, 1.2816457117686735, 1.79094116263601, 1.7005277175592437, 1.8089358118443366, 1.3329736741309195, 1.0523675489659898, 1.7537055403190858, 1.1727208177253146, 1.877718585910817]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3c7da48aabb8470d89d142bd4ca0b398","data","plot data",["x", "y0"],[[3001.0, 3031.0, 3061.0, 3091.0, 3121.0, 3151.0, 3181.0, 3211.0, 3241.0, 3271.0, 3301.0, 3331.0, 3361.0, 3391.0, 3421.0, 3451.0, 3481.0, 3511.0, 3541.0, 3571.0, 3601.0, 3631.0, 3661.0, 3691.0, 3721.0, 3751.0, 3781.0, 3811.0, 3841.0, 3871.0, 3901.0, 3931.0, 3961.0, 3991.0, 4021.0, 4051.0, 4081.0, 4111.0, 4141.0, 4171.0, 4201.0, 4231.0, 4261.0, 4291.0, 4321.0, 4351.0, 4381.0, 4411.0, 4441.0, 4471.0, 4501.0, 4531.0, 4561.0, 4591.0, 4621.0, 4651.0, 4681.0, 4711.0, 4741.0, 4771.0, 4801.0, 4831.0, 4861.0, 4891.0, 4921.0, 4951.0, 4981.0, 5011.0, 5041.0, 5071.0, 5101.0, 5131.0, 5161.0, 5191.0, 5221.0, 5251.0, 5281.0, 5311.0, 5341.0, 5371.0, 5401.0, 5431.0, 5461.0, 5491.0, 5521.0, 5551.0, 5581.0, 5611.0, 5641.0, 5671.0, 5701.0, 5731.0, 5761.0, 5791.0, 5821.0, 5851.0, 5881.0, 5911.0, 5941.0, 5971.0, 6001.0, 6031.0, 6061.0, 6091.0, 6121.0, 6151.0, 6181.0, 6211.0, 6241.0, 6271.0, 6301.0, 6331.0, 6361.0, 6391.0, 6421.0, 6451.0, 6481.0, 6511.0, 6541.0, 6571.0, 6601.0, 6631.0, 6661.0, 6691.0, 6721.0, 6751.0, 6781.0, 6811.0, 6841.0, 6871.0, 6901.0, 6931.0, 6961.0, 6991.0, 7021.0, 7051.0, 7081.0, 7111.0, 7141.0, 7171.0, 7201.0, 7231.0, 7261.0, 7291.0, 7321.0, 7351.0, 7381.0, 7411.0, 7441.0, 7471.0, 7501.0, 7531.0, 7561.0, 7591.0, 7621.0, 7651.0, 7681.0, 7711.0, 7741.0, 7771.0, 7801.0, 7831.0, 7861.0, 7891.0, 7921.0, 7951.0, 7981.0, 8011.0, 8041.0, 8071.0, 8101.0, 8131.0, 8161.0, 8191.0, 8221.0, 8251.0, 8281.0, 8311.0, 8341.0, 8371.0, 8401.0, 8431.0, 8461.0, 8491.0, 8521.0, 8551.0, 8581.0, 8611.0, 8641.0, 8671.0, 8701.0, 8731.0, 8761.0, 8791.0, 8821.0, 8851.0, 8881.0, 8911.0, 8941.0, 8971.0, 9001.0, 9031.0, 9061.0, 9091.0, 9121.0, 9151.0, 9181.0, 9211.0, 9241.0, 9271.0, 9301.0, 9331.0, 9361.0, 9391.0, 9421.0, 9451.0, 9481.0, 9511.0, 9541.0, 9571.0, 9601.0, 9631.0, 9661.0, 9691.0, 9721.0, 9751.0, 9781.0, 9811.0, 9841.0, 9871.0, 9901.0, 9931.0, 9961.0, 9991.0, 10021.0, 10051.0, 10081.0, 10111.0, 10141.0, 10171.0, 10201.0, 10231.0, 10261.0, 10291.0, 10321.0, 10351.0, 10381.0, 10411.0, 10441.0, 10471.0, 10501.0, 10531.0, 10561.0, 10591.0, 10621.0, 10651.0, 10681.0, 10711.0, 10741.0, 10771.0, 10801.0, 10831.0, 10861.0, 10891.0, 10921.0, 10951.0, 10981.0, 11011.0, 11041.0, 11071.0, 11101.0, 11131.0, 11161.0, 11191.0, 11221.0, 11251.0, 11281.0, 11311.0, 11341.0, 11371.0, 11401.0, 11431.0, 11461.0, 11491.0, 11521.0, 11551.0, 11581.0, 11611.0, 11641.0, 11671.0, 11701.0, 11731.0, 11761.0, 11791.0, 11821.0, 11851.0, 11881.0, 11911.0, 11941.0, 11971.0], [1.5325849423392575, 2.0639881763299655, 1.2024835837468708, 1.9178076634310823, 1.8257821886823642, 1.6228430225597519, 1.1725893404276382, 1.309462102514054, 1.1981764371048964, 1.379060332699535, 1.1743690701234935, 1.5906887292803913, 1.8476471252220852, 1.6104497917824696, 1.1929444235932338, 1.8035882177170126, 1.4601271576526071, 1.045325192028235, 0.7556565987934305, 1.1010112333227673, 0.9597300936066311, 1.6028641147900662, 1.4576966622250904, 0.9907514836920595, 1.8273573974013106, 2.2534255325486847, 2.05666707542108, 1.614916334541621, 0.9367939287372992, 1.2113531749709316, 1.1333651102001896, 1.5348474294553989, 1.851096486232284, 1.3461764663445477, 2.057450258405821, 0.9856486184254423, 1.3772490278310718, 1.6399357420423668, 1.8237657786979722, 1.116813725364035, 1.02585042231575, 1.1394287638721545, 1.5600286639918413, 1.7937940016151004, 2.452412147379459, 1.1720585906863872, 0.9733565886810542, 1.592192314200542, 1.372961909227482, 1.872541009449373, 2.2544584139491697, 1.2099717580115605, 1.5315307043266961, 1.55829450474217, 1.2791956298271603, 1.3999088758508755, 1.4567334398822425, 1.648656819929141, 1.60923005542001, 1.7165029654147321, 1.1635853563919154, 1.632191283971914, 1.2621721587216073, 1.6292571441574193, 1.1926540880566874, 1.7404210386387826, 1.93477669454002, 2.1676862338917755, 1.3083026639718345, 1.3238420779005726, 1.0761436871600971, 1.0494464107352628, 1.6872914967416555, 2.2902370075858487, 1.2967873509222365, 2.1310833284787947, 1.0780648045417986, 1.517385283954338, 0.7305509571568988, 1.1321987839346077, 1.5026485851144629, 1.2018531894464644, 1.2331219044214927, 1.679519799869035, 1.1213280711289704, 1.0281451652138631, 1.6989064276518648, 2.031277045860821, 1.6371316243331493, 1.6923295413796557, 1.4977968750915711, 1.8751423396308706, 0.9470252134559053, 1.9572373925614595, 1.4655976414106653, 1.9698189742200205, 2.0192569639571345, 2.1525783875697497, 1.0803546879746113, 1.1282341983058983, 1.0673085099898305, 1.6452992411362763, 0.9377464208845612, 1.6571790339626562, 1.1773059544018654, 2.0025528801802923, 1.3234780658459635, 1.8452810836988773, 0.9937465060891646, 1.2848941716365325, 1.329400846942233, 1.2127531237484535, 1.5559349419800927, 1.3443320623095194, 1.3182623910882272, 1.5190827993801768, 1.340830482086265, 0.7851328249155679, 1.4786221020222656, 1.320679452694172, 1.1635734777822955, 2.2382661750503985, 1.4192873756757207, 1.2051056027537153, 1.0279164710422442, 1.4254060487894484, 1.593256973726625, 0.750830086278307, 1.0364021156234333, 1.5960868981900218, 1.6525069504390624, 1.5301703173811922, 1.4091015117838481, 1.4734263064787096, 0.9784034246889315, 1.1002895936933226, 1.267848919791982, 1.1001148211172362, 0.710317020923259, 1.8111857166330707, 1.9116874306336462, 1.2944994695528245, 1.6267073172111008, 1.8625624234730622, 1.2918283609770305, 1.2584785389747153, 1.6352360485965949, 1.2763161227903703, 1.9330451030050306, 1.0238061345334757, 1.3162375551441798, 1.1656924997234486, 1.2843492121448012, 1.7629094902511961, 1.935496971142407, 1.2047408352433595, 1.4950165038106014, 1.6245812061264033, 1.8726564262119898, 1.1549073058572417, 1.757353885548447, 1.7344144721410046, 2.0199803525323965, 1.1360639743170808, 1.1607557591186353, 1.823277513603202, 1.3487146561134578, 1.230278221392957, 1.2878100825658774, 2.190454069255874, 1.5181716635885887, 1.3054110676408335, 1.2410632642978148, 1.763156354466301, 2.179695612159599, 1.7577371962815758, 1.4197391557202592, 1.0081199329538224, 2.080311828651201, 1.836815747242703, 2.3644863264529468, 1.0168983985179332, 1.3206865863151258, 1.945659157522114, 2.660366715172503, 1.8676771309822768, 1.546166606547186, 1.1995522145557391, 2.0168413514413377, 1.7793728908673092, 0.806011997747492, 1.3446371965310562, 1.8412519712154092, 1.6454129024624584, 1.8352655878664128, 1.0049397425417987, 0.8633493870946531, 1.3317754293473125, 1.5632114111435031, 1.7360699384371547, 0.9068956226100566, 1.777476402607923, 1.164438645790395, 1.4996570830242095, 1.7667303868141422, 1.6566190451913565, 1.204414803179391, 2.1615315769466092, 1.514883203027714, 1.254171932624917, 1.7428750884751198, 1.584834277038377, 1.2754920321284282, 1.0650577784391304, 1.5054896536879683, 1.0230015875992633, 2.108853830465477, 1.9356467051095203, 1.2030238624335323, 1.4235408488376293, 1.6215580264447957, 1.4890505064590576, 1.2939004368221452, 1.2075408347746797, 1.5615250741332791, 1.33935020451705, 1.6083681291574243, 0.9805232078536498, 0.6830342851258064, 1.6466761847177513, 1.3839298867087666, 1.9303541842996694, 1.2118367920853927, 1.1468036636231325, 0.9875843316413636, 1.3939986185083313, 1.7116653345038755, 1.3270318671015155, 1.5509010721252061, 1.5102172028761724, 1.0663845139100951, 1.1986463540125871, 2.058994614006918, 1.4390612173974404, 1.6171639559515374, 1.5607516440339593, 0.9835313133366792, 1.5437799986203011, 1.4792963119351787, 1.5575305686224377, 1.9416057461496996, 1.4437711068793682, 1.8293987886427123, 1.0447131560472074, 1.1609697856685153, 1.6583737652083914, 1.659081073719419, 0.6640266552196458, 1.9350180094843814, 1.3667089335421678, 1.4242836765742886, 1.8918781201828818, 2.000320717416425, 1.3331171740475858, 1.7001359253249027, 1.026633659422961, 1.5265503653793608, 2.331047308246819, 1.4700148062769587, 1.152821209180277, 1.5581770834634443, 1.2405489766141438, 1.7121032934101652, 1.4844956843176296, 1.2001808681508213, 1.6613818924141772, 1.9794873020786736, 1.4107991189758842, 1.29574367556356, 1.8596862607504652, 1.559482543850244, 0.9638121479697412, 2.0815722535825363, 1.627663771444796, 1.1876597346775033, 1.9151209966513194, 1.926259274573637, 1.8684403720521434, 1.6080251654894944, 0.81541697192802, 0.62437521240662, 1.6061886737937983, 1.1610425905892154, 1.5133717837936294, 1.4039888269125556, 1.1275804264731988, 1.194112521482503, 1.0618066892783717, 1.5369094464712985, 1.4848421443567734]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t72e48af3bc4141b095a2c9b8b2225c69",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12000.0, "min": 3000.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 690.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te4008a3bea374208b40d4934f73ab5f2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 140.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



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
      <th>liability[42]</th>
      <td>1.003611</td>
      <td>1858.691524</td>
      <td>2062.340023</td>
      <td>1647.730342</td>
      <td>0.013609</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[41]</th>
      <td>1.003553</td>
      <td>1934.561917</td>
      <td>2325.360987</td>
      <td>1716.316715</td>
      <td>0.013861</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[38]</th>
      <td>1.003544</td>
      <td>1057.266371</td>
      <td>2004.544692</td>
      <td>1052.519122</td>
      <td>0.012330</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[34]</th>
      <td>1.003253</td>
      <td>1057.709127</td>
      <td>2154.687745</td>
      <td>1052.902955</td>
      <td>0.012318</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[43]</th>
      <td>1.003197</td>
      <td>1823.054284</td>
      <td>1987.655964</td>
      <td>1652.015702</td>
      <td>0.013049</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[17]</th>
      <td>1.003097</td>
      <td>2248.138088</td>
      <td>2891.641207</td>
      <td>1992.076464</td>
      <td>0.013790</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[18]</th>
      <td>1.002984</td>
      <td>2273.930688</td>
      <td>2984.770054</td>
      <td>2014.588943</td>
      <td>0.013620</td>
      <td>False</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>liability[40]</th>
      <td>1.002910</td>
      <td>1912.311624</td>
      <td>2057.715469</td>
      <td>1725.512834</td>
      <td>0.012996</td>
      <td>False</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



A fixed cut has zero numerical uncertainty and undefined R-hat/ESS. That differs from a sampled quantity whose chain does not move: the latter has undefined diagnostics and cannot pass the mixing rule. Numerical chain failures retain partial draws and an error in `chain_diagnostics`; pooled summaries are deliberately unavailable for incomplete runs.

If checks fail, inspect which quantities are affected, compare independent longer runs, and reconsider the amount of information in the observations. Rare categories, short branches and uncertain cuts can couple liabilities strongly. Increasing iterations cannot make a weakly identified gap scientifically precise. The full per-chain record is available as `fit.chain_diagnostics`; its rejection counts concern truncated-normal conditional draws, not a Metropolis acceptance rate for the tree model. The conditional tail sampler follows the truncated-normal approach described by [Robert (1995)](#references).

## Reconstruct ancestral categories and liabilities

Pass `model_fit=fit` to reuse the posterior without sampling again. The wrapper verifies the tree, aligned evidence and model configuration. It refuses incomplete chains and warns if a complete fit fails the mixing checks.

For each retained draw, the method compares a node's liability with the **cuts from that same draw**. Averaging the resulting category indicators gives the ancestral probabilities. Thresholding a posterior mean liability would discard uncertainty and generally gives a different answer. Root and free-cut uncertainty are integrated under their priors; the tree, diffusion and any supplied fixed values remain conditioned upon.


```python
ancestral = tree.pcm.infer_ancestral_states_discrete_threshold(
    observed, nstates=3, model_fit=fit, inplace=True,
)
node_data = ancestral["data"]
node_data.iloc[tree.ntips:].head()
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
      <th>expression_anc</th>
      <th>expression_anc_posterior</th>
      <th>expression_anc_mcse</th>
      <th>expression_liability_mean</th>
      <th>expression_liability_lower</th>
      <th>expression_liability_upper</th>
    </tr>
    <tr>
      <th>node</th>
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
      <th>28</th>
      <td>middle</td>
      <td>(0.003, 0.6230277777777777, 0.3739722222222222)</td>
      <td>(0.00030688684474103084, 0.00313537392273041, ...</td>
      <td>1.321770</td>
      <td>0.366113</td>
      <td>2.375298</td>
    </tr>
    <tr>
      <th>29</th>
      <td>low</td>
      <td>(0.6085833333333334, 0.3907777777777778, 0.000...</td>
      <td>(0.004387122559278502, 0.0043898232866572, 0.0...</td>
      <td>-0.123299</td>
      <td>-0.992130</td>
      <td>0.717900</td>
    </tr>
    <tr>
      <th>30</th>
      <td>low</td>
      <td>(0.6554166666666666, 0.3437777777777778, 0.000...</td>
      <td>(0.0053530042365526305, 0.005349848402195214, ...</td>
      <td>-0.180453</td>
      <td>-1.076441</td>
      <td>0.698581</td>
    </tr>
    <tr>
      <th>31</th>
      <td>low</td>
      <td>(0.5133333333333333, 0.48494444444444446, 0.00...</td>
      <td>(0.008056942302513196, 0.008007057747907045, 0...</td>
      <td>-0.019502</td>
      <td>-0.888645</td>
      <td>0.826878</td>
    </tr>
    <tr>
      <th>32</th>
      <td>middle</td>
      <td>(0.4023333333333333, 0.5952222222222222, 0.002...</td>
      <td>(0.008977478397611502, 0.008907908433777745, 0...</td>
      <td>0.100578</td>
      <td>-0.732606</td>
      <td>0.930324</td>
    </tr>
  </tbody>
</table>
</div>




```python
canvas, axes, mark = tree.draw(
    width=820, height=470, layout="d", tip_labels=False,
    scale_bar=True, label="Posterior ancestral category probabilities",
)
tree.annotate.add_node_pie_markers(
    axes, np.array(node_data.expression_anc_posterior.tolist()),
    colors=[toytree.color.ToyColor(color) for color in state_colors],
    size=14, mask=False, istroke_width=0.3,
)
canvas.text(410, 445, "Teal: low; gold: middle; salmon: high. A mixed pie retains uncertainty.");
```


<div class="toyplot" id="ta44d7fb163194499a4fe5bf568405d5a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="470.0px" viewBox="0 0 820.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbb774906dcb94b309c3dc3b72275dad8"><g class="toyplot-coordinates-Cartesian" id="te2167778939c4358973abafa43f0fca9"><clipPath id="tc2abcdb04c89419c9129d646ce9a1801"><rect x="37.466299862448416" y="50.0" width="720.0" height="370.0"></rect></clipPath><g clip-path="url(#tc2abcdb04c89419c9129d646ce9a1801)"></g><g class="toyplot-coordinates-Axis" id="ta4476b350acf4f1f96897389df1773ce" transform="translate(37.466299862448416,420.0)rotate(-90.0)"><line x1="3.4350132625994694" y1="0" x2="366.56498673740055" y2="0" style=""></line><g><line x1="3.4350132625994694" y1="0" x2="3.4350132625994694" y2="5.0" style=""></line><line x1="124.47833775419981" y1="0" x2="124.47833775419981" y2="5.0" style=""></line><line x1="245.52166224580017" y1="0" x2="245.52166224580017" y2="5.0" style=""></line><line x1="366.56498673740055" y1="0" x2="366.56498673740055" y2="5.0" style=""></line></g><g><g transform="translate(3.4350132625994694,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(124.47833775419981,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(245.52166224580017,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(366.56498673740055,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t85b66c2fb9d846099c9cb9eff45944de"><clipPath id="t8d23f8d1ed2d42d5972c3b1f26411c1c"><rect x="35.0" y="35.0" width="750.0" height="400.0"></rect></clipPath><g clip-path="url(#t8d23f8d1ed2d42d5972c3b1f26411c1c)"><g class="toytree-mark-Toytree" id="t996c495c81bf4b829f53c73b0514d74e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 66.7 358.2 L 53.5 358.2 L 53.5 416.6" id="28,0" style=""></path><path d="M 66.7 358.2 L 79.9 358.2 L 79.9 416.6" id="28,1" style=""></path><path d="M 144.3 199.2 L 106.3 199.2 L 106.3 416.6" id="32,2" style=""></path><path d="M 152.5 280.2 L 132.7 280.2 L 132.7 416.6" id="30,3" style=""></path><path d="M 172.3 326.1 L 159.1 326.1 L 159.1 416.6" id="29,4" style=""></path><path d="M 172.3 326.1 L 185.5 326.1 L 185.5 416.6" id="29,5" style=""></path><path d="M 182.2 218.3 L 211.9 218.3 L 211.9 416.6" id="31,6" style=""></path><path d="M 251.5 246.9 L 238.3 246.9 L 238.3 416.6" id="33,7" style=""></path><path d="M 251.5 246.9 L 264.7 246.9 L 264.7 416.6" id="33,8" style=""></path><path d="M 304.4 408.7 L 291.2 408.7 L 291.2 416.6" id="35,9" style=""></path><path d="M 304.4 408.7 L 317.6 408.7 L 317.6 416.6" id="35,10" style=""></path><path d="M 357.2 359.8 L 344.0 359.8 L 344.0 416.6" id="36,11" style=""></path><path d="M 357.2 359.8 L 370.4 359.8 L 370.4 416.6" id="36,12" style=""></path><path d="M 410.0 411.2 L 396.8 411.2 L 396.8 416.6" id="39,13" style=""></path><path d="M 410.0 411.2 L 423.2 411.2 L 423.2 416.6" id="39,14" style=""></path><path d="M 462.8 353.6 L 449.6 353.6 L 449.6 416.6" id="40,15" style=""></path><path d="M 462.8 353.6 L 476.0 353.6 L 476.0 416.6" id="40,16" style=""></path><path d="M 515.6 396.6 L 502.4 396.6 L 502.4 416.6" id="41,17" style=""></path><path d="M 515.6 396.6 L 528.8 396.6 L 528.8 416.6" id="41,18" style=""></path><path d="M 535.4 377.1 L 555.3 377.1 L 555.3 416.6" id="42,19" style=""></path><path d="M 594.9 337.4 L 581.7 337.4 L 581.7 416.6" id="44,20" style=""></path><path d="M 594.9 337.4 L 608.1 337.4 L 608.1 416.6" id="44,21" style=""></path><path d="M 679.1 236.7 L 634.5 236.7 L 634.5 416.6" id="50,22" style=""></path><path d="M 674.1 299.0 L 660.9 299.0 L 660.9 416.6" id="46,23" style=""></path><path d="M 674.1 299.0 L 687.3 299.0 L 687.3 416.6" id="46,24" style=""></path><path d="M 693.9 296.4 L 713.7 296.4 L 713.7 416.6" id="47,25" style=""></path><path d="M 753.3 282.7 L 740.1 282.7 L 740.1 416.6" id="48,26" style=""></path><path d="M 753.3 282.7 L 766.5 282.7 L 766.5 416.6" id="48,27" style=""></path><path d="M 227.3 53.4 L 66.7 53.4 L 66.7 358.2" id="54,28" style=""></path><path d="M 152.5 280.2 L 172.3 280.2 L 172.3 326.1" id="30,29" style=""></path><path d="M 182.2 218.3 L 152.5 218.3 L 152.5 280.2" id="31,30" style=""></path><path d="M 144.3 199.2 L 182.2 199.2 L 182.2 218.3" id="32,31" style=""></path><path d="M 197.9 165.0 L 144.3 165.0 L 144.3 199.2" id="34,32" style=""></path><path d="M 197.9 165.0 L 251.5 165.0 L 251.5 246.9" id="34,33" style=""></path><path d="M 264.3 162.8 L 197.9 162.8 L 197.9 165.0" id="38,34" style=""></path><path d="M 330.8 230.2 L 304.4 230.2 L 304.4 408.7" id="37,35" style=""></path><path d="M 330.8 230.2 L 357.2 230.2 L 357.2 359.8" id="37,36" style=""></path><path d="M 264.3 162.8 L 330.8 162.8 L 330.8 230.2" id="38,37" style=""></path><path d="M 387.9 115.0 L 264.3 115.0 L 264.3 162.8" id="53,38" style=""></path><path d="M 511.5 122.3 L 410.0 122.3 L 410.0 411.2" id="52,39" style=""></path><path d="M 499.1 345.0 L 462.8 345.0 L 462.8 353.6" id="43,40" style=""></path><path d="M 535.4 377.1 L 515.6 377.1 L 515.6 396.6" id="42,41" style=""></path><path d="M 499.1 345.0 L 535.4 345.0 L 535.4 377.1" id="43,42" style=""></path><path d="M 547.0 220.9 L 499.1 220.9 L 499.1 345.0" id="45,43" style=""></path><path d="M 547.0 220.9 L 594.9 220.9 L 594.9 337.4" id="45,44" style=""></path><path d="M 613.0 172.7 L 547.0 172.7 L 547.0 220.9" id="51,45" style=""></path><path d="M 693.9 296.4 L 674.1 296.4 L 674.1 299.0" id="47,46" style=""></path><path d="M 723.6 249.0 L 693.9 249.0 L 693.9 296.4" id="49,47" style=""></path><path d="M 723.6 249.0 L 753.3 249.0 L 753.3 282.7" id="49,48" style=""></path><path d="M 679.1 236.7 L 723.6 236.7 L 723.6 249.0" id="50,49" style=""></path><path d="M 613.0 172.7 L 679.1 172.7 L 679.1 236.7" id="51,50" style=""></path><path d="M 511.5 122.3 L 613.0 122.3 L 613.0 172.7" id="52,51" style=""></path><path d="M 387.9 115.0 L 511.5 115.0 L 511.5 122.3" id="53,52" style=""></path><path d="M 227.3 53.4 L 387.9 53.4 L 387.9 115.0" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="tbe88eac933c84e76896877cd56fcbb61"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(53.4663,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(79.8762,416.5650) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(106.2861,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(132.6960,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(159.1059,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(185.5158,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(211.9257,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(238.3356,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(264.7455,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(291.1554,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(317.5653,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(343.9752,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(370.3851,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(396.7950,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(423.2050,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(449.6149,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(476.0248,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(502.4347,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(528.8446,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(555.2545,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(581.6644,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(608.0743,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(634.4842,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(660.8941,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(687.3040,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(713.7139,416.5650) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(740.1238,416.5650) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(766.5337,416.5650) rotate(-45)"><title>1, 0, 0</title><circle r="7.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(66.6713,358.1624) rotate(-45)"><title>0.003, 0.623028, 0.373972</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 6.9987568 0.13193880000000002 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9987568 0.13193880000000002 A 7.0 7.0 0 1 1 -4.9176806 -4.9816081 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9176806 -4.9816081 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(172.3109,326.1055) rotate(-45)"><title>0.608583, 0.390778, 0.000638889</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 -5.4330955 -4.4137828 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4330955 -4.4137828 A 7.0 7.0 0 0 1 6.9999433 -0.0280994 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9999433 -0.0280994 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(152.5034,280.2213) rotate(-45)"><title>0.655417, 0.343778, 0.000805556</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 -3.9194134 -5.799845100000001 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9194134 -5.799845100000001 A 7.0 7.0 0 0 1 6.9999104 -0.0354298 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9999104 -0.0354298 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(182.2146,218.3114) rotate(-45)"><title>0.513333, 0.484944, 0.00172222</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 -6.9754503 -0.5857446 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -6.9754503 -0.5857446 A 7.0 7.0 0 0 1 6.9995905 -0.0757456 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9995905 -0.0757456 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(144.2503,199.1993) rotate(-45)"><title>0.402333, 0.595222, 0.00244444</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -5.7228297 4.0310319 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -5.7228297 4.0310319 A 7.0 7.0 0 1 1 6.9991747 -0.1075081 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9991747 -0.1075081 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(251.5406,246.9173) rotate(-45)"><title>0.195028, 0.775306, 0.0296667</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 2.3700159 6.5865793 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3700159 6.5865793 A 7.0 7.0 0 1 1 6.8787424999999995 -1.2972652 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.8787424999999995 -1.2972652 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(197.8955,165.0073) rotate(-45)"><title>0.283889, 0.713556, 0.00255556</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -1.4792736 6.8419113 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.4792736 6.8419113 A 7.0 7.0 0 1 1 6.9990977 -0.1123941 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9990977 -0.1123941 A 7.0 7.0 0 0 1 7.0 0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(304.3604,408.6724) rotate(-45)"><title>0.0203889, 0.968639, 0.0109722</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 6.9426385 0.8942997000000001 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9426385 0.8942997000000001 A 7.0 7.0 0 1 1 6.9833715000000005 -0.4822013 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9833715000000005 -0.4822013 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(357.1802,359.8286) rotate(-45)"><title>0.0743056, 0.891722, 0.0339722</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 6.2508523 3.1506888 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.2508523 3.1506888 A 7.0 7.0 0 1 1 6.841135700000001 -1.4828555 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.841135700000001 -1.4828555 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(330.7703,230.2349) rotate(-45)"><title>0.188778, 0.788778, 0.0224444</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 2.6267766000000004 6.4884547 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 2.6267766000000004 6.4884547 A 7.0 7.0 0 1 1 6.9305096 -0.9838892 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9305096 -0.9838892 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(264.3329,162.7970) rotate(-45)"><title>0.282167, 0.715333, 0.0025</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -1.405152 6.8575178 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.405152 6.8575178 A 7.0 7.0 0 1 1 6.9991362 -0.1099511 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9991362 -0.1099511 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(410.0000,411.1980) rotate(-45)"><title>0.986333, 0.0136667, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 6.974207799999999 -0.6003529 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.974207799999999 -0.6003529 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 -0.0 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(462.8198,353.6486) rotate(-45)"><title>0.973861, 0.0261389, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 6.9058052 -1.1444867 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9058052 -1.1444867 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 -0.0 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(515.6396,396.5975) rotate(-45)"><title>0.990722, 0.00927778, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 6.9881098 -0.407827 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9881098 -0.407827 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 -0.0 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(535.4470,377.1165) rotate(-45)"><title>0.986333, 0.0136667, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 6.974207799999999 -0.6003529 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.974207799999999 -0.6003529 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 -0.0 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(499.1334,345.0485) rotate(-45)"><title>0.970222, 0.0297778, 0</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 6.8778353 -1.3020672 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.8778353 -1.3020672 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.0 -0.0 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(594.8693,337.3794) rotate(-45)"><title>0.171389, 0.811722, 0.0168889</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 3.3186174 6.1633417999999995 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.3186174 6.1633417999999995 A 7.0 7.0 0 1 1 6.960625 -0.7414189999999999 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.960625 -0.7414189999999999 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(547.0014,220.9434) rotate(-45)"><title>0.560139, 0.438417, 0.00144444</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 1 1 -6.5061843 -2.5825506 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -6.5061843 -2.5825506 A 7.0 7.0 0 0 1 6.9997116 -0.0635292 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9997116 -0.0635292 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(674.0990,299.0196) rotate(-45)"><title>0.175, 0.817139, 0.00786111</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 3.1779335 6.237045500000001 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.1779335 6.237045500000001 A 7.0 7.0 0 1 1 6.9914628 -0.3456089 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9914628 -0.3456089 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(693.9065,296.3514) rotate(-45)"><title>0.166611, 0.825306, 0.00808333</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 3.5021161 6.0609556 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.5021161 6.0609556 A 7.0 7.0 0 1 1 6.9909735 -0.3553704 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9909735 -0.3553704 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(753.3287,282.7251) rotate(-45)"><title>0.44525, 0.552694, 0.00205556</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -6.5898819 2.3608172 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -6.5898819 2.3608172 A 7.0 7.0 0 1 1 6.999416200000001 -0.0904057 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.999416200000001 -0.0904057 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(723.6176,248.9681) rotate(-45)"><title>0.397361, 0.601333, 0.00130556</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -5.5941228 4.2078253 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -5.5941228 4.2078253 A 7.0 7.0 0 1 1 6.9997648 -0.057421 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9997648 -0.057421 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(679.0509,236.6756) rotate(-45)"><title>0.449694, 0.548917, 0.00138889</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -6.653230499999999 2.1758961 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -6.653230499999999 2.1758961 A 7.0 7.0 0 1 1 6.9997333 -0.0610855 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9997333 -0.0610855 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(613.0261,172.7136) rotate(-45)"><title>0.479028, 0.519306, 0.00166667</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -6.9393142 0.9197390999999999 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -6.9393142 0.9197390999999999 A 7.0 7.0 0 1 1 6.9996164 -0.0733026 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9996164 -0.0733026 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(511.5131,122.2882) rotate(-45)"><title>0.403583, 0.593444, 0.00297222</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -5.7543128999999995 3.985961 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -5.7543128999999995 3.985961 A 7.0 7.0 0 1 1 6.9987791999999995 -0.1307173 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9987791999999995 -0.1307173 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(387.9230,115.0392) rotate(-45)"><title>0.371444, 0.625194, 0.00336111</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -4.8379429 5.0590813 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.8379429 5.0590813 A 7.0 7.0 0 1 1 6.998439 -0.1478183 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.998439 -0.1478183 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(227.2971,53.4350) rotate(-45)"><title>0.288, 0.679667, 0.0323333</title><path d="M 0 0 L 7.0 0.0 A 7.0 7.0 0 0 1 -1.6554929999999999 6.8014219 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6554929999999999 6.8014219 A 7.0 7.0 0 1 1 6.8560422 -1.4123318999999999 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.8560422 -1.4123318999999999 A 7.0 7.0 0 0 1 7.0 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(410.0,42.0)"><text x="-138.10299999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Posterior ancestral category probabilities</text></g></g><g class="toyplot-mark-Text" id="t93901797d21b4c4ea440c859570405a0"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,445.0)"><text x="-184.07399999999998" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Teal: low; gold: middle; salmon: high. A mixed pie retains uncertainty.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tbb774906dcb94b309c3dc3b72275dad8";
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
        })(modules["toyplot.coordinates.Axis"],"ta4476b350acf4f1f96897389df1773ce",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5141891891891892, "min": -0.01418918918918919}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 370.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Known tip categories have one-hot probabilities, but their liabilities can still vary within the observed interval. The `{trait}_anc` column selects the most probable category; ties use the first category in the declared order. It is a convenient summary, not a replacement for the probability tuple.

`expression_anc_mcse` reports Monte Carlo errors for those probabilities, using each category indicator's autocorrelation. A sampled category never visited by any chain has **undefined MCSE**, rather than artificial zero error: an empirical zero probability can reflect inadequate exploration. Categories fixed by an observation have zero MCSE. Detailed per-node/category checks are in `ancestral["probability_diagnostics"]`.


```python
selected_nodes = np.linspace(tree.ntips, tree.nnodes - 1, 7, dtype=int)
canvas = toyplot.Canvas(width=820, height=420)
axes = canvas.cartesian(bounds=(145, 755, 45, 300), xlabel="Liability in identified units")
axes.y.ticks.locator = toyplot.locator.Explicit(
    np.arange(len(selected_nodes)),
    labels=[f"Node {i}" + (" (root)" if i == tree.nnodes - 1 else "") for i in selected_nodes],
)
axes.y.ticks.labels.angle = -90
for position, node in enumerate(selected_nodes):
    row = node_data.loc[node]
    axes.plot([row.expression_liability_lower, row.expression_liability_upper],
              [position, position], color="darkcyan", style={"stroke-width": 3})
    axes.scatterplot(row.expression_liability_mean, position, color="darkcyan", size=7)
    axes.scatterplot(truth.loc[node, "expression_liability"], position,
                     color="salmon", marker="^", size=9)
axes.plot([0, 0], [-0.5, len(selected_nodes) - 0.5], color="gray",
          style={"stroke-dasharray": "4,3"})
canvas.text(410, 25, "Posterior liability means and equal-tail 95% credible intervals")
canvas.text(410, 385, "Salmon triangles are simulated truth, withheld from fitting; dashed line is the fixed first cut.");
```


<div class="toyplot" id="t10333734c8ca4b21af711e1f53c52775" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="420.0px" viewBox="0 0 820.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td6b9c136bd1a49668dc5c070e499dcfa"><g class="toyplot-coordinates-Cartesian" id="t3dfd4bf837184aafa7ce3037e2edaa3c"><clipPath id="t60cdc68390b0481a9fdafe08b4caaf51"><rect x="135.0" y="35.0" width="630.0" height="275.0"></rect></clipPath><g clip-path="url(#t60cdc68390b0481a9fdafe08b4caaf51)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="te0066a960957413285dccc1c0bf3ce8b"><g class="toyplot-Series"><path d="M 493.7096908082408 281.7857142857143 L 755.0 281.7857142857143" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t5b75cf2e11e147738fd80808a94230ff"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(617.9909216406265, 281.7857142857143)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t17d225e6058f4f0f9b763cea50ab3090"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(590.0819320419432, 281.7857142857143)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t275676442eef4a6e8a7722db2b81a716"><g class="toyplot-Series"><path d="M 350.82349309799474 245.35714285714286 L 567.0840694809417 245.35714285714286" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="tbd8813c8fd534c41854427b16dc22c71"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(459.1773414100122, 245.35714285714286)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t63ee463355fd43a8a23dc82f45f5db78"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(490.57629154551535, 245.35714285714286)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t2c4626420d8b4245a2a1f51e31b298ab"><g class="toyplot-Series"><path d="M 419.34311318432293 208.92857142857142 L 649.2942720298133 208.92857142857142" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t1b359983bb314d9b921c5afa006a4a9d"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(528.5630137373696, 208.92857142857142)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t967084e11d404ff9ac1e9fc0094ab637"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(570.5381314331645, 208.92857142857142)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="tb9b52de8e8294187af36368a32f18c0a"><g class="toyplot-Series"><path d="M 145.0 172.5 L 431.9401568377714 172.5" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t111c77053d314841a5b066c18de98c99"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(316.7912608030291, 172.5)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="ta3c2710c98a14d8e89f616970284e32f"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(157.0593038524523, 172.5)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="tb869b64469b842cf8accfd0287d77f41"><g class="toyplot-Series"><path d="M 313.2811987246541 136.07142857142856 L 556.6609674668631 136.07142857142856" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="ta7b50ae0ba644841b968a5e5af7d7d77"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(436.3503969238883, 136.07142857142856)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t24590ac4f4d54e96939bf235e82e9005"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(425.20803361442063, 136.07142857142856)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t116bb78b5d8b4c42b639af63d8473d8b"><g class="toyplot-Series"><path d="M 359.5081287090646 99.64285714285714 L 560.2684266356013 99.64285714285714" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="tee4b2688eef54bdb8c5d6c3d60be29ca"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(459.8370377304301, 99.64285714285714)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t18a5d425f406433a808cc9e331ce4d92"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(468.30806263380885, 99.64285714285714)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="tf7674eead72749a9bfae3fa4a698eb13"><g class="toyplot-Series"><path d="M 340.7599781848441 63.21428571428571 L 639.4064641932699 63.21428571428571" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t64de972de5584f88b94e43357c5a1fca"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(488.8101528268296, 63.21428571428571)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="taa3f8e798de44628afe43bfcff4431c2"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(491.61420401502755, 63.21428571428571)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="t9f3dd8911fd74d96be32eb0635a12357"><g class="toyplot-Series"><path d="M 446.0974342546848 300.0 L 446.0974342546848 45.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t0cfaa7fac32d4382ad760665d4c0e865" transform="translate(145.0,300.0)translate(0,10.0)"><line x1="0" y1="0" x2="610.0" y2="0" style=""></line><g><g transform="translate(41.001607052726264,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(301.0974342546848,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(561.1932614566433,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(305.0,22)"><text x="-74.016" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability in identified units</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t62eeb7d796cc44a2aa242f31e00152af" transform="translate(145.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="255.0" y2="0" style=""></line><g><g transform="translate(18.21428571428571,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 28</text></g><g transform="translate(54.64285714285714,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 32</text></g><g transform="translate(91.07142857142857,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 36</text></g><g transform="translate(127.5,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 41</text></g><g transform="translate(163.92857142857144,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 45</text></g><g transform="translate(200.35714285714286,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 49</text></g><g transform="translate(236.7857142857143,-6)rotate(90)"><text x="-64.47" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 54 (root)</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t4026e789016a40f6bc07ab76e3c4b8c7"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,25.0)"><text x="-161.388" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Posterior liability means and equal-tail 95% credible intervals</text></g></g></g><g class="toyplot-mark-Text" id="t553a0b685a444ac0ad10932fff6a8eaa"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,385.0)"><text x="-238.09799999999998" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Salmon triangles are simulated truth, withheld from fitting; dashed line is the fixed first cut.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t10333734c8ca4b21af711e1f53c52775";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "td6b9c136bd1a49668dc5c070e499dcfa";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te0066a960957413285dccc1c0bf3ce8b","data","plot data",["x", "y0"],[[0.36611319040182994, 2.3752981281430507], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5b75cf2e11e147738fd80808a94230ff","data","point",["x", "y0"],[[1.3217704354208677], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t17d225e6058f4f0f9b763cea50ab3090","data","point",["x", "y0"],[[1.1071649963492702], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t275676442eef4a6e8a7722db2b81a716","data","plot data",["x", "y0"],[[-0.7326064564866086, 0.9303235390417363], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbd8813c8fd534c41854427b16dc22c71","data","point",["x", "y0"],[[0.10057760092530219], [1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t63ee463355fd43a8a23dc82f45f5db78","data","point",["x", "y0"],[[0.34201899945356495], [1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2c4626420d8b4245a2a1f51e31b298ab","data","plot data",["x", "y0"],[[-0.20572664589184408, 1.5624767222224671], [2.0, 2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1b359983bb314d9b921c5afa006a4a9d","data","point",["x", "y0"],[[0.6341168973745371], [2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t967084e11d404ff9ac1e9fc0094ab637","data","point",["x", "y0"],[[0.9568834572794152], [2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb9b52de8e8294187af36368a32f18c0a","data","plot data",["x", "y0"],[[-2.3152807755034797, -0.10886201112269753], [3.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t111c77053d314841a5b066c18de98c99","data","point",["x", "y0"],[[-0.9942964086944184], [3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta3c2710c98a14d8e89f616970284e32f","data","point",["x", "y0"],[[-2.2225510767445025], [3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb869b64469b842cf8accfd0287d77f41","data","plot data",["x", "y0"],[[-1.0212869384244438, 0.8501753711437146], [4.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta7b50ae0ba644841b968a5e5af7d7d77","data","point",["x", "y0"],[[-0.07494958635555596], [4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t24590ac4f4d54e96939bf235e82e9005","data","point",["x", "y0"],[[-0.160628495004989], [4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t116bb78b5d8b4c42b639af63d8473d8b","data","plot data",["x", "y0"],[[-0.6658261801208026, 0.8779148332300253], [5.0, 5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tee4b2688eef54bdb8c5d6c3d60be29ca","data","point",["x", "y0"],[[0.10565031837344142], [5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t18a5d425f406433a808cc9e331ce4d92","data","point",["x", "y0"],[[0.1707880408391024], [5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf7674eead72749a9bfae3fa4a698eb13","data","plot data",["x", "y0"],[[-0.8099895888606359, 1.4864446847775452], [6.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t64de972de5584f88b94e43357c5a1fca","data","point",["x", "y0"],[[0.32843832238015397], [6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"taa3f8e798de44628afe43bfcff4431c2","data","point",["x", "y0"],[[0.35], [6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9f3dd8911fd74d96be32eb0635a12357","data","plot data",["x", "y0"],[[0.0, 0.0], [-0.5, 6.5]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0cfaa7fac32d4382ad760665d4c0e865",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.3752981281430507, "min": -2.3152807755034797}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 610.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t62eeb7d796cc44a2aa242f31e00152af",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 6.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 255.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


These intervals describe the posterior for each liability under the specified model. Unlike a Gaussian ML reconstruction conditioned on an estimated root, the estimated root here has posterior uncertainty. The simulated values provide a useful illustration, but one realization is not a coverage study. The validation section below describes the separate recovery experiments.

## Fixed cuts and binary categories

Supply `thresholds` when the cut locations are externally justified in the identified scale. This changes the model: uncertainty in these values is then excluded. In our simulation we know the generating cut, so we can illustrate that distinction directly. In an empirical analysis, fixing a convenient cut merely to obtain narrower intervals would be an additional assumption.


```python
fixed_cut_fit = tree.pcm.fit_discrete_threshold_mcmc(
    observed, 3, state_names=state_names, thresholds=[0.0, 0.9],
    nchains=4, nsteps=10000, burnin=2000, seed=924,
)
pd.DataFrame({
    "estimated_cut": fit.parameter_summary.loc["root_liability"],
    "fixed_cut": fixed_cut_fit.parameter_summary.loc["root_liability"],
}).loc[["mean", "lower", "upper", "rhat", "ess_bulk", "status"]]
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
      <th>estimated_cut</th>
      <th>fixed_cut</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>mean</th>
      <td>0.328438</td>
      <td>0.115462</td>
    </tr>
    <tr>
      <th>lower</th>
      <td>-0.80999</td>
      <td>-1.001818</td>
    </tr>
    <tr>
      <th>upper</th>
      <td>1.486445</td>
      <td>1.231267</td>
    </tr>
    <tr>
      <th>rhat</th>
      <td>1.000971</td>
      <td>1.000783</td>
    </tr>
    <tr>
      <th>ess_bulk</th>
      <td>3490.387627</td>
      <td>3107.598832</td>
    </tr>
    <tr>
      <th>status</th>
      <td>passed</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>



A binary model has only the fixed cut at zero. To illustrate it without simulating a second dataset, merge our adjacent middle/high categories into “at least middle.” This loses information about the second cut while retaining the same threshold at zero. Arbitrarily merging nonadjacent categories would not preserve this threshold interpretation.


```python
binary_observed = observed.map({"low": "low", "middle": "at least middle", "high": "at least middle"})
binary_observed.name = "binary_expression"
canvas, axes, mark = tree.draw(
    width=820, height=340, layout="d", tip_labels=False, scale_bar=True,
    label="The same tip data reduced to a binary threshold",
)
tree.annotate.add_tip_tiles(axes, offset=12, depth=20,
    color=["darkcyan" if value == "low" else "salmon" for value in binary_observed]);
```


<div class="toyplot" id="t846c519e81864f32945110055d66ffdf" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="340.0px" viewBox="0 0 820.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te8f3595a6c0440c2841e2f09eff61be4"><g class="toyplot-coordinates-Cartesian" id="tc1af83c9d4644bbab3326a03d851d3f5"><clipPath id="t02cebbf207d2454181a11517efc95349"><rect x="46.857142857142854" y="50.0" width="720.0" height="240.0"></rect></clipPath><g clip-path="url(#t02cebbf207d2454181a11517efc95349)"></g><g class="toyplot-coordinates-Axis" id="t2e7834ab81da4270949e179581eaa459" transform="translate(46.857142857142854,290.0)rotate(-90.0)"><line x1="31.928225125587474" y1="0" x2="239.00224296482543" y2="0" style=""></line><g><line x1="31.928225125587474" y1="0" x2="31.928225125587474" y2="5.0" style=""></line><line x1="100.95289773866679" y1="0" x2="100.95289773866679" y2="5.0" style=""></line><line x1="169.9775703517461" y1="0" x2="169.9775703517461" y2="5.0" style=""></line><line x1="239.00224296482543" y1="0" x2="239.00224296482543" y2="5.0" style=""></line></g><g><g transform="translate(31.928225125587474,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(100.95289773866679,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(169.9775703517461,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(239.00224296482543,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t4eb38c87a8294562bb6b0cff6fd0339c"><clipPath id="t845c6e4e974d4d31bbc1c1f88f8c5b49"><rect x="35.0" y="35.0" width="750.0" height="270.0"></rect></clipPath><g clip-path="url(#t845c6e4e974d4d31bbc1c1f88f8c5b49)"><g class="toytree-Annotation-TipTiles" id="t8fa8a2f7418f4b1a81f009a9a35681dc" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 270.07177 L 75.714286 270.07177 L 75.714286 290.07177 L 50 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 75.714286 270.07177 L 101.42857 270.07177 L 101.42857 290.07177 L 75.714286 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 101.42857 270.07177 L 127.14286 270.07177 L 127.14286 290.07177 L 101.42857 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 127.14286 270.07177 L 152.85714 270.07177 L 152.85714 290.07177 L 127.14286 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 152.85714 270.07177 L 178.57143 270.07177 L 178.57143 290.07177 L 152.85714 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 178.57143 270.07177 L 204.28571 270.07177 L 204.28571 290.07177 L 178.57143 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 204.28571 270.07177 L 230 270.07177 L 230 290.07177 L 204.28571 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 230 270.07177 L 255.71429 270.07177 L 255.71429 290.07177 L 230 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 255.71429 270.07177 L 281.42857 270.07177 L 281.42857 290.07177 L 255.71429 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 281.42857 270.07177 L 307.14286 270.07177 L 307.14286 290.07177 L 281.42857 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 307.14286 270.07177 L 332.85714 270.07177 L 332.85714 290.07177 L 307.14286 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 332.85714 270.07177 L 358.57143 270.07177 L 358.57143 290.07177 L 332.85714 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 358.57143 270.07177 L 384.28571 270.07177 L 384.28571 290.07177 L 358.57143 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 384.28571 270.07177 L 410 270.07177 L 410 290.07177 L 384.28571 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 410 270.07177 L 435.71429 270.07177 L 435.71429 290.07177 L 410 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 435.71429 270.07177 L 461.42857 270.07177 L 461.42857 290.07177 L 435.71429 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 461.42857 270.07177 L 487.14286 270.07177 L 487.14286 290.07177 L 461.42857 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 487.14286 270.07177 L 512.85714 270.07177 L 512.85714 290.07177 L 487.14286 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 512.85714 270.07177 L 538.57143 270.07177 L 538.57143 290.07177 L 512.85714 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 538.57143 270.07177 L 564.28571 270.07177 L 564.28571 290.07177 L 538.57143 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 564.28571 270.07177 L 590 270.07177 L 590 290.07177 L 564.28571 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 590 270.07177 L 615.71429 270.07177 L 615.71429 290.07177 L 590 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 615.71429 270.07177 L 641.42857 270.07177 L 641.42857 290.07177 L 615.71429 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 641.42857 270.07177 L 667.14286 270.07177 L 667.14286 290.07177 L 641.42857 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 667.14286 270.07177 L 692.85714 270.07177 L 692.85714 290.07177 L 667.14286 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 692.85714 270.07177 L 718.57143 270.07177 L 718.57143 290.07177 L 692.85714 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 718.57143 270.07177 L 744.28571 270.07177 L 744.28571 290.07177 L 718.57143 290.07177 Z" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 744.28571 270.07177 L 770 270.07177 L 770 290.07177 L 744.28571 290.07177 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="tefcecc66b5474915b7896dacb66c71c1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 75.7 224.8 L 62.9 224.8 L 62.9 258.1" id="28,0" style=""></path><path d="M 75.7 224.8 L 88.6 224.8 L 88.6 258.1" id="28,1" style=""></path><path d="M 151.2 134.1 L 114.3 134.1 L 114.3 258.1" id="32,2" style=""></path><path d="M 159.3 180.3 L 140.0 180.3 L 140.0 258.1" id="30,3" style=""></path><path d="M 178.6 206.5 L 165.7 206.5 L 165.7 258.1" id="29,4" style=""></path><path d="M 178.6 206.5 L 191.4 206.5 L 191.4 258.1" id="29,5" style=""></path><path d="M 188.2 145.0 L 217.1 145.0 L 217.1 258.1" id="31,6" style=""></path><path d="M 255.7 161.3 L 242.9 161.3 L 242.9 258.1" id="33,7" style=""></path><path d="M 255.7 161.3 L 268.6 161.3 L 268.6 258.1" id="33,8" style=""></path><path d="M 307.1 253.6 L 294.3 253.6 L 294.3 258.1" id="35,9" style=""></path><path d="M 307.1 253.6 L 320.0 253.6 L 320.0 258.1" id="35,10" style=""></path><path d="M 358.6 225.7 L 345.7 225.7 L 345.7 258.1" id="36,11" style=""></path><path d="M 358.6 225.7 L 371.4 225.7 L 371.4 258.1" id="36,12" style=""></path><path d="M 410.0 255.0 L 397.1 255.0 L 397.1 258.1" id="39,13" style=""></path><path d="M 410.0 255.0 L 422.9 255.0 L 422.9 258.1" id="39,14" style=""></path><path d="M 461.4 222.2 L 448.6 222.2 L 448.6 258.1" id="40,15" style=""></path><path d="M 461.4 222.2 L 474.3 222.2 L 474.3 258.1" id="40,16" style=""></path><path d="M 512.9 246.7 L 500.0 246.7 L 500.0 258.1" id="41,17" style=""></path><path d="M 512.9 246.7 L 525.7 246.7 L 525.7 258.1" id="41,18" style=""></path><path d="M 532.1 235.6 L 551.4 235.6 L 551.4 258.1" id="42,19" style=""></path><path d="M 590.0 212.9 L 577.1 212.9 L 577.1 258.1" id="44,20" style=""></path><path d="M 590.0 212.9 L 602.9 212.9 L 602.9 258.1" id="44,21" style=""></path><path d="M 672.0 155.5 L 628.6 155.5 L 628.6 258.1" id="50,22" style=""></path><path d="M 667.1 191.0 L 654.3 191.0 L 654.3 258.1" id="46,23" style=""></path><path d="M 667.1 191.0 L 680.0 191.0 L 680.0 258.1" id="46,24" style=""></path><path d="M 686.4 189.5 L 705.7 189.5 L 705.7 258.1" id="47,25" style=""></path><path d="M 744.3 181.7 L 731.4 181.7 L 731.4 258.1" id="48,26" style=""></path><path d="M 744.3 181.7 L 757.1 181.7 L 757.1 258.1" id="48,27" style=""></path><path d="M 232.1 51.0 L 75.7 51.0 L 75.7 224.8" id="54,28" style=""></path><path d="M 159.3 180.3 L 178.6 180.3 L 178.6 206.5" id="30,29" style=""></path><path d="M 188.2 145.0 L 159.3 145.0 L 159.3 180.3" id="31,30" style=""></path><path d="M 151.2 134.1 L 188.2 134.1 L 188.2 145.0" id="32,31" style=""></path><path d="M 203.5 114.6 L 151.2 114.6 L 151.2 134.1" id="34,32" style=""></path><path d="M 203.5 114.6 L 255.7 114.6 L 255.7 161.3" id="34,33" style=""></path><path d="M 268.2 113.4 L 203.5 113.4 L 203.5 114.6" id="38,34" style=""></path><path d="M 332.9 151.8 L 307.1 151.8 L 307.1 253.6" id="37,35" style=""></path><path d="M 332.9 151.8 L 358.6 151.8 L 358.6 225.7" id="37,36" style=""></path><path d="M 268.2 113.4 L 332.9 113.4 L 332.9 151.8" id="38,37" style=""></path><path d="M 388.5 86.1 L 268.2 86.1 L 268.2 113.4" id="53,38" style=""></path><path d="M 508.8 90.3 L 410.0 90.3 L 410.0 255.0" id="52,39" style=""></path><path d="M 496.8 217.3 L 461.4 217.3 L 461.4 222.2" id="43,40" style=""></path><path d="M 532.1 235.6 L 512.9 235.6 L 512.9 246.7" id="42,41" style=""></path><path d="M 496.8 217.3 L 532.1 217.3 L 532.1 235.6" id="43,42" style=""></path><path d="M 543.4 146.5 L 496.8 146.5 L 496.8 217.3" id="45,43" style=""></path><path d="M 543.4 146.5 L 590.0 146.5 L 590.0 212.9" id="45,44" style=""></path><path d="M 607.7 119.0 L 543.4 119.0 L 543.4 146.5" id="51,45" style=""></path><path d="M 686.4 189.5 L 667.1 189.5 L 667.1 191.0" id="47,46" style=""></path><path d="M 715.4 162.5 L 686.4 162.5 L 686.4 189.5" id="49,47" style=""></path><path d="M 715.4 162.5 L 744.3 162.5 L 744.3 181.7" id="49,48" style=""></path><path d="M 672.0 155.5 L 715.4 155.5 L 715.4 162.5" id="50,49" style=""></path><path d="M 607.7 119.0 L 672.0 119.0 L 672.0 155.5" id="51,50" style=""></path><path d="M 508.8 90.3 L 607.7 90.3 L 607.7 119.0" id="52,51" style=""></path><path d="M 388.5 86.1 L 508.8 86.1 L 508.8 90.3" id="53,52" style=""></path><path d="M 232.1 51.0 L 388.5 51.0 L 388.5 86.1" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(410.0,42.0)"><text x="-159.488" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The same tip data reduced to a binary threshold</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te8f3595a6c0440c2841e2f09eff61be4";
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
        })(modules["toyplot.coordinates.Axis"],"t2e7834ab81da4270949e179581eaa459",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5072275390624998, "min": -0.23128124999999983}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
binary_fit = tree.pcm.fit_discrete_threshold_mcmc(
    binary_observed, 2, state_names=["low", "at least middle"],
    nchains=4, nsteps=10000, burnin=2000, seed=925,
)
binary_fit.parameter_summary[["mean", "lower", "upper", "rhat", "ess_bulk", "status"]]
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
      <th>lower</th>
      <th>upper</th>
      <th>rhat</th>
      <th>ess_bulk</th>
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
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root_liability</th>
      <td>0.393801</td>
      <td>-0.76082</td>
      <td>1.593012</td>
      <td>1.001118</td>
      <td>3303.108151</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.00000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>fixed</td>
    </tr>
  </tbody>
</table>
</div>



## Examine prior sensitivity

A positive gap and an uncertain root can explain similar patterns in a small categorical sample. The prior therefore deserves the same attention as the likelihood assumptions. Here we refit the **same observations** with a tighter root prior and a log-gap prior centered at a larger gap. This is a sensitivity analysis, not a competition with an AIC winner: the posterior result has no observed-category log likelihood or AIC.

The root prior's `root_sd` is in liability units; `log_gap_mean` and `log_gap_sd` describe the logarithm of a positive gap. A value of `log_gap_mean=np.log(2)` gives a prior median gap of two, not a gap mean of two. For multiple gaps, these entries may be vectors of length `nstates-2`.

Branch units also matter. Multiplying every branch duration by $b$ with diffusion still fixed to one requires multiplying cuts, liabilities and root-prior mean/SD by $\sqrt b$, and adding $\log b/2$ to log-gap means, to preserve the same categorical analysis. The defaults are not transformed automatically.


```python
alternative_priors = {"root_mean": 0.0, "root_sd": 0.7,
                      "log_gap_mean": np.log(2.0), "log_gap_sd": 0.4}
alternative_fit = tree.pcm.fit_discrete_threshold_mcmc(
    observed, 3, state_names=state_names, priors=alternative_priors,
    nchains=4, nsteps=12000, burnin=3000, seed=926,
)
pd.concat({"default priors": fit.parameter_summary,
           "alternative priors": alternative_fit.parameter_summary})[
    ["mean", "lower", "upper", "rhat", "ess_bulk", "status"]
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
      <th></th>
      <th>mean</th>
      <th>lower</th>
      <th>upper</th>
      <th>rhat</th>
      <th>ess_bulk</th>
      <th>status</th>
    </tr>
    <tr>
      <th></th>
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
      <th rowspan="4" valign="top">default priors</th>
      <th>root_liability</th>
      <td>0.328438</td>
      <td>-0.809990</td>
      <td>1.486445</td>
      <td>1.000971</td>
      <td>3490.387627</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.454396</td>
      <td>0.826284</td>
      <td>2.221599</td>
      <td>1.002266</td>
      <td>1721.259482</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.343723</td>
      <td>-0.190816</td>
      <td>0.798227</td>
      <td>1.002266</td>
      <td>1721.259482</td>
      <td>passed</td>
    </tr>
    <tr>
      <th rowspan="4" valign="top">alternative priors</th>
      <th>root_liability</th>
      <td>0.236176</td>
      <td>-0.668086</td>
      <td>1.134520</td>
      <td>1.000333</td>
      <td>5615.276965</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>threshold[0]</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>fixed</td>
    </tr>
    <tr>
      <th>threshold[1]</th>
      <td>1.610530</td>
      <td>1.035389</td>
      <td>2.317303</td>
      <td>1.001524</td>
      <td>2127.875451</td>
      <td>passed</td>
    </tr>
    <tr>
      <th>log_gap[0]</th>
      <td>0.455341</td>
      <td>0.034777</td>
      <td>0.840404</td>
      <td>1.001524</td>
      <td>2127.875451</td>
      <td>passed</td>
    </tr>
  </tbody>
</table>
</div>




```python
canvas = toyplot.Canvas(width=820, height=385)
for position, quantity, label in [(0, "root_liability", "Root liability"),
                                  (1, "threshold[1]", "Positive gap")]:
    axes = canvas.cartesian(bounds=(65 + 410 * position, 355 + 410 * position, 50, 270),
                            xlabel=label, ylabel="Posterior density")
    for fitted, color in [(fit, "darkcyan"), (alternative_fit, "salmon")]:
        values = fitted.root_draws if position == 0 else fitted.threshold_draws[:, :, 1]
        density, edges = np.histogram(values, bins=40, density=True)
        axes.plot((edges[:-1] + edges[1:]) / 2, density, color=color,
                  style={"stroke-width": 2})
canvas.text(410, 25, "Same observations, different proper priors")
canvas.text(410, 360, "Teal: default priors; salmon: alternative priors. Check mixing for both fits.");
```


<div class="toyplot" id="tfa330af9370c4ebd9316bf791b373ade" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="385.0px" viewBox="0 0 820.0 385.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7fd8ae8b431b414a87ddc00083c81a06"><g class="toyplot-coordinates-Cartesian" id="tb66e91749dfa4e6cb580cfbf2c28f8f2"><clipPath id="t57d066ebf3054c27abfa0466c85332c8"><rect x="55.0" y="40.0" width="310.0" height="240.0"></rect></clipPath><g clip-path="url(#t57d066ebf3054c27abfa0466c85332c8)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="tf7c811bb2ba144c6b2f4040755983eb2"><g class="toyplot-Series"><path d="M 65.0 269.8917207459665 L 72.22163232066131 269.94586037298325 L 79.44326464132259 269.45860372983236 L 86.66489696198387 269.1879055947486 L 93.88652928264518 269.0254867136983 L 101.10816160330647 267.88855454634626 L 108.32979392396774 265.5064109576087 L 115.55142624462906 263.88222214710584 L 122.77305856529034 258.9555160885804 L 129.99469088595163 253.43327413287057 L 137.21632320661294 242.49706947548444 L 144.4379555272742 227.98764943499205 L 151.6595878479355 212.82855387029846 L 158.88122016859683 193.28414851724693 L 166.10285248925808 177.25881892028528 L 173.3244848099194 151.81319422240674 L 180.54611713058065 128.47901497818168 L 187.76774945124197 116.67657628852791 L 194.98938177190328 106.5524660363927 L 202.21101409256457 102.27543550206903 L 209.43264641322588 108.12251521987884 L 216.65427873388714 121.0618860768852 L 223.87591105454842 135.4630268633446 L 231.09754337520974 157.8226928212672 L 238.31917569587102 184.8383667026319 L 245.54080801653234 199.83504338627552 L 252.76244033719362 218.2966561989914 L 259.9840726578549 234.75510281208733 L 267.20570497851617 243.90469977792037 L 274.4273372991775 253.27085525182025 L 281.6489696198388 259.7676104938318 L 288.8706019405001 264.1529202821896 L 296.0922342611613 266.5892034979439 L 303.31386658182265 268.2133923084468 L 310.53549890248394 268.8089282056312 L 317.7571312231452 269.7293018649162 L 324.97876354380656 269.7293018649162 L 332.2003958644678 269.8375811189497 L 339.42202818512914 270.0 L 346.64366050579036 269.94586037298325" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="t842b57f9900d4d35afb2daa82ddff236"><g class="toyplot-Series"><path d="M 69.34811913587657 269.93596133360677 L 75.45343803636992 269.93596133360677 L 81.55875693686328 270.0 L 87.6640758373566 270.0 L 93.76939473784998 269.93596133360677 L 99.87471363834331 269.7438453344272 L 105.98003253883667 269.2315360032816 L 112.08535143933001 268.59114933934956 L 118.19067033982337 267.3103760114855 L 124.29598924031671 264.68479068936426 L 130.40130814081007 259.30554271233535 L 136.5066270413034 251.49282541236474 L 142.61194594179676 243.68010811239415 L 148.7172648422901 227.41428684852093 L 154.82258374278348 208.33076426334688 L 160.9279026432768 178.68086172329453 L 167.03322154377017 150.63192584307222 L 173.1385404442635 125.144536618578 L 179.24385934475688 96.26309807524372 L 185.34917824525022 73.14513950729872 L 191.45449714574357 59.88913556390603 L 197.55981604623693 57.7758595729295 L 203.66513494673023 66.80531153437089 L 209.7704538472236 88.32230344248748 L 215.87577274771698 112.27276467354481 L 221.9810916482103 139.7453525562277 L 228.08641054870364 166.7696697741588 L 234.19172944919697 195.0107216535611 L 240.29704834969039 217.55233222396802 L 246.40236725018372 235.86739081242345 L 252.50768615067705 248.54704675827745 L 258.61300505117043 257.25630538775295 L 264.71832395166376 261.99516670084984 L 270.82364285215715 266.4778733483739 L 276.9289617526504 268.07884000820394 L 283.0342806531438 269.55172933524756 L 289.1395995536372 269.7438453344272 L 295.2449184541305 269.7438453344272 L 301.3502373546238 269.80788400082037 L 307.4555562551172 269.93596133360677" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2"></path></g></g></g><g class="toyplot-coordinates-Axis" id="teaedffda71df4eca8b4da1dc28facd0a" transform="translate(65.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="281.64366050579036" y2="0" style=""></line><g><g transform="translate(2.0991372389367218,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(59.679309791149386,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(117.25948234336204,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(174.83965489557468,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.41982744778733,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(290.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(145.0,22)"><text x="-36.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root liability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t911a5f85adf1418c87e1a37130528d74" transform="translate(65.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="212.2241404270705" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(73.33333333333333,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(146.66666666666666,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g><g transform="translate(220.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.9</text></g></g><g transform="translate(110.0,-22)"><text x="-49.014" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Posterior density</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t964b60c97e334868a8d4fcac5b02b58b"><clipPath id="tdd253934130b463d9bb5ca81366ac202"><rect x="465.0" y="40.0" width="310.0" height="240.0"></rect></clipPath><g clip-path="url(#tdd253934130b463d9bb5ca81366ac202)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="t8dd261fb43aa400b964f4bb7fa77d8c2"><g class="toyplot-Series"><path d="M 475.0 269.69648108710015 L 481.2709345064704 268.9376838048506 L 487.5418690129408 265.9783744040774 L 493.8128035194112 258.39040158158195 L 500.0837380258816 248.22251799943805 L 506.35467253235197 234.7918061036211 L 512.6256070388224 214.38015921110835 L 518.8965415452927 193.05795557989592 L 525.1674760517632 166.95532907051185 L 531.4384105582336 136.6034377805296 L 537.7093450647039 115.20535442109288 L 543.9802795711744 91.60675894313204 L 550.2512140776447 77.79664840618965 L 556.5221485841151 71.19511205061927 L 562.7930830905856 70.20867558369417 L 569.0640175970559 69.82927694257009 L 575.3349521035263 76.27905384169122 L 581.6058866099968 97.14597910355312 L 587.8768211164671 117.55762599606645 L 594.1477556229376 140.32154446355239 L 600.418690129408 158.4567995093169 L 606.6896246358783 179.70312341230382 L 612.9605591423488 191.61624074362203 L 619.2314936488191 209.14445796358632 L 625.5024281552895 223.63748605455265 L 631.77336266176 233.4259709955721 L 638.0442971682304 245.0355694139899 L 644.3152316747007 250.80242875908644 L 650.5861661811712 256.56928810418304 L 656.8571006876415 259.8321164178562 L 663.1280351941119 262.6396663621794 L 669.3989697005823 264.991937937153 L 675.6699042070527 266.3577730452022 L 681.940838713523 267.42008924035156 L 688.2117732199936 267.95124733792625 L 694.4827077264639 268.25476625082604 L 700.7536422329342 269.3170824459754 L 707.0245767394047 269.5447216306503 L 713.2955112458751 269.69648108710015 L 719.5664457523454 269.77236081532516" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="t9a7a8a974ab34ed5979ee7bec373e794"><g class="toyplot-Series"><path d="M 495.745580392154 269.5175438596491 L 502.64953986927816 267.51879699248116 L 509.5534993464025 264.0726817042606 L 516.4574588235267 255.45739348370924 L 523.3614183006509 240.5012531328319 L 530.2653777777753 219.6867167919798 L 537.1693372548996 181.5037593984957 L 544.0732967320237 151.6604010025059 L 550.977256209148 119.1290726817038 L 557.8812156862723 90.80200501253023 L 564.7851751633965 63.02631578947241 L 571.6891346405208 50.0 L 578.593094117645 50.96491228070044 L 585.4970535947692 59.166666666665385 L 592.4010130718935 77.56892230576327 L 599.3049725490177 98.03884711779449 L 606.2089320261421 128.5025062656633 L 613.1128915032664 152.14285714285643 L 620.0168509803906 172.33709273182959 L 626.9208104575149 191.7042606516286 L 633.8247699346391 214.1040100250623 L 640.7287294117634 228.23308270676668 L 647.6326888888876 241.46616541353382 L 654.5366483660118 250.2192982456139 L 661.4406078431361 256.62907268170414 L 668.3445673202604 260.6954887218045 L 675.2485267973847 264.0037593984962 L 682.1524862745089 266.55388471177946 L 689.0564457516332 267.93233082706763 L 695.9604052287574 268.3458646616541 L 702.8643647058817 269.51754385964915 L 709.7683241830059 269.03508771929825 L 716.6722836601301 269.5864661654135 L 723.5762431372546 269.65538847117796 L 730.4802026143786 269.8621553884712 L 737.384162091503 269.79323308270676 L 744.2881215686273 269.93107769423557 L 751.1920810457516 270.0 L 758.0960405228758 270.0 L 765.0 269.93107769423557" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t4124b4bdf2be49cd847f2534e2ec751b" transform="translate(475.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="290.0" y2="0" style=""></line><g><g transform="translate(2.6032249338896936,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(97.39171900091449,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(192.1802130679393,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(286.96870713496406,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(145.0,22)"><text x="-35.346" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Positive gap</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t7813ef8f19f6458d97030137882cad05" transform="translate(475.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="220.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(72.28778212813889,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(144.57556425627777,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(216.8633463844167,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.2</text></g></g><g transform="translate(110.0,-22)"><text x="-49.014" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Posterior density</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t76f12812154a46fda88524d7cb432807"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,25.0)"><text x="-112.044" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Same observations, different proper priors</text></g></g></g><g class="toyplot-mark-Text" id="t56461d767f3f4a6c90fdd740bd76c67f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,360.0)"><text x="-192.40200000000002" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Teal: default priors; salmon: alternative priors. Check mixing for both fits.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tfa330af9370c4ebd9316bf791b373ade";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t7fd8ae8b431b414a87ddc00083c81a06";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf7c811bb2ba144c6b2f4040755983eb2","data","plot data",["x", "y0"],[[-2.0364559039317442, -1.9110371703544375, -1.7856184367771313, -1.660199703199825, -1.5347809696225183, -1.409362236045212, -1.2839435024679058, -1.158524768890599, -1.0331060353132928, -0.9076873017359862, -0.7822685681586798, -0.6568498345813735, -0.531431101004067, -0.4060123674267606, -0.28059363384945424, -0.15517490027214775, -0.02975616669484138, 0.0956625668824651, 0.2210813004597716, 0.3465000340370781, 0.47191876761438456, 0.5973375011916908, 0.7227562347689973, 0.8481749683463038, 0.97359370192361, 1.0990124355009165, 1.224431169078223, 1.3498499026555293, 1.4752686362328358, 1.6006873698101423, 1.7261061033874487, 1.8515248369647552, 1.9769435705420615, 2.1023623041193678, 2.2277810376966745, 2.353199771273981, 2.4786185048512874, 2.6040372384285937, 2.7294559720059, 2.854874705583206], [0.00044296058468260507, 0.00022148029234130253, 0.0022148029234130293, 0.0033222043851195383, 0.003986645262143446, 0.008637731401310815, 0.018382864264328114, 0.02502727303456719, 0.04518197963762572, 0.06777296945643858, 0.11251198850938189, 0.17186870685685077, 0.23388318871241548, 0.31383757424762626, 0.37939574078065125, 0.4834914781810634, 0.5789494841801659, 0.6272321879105677, 0.6686490025783935, 0.6861459456733541, 0.6622260741004958, 0.6092922842309243, 0.5503785264681358, 0.4589071657311797, 0.3483884998528695, 0.28703845887432755, 0.2115136791859443, 0.14418367031418822, 0.10675350090850765, 0.06843741033346261, 0.04185977525250611, 0.023919871572860716, 0.013953258417502085, 0.007308849647262997, 0.00487256643150863, 0.0011074014617065146, 0.0011074014617065146, 0.0006644408770239089, 0.0, 0.00022148029234130294]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t842b57f9900d4d35afb2daa82ddff236","data","plot data",["x", "y0"],[[-1.9609417305080057, -1.8549101118122273, -1.7488784931164485, -1.6428468744206701, -1.5368152557248913, -1.430783637029113, -1.3247520183333341, -1.2187203996375557, -1.112688780941777, -1.0066571622459985, -0.9006255435502198, -0.7945939248544412, -0.6885623061586627, -0.5825306874628841, -0.47649906876710546, -0.37046745007132686, -0.26443583137554827, -0.15840421267976967, -0.05237259398399119, 0.053659024711787406, 0.15969064340756622, 0.2657222621033448, 0.3717538807991232, 0.4777854994949018, 0.5838171181906806, 0.6898487368864592, 0.7958803555822376, 0.9019119742780162, 1.007943592973795, 1.1139752116695736, 1.220006830365352, 1.3260384490611306, 1.4320700677569094, 1.538101686452688, 1.6441333051484663, 1.750164923844245, 1.8561965425400238, 1.9622281612358021, 2.0682597799315805, 2.1742913986273593], [0.00026197636251764294, 0.00026197636251764294, 0.0, 0.0, 0.00026197636251764294, 0.0010479054500705718, 0.003143716350211715, 0.005763479975388144, 0.011003007225741003, 0.02174403808896436, 0.043750052540446366, 0.0757111687675988, 0.10767228499475125, 0.17421428107423254, 0.25228323710449013, 0.3735782929501588, 0.4883239397328864, 0.5925905320149083, 0.7107418715103667, 0.8053153383792326, 0.8595444454203846, 0.8681896653834704, 0.8312509982684828, 0.7432269404625513, 0.6452477808809531, 0.5328599213608868, 0.42230589637844124, 0.3067743205081592, 0.2145586409019491, 0.13963340122190399, 0.08776208144341056, 0.05213329614101083, 0.0327470453147053, 0.014408699938470392, 0.007859290875529305, 0.0018338345376234966, 0.0010479054500705696, 0.0010479054500705783, 0.0007859290875529271, 0.0002619763625176424]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"teaedffda71df4eca8b4da1dc28facd0a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -2.0364559039317442}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t911a5f85adf1418c87e1a37130528d74",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.9000000000000001, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8dd261fb43aa400b964f4bb7fa77d8c2","data","plot data",["x", "y0"],[[0.47253648810952775, 0.5386936158093965, 0.6048507435092649, 0.6710078712091336, 0.7371649989090021, 0.8033221266088708, 0.8694792543087394, 0.935636382008608, 1.0017935097084765, 1.0679506374083452, 1.1341077651082139, 1.2002648928080824, 1.266422020507951, 1.3325791482078198, 1.3987362759076882, 1.4648934036075567, 1.5310505313074256, 1.5972076590072941, 1.6633647867071626, 1.7295219144070313, 1.7956790421069, 1.8618361698067685, 1.927993297506637, 1.9941504252065057, 2.060307552906374, 2.126464680606243, 2.1926218083061118, 2.25877893600598, 2.3249360637058487, 2.391093191405717, 2.4572503191055857, 2.5234074468054546, 2.5895645745053226, 2.6557217022051915, 2.7218788299050605, 2.7880359576049285, 2.8541930853047974, 2.920350213004666, 2.9865073407045344, 3.0526644684044033], [0.001679503251942598, 0.005878261381799098, 0.02225341808823944, 0.06424099938680441, 0.1205043583268815, 0.19482237722534151, 0.30776897091848077, 0.42575407436744966, 0.5701913540345115, 0.7381416792287736, 0.8565466584907242, 0.987128036329261, 1.063545434292653, 1.1000746300224007, 1.105533015591218, 1.1076323946561424, 1.071942950552362, 0.9564771019813119, 0.8435305082881691, 0.7175677643924767, 0.6172174450889042, 0.49965221745292415, 0.43373171481417555, 0.33674040201449174, 0.25654412173423247, 0.20238014185908218, 0.13813914247227901, 0.10622858068536958, 0.07431801889846014, 0.056263358940076794, 0.040727953859608104, 0.027711803657052933, 0.020154039023311227, 0.014275777641512024, 0.011336646950612565, 0.009657143698669962, 0.0037788823168708545, 0.0025192548779138864, 0.0016795032519426021, 0.0012596274389569517]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9a7a8a974ab34ed5979ee7bec373e794","data","plot data",["x", "y0"],[[0.6913982877018368, 0.7642337045430672, 0.8370691213842978, 0.9099045382255283, 0.9827399550667588, 1.0555753719079894, 1.1284107887492199, 1.2012462055904503, 1.274081622431681, 1.3469170392729115, 1.419752456114142, 1.4925878729553725, 1.5654232897966032, 1.6382587066378336, 1.711094123479064, 1.7839295403202946, 1.8567649571615252, 1.9296003740027556, 2.002435790843986, 2.075271207685217, 2.1481066245264473, 2.2209420413676777, 2.2937774582089085, 2.366612875050139, 2.4394482918913694, 2.5122837087325998, 2.5851191255738306, 2.657954542415061, 2.7307899592562914, 2.803625376097522, 2.8764607929387527, 2.949296209779983, 3.0221316266212135, 3.094967043462444, 3.1678024603036747, 3.240637877144905, 3.3134732939861355, 3.3863087108273664, 3.459144127668597, 3.531979544509827], [0.002669641403553741, 0.013729584361133527, 0.03279845152937454, 0.08047061944997694, 0.1632295029601433, 0.2784054606563183, 0.48968850888042986, 0.6548248985573953, 0.8348350046255901, 0.9915810927485341, 1.1452761621245569, 1.2173564800205006, 1.2120171972134004, 1.1666332933529868, 1.0648055426745795, 0.951536471695222, 0.782967685927977, 0.6521552571538435, 0.5404116955479477, 0.4332446620624364, 0.3092970254688696, 0.2311146700790814, 0.15789022015303483, 0.10945529754570356, 0.07398720461277523, 0.05148594135425049, 0.0331798288727394, 0.01906886716824104, 0.011441320300944623, 0.009153056240755698, 0.002669641403553729, 0.00533928280710749, 0.0022882640601889245, 0.0019068867168240923, 0.0007627546867296415, 0.0011441320300944623, 0.00038137734336482075, 0.0, 0.0, 0.00038137734336482075]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4124b4bdf2be49cd847f2534e2ec751b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.531979544509827, "min": 0.47253648810952775}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7813ef8f19f6458d97030137882cad05",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.2173564800205006, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


A visible shift is a finding about sensitivity to assumptions. More MCMC samples may estimate that shift more precisely, but do not remove it. Fixed root liabilities can also be supplied with `root_state`; a known **root category** should instead be an internal observation, leaving its within-interval liability uncertain.

## Simulate new data from posterior draws

Posterior predictive simulation combines the fitted uncertainty with a fresh evolutionary realization. Each replicate below takes a root and cuts from the same posterior draw, then simulates a new character on the original tree. It does not condition the new tips on the observed categories.

Category counts are a simple diagnostic: do generated datasets tend to omit categories that were common in the observations? Counts discard phylogenetic arrangement, so agreement here is only one check. Other useful comparisons include clade-level category patterns and the amount of clustering. A posterior predictive interval is not a confidence interval for a fitted transition rate—this model has no CTMC rate matrix.


```python
rng = np.random.default_rng(927)
replicate_counts = []
for replicate in range(100):
    chain = int(rng.integers(fit.root_draws.shape[0]))
    draw = int(rng.integers(fit.root_draws.shape[1]))
    simulated = tree.pcm.simulate_discrete_threshold_trait(
        thresholds=fit.threshold_draws[chain, draw],
        root_state=fit.root_draws[chain, draw], sigma2=1.0,
        state_names=state_names, name="expression", tips_only=True, seed=rng,
    )
    replicate_counts.append(simulated.expression.value_counts().reindex(state_names, fill_value=0))
replicate_counts = pd.DataFrame(replicate_counts)
predictive_summary = replicate_counts.quantile([0.05, 0.5, 0.95]).T
predictive_summary.columns = ["predictive_5%", "predictive_median", "predictive_95%"]
predictive_summary["observed_count"] = observed.value_counts().reindex(state_names, fill_value=0)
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
      <th>predictive_5%</th>
      <th>predictive_median</th>
      <th>predictive_95%</th>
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
      <td>0.95</td>
      <td>11.0</td>
      <td>22.10</td>
      <td>13</td>
    </tr>
    <tr>
      <th>middle</th>
      <td>3.95</td>
      <td>11.0</td>
      <td>20.00</td>
      <td>13</td>
    </tr>
    <tr>
      <th>high</th>
      <td>0.00</td>
      <td>4.0</td>
      <td>20.05</td>
      <td>2</td>
    </tr>
  </tbody>
</table>
</div>




```python
canvas = toyplot.Canvas(width=740, height=340)
axes = canvas.cartesian(bounds=(75, 680, 45, 265), ylabel="Number of tips", ymin=0, ymax=tree.ntips)
axes.x.ticks.locator = toyplot.locator.Explicit(np.arange(3), labels=state_names)
for position, state in enumerate(state_names):
    row = predictive_summary.loc[state]
    axes.plot([position, position], [row["predictive_5%"], row["predictive_95%"]],
              color=state_colors[position], style={"stroke-width": 4})
    axes.scatterplot(position, row.predictive_median, color=state_colors[position], size=9)
    axes.scatterplot(position, row.observed_count, color="#262626", marker="x", size=12)
canvas.text(370, 25, "New category counts under the fitted posterior")
canvas.text(370, 305, "Colored intervals: predictive 5–95%; circles: predictive median; crosses: observed counts.");
```


<div class="toyplot" id="tb98b1fd4e482496d88b0c2075c619436" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="740.0px" height="340.0px" viewBox="0 0 740.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t46394741825b49a4a9a8637eec5356d9"><g class="toyplot-coordinates-Cartesian" id="t9919442f4f534cb9af2aa5dd30e11ca4"><clipPath id="tc6e57758a3674ea5a3a6e16c812b1615"><rect x="65.0" y="35.0" width="625.0" height="240.0"></rect></clipPath><g clip-path="url(#tc6e57758a3674ea5a3a6e16c812b1615)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:4" id="t9b75f466ed5d4e10a63860ac6ab93f0a"><g class="toyplot-Series"><path d="M 80.88330632090762 258.03333333333336 L 80.88330632090762 102.93333333333338" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:4"></path></g></g><g class="toyplot-mark-Point" id="t64e026a49f16451886c07f161d21f84e"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(80.88330632090762, 184.33333333333331)"><circle r="4.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t809218ac0a2f478e9f36cf5385d68ca3"><g class="toyplot-Series"><g style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(80.88330632090762, 169.66666666666666)"><line y1="-6.0" y2="6.0" transform="rotate(45)"></line><line y1="-6.0" y2="6.0" transform="rotate(-45)"></line></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:4" id="t6a3582ec922f49d0b840f506a0ad15eb"><g class="toyplot-Series"><path d="M 377.50000000000006 236.03333333333333 L 377.50000000000006 118.33333333333334" style="stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0;stroke-width:4"></path></g></g><g class="toyplot-mark-Point" id="t240af9c615d14436a1612edfaa49c91e"><g class="toyplot-Series"><g style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(85.5%,64.7%,12.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(377.50000000000006, 184.33333333333331)"><circle r="4.5"></circle></g></g></g><g class="toyplot-mark-Point" id="ta23ce710a1954f528eea39ab277f42d5"><g class="toyplot-Series"><g style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(377.50000000000006, 169.66666666666666)"><line y1="-6.0" y2="6.0" transform="rotate(45)"></line><line y1="-6.0" y2="6.0" transform="rotate(-45)"></line></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:4" id="t24532d1800e44fbc8d26b6d4dac99fbb"><g class="toyplot-Series"><path d="M 674.1166936790925 265.0 L 674.1166936790925 117.9666666666667" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:4"></path></g></g><g class="toyplot-mark-Point" id="t4be354fd55644531ae7420f71735a5fe"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(674.1166936790925, 235.66666666666669)"><circle r="4.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t43d96221151340c5952aa637fd24d471"><g class="toyplot-Series"><g style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(674.1166936790925, 250.33333333333334)"><line y1="-6.0" y2="6.0" transform="rotate(45)"></line><line y1="-6.0" y2="6.0" transform="rotate(-45)"></line></g></g></g></g><g class="toyplot-coordinates-Axis" id="t4a88e36c964e416bafc5fba5c2a41fd2" transform="translate(75.0,265.0)translate(0,10.0)"><line x1="5.883306320907619" y1="0" x2="599.1166936790925" y2="0" style=""></line><g><g transform="translate(5.883306320907619,6)"><text x="-7.5" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(302.50000000000006,6)"><text x="-14.725" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(599.1166936790925,6)"><text x="-9.450000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t344d8e692da744ae91cc23753d702d6e" transform="translate(75.0,265.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="162.06666666666663" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(73.33333333333333,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(146.66666666666666,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(220.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g></g><g transform="translate(110.0,-22)"><text x="-42.336" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Number of tips</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t3f03eb16b1de4504aa3f3efb62d5116f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(370.0,25.0)"><text x="-122.724" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">New category counts under the fitted posterior</text></g></g></g><g class="toyplot-mark-Text" id="t6e8f8c155daa475584489588caa1bf19"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(370.0,305.0)"><text x="-238.08599999999998" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Colored intervals: predictive 5–95%; circles: predictive median; crosses: observed counts.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tb98b1fd4e482496d88b0c2075c619436";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t46394741825b49a4a9a8637eec5356d9";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9b75f466ed5d4e10a63860ac6ab93f0a","data","plot data",["x", "y0"],[[0.0, 0.0], [0.9500000000000002, 22.099999999999994]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t64e026a49f16451886c07f161d21f84e","data","point",["x", "y0"],[[0.0], [11.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t809218ac0a2f478e9f36cf5385d68ca3","data","point",["x", "y0"],[[0.0], [13.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6a3582ec922f49d0b840f506a0ad15eb","data","plot data",["x", "y0"],[[1.0, 1.0], [3.95, 20.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t240af9c615d14436a1612edfaa49c91e","data","point",["x", "y0"],[[1.0], [11.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta23ce710a1954f528eea39ab277f42d5","data","point",["x", "y0"],[[1.0], [13.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t24532d1800e44fbc8d26b6d4dac99fbb","data","plot data",["x", "y0"],[[2.0, 2.0], [0.0, 20.049999999999997]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4be354fd55644531ae7420f71735a5fe","data","point",["x", "y0"],[[2.0], [4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t43d96221151340c5952aa637fd24d471","data","point",["x", "y0"],[[2.0], [2.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4a88e36c964e416bafc5fba5c2a41fd2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0198347107438015, "min": -0.019834710743801654}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 605.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t344d8e692da744ae91cc23753d702d6e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 30.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Validation and current limitations

The implementation has independent Gaussian conditional/density checks, simulator and exact zero-branch checks, and posterior comparisons with small-tree numerical integration. A free-gap example is also checked against a separate scalar integral. Those sampling comparisons use measured Monte Carlo errors and require adequate effective samples, rather than treating every retained draw as independent.

Two kinds of matched R reference are stored with generators and version records. Thirteen `posterior` cases check rank-normalized R-hat, bulk/tail ESS and mean Monte Carlo errors, including unequal chain scales and discrete ties. Six `mvtnorm` Gaussian-rectangle cases check known-cut ancestral probabilities under matching root distributions, missing/internal observations and zero branches. Increasing the deterministic Miwa integration resolution checks numerical stability of those references.

These checks do **not** demonstrate that this fitter is as accurate or faster than `phytools::ancThresh`. A matching `ancThresh` setup has not been established for the continuous root and independent log-gap priors used here. Method names alone are insufficient for a comparison; liability scale, root treatment, cuts, observations, priors and effective sampling must agree.

The [reproducible validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) keeps exact checks separate from recovery studies. The threshold study evaluates prior-generative calibration, rare/absent categories, missing/internal data, zero branches and paired prior sensitivity. It retains poor mixing and scores saved fits without resampling. The completed confirmation study is summarized below; its quick pilot remains available separately in the validation record. Prior-generative calibration follows the motivation of [Talts et al. (2018/2020)](#references). The small-tree checks alone establish no general coverage or mixing guarantee.

This first implementation supports **one ordered character with BM liability evolution**. It does not fit OU liabilities, correlated liabilities, observation misclassification or uncertain trees. Posterior intervals integrate uncertainty in the sampled root/cuts, conditional on the fixed model assumptions. They do not turn an unmeasured liability into an observed historical fact.

### What the confirmation study shows

The confirmation study used **384 datasets: 64 trees with 64 tips in each of six prespecified scenarios**. Each fit requested four chains of 10,000 sweeps, with 2,000 burnin sweeps and every fourth subsequent draw saved. **384 datasets completed and 300 passed the full mixing rule.** The prior-sensitivity scenario fits the same data under two priors and requires both fits to pass; the archive contains 448 posterior fits in total. Completion and adequate mixing are separate outcomes.

The scenarios include binary/ordered prior-generative calibration, fixed generating parameters with rare or effectively absent upper categories, paired alternative priors, and missing/internal observations with exact zero branches. Balanced, asymmetric, star and non-ultrametric trees are all included. Priors transform with branch units, and observations are never redrawn to obtain preferred categories.

The table includes all complete fits, including those that failed mixing checks. Root and gap coverage refer to **95% equal-tail posterior intervals**. Nonroot liability coverage first averages over ancestral nodes within each tree, then over trees; stars have no nonroot ancestors and remain in the root and parameter summaries. For the paired-prior scenario, coverage uses the default-prior fit, while the mixing count requires both fits to pass. Task time includes generation, fitting, summaries and archive writing under concurrent local load; it is not an R runtime benchmark.


```python
# Values come from the saved confirmation report; this cell does not refit.
# Keep completion and mixing counts alongside the recovery summaries.
validation_summary = pd.DataFrame([
    {'scenario': 'binary_sbc', 'datasets': 64, 'completed': 64, 'mixing_passed': 55, 'root_95_coverage': 0.953125, 'gap_95_coverage': None, 'nonroot_95_coverage': 0.942540322580645, 'mean_task_seconds': 67.1},
    {'scenario': 'missing_zero_sbc', 'datasets': 64, 'completed': 64, 'mixing_passed': 48, 'root_95_coverage': 0.96875, 'gap_95_coverage': 0.96875, 'nonroot_95_coverage': 0.9637096774193546, 'mean_task_seconds': 91.8},
    {'scenario': 'ordered_absent', 'datasets': 64, 'completed': 64, 'mixing_passed': 55, 'root_95_coverage': 1.0, 'gap_95_coverage': 1.0, 'nonroot_95_coverage': 0.9630376344086025, 'mean_task_seconds': 92.3},
    {'scenario': 'ordered_rare', 'datasets': 64, 'completed': 64, 'mixing_passed': 54, 'root_95_coverage': 0.953125, 'gap_95_coverage': 0.921875, 'nonroot_95_coverage': 0.9532930107526885, 'mean_task_seconds': 99.6},
    {'scenario': 'ordered_sbc', 'datasets': 64, 'completed': 64, 'mixing_passed': 47, 'root_95_coverage': 0.90625, 'gap_95_coverage': 1.0, 'nonroot_95_coverage': 0.9448924731182796, 'mean_task_seconds': 102.6},
    {'scenario': 'prior_sensitivity', 'datasets': 64, 'completed': 64, 'mixing_passed': 41, 'root_95_coverage': 0.921875, 'gap_95_coverage': 0.921875, 'nonroot_95_coverage': 0.9422043010752691, 'mean_task_seconds': 199.6},
])
validation_summary.round(3)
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
      <th>scenario</th>
      <th>datasets</th>
      <th>completed</th>
      <th>mixing_passed</th>
      <th>root_95_coverage</th>
      <th>gap_95_coverage</th>
      <th>nonroot_95_coverage</th>
      <th>mean_task_seconds</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>binary_sbc</td>
      <td>64</td>
      <td>64</td>
      <td>55</td>
      <td>0.953</td>
      <td>NaN</td>
      <td>0.943</td>
      <td>67.1</td>
    </tr>
    <tr>
      <th>1</th>
      <td>missing_zero_sbc</td>
      <td>64</td>
      <td>64</td>
      <td>48</td>
      <td>0.969</td>
      <td>0.969</td>
      <td>0.964</td>
      <td>91.8</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ordered_absent</td>
      <td>64</td>
      <td>64</td>
      <td>55</td>
      <td>1.000</td>
      <td>1.000</td>
      <td>0.963</td>
      <td>92.3</td>
    </tr>
    <tr>
      <th>3</th>
      <td>ordered_rare</td>
      <td>64</td>
      <td>64</td>
      <td>54</td>
      <td>0.953</td>
      <td>0.922</td>
      <td>0.953</td>
      <td>99.6</td>
    </tr>
    <tr>
      <th>4</th>
      <td>ordered_sbc</td>
      <td>64</td>
      <td>64</td>
      <td>47</td>
      <td>0.906</td>
      <td>1.000</td>
      <td>0.945</td>
      <td>102.6</td>
    </tr>
    <tr>
      <th>5</th>
      <td>prior_sensitivity</td>
      <td>64</td>
      <td>64</td>
      <td>41</td>
      <td>0.922</td>
      <td>0.922</td>
      <td>0.942</td>
      <td>199.6</td>
    </tr>
  </tbody>
</table>
</div>




```python
from scipy.stats import binomtest

# Saved ordered-trait SBC counts: one retained draw from each of four chains.
rank_counts = {'root': [14, 9, 11, 16, 14], 'log_gap': [11, 10, 12, 17, 14]}
canvas = toyplot.Canvas(width=820, height=370)
for panel, quantity in enumerate(["root", "log_gap"]):
    counts = np.array(rank_counts[quantity])
    n_datasets = counts.sum()
    fractions = counts / n_datasets
    intervals = []
    for count in counts:
        interval = binomtest(int(count), int(n_datasets)).proportion_ci()
        intervals.append([interval.low, interval.high])
    axes = canvas.cartesian(
        bounds=(65 + 410 * panel, 365 + 410 * panel, 60, 270),
        xlabel=f"{quantity}: rank among four draws", ylabel="Fraction of datasets",
        ymin=0, ymax=1, xmin=-0.3, xmax=4.3,
    )
    axes.x.ticks.locator = toyplot.locator.Explicit(np.arange(5))
    for rank in range(5):
        axes.plot([rank, rank], intervals[rank], color="lightgray",
                  style={"stroke-width": 3})
    axes.scatterplot(np.arange(5), fractions, color="darkcyan", size=9)
    axes.plot([-0.3, 4.3], [0.2, 0.2], color="salmon",
              style={"stroke-dasharray": "4,3"})
canvas.text(410, 25, "Coarse calibration ranks: 64 ordered-trait datasets")
canvas.text(410, 345, "Points: observed rank frequencies; gray: per-bin 95% intervals; dashed: uniform expectation.");
```


<div class="toyplot" id="tac7fec053eb347aa82569c4c0edbcae5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="370.0px" viewBox="0 0 820.0 370.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t15db3da58e14490c8d0527e6eaef7adb"><g class="toyplot-coordinates-Cartesian" id="tcf7ade685ff54099bfa23050e9d5db49"><clipPath id="t29d6bb83d29c41739effa47e32cfa519"><rect x="55.0" y="50.0" width="320.0" height="230.0"></rect></clipPath><g clip-path="url(#t29d6bb83d29c41739effa47e32cfa519)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="td07e661472d04e0a8449cbb74cdf5658"><g class="toyplot-Series"><path d="M 84.56521739130434 243.73566251979824 L 84.56521739130434 198.6637745188484" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t6b7cace05e76404ca5cbdd530083a4a0"><g class="toyplot-Series"><path d="M 149.7826086956522 256.06144494963047 L 149.7826086956522 217.45026451895748" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t4c875cb5a1564af8b953bc9ca09b6677"><g class="toyplot-Series"><path d="M 215.0 251.29971077088845 L 215.0 209.7817318465714" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t713f5dc36cc54949bae3886ec2d78f1d"><g class="toyplot-Series"><path d="M 280.2173913043478 238.4673294420858 L 280.2173913043478 191.46200405481798" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t3eb10eacca4b4c1f9e4252a31ec6d552"><g class="toyplot-Series"><path d="M 345.4347826086957 243.73566251979824 L 345.4347826086957 198.6637745188484" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="tf6faf2070ed94b5b8410190c94d1aab7"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(84.56521739130434, 224.0625)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(149.7826086956522, 240.46875)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.0, 233.90625)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(280.2173913043478, 217.5)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(345.4347826086957, 224.0625)"><circle r="4.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="tcc012c0d37914735b5e010a4f0c9342e"><g class="toyplot-Series"><path d="M 65.0 228.0 L 365.0 228.0" style="stroke:rgb(98%,50.2%,44.7%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="ta869f396548848e7ab2fe7abb39b2a24" transform="translate(65.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="300.0" y2="0" style=""></line><g><g transform="translate(19.565217391304348,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(84.78260869565219,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(150.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(215.2173913043478,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(280.4347826086957,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(150.0,22)"><text x="-81.678" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">root: rank among four draws</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="te875689befda40e4a5632355b62920e9" transform="translate(65.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="13.93855505036953" y1="0" x2="78.53799594518199" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(105.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(210.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(105.0,-22)"><text x="-57.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fraction of datasets</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t516868299df74840a299fc40bb33403a"><clipPath id="t6330b48cf9d84d6f8dcfdb2612bf09f8"><rect x="465.0" y="50.0" width="320.0" height="230.0"></rect></clipPath><g clip-path="url(#t6330b48cf9d84d6f8dcfdb2612bf09f8)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t973396c54fcd4fd0ad3754c9225317e0"><g class="toyplot-Series"><path d="M 494.5652173913044 251.29971077088845 L 494.5652173913044 209.7817318465714" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t1b1bcf3c24d646d1a4a4b11b1107e40e"><g class="toyplot-Series"><path d="M 559.7826086956522 253.7129603219741 L 559.7826086956522 213.5868087040827" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="taa9d14878fc94aa2a5450df3e1691736"><g class="toyplot-Series"><path d="M 625.0 248.82881653573546 L 625.0 206.0291965240189" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t5975fe029bbf4b5199c8aa9272a511d3"><g class="toyplot-Series"><path d="M 690.2173913043479 235.7750291916127 L 690.2173913043479 187.91601287778366" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="td92817506a4445baaf5cb5276502ca3f"><g class="toyplot-Series"><path d="M 755.4347826086957 243.73566251979824 L 755.4347826086957 198.6637745188484" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="ted1513dd6d944206b85694ac925ea4cb"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(494.5652173913044, 233.90625)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(559.7826086956522, 237.1875)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(625.0, 230.625)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(690.2173913043479, 214.21875)"><circle r="4.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(755.4347826086957, 224.0625)"><circle r="4.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="tad73b3ae01a043aa8a4a60ebf51d9642"><g class="toyplot-Series"><path d="M 475.0 228.0 L 775.0 228.0" style="stroke:rgb(98%,50.2%,44.7%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t794099dbc4234d348e30b1e412f53c48" transform="translate(475.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="300.0" y2="0" style=""></line><g><g transform="translate(19.565217391304348,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(84.78260869565219,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(150.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(215.2173913043478,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(280.4347826086957,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(150.0,22)"><text x="-93.01799999999999" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">log_gap: rank among four draws</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tb30a174cc9634357b99345c75a72eb27" transform="translate(475.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="16.287039678025877" y1="0" x2="82.08398712221634" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(105.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(210.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(105.0,-22)"><text x="-57.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fraction of datasets</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="taf8d48cbeb844727a9801d9cb3995de5"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,25.0)"><text x="-133.386" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Coarse calibration ranks: 64 ordered-trait datasets</text></g></g></g><g class="toyplot-mark-Text" id="tbe6c64dec5f04834a156e0fe5238c348"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,345.0)"><text x="-245.77800000000002" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Points: observed rank frequencies; gray: per-bin 95% intervals; dashed: uniform expectation.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tac7fec053eb347aa82569c4c0edbcae5";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t15db3da58e14490c8d0527e6eaef7adb";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td07e661472d04e0a8449cbb74cdf5658","data","plot data",["x", "y0"],[[0.0, 0.0], [0.12506827371524637, 0.3396963118150075]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6b7cace05e76404ca5cbdd530083a4a0","data","plot data",["x", "y0"],[[1.0, 1.0], [0.06637407166842633, 0.250236835624012]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4c875cb5a1564af8b953bc9ca09b6677","data","plot data",["x", "y0"],[[2.0, 2.0], [0.08904899632910263, 0.2867536578734695]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t713f5dc36cc54949bae3886ec2d78f1d","data","plot data",["x", "y0"],[[3.0, 3.0], [0.15015557408530572, 0.37399045688181903]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3eb10eacca4b4c1f9e4252a31ec6d552","data","plot data",["x", "y0"],[[4.0, 4.0], [0.12506827371524637, 0.3396963118150075]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf6faf2070ed94b5b8410190c94d1aab7","data","point",["x", "y0"],[[0.0, 1.0, 2.0, 3.0, 4.0], [0.21875, 0.140625, 0.171875, 0.25, 0.21875]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcc012c0d37914735b5e010a4f0c9342e","data","plot data",["x", "y0"],[[-0.3, 4.3], [0.2, 0.2]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta869f396548848e7ab2fe7abb39b2a24",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.3, "min": -0.3}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te875689befda40e4a5632355b62920e9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t973396c54fcd4fd0ad3754c9225317e0","data","plot data",["x", "y0"],[[0.0, 0.0], [0.08904899632910263, 0.2867536578734695]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1b1bcf3c24d646d1a4a4b11b1107e40e","data","plot data",["x", "y0"],[[1.0, 1.0], [0.07755733180012322, 0.2686342442662729]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"taa9d14878fc94aa2a5450df3e1691736","data","plot data",["x", "y0"],[[2.0, 2.0], [0.10081515935364069, 0.3046228736951482]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5975fe029bbf4b5199c8aa9272a511d3","data","plot data",["x", "y0"],[[3.0, 3.0], [0.16297605146851102, 0.39087612915341113]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td92817506a4445baaf5cb5276502ca3f","data","plot data",["x", "y0"],[[4.0, 4.0], [0.12506827371524637, 0.3396963118150075]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ted1513dd6d944206b85694ac925ea4cb","data","point",["x", "y0"],[[0.0, 1.0, 2.0, 3.0, 4.0], [0.171875, 0.15625, 0.1875, 0.265625, 0.21875]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tad73b3ae01a043aa8a4a60ebf51d9642","data","plot data",["x", "y0"],[[-0.3, 4.3], [0.2, 0.2]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t794099dbc4234d348e30b1e412f53c48",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.3, "min": -0.3}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb30a174cc9634357b99345c75a72eb27",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The rank plot is a **coarse calibration diagnostic**, not a proof that every posterior is correct. Each independently generated dataset contributes one randomly chosen retained draw from each of four independent chains, giving ranks 0–4. Under ideal posterior sampling in the prior-generative experiment, these ranks have equal probability. The gray intervals quantify finite-dataset uncertainty for each bin separately; they are not a simultaneous confidence band. The plotted counts include complete fits that failed mixing checks. The report also retains ranks for the binary and missing-data scenarios, a prespecified internal liability, and the mixing-passed subsets. Selecting only passing fits changes the collection of datasets and cannot establish general calibration by itself. [Talts et al. (2018/2020)](#references)

**Completion is not enough to trust a posterior summary.** Of 384 datasets, 300 passed the complete mixing rule; counted individually, 347 of 448 posterior fits passed. Asymmetric trees accounted for 58 of the 84 failing datasets. The largest failure was an ordered-trait example with no observed low-category tips: its maximum R-hat was about 1.26 and minimum bulk ESS about 12, despite all requested sweeps finishing. Its posterior summaries need further sampling assessment. These failures remain in the evidence rather than being replaced by easier simulations.

Coverage also needs a denominator and a model context. In the ordered prior-generative scenario, the root's 95% interval covered its generating value in **58/64 datasets (90.6%)**, with a binomial interval of approximately 80.7–96.5% for that empirical coverage fraction. Restricting to the 47 mixing-passed datasets gives 41/47 (87.2%); this is a different subset, not evidence that passing diagnostics worsens an analysis. Mean nonroot liability coverage across all complete datasets ranged from about 94.2% to 96.4% across the six scenarios. Those finite-study outcomes do not establish universal 95% coverage, and the fixed-parameter rare/absent scenarios are not prior-generative calibration experiments.

The absent-category case illustrates why coverage and precision are different. The upper category was absent from **all 64 datasets** when the generating gap was eight in standardized branch units. Every gap interval contained eight, but the median posterior-mean estimate across datasets was only about 4.80; the mean estimation error was −3.25 and RMSE 3.30. Wide intervals can contain the truth while the gap remains weakly identified and sensitive to its prior. In the rare-category scenario, the upper category was absent in 31/64 datasets and gap coverage was 59/64. Neither scenario was redrawn to obtain more informative observations.

The paired prior comparison found an average ancestral category **total variation distance** of about 0.013, with a maximum dataset average of 0.102. For one node, this distance is half the sum of absolute differences between its category probabilities; zero means identical distributions and one means disjoint support. The study averages within each tree before averaging across datasets. Among the 41 pairs that passed both mixing checks, the mean was also about 0.013. These differences include Monte Carlo error, so small changes require care. A modest average does not make priors irrelevant: in one passing pair the posterior mean gap shifted by about 1.37 standardized liability units. Examine the quantities and ancestors relevant to the biological question.

The independent archive audit checked **448 posterior fits and 21,280 ancestral summaries**, including observation-interval support in **398,592,000 scalar liability draws**. Recomputed category probabilities and credible-interval endpoints agreed exactly with the saved summaries; the maximum mean discrepancy was below $3\times10^{-15}$. This verifies archive integrity and calculations from saved draws, not convergence to the target posterior.

The [confirmation report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-confirmation.json), [archive audit](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-confirmation-audit.json), and separate [quick pilot](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-quick.json) retain configuration and source provenance. All confirmation fits used frozen commit `d4e69f6`; scoring reused the saved fits. Neither this study nor the matched R mathematical checks establish an accuracy or speed advantage over an R threshold fitter.

## References

- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Phylogenetic ancestral estimation with a latent liability.
- Robert, C. P. (1995). [Simulation of truncated normal variables](https://doi.org/10.1007/BF00143942). *Statistics and Computing*, 5, 121–125. Conditional truncated-normal sampling, including tail rejection methods.
- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P.-C. (2021). [Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC](https://doi.org/10.1214/20-BA1221). *Bayesian Analysis*, 16, 667–718. Sampling diagnostics; the [R posterior documentation](https://mc-stan.org/posterior/reference/index.html) describes the reference implementation.
- Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A. (2018; revised 2020). [Validating Bayesian inference algorithms with simulation-based calibration](https://arxiv.org/abs/1804.06788). Motivation and interpretation of prior-generative calibration.
