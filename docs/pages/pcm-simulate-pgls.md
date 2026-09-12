<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate PGLS responses

Use `simulate_pgls_trait` to generate a Gaussian response with a specified regression mean and phylogenetically correlated residuals. This lets you distinguish an effect of a predictor from the dependence that remains after accounting for predictors. The example supplies known coefficients, displays the predictors and response on the tree, and hands the tip observations to [PGLS fitting](pgls.md). The comparative-regression and covariance background is described by [Grafen (1989) and Pagel (1999)](#references).

See the [simulation overview](pcm-simulate-traits.md) to choose among the five methods and review shared branch, output, and random-stream conventions. This notebook runs independently from the other simulation examples.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=4, suppress=True)

# Branch lengths represent Myr; every page creates its own example tree.
tree = toytree.rtree.unittree(ntips=28, treeheight=3.0, seed=123)

label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
```

## PGLS: simulate a Gaussian response to predictors

A regression simulation starts with predictors and a specified relationship. `simulate_pgls_trait` builds a design matrix from the formula, computes $X\beta$, and adds Gaussian residuals with covariance $sigma^2 V_\lambda$. The coefficients set the expected response; `sigma2` and `lambda_` describe residual variation **after accounting for those predictors**.

The regression simulators normalize a working copy of the tree to root height one. Thus, `sigma2` here refers to residual variance on that normalized scale, unlike the original-time diffusion rate of single-trait BM. Pagel’s covariance lambda scales shared covariance while preserving tip variances. It is unrelated to the smoothing parameter called lambda in penalized-likelihood dating.

We use continuous and binary predictors with specified generating coefficients: intercept 0.5, a 1.2-unit response increase per unit of `x_cont`, and a −0.4 difference when `x_disc` changes from 0 to 1. The binary predictor is explicitly numeric, so its coefficient has that direct 0/1 interpretation. The simulated response is plotted with both predictors before fitting.


```python
x_cont = tree.pcm.simulate_continuous_trait(
    model="bm", params=0.8, name="x_cont", tips_only=True, inplace=True, seed=13,
)
x_disc = tree.pcm.simulate_discrete_trait(
    nstates=2, model="ER", name="x_disc", state_names=[0, 1],
    tips_only=True, inplace=True, seed=14,
)
# Regression data and returned responses use tip names, not node indices.
predictors = pd.DataFrame(
    {"x_cont": x_cont.to_numpy(), "x_disc": x_disc.to_numpy(dtype=float)},
    index=tree.get_tip_labels(),
)
y_pgls = tree.pcm.simulate_pgls_trait(
    formula="y ~ x_cont + x_disc",
    betas={"Intercept": 0.5, "x_cont": 1.2, "x_disc": -0.4},
    data=predictors, lambda_=0.7, sigma2=0.4, seed=15,
)
regression_data = predictors.assign(y=y_pgls)
tree.set_node_data("y_pgls", y_pgls, inplace=True)
canvas, axes, mark = tree.draw(
    width=820, height=500, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="Predictors and Gaussian response: separate color mappings",
)
tree.annotate.add_tip_tiles(axes, offset=45, depth=20, color=("x_cont", "BlueRed"))
tree.annotate.add_tip_tiles(axes, offset=70, depth=20, color=("x_disc", "Set2"))
tree.annotate.add_tip_tiles(axes, offset=95, depth=20, color=("y_pgls", "BlueRed"))
for label, shift in [("x_cont", 55), ("x_disc", 80), ("y", 105)]:
    axes.text(0, 0, label, style={"baseline-shift": -shift, **label_style});
```


<div class="toyplot" id="t456971ba159a4b5188bf9db6799487ef" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="500.0px" viewBox="0 0 820.0 500.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9d1f35d029b849f3893fa9fe0343ddfc"><g class="toyplot-coordinates-Cartesian" id="t8e257a1a389c45fe9aa8cf7bae5ff5a0"><clipPath id="t670963fea08848779d4483e97dc01d1f"><rect x="79.35194060740452" y="50.0" width="720.0" height="400.0"></rect></clipPath><g clip-path="url(#t670963fea08848779d4483e97dc01d1f)"></g><g class="toyplot-coordinates-Axis" id="tb10dd9c492c4411d9bfdfef35a0139e4" transform="translate(79.35194060740452,450.0)rotate(-90.0)"><line x1="114.83242679196286" y1="0" x2="399.00145715833077" y2="0" style=""></line><g><line x1="114.83242679196286" y1="0" x2="114.83242679196286" y2="5.0" style=""></line><line x1="209.5554369140855" y1="0" x2="209.5554369140855" y2="5.0" style=""></line><line x1="304.27844703620815" y1="0" x2="304.27844703620815" y2="5.0" style=""></line><line x1="399.00145715833077" y1="0" x2="399.00145715833077" y2="5.0" style=""></line></g><g><g transform="translate(114.83242679196286,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(209.5554369140855,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(304.27844703620815,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(399.00145715833077,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t54026f657c89433780f92d38b2310963"><clipPath id="t6b73e00288c447f8ab3ed04cdcca2a94"><rect x="35.0" y="35.0" width="750.0" height="430.0"></rect></clipPath><g clip-path="url(#t6b73e00288c447f8ab3ed04cdcca2a94)"><g class="toytree-Annotation-TipTiles" id="t1a8637089a2546e1871a4c4e8c244085" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 88.176521 380.16757 L 112.52736 380.16757 L 112.52736 400.16757 L 88.176521 400.16757 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 112.52736 380.16757 L 136.8782 380.16757 L 136.8782 400.16757 L 112.52736 400.16757 Z" style="fill:rgb(74.8%,19.4%,21.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 136.8782 380.16757 L 161.22904 380.16757 L 161.22904 400.16757 L 136.8782 400.16757 Z" style="fill:rgb(77.2%,24.2%,23.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 161.22904 380.16757 L 185.57988 380.16757 L 185.57988 400.16757 L 161.22904 400.16757 Z" style="fill:rgb(92.8%,58.2%,46.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 185.57988 380.16757 L 209.93071 380.16757 L 209.93071 400.16757 L 185.57988 400.16757 Z" style="fill:rgb(74.8%,19.4%,21.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.93071 380.16757 L 234.28155 380.16757 L 234.28155 400.16757 L 209.93071 400.16757 Z" style="fill:rgb(98.0%,91.3%,87.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 234.28155 380.16757 L 258.63239 380.16757 L 258.63239 400.16757 L 234.28155 400.16757 Z" style="fill:rgb(96.9%,96.7%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 258.63239 380.16757 L 282.98323 380.16757 L 282.98323 400.16757 L 258.63239 400.16757 Z" style="fill:rgb(97.1%,73.3%,61.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.98323 380.16757 L 307.33407 380.16757 L 307.33407 400.16757 L 282.98323 400.16757 Z" style="fill:rgb(98.3%,90.1%,85.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 307.33407 380.16757 L 331.68491 380.16757 L 331.68491 400.16757 L 307.33407 400.16757 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 331.68491 380.16757 L 356.03575 380.16757 L 356.03575 400.16757 L 331.68491 400.16757 Z" style="fill:rgb(50.5%,73.0%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 356.03575 380.16757 L 380.38658 380.16757 L 380.38658 400.16757 L 356.03575 400.16757 Z" style="fill:rgb(13.6%,40.9%,67.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 380.38658 380.16757 L 404.73742 380.16757 L 404.73742 400.16757 L 380.38658 400.16757 Z" style="fill:rgb(46.3%,70.3%,83.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.73742 380.16757 L 429.08826 380.16757 L 429.08826 400.16757 L 404.73742 400.16757 Z" style="fill:rgb(17.1%,45.5%,70.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 429.08826 380.16757 L 453.4391 380.16757 L 453.4391 400.16757 L 429.08826 400.16757 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 453.4391 380.16757 L 477.78994 380.16757 L 477.78994 400.16757 L 453.4391 400.16757 Z" style="fill:rgb(67.4%,82.4%,90.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.78994 380.16757 L 502.14078 380.16757 L 502.14078 400.16757 L 477.78994 400.16757 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 502.14078 380.16757 L 526.49161 380.16757 L 526.49161 400.16757 L 502.14078 400.16757 Z" style="fill:rgb(98.5%,81.7%,72.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.49161 380.16757 L 550.84245 380.16757 L 550.84245 400.16757 L 526.49161 400.16757 Z" style="fill:rgb(98.5%,89.2%,83.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.84245 380.16757 L 575.19329 380.16757 L 575.19329 400.16757 L 550.84245 400.16757 Z" style="fill:rgb(74.4%,86.0%,92.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 575.19329 380.16757 L 599.54413 380.16757 L 599.54413 400.16757 L 575.19329 400.16757 Z" style="fill:rgb(96.1%,67.1%,54.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.54413 380.16757 L 623.89497 380.16757 L 623.89497 400.16757 L 599.54413 400.16757 Z" style="fill:rgb(88.4%,48.1%,38.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.89497 380.16757 L 648.24581 380.16757 L 648.24581 400.16757 L 623.89497 400.16757 Z" style="fill:rgb(91.0%,53.9%,42.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.24581 380.16757 L 672.59665 380.16757 L 672.59665 400.16757 L 648.24581 400.16757 Z" style="fill:rgb(72.7%,15.2%,19.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.59665 380.16757 L 696.94748 380.16757 L 696.94748 400.16757 L 672.59665 400.16757 Z" style="fill:rgb(98.1%,79.2%,69.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.94748 380.16757 L 721.29832 380.16757 L 721.29832 400.16757 L 696.94748 400.16757 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.29832 380.16757 L 745.64916 380.16757 L 745.64916 400.16757 L 721.29832 400.16757 Z" style="fill:rgb(98.7%,83.0%,74.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.64916 380.16757 L 770 380.16757 L 770 400.16757 L 745.64916 400.16757 Z" style="fill:rgb(27.5%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t198fdb6cfa0b4bd183e2f86e2ed9768f" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 88.176521 405.16757 L 112.52736 405.16757 L 112.52736 425.16757 L 88.176521 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 112.52736 405.16757 L 136.8782 405.16757 L 136.8782 425.16757 L 112.52736 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 136.8782 405.16757 L 161.22904 405.16757 L 161.22904 425.16757 L 136.8782 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 161.22904 405.16757 L 185.57988 405.16757 L 185.57988 425.16757 L 161.22904 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 185.57988 405.16757 L 209.93071 405.16757 L 209.93071 425.16757 L 185.57988 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.93071 405.16757 L 234.28155 405.16757 L 234.28155 425.16757 L 209.93071 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 234.28155 405.16757 L 258.63239 405.16757 L 258.63239 425.16757 L 234.28155 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 258.63239 405.16757 L 282.98323 405.16757 L 282.98323 425.16757 L 258.63239 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.98323 405.16757 L 307.33407 405.16757 L 307.33407 425.16757 L 282.98323 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 307.33407 405.16757 L 331.68491 405.16757 L 331.68491 425.16757 L 307.33407 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 331.68491 405.16757 L 356.03575 405.16757 L 356.03575 425.16757 L 331.68491 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 356.03575 405.16757 L 380.38658 405.16757 L 380.38658 425.16757 L 356.03575 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 380.38658 405.16757 L 404.73742 405.16757 L 404.73742 425.16757 L 380.38658 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.73742 405.16757 L 429.08826 405.16757 L 429.08826 425.16757 L 404.73742 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 429.08826 405.16757 L 453.4391 405.16757 L 453.4391 425.16757 L 429.08826 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 453.4391 405.16757 L 477.78994 405.16757 L 477.78994 425.16757 L 453.4391 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.78994 405.16757 L 502.14078 405.16757 L 502.14078 425.16757 L 477.78994 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 502.14078 405.16757 L 526.49161 405.16757 L 526.49161 425.16757 L 502.14078 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.49161 405.16757 L 550.84245 405.16757 L 550.84245 425.16757 L 526.49161 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.84245 405.16757 L 575.19329 405.16757 L 575.19329 425.16757 L 550.84245 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 575.19329 405.16757 L 599.54413 405.16757 L 599.54413 425.16757 L 575.19329 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.54413 405.16757 L 623.89497 405.16757 L 623.89497 425.16757 L 599.54413 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.89497 405.16757 L 648.24581 405.16757 L 648.24581 425.16757 L 623.89497 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.24581 405.16757 L 672.59665 405.16757 L 672.59665 425.16757 L 648.24581 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.59665 405.16757 L 696.94748 405.16757 L 696.94748 425.16757 L 672.59665 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.94748 405.16757 L 721.29832 405.16757 L 721.29832 425.16757 L 696.94748 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.29832 405.16757 L 745.64916 405.16757 L 745.64916 425.16757 L 721.29832 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.64916 405.16757 L 770 405.16757 L 770 425.16757 L 745.64916 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="ta7e7960a58044279b0a5ebf3996f49f8" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 88.176521 430.16757 L 112.52736 430.16757 L 112.52736 450.16757 L 88.176521 450.16757 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 112.52736 430.16757 L 136.8782 430.16757 L 136.8782 450.16757 L 112.52736 450.16757 Z" style="fill:rgb(85.4%,40.9%,32.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 136.8782 430.16757 L 161.22904 430.16757 L 161.22904 450.16757 L 136.8782 450.16757 Z" style="fill:rgb(74.1%,18.1%,20.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 161.22904 430.16757 L 185.57988 430.16757 L 185.57988 450.16757 L 161.22904 450.16757 Z" style="fill:rgb(88.0%,47.1%,37.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 185.57988 430.16757 L 209.93071 430.16757 L 209.93071 450.16757 L 185.57988 450.16757 Z" style="fill:rgb(94.5%,62.0%,48.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.93071 430.16757 L 234.28155 430.16757 L 234.28155 450.16757 L 209.93071 450.16757 Z" style="fill:rgb(98.1%,90.9%,86.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 234.28155 430.16757 L 258.63239 430.16757 L 258.63239 450.16757 L 234.28155 450.16757 Z" style="fill:rgb(97.1%,95.5%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 258.63239 430.16757 L 282.98323 430.16757 L 282.98323 450.16757 L 258.63239 450.16757 Z" style="fill:rgb(98.9%,83.8%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.98323 430.16757 L 307.33407 430.16757 L 307.33407 450.16757 L 282.98323 450.16757 Z" style="fill:rgb(97.9%,77.9%,67.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 307.33407 430.16757 L 331.68491 430.16757 L 331.68491 450.16757 L 307.33407 450.16757 Z" style="fill:rgb(97.0%,96.0%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 331.68491 430.16757 L 356.03575 430.16757 L 356.03575 450.16757 L 331.68491 450.16757 Z" style="fill:rgb(82.7%,90.1%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 356.03575 430.16757 L 380.38658 430.16757 L 380.38658 450.16757 L 356.03575 450.16757 Z" style="fill:rgb(37.7%,64.9%,80.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 380.38658 430.16757 L 404.73742 430.16757 L 404.73742 450.16757 L 380.38658 450.16757 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.73742 430.16757 L 429.08826 430.16757 L 429.08826 450.16757 L 404.73742 450.16757 Z" style="fill:rgb(23.5%,53.9%,74.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 429.08826 430.16757 L 453.4391 430.16757 L 453.4391 450.16757 L 429.08826 450.16757 Z" style="fill:rgb(98.4%,89.7%,84.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 453.4391 430.16757 L 477.78994 430.16757 L 477.78994 450.16757 L 453.4391 450.16757 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.78994 430.16757 L 502.14078 430.16757 L 502.14078 450.16757 L 477.78994 450.16757 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 502.14078 430.16757 L 526.49161 430.16757 L 526.49161 450.16757 L 502.14078 450.16757 Z" style="fill:rgb(88.8%,48.8%,38.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.49161 430.16757 L 550.84245 430.16757 L 550.84245 450.16757 L 526.49161 450.16757 Z" style="fill:rgb(97.1%,95.6%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.84245 430.16757 L 575.19329 430.16757 L 575.19329 450.16757 L 550.84245 450.16757 Z" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 575.19329 430.16757 L 599.54413 430.16757 L 599.54413 450.16757 L 575.19329 450.16757 Z" style="fill:rgb(99.1%,86.5%,79.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.54413 430.16757 L 623.89497 430.16757 L 623.89497 450.16757 L 599.54413 450.16757 Z" style="fill:rgb(98.2%,79.9%,70.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.89497 430.16757 L 648.24581 430.16757 L 648.24581 450.16757 L 623.89497 450.16757 Z" style="fill:rgb(98.5%,81.8%,72.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.24581 430.16757 L 672.59665 430.16757 L 672.59665 450.16757 L 648.24581 450.16757 Z" style="fill:rgb(80.9%,31.5%,27.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.59665 430.16757 L 696.94748 430.16757 L 696.94748 450.16757 L 672.59665 450.16757 Z" style="fill:rgb(80.8%,89.2%,93.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.94748 430.16757 L 721.29832 430.16757 L 721.29832 450.16757 L 696.94748 450.16757 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.29832 430.16757 L 745.64916 430.16757 L 745.64916 450.16757 L 721.29832 450.16757 Z" style="fill:rgb(97.3%,94.9%,93.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.64916 430.16757 L 770 430.16757 L 770 450.16757 L 745.64916 450.16757 Z" style="fill:rgb(22.6%,52.7%,74.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t1889c3bbbfaa4d959e7635ed40ef8609"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 112.5 264.1 L 100.4 264.1 L 100.4 335.2" id="28,0" style=""></path><path d="M 112.5 264.1 L 124.7 264.1 L 124.7 335.2" id="28,1" style=""></path><path d="M 130.8 228.6 L 149.1 228.6 L 149.1 335.2" id="29,2" style=""></path><path d="M 152.1 193.1 L 173.4 193.1 L 173.4 335.2" id="30,3" style=""></path><path d="M 174.9 157.6 L 197.8 157.6 L 197.8 335.2" id="31,4" style=""></path><path d="M 198.5 122.0 L 222.1 122.0 L 222.1 335.2" id="32,5" style=""></path><path d="M 258.6 193.1 L 246.5 193.1 L 246.5 335.2" id="33,6" style=""></path><path d="M 258.6 193.1 L 270.8 193.1 L 270.8 335.2" id="33,7" style=""></path><path d="M 307.3 193.1 L 295.2 193.1 L 295.2 335.2" id="34,8" style=""></path><path d="M 307.3 193.1 L 319.5 193.1 L 319.5 335.2" id="34,9" style=""></path><path d="M 356.0 264.1 L 343.9 264.1 L 343.9 335.2" id="36,10" style=""></path><path d="M 356.0 264.1 L 368.2 264.1 L 368.2 335.2" id="36,11" style=""></path><path d="M 374.3 228.6 L 392.6 228.6 L 392.6 335.2" id="37,12" style=""></path><path d="M 395.6 193.1 L 416.9 193.1 L 416.9 335.2" id="38,13" style=""></path><path d="M 462.6 228.6 L 441.3 228.6 L 441.3 335.2" id="41,14" style=""></path><path d="M 483.9 264.1 L 465.6 264.1 L 465.6 335.2" id="40,15" style=""></path><path d="M 502.1 299.6 L 490.0 299.6 L 490.0 335.2" id="39,16" style=""></path><path d="M 502.1 299.6 L 514.3 299.6 L 514.3 335.2" id="39,17" style=""></path><path d="M 550.8 228.6 L 538.7 228.6 L 538.7 335.2" id="42,18" style=""></path><path d="M 550.8 228.6 L 563.0 228.6 L 563.0 335.2" id="42,19" style=""></path><path d="M 599.5 193.1 L 587.4 193.1 L 587.4 335.2" id="47,20" style=""></path><path d="M 599.5 193.1 L 611.7 193.1 L 611.7 335.2" id="47,21" style=""></path><path d="M 648.2 193.1 L 636.1 193.1 L 636.1 335.2" id="48,22" style=""></path><path d="M 648.2 193.1 L 660.4 193.1 L 660.4 335.2" id="48,23" style=""></path><path d="M 654.3 122.0 L 684.8 122.0 L 684.8 335.2" id="50,24" style=""></path><path d="M 727.4 122.0 L 709.1 122.0 L 709.1 335.2" id="52,25" style=""></path><path d="M 745.6 157.6 L 733.5 157.6 L 733.5 335.2" id="51,26" style=""></path><path d="M 745.6 157.6 L 757.8 157.6 L 757.8 335.2" id="51,27" style=""></path><path d="M 130.8 228.6 L 112.5 228.6 L 112.5 264.1" id="29,28" style=""></path><path d="M 152.1 193.1 L 130.8 193.1 L 130.8 228.6" id="30,29" style=""></path><path d="M 174.9 157.6 L 152.1 157.6 L 152.1 193.1" id="31,30" style=""></path><path d="M 198.5 122.0 L 174.9 122.0 L 174.9 157.6" id="32,31" style=""></path><path d="M 282.8 86.5 L 198.5 86.5 L 198.5 122.0" id="46,32" style=""></path><path d="M 283.0 157.6 L 258.6 157.6 L 258.6 193.1" id="35,33" style=""></path><path d="M 283.0 157.6 L 307.3 157.6 L 307.3 193.1" id="35,34" style=""></path><path d="M 367.1 122.0 L 283.0 122.0 L 283.0 157.6" id="45,35" style=""></path><path d="M 374.3 228.6 L 356.0 228.6 L 356.0 264.1" id="37,36" style=""></path><path d="M 395.6 193.1 L 374.3 193.1 L 374.3 228.6" id="38,37" style=""></path><path d="M 451.2 157.6 L 395.6 157.6 L 395.6 193.1" id="44,38" style=""></path><path d="M 483.9 264.1 L 502.1 264.1 L 502.1 299.6" id="40,39" style=""></path><path d="M 462.6 228.6 L 483.9 228.6 L 483.9 264.1" id="41,40" style=""></path><path d="M 506.7 193.1 L 462.6 193.1 L 462.6 228.6" id="43,41" style=""></path><path d="M 506.7 193.1 L 550.8 193.1 L 550.8 228.6" id="43,42" style=""></path><path d="M 451.2 157.6 L 506.7 157.6 L 506.7 193.1" id="44,43" style=""></path><path d="M 367.1 122.0 L 451.2 122.0 L 451.2 157.6" id="45,44" style=""></path><path d="M 282.8 86.5 L 367.1 86.5 L 367.1 122.0" id="46,45" style=""></path><path d="M 486.8 51.0 L 282.8 51.0 L 282.8 86.5" id="54,46" style=""></path><path d="M 623.9 157.6 L 599.5 157.6 L 599.5 193.1" id="49,47" style=""></path><path d="M 623.9 157.6 L 648.2 157.6 L 648.2 193.1" id="49,48" style=""></path><path d="M 654.3 122.0 L 623.9 122.0 L 623.9 157.6" id="50,49" style=""></path><path d="M 690.9 86.5 L 654.3 86.5 L 654.3 122.0" id="53,50" style=""></path><path d="M 727.4 122.0 L 745.6 122.0 L 745.6 157.6" id="52,51" style=""></path><path d="M 690.9 86.5 L 727.4 86.5 L 727.4 122.0" id="53,52" style=""></path><path d="M 486.8 51.0 L 690.9 51.0 L 690.9 86.5" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(100.352,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(124.703,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(149.054,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(173.404,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(197.755,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(222.106,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(246.457,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(270.808,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(295.159,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(319.509,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(343.86,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(368.211,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(392.562,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(416.913,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(441.264,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(465.615,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(489.965,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(514.316,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(538.667,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(563.018,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(587.369,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(611.72,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(636.07,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(660.421,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(684.772,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(709.123,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(733.474,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(757.825,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="t7beea06991404cbe8428b714a4ddbc32"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(100.35194060740452,335.1675732080372)"><text x="-50.352000000000004" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">x_cont</text></g></g></g><g class="toyplot-mark-Text" id="tc6c52cfac33d442487541491fb0c720f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(100.35194060740452,335.1675732080372)"><text x="-49.008" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">x_disc</text></g></g></g><g class="toyplot-mark-Text" id="ta1623baf6a8f4c5a9d432721964bd563"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(100.35194060740452,335.1675732080372)"><text x="-21.0" y="108.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">y</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-202.678" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictors and Gaussian response: separate color mappings</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t9d1f35d029b849f3893fa9fe0343ddfc";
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
        })(modules["toyplot.coordinates.Axis"],"tb10dd9c492c4411d9bfdfef35a0139e4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0105417135749994, "min": -1.2122970611249997}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The fixed-effect coefficients and covariance parameters can now be estimated with [PGLS](pgls.md). We fix lambda at its generating value below to focus on coefficient recovery; omitting `lambda_` also estimates it. The standard errors condition on the covariance estimates, so matching coefficients in one realization would not establish calibrated intervals.


```python
pgls_fit = tree.pcm.pgls("y ~ x_cont + x_disc", data=regression_data, lambda_=0.7)
pd.DataFrame({
    "generating beta": pd.Series({"Intercept": 0.5, "x_cont": 1.2, "x_disc": -0.4}),
    "estimated beta": pgls_fit.params,
    "conditional SE": pgls_fit.bse,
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
      <th>generating beta</th>
      <th>estimated beta</th>
      <th>conditional SE</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.5</td>
      <td>0.328533</td>
      <td>0.291394</td>
    </tr>
    <tr>
      <th>x_cont</th>
      <td>1.2</td>
      <td>1.192989</td>
      <td>0.089699</td>
    </tr>
    <tr>
      <th>x_disc</th>
      <td>-0.4</td>
      <td>-0.269716</td>
      <td>0.235070</td>
    </tr>
  </tbody>
</table>
</div>



### Isolate the deterministic mean

Set `sigma2=0` to remove Gaussian residual variation. This is useful for checking a design matrix or verifying coefficient names before adding noise. It is not a realistic demonstration of regression uncertainty.

Formula variables can come from stored tip features or `data`; table values take precedence when both provide a predictor. Patsy filters rows missing variables used by the formula. For categorical predictors, `betas` must use the expanded column names, such as `"C(group)[T.B]"`, rather than just `"group"`. See [the PGLS notebook](pgls.md) for row filtering and interpretation.


```python
y_mean = tree.pcm.simulate_pgls_trait(
    formula="y ~ x_cont + x_disc",
    betas={"Intercept": 0.5, "x_cont": 1.2, "x_disc": -0.4},
    data=predictors, lambda_=0.7, sigma2=0.0, seed=15,
)
expected_mean = 0.5 + 1.2 * predictors.x_cont - 0.4 * predictors.x_disc
pd.Series({"largest difference from X beta": np.max(np.abs(y_mean - expected_mean))})
```




    largest difference from X beta    0.0
    dtype: float64



## Validation, limitations, and comparison with R

The [simulation validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation) checks residual covariance against independent Gaussian calculations, exact behavior at `sigma2=0`, formula column alignment, numeric and categorical predictors, and missing-row filtering. Its recorded confirmation study includes coefficient and covariance-parameter recovery on 100 independent 128-tip datasets under the specified design.

The broader [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) compares coefficients and standard errors with independent dense calculations and reports empirical coverage across tree shapes and scales. Covariance parameters estimated from a small dataset introduce uncertainty beyond the conditional standard errors shown above; one successful fit does not establish interval calibration.

No direct R benchmark of `simulate_pgls_trait`, or superiority claim over an R implementation, is established. The [PGLS analysis page](pgls.md) describes the independent dense validation and the root-height normalization that must be matched in any external comparison.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative models and independent contrasts.
- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. Regression with phylogenetic dependence.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.
