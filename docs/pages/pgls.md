<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic generalized least squares

A comparative regression asks whether species with different predictor values also differ in a response. Ordinary least squares treats the residuals as independent. Shared ancestry can violate that assumption even after a useful predictor has been included. **Phylogenetic generalized least squares (PGLS)** models those residual relationships explicitly, following the comparative-regression framework of [Felsenstein (1985) and Grafen (1989)](#references).

Our main example relates a continuous response `y` to a continuous predictor `x`. We simulate a known association, view both traits on the tree, fit the model, and interpret its coefficients and uncertainty. Smaller examples then separate the effect of covariance lambda from measurement error and missing formula variables.

PGLS models `y = X beta + residual`, with Gaussian residual covariance `sigma2 * V_lambda`. The working tree is normalized to root height one, so the reported residual variance is on that scale. This differs from single-trait BM fitting, which uses the original branch units. Lambda acts on the residual covariance; it does not transform the slope into a phylogenetic effect.

The pruning calculations are informed by [Ho and Ané (2014)](#references). Their algorithmic framework explains how tree structure can avoid some dense matrix calculations; it does not imply that every approximation or response-family path here reproduces an estimator from that paper.

For joint tests of categorical predictors, adjusted term tables, and nested-model comparisons, see [phylogenetic ANOVA](pcm-anova.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a regression

Predictor and response tables align by exact tip names or indices. Patsy creates the design matrix and filters rows missing formula variables.


```python
tree = toytree.rtree.unittree(32, treeheight=5, seed=31)
data = pd.DataFrame({'x': np.random.default_rng(32).normal(size=tree.ntips)}, index=tree.get_tip_labels())
data['y'] = tree.pcm.simulate_pgls_trait('y ~ x', betas={'Intercept': 0.3, 'x': 0.8}, data=data, sigma2=0.5, lambda_=0.6, seed=33)
data.head()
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
      <th>x</th>
      <th>y</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>r0</th>
      <td>0.909145</td>
      <td>0.695836</td>
    </tr>
    <tr>
      <th>r1</th>
      <td>0.751397</td>
      <td>0.265683</td>
    </tr>
    <tr>
      <th>r2</th>
      <td>-0.025538</td>
      <td>1.353940</td>
    </tr>
    <tr>
      <th>r3</th>
      <td>0.652506</td>
      <td>0.653853</td>
    </tr>
    <tr>
      <th>r4</th>
      <td>-0.650954</td>
      <td>0.314922</td>
    </tr>
  </tbody>
</table>
</div>



Before fitting, we should look at what was simulated. The two strips use separate color scales because `x` and `y` have different meanings. Similar colors among neighboring tips show potential structure, but the regression asks about the response **conditional on** the predictor. A scatter plot displays that association more directly, while leaving the tree visible as a reminder of residual dependence.


```python
tree.set_node_data("x", data.x, inplace=True)
tree.set_node_data("y", data.y, inplace=True)
canvas, axes, mark = tree.draw(
    width=820, height=460, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Predictor and response on the tree",
)

# Use separate color mappings because x and y have different units.
tree.annotate.add_tip_tiles(axes, offset=45, depth=20, color=("x", "BlueRed"))
tree.annotate.add_tip_tiles(axes, offset=70, depth=20, color=("y", "BlueRed"))
label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
axes.text(0, 0, "x", style={"baseline-shift": -55, **label_style})
axes.text(0, 0, "y", style={"baseline-shift": -80, **label_style});
```


<div class="toyplot" id="t13bd83a92482477bba1850ab6b284631" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="460.0px" viewBox="0 0 820.0 460.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t181c4e01dfcc498bba9e56ff9325d5dd"><g class="toyplot-coordinates-Cartesian" id="te2124d59c2424d3ab726eeff195ed180"><clipPath id="tf6f66729c87e4e4eb7c44db612d9a565"><rect x="49.99999304117496" y="50.0" width="720.0" height="360.0"></rect></clipPath><g clip-path="url(#tf6f66729c87e4e4eb7c44db612d9a565)"></g><g class="toyplot-coordinates-Axis" id="tc1c42fdfcd15465faa68b8808bd51ec0" transform="translate(49.99999304117496,410.0)rotate(-90.0)"><line x1="89.72514965055153" y1="0" x2="359.0030538927716" y2="0" style=""></line><g><line x1="89.72514965055153" y1="0" x2="89.72514965055153" y2="5.0" style=""></line><line x1="143.58073049899554" y1="0" x2="143.58073049899554" y2="5.0" style=""></line><line x1="197.43631134743958" y1="0" x2="197.43631134743958" y2="5.0" style=""></line><line x1="251.29189219588358" y1="0" x2="251.29189219588358" y2="5.0" style=""></line><line x1="305.1474730443276" y1="0" x2="305.1474730443276" y2="5.0" style=""></line><line x1="359.0030538927716" y1="0" x2="359.0030538927716" y2="5.0" style=""></line></g><g><g transform="translate(89.72514965055153,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(143.58073049899554,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(197.43631134743958,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(251.29189219588358,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(305.1474730443276,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(359.0030538927716,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf7ce7262cd9f42da9f14ff5e559e572b"><clipPath id="td914469011b84db697f03fb8b51643b8"><rect x="35.0" y="35.0" width="750.0" height="390.0"></rect></clipPath><g clip-path="url(#td914469011b84db697f03fb8b51643b8)"><g class="toytree-Annotation-TipTiles" id="t6c90e45ccab84a1d97b25c06d60a5f87" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 59.904755 365.27485 L 82.095231 365.27485 L 82.095231 385.27485 L 59.904755 385.27485 Z" style="fill:rgb(98.8%,83.4%,74.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 82.095231 365.27485 L 104.28571 365.27485 L 104.28571 385.27485 L 82.095231 385.27485 Z" style="fill:rgb(98.7%,88.1%,81.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 104.28571 365.27485 L 126.47618 365.27485 L 126.47618 385.27485 L 104.28571 385.27485 Z" style="fill:rgb(84.9%,91.2%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 126.47618 365.27485 L 148.66666 365.27485 L 148.66666 385.27485 L 126.47618 385.27485 Z" style="fill:rgb(98.3%,90.4%,85.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 148.66666 365.27485 L 170.85714 365.27485 L 170.85714 385.27485 L 148.66666 385.27485 Z" style="fill:rgb(54.5%,75.5%,86.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 170.85714 365.27485 L 193.04761 365.27485 L 193.04761 385.27485 L 170.85714 385.27485 Z" style="fill:rgb(7.3%,29.1%,52.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 193.04761 365.27485 L 215.23809 365.27485 L 215.23809 385.27485 L 193.04761 385.27485 Z" style="fill:rgb(87.4%,45.7%,36.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 215.23809 365.27485 L 237.42857 365.27485 L 237.42857 385.27485 L 215.23809 385.27485 Z" style="fill:rgb(97.4%,94.3%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 237.42857 365.27485 L 259.61904 365.27485 L 259.61904 385.27485 L 237.42857 385.27485 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 259.61904 365.27485 L 281.80952 365.27485 L 281.80952 385.27485 L 259.61904 385.27485 Z" style="fill:rgb(28.5%,59.1%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 281.80952 365.27485 L 304 365.27485 L 304 385.27485 L 281.80952 385.27485 Z" style="fill:rgb(56.5%,76.8%,86.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 304 365.27485 L 326.19047 365.27485 L 326.19047 385.27485 L 304 385.27485 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 326.19047 365.27485 L 348.38095 365.27485 L 348.38095 385.27485 L 326.19047 385.27485 Z" style="fill:rgb(95.8%,65.2%,51.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 348.38095 365.27485 L 370.57142 365.27485 L 370.57142 385.27485 L 348.38095 385.27485 Z" style="fill:rgb(95.1%,96.0%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 370.57142 365.27485 L 392.7619 365.27485 L 392.7619 385.27485 L 370.57142 385.27485 Z" style="fill:rgb(66.1%,81.8%,89.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 392.7619 365.27485 L 414.95238 365.27485 L 414.95238 385.27485 L 392.7619 385.27485 Z" style="fill:rgb(97.4%,94.6%,92.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 414.95238 365.27485 L 437.14285 365.27485 L 437.14285 385.27485 L 414.95238 385.27485 Z" style="fill:rgb(76.8%,87.2%,92.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 437.14285 365.27485 L 459.33333 365.27485 L 459.33333 385.27485 L 437.14285 385.27485 Z" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 459.33333 365.27485 L 481.52381 365.27485 L 481.52381 385.27485 L 459.33333 385.27485 Z" style="fill:rgb(53.5%,74.9%,85.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 481.52381 365.27485 L 503.71428 365.27485 L 503.71428 385.27485 L 481.52381 385.27485 Z" style="fill:rgb(23.2%,53.5%,74.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 503.71428 365.27485 L 525.90476 365.27485 L 525.90476 385.27485 L 503.71428 385.27485 Z" style="fill:rgb(96.1%,67.1%,54.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 525.90476 365.27485 L 548.09524 365.27485 L 548.09524 385.27485 L 525.90476 385.27485 Z" style="fill:rgb(71.9%,84.7%,91.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 548.09524 365.27485 L 570.28571 365.27485 L 570.28571 385.27485 L 548.09524 385.27485 Z" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 570.28571 365.27485 L 592.47619 365.27485 L 592.47619 385.27485 L 570.28571 385.27485 Z" style="fill:rgb(57.6%,77.4%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 592.47619 365.27485 L 614.66667 365.27485 L 614.66667 385.27485 L 592.47619 385.27485 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 614.66667 365.27485 L 636.85714 365.27485 L 636.85714 385.27485 L 614.66667 385.27485 Z" style="fill:rgb(70.2%,83.8%,90.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 636.85714 365.27485 L 659.04762 365.27485 L 659.04762 385.27485 L 636.85714 385.27485 Z" style="fill:rgb(98.3%,90.2%,85.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 659.04762 365.27485 L 681.23809 365.27485 L 681.23809 385.27485 L 659.04762 385.27485 Z" style="fill:rgb(96.5%,69.9%,57.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 681.23809 365.27485 L 703.42857 365.27485 L 703.42857 385.27485 L 681.23809 385.27485 Z" style="fill:rgb(97.7%,92.8%,90.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 703.42857 365.27485 L 725.61905 365.27485 L 725.61905 385.27485 L 703.42857 385.27485 Z" style="fill:rgb(60.0%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 725.61905 365.27485 L 747.80952 365.27485 L 747.80952 385.27485 L 725.61905 385.27485 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 747.80952 365.27485 L 770 365.27485 L 770 385.27485 L 747.80952 385.27485 Z" style="fill:rgb(99.2%,86.2%,78.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="te9a6d574bc1d49cfb1fdc42c0fff9062" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 59.904755 390.27485 L 82.095231 390.27485 L 82.095231 410.27485 L 59.904755 410.27485 Z" style="fill:rgb(98.0%,91.4%,87.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 82.095231 390.27485 L 104.28571 390.27485 L 104.28571 410.27485 L 82.095231 410.27485 Z" style="fill:rgb(92.3%,94.7%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 104.28571 390.27485 L 126.47618 390.27485 L 126.47618 410.27485 L 104.28571 410.27485 Z" style="fill:rgb(96.6%,70.4%,58.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 126.47618 390.27485 L 148.66666 390.27485 L 148.66666 410.27485 L 126.47618 410.27485 Z" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 148.66666 390.27485 L 170.85714 390.27485 L 170.85714 410.27485 L 148.66666 410.27485 Z" style="fill:rgb(93.7%,95.3%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 170.85714 390.27485 L 193.04761 390.27485 L 193.04761 410.27485 L 170.85714 410.27485 Z" style="fill:rgb(9.9%,34.0%,59.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 193.04761 390.27485 L 215.23809 390.27485 L 215.23809 410.27485 L 193.04761 410.27485 Z" style="fill:rgb(88.0%,47.1%,37.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 215.23809 390.27485 L 237.42857 390.27485 L 237.42857 410.27485 L 215.23809 410.27485 Z" style="fill:rgb(83.2%,90.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 237.42857 390.27485 L 259.61904 390.27485 L 259.61904 410.27485 L 237.42857 410.27485 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 259.61904 390.27485 L 281.80952 390.27485 L 281.80952 410.27485 L 259.61904 410.27485 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 281.80952 390.27485 L 304 390.27485 L 304 410.27485 L 281.80952 410.27485 Z" style="fill:rgb(65.9%,81.6%,89.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 304 390.27485 L 326.19047 390.27485 L 326.19047 410.27485 L 304 410.27485 Z" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 326.19047 390.27485 L 348.38095 390.27485 L 348.38095 410.27485 L 326.19047 410.27485 Z" style="fill:rgb(96.8%,71.5%,59.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 348.38095 390.27485 L 370.57142 390.27485 L 370.57142 410.27485 L 348.38095 410.27485 Z" style="fill:rgb(74.2%,85.9%,91.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 370.57142 390.27485 L 392.7619 390.27485 L 392.7619 410.27485 L 370.57142 410.27485 Z" style="fill:rgb(86.3%,91.9%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 392.7619 390.27485 L 414.95238 390.27485 L 414.95238 410.27485 L 392.7619 410.27485 Z" style="fill:rgb(97.9%,92.2%,89.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 414.95238 390.27485 L 437.14285 390.27485 L 437.14285 410.27485 L 414.95238 410.27485 Z" style="fill:rgb(73.1%,85.3%,91.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 437.14285 390.27485 L 459.33333 390.27485 L 459.33333 410.27485 L 437.14285 410.27485 Z" style="fill:rgb(82.3%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 459.33333 390.27485 L 481.52381 390.27485 L 481.52381 410.27485 L 459.33333 410.27485 Z" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 481.52381 390.27485 L 503.71428 390.27485 L 503.71428 410.27485 L 481.52381 410.27485 Z" style="fill:rgb(17.9%,46.5%,70.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 503.71428 390.27485 L 525.90476 390.27485 L 525.90476 410.27485 L 503.71428 410.27485 Z" style="fill:rgb(97.4%,75.1%,64.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 525.90476 390.27485 L 548.09524 390.27485 L 548.09524 410.27485 L 525.90476 410.27485 Z" style="fill:rgb(68.2%,82.8%,90.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 548.09524 390.27485 L 570.28571 390.27485 L 570.28571 410.27485 L 548.09524 410.27485 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 570.28571 390.27485 L 592.47619 390.27485 L 592.47619 410.27485 L 570.28571 410.27485 Z" style="fill:rgb(90.9%,94.1%,95.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 592.47619 390.27485 L 614.66667 390.27485 L 614.66667 410.27485 L 592.47619 410.27485 Z" style="fill:rgb(80.6%,89.1%,93.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 614.66667 390.27485 L 636.85714 390.27485 L 636.85714 410.27485 L 614.66667 410.27485 Z" style="fill:rgb(97.1%,73.4%,62.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 636.85714 390.27485 L 659.04762 390.27485 L 659.04762 410.27485 L 636.85714 410.27485 Z" style="fill:rgb(95.8%,65.1%,51.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 659.04762 390.27485 L 681.23809 390.27485 L 681.23809 410.27485 L 659.04762 410.27485 Z" style="fill:rgb(98.3%,90.1%,85.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 681.23809 390.27485 L 703.42857 390.27485 L 703.42857 410.27485 L 681.23809 410.27485 Z" style="fill:rgb(99.2%,85.5%,77.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 703.42857 390.27485 L 725.61905 390.27485 L 725.61905 410.27485 L 703.42857 410.27485 Z" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 725.61905 390.27485 L 747.80952 390.27485 L 747.80952 410.27485 L 725.61905 410.27485 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 747.80952 390.27485 L 770 390.27485 L 770 410.27485 L 747.80952 410.27485 Z" style="fill:rgb(94.1%,61.1%,48.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t5cba2d5f4f7a4927a3a2395c34cde615"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 87.6 131.8 L 71.0 131.8 L 71.0 320.3" id="33,0" style=""></path><path d="M 104.3 158.7 L 93.2 158.7 L 93.2 320.3" id="32,1" style=""></path><path d="M 104.3 158.7 L 115.4 158.7 L 115.4 320.3" id="32,2" style=""></path><path d="M 154.2 158.7 L 137.6 158.7 L 137.6 320.3" id="35,3" style=""></path><path d="M 170.9 185.6 L 159.8 185.6 L 159.8 320.3" id="34,4" style=""></path><path d="M 170.9 185.6 L 182.0 185.6 L 182.0 320.3" id="34,5" style=""></path><path d="M 179.2 131.8 L 204.1 131.8 L 204.1 320.3" id="36,6" style=""></path><path d="M 237.4 104.9 L 226.3 104.9 L 226.3 320.3" id="38,7" style=""></path><path d="M 237.4 104.9 L 248.5 104.9 L 248.5 320.3" id="38,8" style=""></path><path d="M 343.9 131.8 L 270.7 131.8 L 270.7 320.3" id="51,9" style=""></path><path d="M 322.0 185.6 L 292.9 185.6 L 292.9 320.3" id="46,10" style=""></path><path d="M 351.2 212.6 L 315.1 212.6 L 315.1 320.3" id="45,11" style=""></path><path d="M 353.9 266.4 L 337.3 266.4 L 337.3 320.3" id="41,12" style=""></path><path d="M 370.6 293.3 L 359.5 293.3 L 359.5 320.3" id="40,13" style=""></path><path d="M 370.6 293.3 L 381.7 293.3 L 381.7 320.3" id="40,14" style=""></path><path d="M 420.5 266.4 L 403.9 266.4 L 403.9 320.3" id="43,15" style=""></path><path d="M 437.1 293.3 L 426.0 293.3 L 426.0 320.3" id="42,16" style=""></path><path d="M 437.1 293.3 L 448.2 293.3 L 448.2 320.3" id="42,17" style=""></path><path d="M 487.1 212.6 L 470.4 212.6 L 470.4 320.3" id="48,18" style=""></path><path d="M 503.7 239.5 L 492.6 239.5 L 492.6 320.3" id="47,19" style=""></path><path d="M 503.7 239.5 L 514.8 239.5 L 514.8 320.3" id="47,20" style=""></path><path d="M 512.0 185.6 L 537.0 185.6 L 537.0 320.3" id="49,21" style=""></path><path d="M 575.8 158.7 L 559.2 158.7 L 559.2 320.3" id="53,22" style=""></path><path d="M 592.5 185.6 L 581.4 185.6 L 581.4 320.3" id="52,23" style=""></path><path d="M 592.5 185.6 L 603.6 185.6 L 603.6 320.3" id="52,24" style=""></path><path d="M 600.8 131.8 L 625.8 131.8 L 625.8 320.3" id="54,25" style=""></path><path d="M 664.6 158.7 L 648.0 158.7 L 648.0 320.3" id="57,26" style=""></path><path d="M 681.2 185.6 L 670.1 185.6 L 670.1 320.3" id="56,27" style=""></path><path d="M 681.2 185.6 L 692.3 185.6 L 692.3 320.3" id="56,28" style=""></path><path d="M 689.6 131.8 L 714.5 131.8 L 714.5 320.3" id="58,29" style=""></path><path d="M 747.8 131.8 L 736.7 131.8 L 736.7 320.3" id="59,30" style=""></path><path d="M 747.8 131.8 L 758.9 131.8 L 758.9 320.3" id="59,31" style=""></path><path d="M 87.6 131.8 L 104.3 131.8 L 104.3 158.7" id="33,32" style=""></path><path d="M 133.4 104.9 L 87.6 104.9 L 87.6 131.8" id="37,33" style=""></path><path d="M 154.2 158.7 L 170.9 158.7 L 170.9 185.6" id="35,34" style=""></path><path d="M 179.2 131.8 L 154.2 131.8 L 154.2 158.7" id="36,35" style=""></path><path d="M 133.4 104.9 L 179.2 104.9 L 179.2 131.8" id="37,36" style=""></path><path d="M 185.4 77.9 L 133.4 77.9 L 133.4 104.9" id="39,37" style=""></path><path d="M 185.4 77.9 L 237.4 77.9 L 237.4 104.9" id="39,38" style=""></path><path d="M 390.5 51.0 L 185.4 51.0 L 185.4 77.9" id="62,39" style=""></path><path d="M 353.9 266.4 L 370.6 266.4 L 370.6 293.3" id="41,40" style=""></path><path d="M 387.2 239.5 L 353.9 239.5 L 353.9 266.4" id="44,41" style=""></path><path d="M 420.5 266.4 L 437.1 266.4 L 437.1 293.3" id="43,42" style=""></path><path d="M 387.2 239.5 L 420.5 239.5 L 420.5 266.4" id="44,43" style=""></path><path d="M 351.2 212.6 L 387.2 212.6 L 387.2 239.5" id="45,44" style=""></path><path d="M 322.0 185.6 L 351.2 185.6 L 351.2 212.6" id="46,45" style=""></path><path d="M 417.0 158.7 L 322.0 158.7 L 322.0 185.6" id="50,46" style=""></path><path d="M 487.1 212.6 L 503.7 212.6 L 503.7 239.5" id="48,47" style=""></path><path d="M 512.0 185.6 L 487.1 185.6 L 487.1 212.6" id="49,48" style=""></path><path d="M 417.0 158.7 L 512.0 158.7 L 512.0 185.6" id="50,49" style=""></path><path d="M 343.9 131.8 L 417.0 131.8 L 417.0 158.7" id="51,50" style=""></path><path d="M 472.3 104.9 L 343.9 104.9 L 343.9 131.8" id="55,51" style=""></path><path d="M 575.8 158.7 L 592.5 158.7 L 592.5 185.6" id="53,52" style=""></path><path d="M 600.8 131.8 L 575.8 131.8 L 575.8 158.7" id="54,53" style=""></path><path d="M 472.3 104.9 L 600.8 104.9 L 600.8 131.8" id="55,54" style=""></path><path d="M 595.5 77.9 L 472.3 77.9 L 472.3 104.9" id="61,55" style=""></path><path d="M 664.6 158.7 L 681.2 158.7 L 681.2 185.6" id="57,56" style=""></path><path d="M 689.6 131.8 L 664.6 131.8 L 664.6 158.7" id="58,57" style=""></path><path d="M 718.7 104.9 L 689.6 104.9 L 689.6 131.8" id="60,58" style=""></path><path d="M 718.7 104.9 L 747.8 104.9 L 747.8 131.8" id="60,59" style=""></path><path d="M 595.5 77.9 L 718.7 77.9 L 718.7 104.9" id="61,60" style=""></path><path d="M 390.5 51.0 L 595.5 51.0 L 595.5 77.9" id="62,61" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(71,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(93.1905,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(115.381,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(137.571,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(159.762,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(181.952,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(204.143,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(226.333,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(248.524,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(270.714,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(292.905,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(315.095,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(337.286,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(359.476,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(381.667,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(403.857,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(426.048,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(448.238,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(470.429,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(492.619,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(514.81,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(537,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(559.19,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(581.381,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(603.571,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(625.762,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(647.952,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(670.143,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(692.333,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(714.524,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(736.714,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(758.905,320.275)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g></g></g><g class="toyplot-mark-Text" id="ta97df91b2c36411793d3eaec4a36064b"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(70.99999304117496,320.2748503494485)"><text x="-21.0" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">x</text></g></g></g><g class="toyplot-mark-Text" id="t99752707d5f741e6a8cf42f87e633150"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(70.99999304117496,320.2748503494485)"><text x="-21.0" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">y</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-115.92" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor and response on the tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t181c4e01dfcc498bba9e56ff9325d5dd";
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
        })(modules["toyplot.coordinates.Axis"],"tc1c42fdfcd15465faa68b8808bd51ec0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.018511472562777, "min": -1.6660325306498638}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 360.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The trait rows use [tip tiles](anno-add-tip-tiles.md). Separate color mappings make each trait’s variation visible; matching colors across the rows do not imply equal numerical values.


```python
canvas = toyplot.Canvas(width=620, height=340)
axes = canvas.cartesian(xlabel='Predictor x', ylabel='Response y', label='Observed species before fitting')
axes.scatterplot(data.x, data.y, color='#3288bd', size=7);
```


<div class="toyplot" id="tab10f4a927a7449fb89b2d5557fd894b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="620.0px" height="340.0px" viewBox="0 0 620.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t189b2de5e983441a8bff23d48f82cb76"><g class="toyplot-coordinates-Cartesian" id="t444f87578ae24e90bb00da45696a18d1"><clipPath id="t595930f5c7004a9fa2fdf93282ac7a34"><rect x="40.0" y="40.0" width="540.0" height="260.0"></rect></clipPath><g clip-path="url(#t595930f5c7004a9fa2fdf93282ac7a34)"><g class="toyplot-mark-Point" id="t13a8f4107b4841a7ada59a683bb3bc9b"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(356.84275883689264, 175.2807102730536)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(340.76069964014084, 191.5904090067332)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(261.5541823994971, 150.32803488728965)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(330.67901820027515, 176.87257098051023)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(197.79470987600735, 189.72345904411733)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(77.64572819487209, 271.9723276153491)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(435.2775673580689, 131.80323010861804)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(312.74731807064467, 203.86027927770022)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.4989080071407, 286.5079139182398)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(156.20200848273709, 190.15976546893404)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(200.99398484447647, 218.7565785701074)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.97876693610607, 175.71881908133412)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(399.43402340368493, 151.4686090928032)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(295.5221693245103, 211.96238059098485)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.01653750199188, 199.6976238604462)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(311.80421873024653, 176.8848767095526)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.50803252256594, 212.87113345157275)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.80056981762453, 205.16523073057851)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.2381471940306, 210.55790078114123)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(141.12665007094517, 258.79425167631183)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(394.97245167978053, 154.87904790407677)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.5397531434112, 216.8993977957121)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.21708934852643, 165.511943050206)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(202.9073627099723, 193.4362901788112)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.60947809274995, 206.6870441516252)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(228.09889201715282, 153.21187329044022)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.23559113520656, 145.34587732817587)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(388.3849969377893, 172.9902551893998)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(319.4826242987259, 164.79266793519906)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(207.6905950869904, 212.18554705593368)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(549.2325981162487, 84.26214917802938)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(349.72673034275783, 142.2337931629759)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t4eff981079d64a7aa034e04bdc8bea01" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="3.337710426885651" y1="0" x2="499.2261167070439" y2="0" style=""></line><g><g transform="translate(10.103837338558996,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(112.08306987084718,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(214.06230240313536,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(316.04153493542356,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(418.02076746771183,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(520.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(260.0,22)"><text x="-31.344000000000005" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor x</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tb310648c41df4d1fb338d3631bda3d3c" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.9561015012011214" y1="0" x2="205.6602044407058" y2="0" style=""></line><g><g transform="translate(11.988359200161348,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(87.99223946677424,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(163.99611973338713,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(240.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(120.0,-22)"><text x="-33.678000000000004" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Response y</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(310.0,42.0)"><text x="-104.64299999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed species before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tab10f4a927a7449fb89b2d5557fd894b";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t189b2de5e983441a8bff23d48f82cb76";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t13a8f4107b4841a7ada59a683bb3bc9b","data","point",["x", "y0"],[[0.9091452127202385, 0.7513966404579656, -0.02553838109090594, 0.6525056443681696, -0.6509536737300202, -1.8294924470976193, 1.6785105600620331, 0.4766139840355337, -2.066348086209916, -1.0589355858128093, -0.6195720544749211, 0.34155856252382527, 1.3269220094636065, 0.30765287100488425, -0.4329802451926226, 0.46736314291940656, -0.2221706334507355, 0.18286697545806377, -0.66622196355003, -1.2068094517591883, 1.2831585485236168, -0.31994927116963606, 0.11828975734121142, -0.6008037722053742, -0.5448718452361216, -0.35370060384285784, 0.6579650562986378, 1.2185423468495589, 0.542680457752009, -0.5538851488473853, 2.796293002240641, 0.8393442424965899], [0.6958364110197492, 0.2656830970290587, 1.3539402905203306, 0.6538525479266781, 0.31492218639467967, -1.8543161279121891, 1.842514990561917, -0.05792345423073553, -2.2376788571129818, 0.30341500544579025, -0.4507996570016798, 0.6842816938635561, 1.3238586941422923, -0.27160892979386553, 0.05186275653694311, 0.6535279956332797, -0.29557645126458476, -0.09234034943024233, -0.23456706565509483, -1.5067564868814092, 1.2339115050012441, -0.40181822099659636, 0.9534786681286567, 0.21699967764972267, -0.13247677972413552, 1.277881703149418, 1.485340117081876, 0.7562450587126682, 0.9724488882071168, -0.27749474019642756, 3.096367305489296, 1.567418476648037]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4eff981079d64a7aa034e04bdc8bea01",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -2.099077401228333}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 520.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb310648c41df4d1fb338d3631bda3d3c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.0, "min": -2.3154670303175986}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Main demonstration: estimate the relationship

The formula includes an intercept by default. We supplied a generating intercept of 0.3 and slope of 0.8: a one-unit increase in `x` increases the expected response by 0.8 response units. The residual variance is 0.5 on the normalized tree, with covariance lambda 0.6. None of these values is guaranteed to be recovered exactly from 32 species.

Omitting `lambda_` asks the fitter to estimate it. Supplying a number fixes it, which is useful for a prespecified hypothesis or a comparison with an independent implementation. Here we reverse the data rows intentionally: labeled rows still match their species.


```python
fit = tree.pcm.pgls('y ~ x', data=data.iloc[::-1])
fit
```




<div style='font-family:sans-serif;line-height:1.3;'><div style='font-weight:600;margin-bottom:4px;'>PCMPGLSResult</div><table style='border-collapse:collapse;margin-bottom:6px;'><tr><th style='text-align:left;padding:2px 8px 2px 0;'>response</th><td style='text-align:left;padding:2px 0;'>y</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>nobs</th><td style='text-align:left;padding:2px 0;'>32</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>k_params</th><td style='text-align:left;padding:2px 0;'>2</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda</th><td style='text-align:left;padding:2px 0;'>0.436551</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_optimized</th><td style='text-align:left;padding:2px 0;'>True</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_bounds</th><td style='text-align:left;padding:2px 0;'>(0, 1.11111)</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>log_likelihood</th><td style='text-align:left;padding:2px 0;'>-26.3985</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>sigma2</th><td style='text-align:left;padding:2px 0;'>0.353172</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>R_squared</th><td style='text-align:left;padding:2px 0;'>0.724786</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>converged</th><td style='text-align:left;padding:2px 0;'>True</td></tr></table><table class="dataframe toytree-pgls-coef">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>coef</th>
      <th>std err</th>
      <th>z</th>
      <th>p</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.306716</td>
      <td>0.166125</td>
      <td>1.846297</td>
      <td>0.064849</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.896101</td>
      <td>0.100074</td>
      <td>8.954356</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table><div style='margin-top:6px;'><strong>optimizer_message:</strong> Profile grid and bounded local searches completed.</div></div>




```python
pd.DataFrame({'estimate': fit.params, 'conditional_SE': fit.bse,
              'generating_value': pd.Series({'Intercept': 0.3, 'x': 0.8})})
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
      <th>estimate</th>
      <th>conditional_SE</th>
      <th>generating_value</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.306716</td>
      <td>0.166125</td>
      <td>0.3</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.896101</td>
      <td>0.100074</td>
      <td>0.8</td>
    </tr>
  </tbody>
</table>
</div>



The slope is an association in response units per predictor unit. The intercept is the expected response at `x=0`, which is meaningful here because the predictor was centered around zero. Neither coefficient establishes causation. Standard errors describe coefficient uncertainty conditional on the fitted covariance; they do not integrate over uncertainty in the tree or lambda.

### Smaller demonstration: independent and Brownian residuals

Fixing lambda to zero removes shared covariance; fixing it to one retains the normalized BM covariance. For an ultrametric tree without observation error, the zero-lambda coefficient calculation corresponds to ordinary least squares. A non-ultrametric tree can still have unequal diagonal variances. The estimates below show how the covariance assumption affects both slopes and uncertainty.


```python
fixed_fits = {value: tree.pcm.pgls('y ~ x', data=data, lambda_=value)
              for value in [0.0, 0.6, 1.0]}
pd.DataFrame({value: {'slope': result.params['x'], 'slope_SE': result.bse['x'],
                     'sigma2': result.sigma2, 'converged': result.converged}
              for value, result in fixed_fits.items()}).T.rename_axis('fixed lambda')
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
      <th>slope</th>
      <th>slope_SE</th>
      <th>sigma2</th>
      <th>converged</th>
    </tr>
    <tr>
      <th>fixed lambda</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0.0</th>
      <td>0.902527</td>
      <td>0.101321</td>
      <td>0.328472</td>
      <td>True</td>
    </tr>
    <tr>
      <th>0.6</th>
      <td>0.894841</td>
      <td>0.100015</td>
      <td>0.376286</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1.0</th>
      <td>0.86182</td>
      <td>0.104768</td>
      <td>0.571454</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



## Validate a fixed covariance

`pgls_matrix` provides a dense statsmodels result. The two implementations should agree on coefficients at the same lambda and root normalization.


```python
pruning = tree.pcm.pgls('y ~ x', data=data, lambda_=0.6)
dense = tree.pcm.pgls_matrix('y ~ x', data=data, lambda_=0.6)
pd.DataFrame({'pruning': pruning.params, 'matrix': dense.params, 'difference': pruning.params - dense.params})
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
      <th>pruning</th>
      <th>matrix</th>
      <th>difference</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.310057</td>
      <td>0.310057</td>
      <td>1.110223e-16</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.894841</td>
      <td>0.894841</td>
      <td>-2.220446e-16</td>
    </tr>
  </tbody>
</table>
</div>



## Include absolute measurement error

`y_stderr` is in response units. The covariance is `sigma2 * V_lambda + diag(SE**2)`: known error variances are not multiplied by the process variance. Nonzero errors require numerical profiling of sigma2 using a dense tip covariance.


```python
se = pd.Series(np.linspace(0.05, 0.2, tree.ntips), index=data.index)
fit_error = tree.pcm.pgls('y ~ x', data=data, y_stderr=se)
pd.DataFrame({'coefficient': fit_error.params, 'standard_error': fit_error.bse})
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
      <th>coefficient</th>
      <th>standard_error</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Intercept</th>
      <td>0.300995</td>
      <td>0.156777</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.894766</td>
      <td>0.097780</td>
    </tr>
  </tbody>
</table>
</div>



Inspect `converged`, `optimizer_message`, and the lambda bounds. Coefficient standard errors condition on covariance estimates. Without measurement error, reported sigma2 uses residual degrees of freedom; with error, it is the ML process variance. Rank-deficient designs are rejected. Pagel’s covariance lambda is unrelated to penalized-likelihood smoothing lambda. The explicit positive epsilon floor approximates zero paths and never repairs negative edges.


```python
pd.Series({'converged': fit_error.converged, 'lambda': fit_error.lambda_, 'lambda_bounds': fit_error.lambda_bounds, 'sigma2': fit_error.sigma2, 'message': fit_error.optimizer_message})
```




    converged                                                     True
    lambda                                                    0.414236
    lambda_bounds                            (0.0, 1.1111111111111112)
    sigma2                                                    0.315265
    message          Profile grid and bounded local searches comple...
    dtype: object



### Smaller demonstration: formula-based row filtering

Real tables often contain unused variables and incomplete records. Patsy filters rows missing variables used by the formula, then PGLS uses the corresponding species covariance. An unrelated missing column does not remove a species. Explicitly inspect the rows retained; changing the analysis sample changes the question and can bias inference if missingness is systematic.

The design matrix must have full rank. Redundant predictors, or a categorical level left with no observations, cannot support distinct coefficients. Centering or rescaling a predictor can improve interpretation, but it does not repair exact redundancy.


```python
incomplete = data.copy()
incomplete.loc[incomplete.index[0], 'x'] = np.nan
filtered = tree.pcm.pgls('y ~ x', data=incomplete, lambda_=0.6)
pd.Series({'input_species': len(incomplete), 'complete_formula_rows': len(incomplete.dropna(subset=['x', 'y'])),
           'slope_after_filtering': filtered.params['x']})
```




    input_species            32.000000
    complete_formula_rows    31.000000
    slope_after_filtering     0.904773
    dtype: float64



For prediction at internal nodes, see [ancestral reconstruction](pcm-asr-pgls.md). A regression with internal predictors requires information about those predictors as well as the response. For counts, binary observations, or bounded proportions, read the family assumptions and current estimator limitations in [PGLM](pcm-pglm.md) before choosing a different response model.

## Continue to ancestral reconstruction

```python
ancestral = tree.pcm.infer_node_states_pgls("y ~ 1", data=data, lambda_=1)
```

This call fits internally. The [PGLS reconstruction tutorial](pcm-asr-pgls.md) explains predictor-conditioned response estimates, missing-predictor flags, and conditional uncertainty.

## Validation and comparison with R

**Exact checks.** Pruning results are compared with independent dense GLS equations for coefficients, standard errors, and likelihood terms. Checks match root-height normalization and fixed lambda, both without error and with absolute measurement-error variances. Additional tests cover formula filtering, rank validation, branch transformations, and Gaussian ancestral conditioning.

**Recovery and limits.** The recorded confirmation design includes 64 PGLS replicates at 64 tips across varied tree shapes and branch units. All these fits converged. Pooled intercept and slope biases were 0.006 and 0.009, but nominal 95% conditional Wald intervals covered the generating values in only 0.750 and 0.844 of replicates. Small pooled bias therefore should not be read as calibrated uncertainty. These rates apply to this particular study and pool different designs.

**R comparison.** The dense comparison above uses statsmodels, and the independent references use explicit Gaussian equations. There is no stored, directly matched R PGLS optimizer or interval benchmark in this study. No claim of equal or better overall performance than an R implementation is established.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. A foundational treatment of regression with phylogenetic dependence.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Ives, A. R., Midford, P. E., & Garland, T., Jr. (2007). [Within-species variation and measurement error in phylogenetic comparative methods](https://doi.org/10.1080/10635150701313830). *Systematic Biology*, 56, 252–270. Why uncertainty in species means belongs in a comparative model.

- Ho, L. S. T., & Ané, C. (2014). [A linear-time algorithm for Gaussian and non-Gaussian trait evolution models](https://pubmed.ncbi.nlm.nih.gov/24500037/). *Systematic Biology*, 63, 397–408. Tree-based computation for comparative models.
