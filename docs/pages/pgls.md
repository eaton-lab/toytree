<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic generalized least squares

A comparative regression asks whether species with different predictor values also differ in a response. Ordinary least squares treats the residuals as independent. Shared ancestry can violate that assumption even after a useful predictor has been included. **Phylogenetic generalized least squares (PGLS)** models those residual relationships explicitly, following the comparative-regression framework of [Felsenstein (1985) and Grafen (1989)](#references).

Our main example relates a continuous response `y` to a continuous predictor `x`. We simulate a known association, view both traits on the tree, fit the model, and interpret its coefficients and uncertainty. Smaller examples then separate the effect of covariance lambda from measurement error and missing formula variables.

PGLS models `y = X beta + residual`, with Gaussian residual covariance `sigma2 * V_lambda`. The working tree is normalized to root height one, so the reported residual variance is on that scale. This differs from single-trait BM fitting, which uses the original branch units. Lambda acts on the residual covariance; it does not transform the slope into a phylogenetic effect.

The pruning calculations are informed by [Ho and Ané (2014)](#references). Their algorithmic framework explains how tree structure can avoid some dense matrix calculations; it does not imply that every approximation or response-family path here reproduces an estimator from that paper.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
from IPython.display import display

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
tree.set_node_data('x', data.x, inplace=True)
tree.set_node_data('y', data.y, inplace=True)
canvas, axes, mark = tree.draw(width=820, height=420, layout='d',
    tip_labels=False, scale_bar=True, label='Predictor x near tips; response y below (separate scales)')
tree.annotate.add_tip_markers(axes, marker='s', size=11, color=('x', 'BlueRed'), yshift=15)
tree.annotate.add_tip_markers(axes, marker='s', size=11, color=('y', 'BlueRed'), yshift=35)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="tb5a1bb960b4740d083da1b5cadd4a885" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="420.0px" viewBox="0 0 820.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfa388b06d7444e10843358a856931a8f"><g class="toyplot-coordinates-Cartesian" id="t24050d6c22b8444ab1f6c639378d15a7"><clipPath id="tc2a4ccd83a844f3d981e45d15589f203"><rect x="40.99994953887547" y="50.0" width="720.0" height="320.0"></rect></clipPath><g clip-path="url(#tc2a4ccd83a844f3d981e45d15589f203)"></g><g class="toyplot-coordinates-Axis" id="ta2e3fc01256f4a609dcd037c88ed5fa2" transform="translate(40.99994953887547,370.0)rotate(-90.0)"><line x1="41.91175783916594" y1="0" x2="319.00210100382947" y2="0" style=""></line><g><line x1="41.91175783916594" y1="0" x2="41.91175783916594" y2="5.0" style=""></line><line x1="97.32982647209866" y1="0" x2="97.32982647209866" y2="5.0" style=""></line><line x1="152.74789510503138" y1="0" x2="152.74789510503138" y2="5.0" style=""></line><line x1="208.1659637379641" y1="0" x2="208.1659637379641" y2="5.0" style=""></line><line x1="263.5840323708968" y1="0" x2="263.5840323708968" y2="5.0" style=""></line><line x1="319.00210100382947" y1="0" x2="319.00210100382947" y2="5.0" style=""></line></g><g><g transform="translate(41.91175783916594,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(97.32982647209866,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(152.74789510503138,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(208.1659637379641,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(263.5840323708968,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(319.00210100382947,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3fdf4314b6e6410b9f576d89bb24ab7c"><clipPath id="t2fe5bf2081fb49da93ef68b1a95694cd"><rect x="35.0" y="35.0" width="750.0" height="350.0"></rect></clipPath><g clip-path="url(#t2fe5bf2081fb49da93ef68b1a95694cd)"><g class="toytree-mark-Toytree" id="td0f0e3dde0e14cde958bc0c0c06294b2"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 74.1 134.1 L 57.0 134.1 L 57.0 328.1" id="33,0" style=""></path><path d="M 91.2 161.8 L 79.8 161.8 L 79.8 328.1" id="32,1" style=""></path><path d="M 91.2 161.8 L 102.5 161.8 L 102.5 328.1" id="32,2" style=""></path><path d="M 142.4 161.8 L 125.3 161.8 L 125.3 328.1" id="35,3" style=""></path><path d="M 159.5 189.5 L 148.1 189.5 L 148.1 328.1" id="34,4" style=""></path><path d="M 159.5 189.5 L 170.9 189.5 L 170.9 328.1" id="34,5" style=""></path><path d="M 168.0 134.1 L 193.6 134.1 L 193.6 328.1" id="36,6" style=""></path><path d="M 227.8 106.4 L 216.4 106.4 L 216.4 328.1" id="38,7" style=""></path><path d="M 227.8 106.4 L 239.2 106.4 L 239.2 328.1" id="38,8" style=""></path><path d="M 337.1 134.1 L 262.0 134.1 L 262.0 328.1" id="51,9" style=""></path><path d="M 314.6 189.5 L 284.7 189.5 L 284.7 328.1" id="46,10" style=""></path><path d="M 344.5 217.3 L 307.5 217.3 L 307.5 328.1" id="45,11" style=""></path><path d="M 347.4 272.7 L 330.3 272.7 L 330.3 328.1" id="41,12" style=""></path><path d="M 364.5 300.4 L 353.1 300.4 L 353.1 328.1" id="40,13" style=""></path><path d="M 364.5 300.4 L 375.8 300.4 L 375.8 328.1" id="40,14" style=""></path><path d="M 415.7 272.7 L 398.6 272.7 L 398.6 328.1" id="43,15" style=""></path><path d="M 432.8 300.4 L 421.4 300.4 L 421.4 328.1" id="42,16" style=""></path><path d="M 432.8 300.4 L 444.2 300.4 L 444.2 328.1" id="42,17" style=""></path><path d="M 484.0 217.3 L 466.9 217.3 L 466.9 328.1" id="48,18" style=""></path><path d="M 501.1 245.0 L 489.7 245.0 L 489.7 328.1" id="47,19" style=""></path><path d="M 501.1 245.0 L 512.5 245.0 L 512.5 328.1" id="47,20" style=""></path><path d="M 509.6 189.5 L 535.3 189.5 L 535.3 328.1" id="49,21" style=""></path><path d="M 575.1 161.8 L 558.0 161.8 L 558.0 328.1" id="53,22" style=""></path><path d="M 592.2 189.5 L 580.8 189.5 L 580.8 328.1" id="52,23" style=""></path><path d="M 592.2 189.5 L 603.6 189.5 L 603.6 328.1" id="52,24" style=""></path><path d="M 600.7 134.1 L 626.4 134.1 L 626.4 328.1" id="54,25" style=""></path><path d="M 666.2 161.8 L 649.1 161.8 L 649.1 328.1" id="57,26" style=""></path><path d="M 683.3 189.5 L 671.9 189.5 L 671.9 328.1" id="56,27" style=""></path><path d="M 683.3 189.5 L 694.7 189.5 L 694.7 328.1" id="56,28" style=""></path><path d="M 691.8 134.1 L 717.5 134.1 L 717.5 328.1" id="58,29" style=""></path><path d="M 751.6 134.1 L 740.2 134.1 L 740.2 328.1" id="59,30" style=""></path><path d="M 751.6 134.1 L 763.0 134.1 L 763.0 328.1" id="59,31" style=""></path><path d="M 74.1 134.1 L 91.2 134.1 L 91.2 161.8" id="33,32" style=""></path><path d="M 121.1 106.4 L 74.1 106.4 L 74.1 134.1" id="37,33" style=""></path><path d="M 142.4 161.8 L 159.5 161.8 L 159.5 189.5" id="35,34" style=""></path><path d="M 168.0 134.1 L 142.4 134.1 L 142.4 161.8" id="36,35" style=""></path><path d="M 121.1 106.4 L 168.0 106.4 L 168.0 134.1" id="37,36" style=""></path><path d="M 174.4 78.7 L 121.1 78.7 L 121.1 106.4" id="39,37" style=""></path><path d="M 174.4 78.7 L 227.8 78.7 L 227.8 106.4" id="39,38" style=""></path><path d="M 384.9 51.0 L 174.4 51.0 L 174.4 78.7" id="62,39" style=""></path><path d="M 347.4 272.7 L 364.5 272.7 L 364.5 300.4" id="41,40" style=""></path><path d="M 381.5 245.0 L 347.4 245.0 L 347.4 272.7" id="44,41" style=""></path><path d="M 415.7 272.7 L 432.8 272.7 L 432.8 300.4" id="43,42" style=""></path><path d="M 381.5 245.0 L 415.7 245.0 L 415.7 272.7" id="44,43" style=""></path><path d="M 344.5 217.3 L 381.5 217.3 L 381.5 245.0" id="45,44" style=""></path><path d="M 314.6 189.5 L 344.5 189.5 L 344.5 217.3" id="46,45" style=""></path><path d="M 412.1 161.8 L 314.6 161.8 L 314.6 189.5" id="50,46" style=""></path><path d="M 484.0 217.3 L 501.1 217.3 L 501.1 245.0" id="48,47" style=""></path><path d="M 509.6 189.5 L 484.0 189.5 L 484.0 217.3" id="49,48" style=""></path><path d="M 412.1 161.8 L 509.6 161.8 L 509.6 189.5" id="50,49" style=""></path><path d="M 337.1 134.1 L 412.1 134.1 L 412.1 161.8" id="51,50" style=""></path><path d="M 468.9 106.4 L 337.1 106.4 L 337.1 134.1" id="55,51" style=""></path><path d="M 575.1 161.8 L 592.2 161.8 L 592.2 189.5" id="53,52" style=""></path><path d="M 600.7 134.1 L 575.1 134.1 L 575.1 161.8" id="54,53" style=""></path><path d="M 468.9 106.4 L 600.7 106.4 L 600.7 134.1" id="55,54" style=""></path><path d="M 595.3 78.7 L 468.9 78.7 L 468.9 106.4" id="61,55" style=""></path><path d="M 666.2 161.8 L 683.3 161.8 L 683.3 189.5" id="57,56" style=""></path><path d="M 691.8 134.1 L 666.2 134.1 L 666.2 161.8" id="58,57" style=""></path><path d="M 721.7 106.4 L 691.8 106.4 L 691.8 134.1" id="60,58" style=""></path><path d="M 721.7 106.4 L 751.6 106.4 L 751.6 134.1" id="60,59" style=""></path><path d="M 595.3 78.7 L 721.7 78.7 L 721.7 106.4" id="61,60" style=""></path><path d="M 384.9 51.0 L 595.3 51.0 L 595.3 78.7" id="62,61" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-Annotation-Markers" id="t9527277893b249958708644604f072f6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,83.4%,74.8%);fill-opacity:1.0" transform="translate(56.9999,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-1" style="fill:rgb(98.7%,88.1%,81.9%);fill-opacity:1.0" transform="translate(79.7741,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-2" style="fill:rgb(84.9%,91.2%,94.7%);fill-opacity:1.0" transform="translate(102.548,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-3" style="fill:rgb(98.3%,90.4%,85.7%);fill-opacity:1.0" transform="translate(125.323,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-4" style="fill:rgb(54.5%,75.5%,86.1%);fill-opacity:1.0" transform="translate(148.097,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-5" style="fill:rgb(7.3%,29.1%,52.4%);fill-opacity:1.0" transform="translate(170.871,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-6" style="fill:rgb(87.4%,45.7%,36.4%);fill-opacity:1.0" transform="translate(193.645,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-7" style="fill:rgb(97.4%,94.3%,92.5%);fill-opacity:1.0" transform="translate(216.419,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-8" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(239.194,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-9" style="fill:rgb(28.5%,59.1%,77.2%);fill-opacity:1.0" transform="translate(261.968,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-10" style="fill:rgb(56.5%,76.8%,86.8%);fill-opacity:1.0" transform="translate(284.742,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-11" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0" transform="translate(307.516,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-12" style="fill:rgb(95.8%,65.2%,51.6%);fill-opacity:1.0" transform="translate(330.29,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-13" style="fill:rgb(95.1%,96.0%,96.5%);fill-opacity:1.0" transform="translate(353.065,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-14" style="fill:rgb(66.1%,81.8%,89.6%);fill-opacity:1.0" transform="translate(375.839,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-15" style="fill:rgb(97.4%,94.6%,92.9%);fill-opacity:1.0" transform="translate(398.613,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-16" style="fill:rgb(76.8%,87.2%,92.7%);fill-opacity:1.0" transform="translate(421.387,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-17" style="fill:rgb(91.3%,94.2%,95.8%);fill-opacity:1.0" transform="translate(444.161,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-18" style="fill:rgb(53.5%,74.9%,85.8%);fill-opacity:1.0" transform="translate(466.935,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-19" style="fill:rgb(23.2%,53.5%,74.4%);fill-opacity:1.0" transform="translate(489.71,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-20" style="fill:rgb(96.1%,67.1%,54.0%);fill-opacity:1.0" transform="translate(512.484,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-21" style="fill:rgb(71.9%,84.7%,91.2%);fill-opacity:1.0" transform="translate(535.258,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-22" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0" transform="translate(558.032,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-23" style="fill:rgb(57.6%,77.4%,87.2%);fill-opacity:1.0" transform="translate(580.806,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-24" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0" transform="translate(603.581,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-25" style="fill:rgb(70.2%,83.8%,90.7%);fill-opacity:1.0" transform="translate(626.355,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-26" style="fill:rgb(98.3%,90.2%,85.5%);fill-opacity:1.0" transform="translate(649.129,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-27" style="fill:rgb(96.5%,69.9%,57.6%);fill-opacity:1.0" transform="translate(671.903,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-28" style="fill:rgb(97.7%,92.8%,90.0%);fill-opacity:1.0" transform="translate(694.677,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-29" style="fill:rgb(60.0%,78.6%,87.8%);fill-opacity:1.0" transform="translate(717.452,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-30" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(740.226,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-31" style="fill:rgb(99.2%,86.2%,78.5%);fill-opacity:1.0" transform="translate(763,343.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g></g><g class="toytree-Annotation-Markers" id="t6e745b8e35e4485b9f8c7d732a7a7b96" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.0%,91.4%,87.5%);fill-opacity:1.0" transform="translate(56.9999,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-1" style="fill:rgb(92.3%,94.7%,96.0%);fill-opacity:1.0" transform="translate(79.7741,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-2" style="fill:rgb(96.6%,70.4%,58.2%);fill-opacity:1.0" transform="translate(102.548,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-3" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0" transform="translate(125.323,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-4" style="fill:rgb(93.7%,95.3%,96.3%);fill-opacity:1.0" transform="translate(148.097,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-5" style="fill:rgb(9.9%,34.0%,59.2%);fill-opacity:1.0" transform="translate(170.871,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-6" style="fill:rgb(88.0%,47.1%,37.5%);fill-opacity:1.0" transform="translate(193.645,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-7" style="fill:rgb(83.2%,90.4%,94.4%);fill-opacity:1.0" transform="translate(216.419,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-8" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(239.194,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-9" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0" transform="translate(261.968,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-10" style="fill:rgb(65.9%,81.6%,89.5%);fill-opacity:1.0" transform="translate(284.742,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-11" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0" transform="translate(307.516,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-12" style="fill:rgb(96.8%,71.5%,59.7%);fill-opacity:1.0" transform="translate(330.29,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-13" style="fill:rgb(74.2%,85.9%,91.9%);fill-opacity:1.0" transform="translate(353.065,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-14" style="fill:rgb(86.3%,91.9%,94.9%);fill-opacity:1.0" transform="translate(375.839,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-15" style="fill:rgb(97.9%,92.2%,89.0%);fill-opacity:1.0" transform="translate(398.613,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-16" style="fill:rgb(73.1%,85.3%,91.6%);fill-opacity:1.0" transform="translate(421.387,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-17" style="fill:rgb(82.3%,90.0%,94.2%);fill-opacity:1.0" transform="translate(444.161,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-18" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0" transform="translate(466.935,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-19" style="fill:rgb(17.9%,46.5%,70.8%);fill-opacity:1.0" transform="translate(489.71,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-20" style="fill:rgb(97.4%,75.1%,64.3%);fill-opacity:1.0" transform="translate(512.484,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-21" style="fill:rgb(68.2%,82.8%,90.2%);fill-opacity:1.0" transform="translate(535.258,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-22" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0" transform="translate(558.032,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-23" style="fill:rgb(90.9%,94.1%,95.8%);fill-opacity:1.0" transform="translate(580.806,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-24" style="fill:rgb(80.6%,89.1%,93.7%);fill-opacity:1.0" transform="translate(603.581,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-25" style="fill:rgb(97.1%,73.4%,62.1%);fill-opacity:1.0" transform="translate(626.355,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-26" style="fill:rgb(95.8%,65.1%,51.5%);fill-opacity:1.0" transform="translate(649.129,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-27" style="fill:rgb(98.3%,90.1%,85.3%);fill-opacity:1.0" transform="translate(671.903,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-28" style="fill:rgb(99.2%,85.5%,77.5%);fill-opacity:1.0" transform="translate(694.677,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-29" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0" transform="translate(717.452,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-30" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(740.226,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g><g id="Mark-31" style="fill:rgb(94.1%,61.1%,48.2%);fill-opacity:1.0" transform="translate(763,363.088)"><rect x="-5.5" y="-5.5" width="11" height="11"></rect></g></g></g><g transform="translate(410.0,42.0)"><text x="-189.462" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor x near tips; response y below (separate scales)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfa388b06d7444e10843358a856931a8f";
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
        })(modules["toyplot.coordinates.Axis"],"ta2e3fc01256f4a609dcd037c88ed5fa2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.018006744384763, "min": -0.7562832641601567}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 320.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
canvas = toyplot.Canvas(width=620, height=340)
axes = canvas.cartesian(xlabel='Predictor x', ylabel='Response y', label='Observed species before fitting')
axes.scatterplot(data.x, data.y, color='#3288bd', size=7)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t129f6dcb798c498d92e4c78356292337" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="620.0px" height="340.0px" viewBox="0 0 620.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb1c7d8b048bf494ab99105abb339cf4f"><g class="toyplot-coordinates-Cartesian" id="ta151875331bf49cdbcc1fada766eaab3"><clipPath id="t259c3abdd69a47fcbfcdf8d6a154b670"><rect x="40.0" y="40.0" width="540.0" height="260.0"></rect></clipPath><g clip-path="url(#t259c3abdd69a47fcbfcdf8d6a154b670)"><g class="toyplot-mark-Point" id="t5ddff285fbe9400da8f364ba17b6b5ca"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(356.84275883689264, 175.2807102730536)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(340.76069964014084, 191.5904090067332)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(261.5541823994971, 150.32803488728965)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(330.67901820027515, 176.87257098051023)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(197.79470987600735, 189.72345904411733)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(77.64572819487209, 271.9723276153491)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(435.2775673580689, 131.80323010861804)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(312.74731807064467, 203.86027927770022)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.4989080071407, 286.5079139182398)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(156.20200848273709, 190.15976546893404)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(200.99398484447647, 218.7565785701074)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.97876693610607, 175.71881908133412)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(399.43402340368493, 151.4686090928032)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(295.5221693245103, 211.96238059098485)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.01653750199188, 199.6976238604462)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(311.80421873024653, 176.8848767095526)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.50803252256594, 212.87113345157275)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.80056981762453, 205.16523073057851)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.2381471940306, 210.55790078114123)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(141.12665007094517, 258.79425167631183)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(394.97245167978053, 154.87904790407677)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.5397531434112, 216.8993977957121)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.21708934852643, 165.511943050206)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(202.9073627099723, 193.4362901788112)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.60947809274995, 206.6870441516252)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(228.09889201715282, 153.21187329044022)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.23559113520656, 145.34587732817587)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(388.3849969377893, 172.9902551893998)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(319.4826242987259, 164.79266793519906)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(207.6905950869904, 212.18554705593368)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(549.2325981162487, 84.26214917802938)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(349.72673034275783, 142.2337931629759)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="ta57867b0f5b249148ba780a5bb604944" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="3.337710426885651" y1="0" x2="499.2261167070439" y2="0" style=""></line><g><g transform="translate(10.103837338558996,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(112.08306987084718,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(214.06230240313536,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(316.04153493542356,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(418.02076746771183,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(520.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(260.0,22)"><text x="-31.344000000000005" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor x</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tf6c7e169f4c04c87a56b3ac3285a7c06" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.9561015012011214" y1="0" x2="205.6602044407058" y2="0" style=""></line><g><g transform="translate(11.988359200161348,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(87.99223946677424,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(163.99611973338713,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(240.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(120.0,-22)"><text x="-33.678000000000004" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Response y</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(310.0,42.0)"><text x="-104.64299999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed species before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t129f6dcb798c498d92e4c78356292337";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tb1c7d8b048bf494ab99105abb339cf4f";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5ddff285fbe9400da8f364ba17b6b5ca","data","point",["x", "y0"],[[0.9091452127202385, 0.7513966404579656, -0.02553838109090594, 0.6525056443681696, -0.6509536737300202, -1.8294924470976193, 1.6785105600620331, 0.4766139840355337, -2.066348086209916, -1.0589355858128093, -0.6195720544749211, 0.34155856252382527, 1.3269220094636065, 0.30765287100488425, -0.4329802451926226, 0.46736314291940656, -0.2221706334507355, 0.18286697545806377, -0.66622196355003, -1.2068094517591883, 1.2831585485236168, -0.31994927116963606, 0.11828975734121142, -0.6008037722053742, -0.5448718452361216, -0.35370060384285784, 0.6579650562986378, 1.2185423468495589, 0.542680457752009, -0.5538851488473853, 2.796293002240641, 0.8393442424965899], [0.6958364110197492, 0.2656830970290587, 1.3539402905203306, 0.6538525479266781, 0.31492218639467967, -1.8543161279121891, 1.842514990561917, -0.05792345423073553, -2.2376788571129818, 0.30341500544579025, -0.4507996570016798, 0.6842816938635561, 1.3238586941422923, -0.27160892979386553, 0.05186275653694311, 0.6535279956332797, -0.29557645126458476, -0.09234034943024233, -0.23456706565509483, -1.5067564868814092, 1.2339115050012441, -0.40181822099659636, 0.9534786681286567, 0.21699967764972267, -0.13247677972413552, 1.277881703149418, 1.485340117081876, 0.7562450587126682, 0.9724488882071168, -0.27749474019642756, 3.096367305489296, 1.567418476648037]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta57867b0f5b249148ba780a5bb604944",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -2.099077401228333}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 520.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf6c7e169f4c04c87a56b3ac3285a7c06",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.0, "min": -2.3154670303175986}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Main demonstration: estimate the relationship

The formula includes an intercept by default. We supplied a generating intercept of 0.3 and slope of 0.8: a one-unit increase in `x` increases the expected response by 0.8 response units. The residual variance is 0.5 on the normalized tree, with covariance lambda 0.6. None of these values is guaranteed to be recovered exactly from 32 species.

Omitting `lambda_` asks the fitter to estimate it. Supplying a number fixes it, which is useful for a prespecified hypothesis or a comparison with an independent implementation. Here we reverse the data rows intentionally: labeled rows still match their species.


```python
fit = tree.pcm.pgls('y ~ x', data=data.iloc[::-1])
fit
```




<div style='font-family:sans-serif;line-height:1.3;'><div style='font-weight:600;margin-bottom:4px;'>PCMPGLSResult</div><table style='border-collapse:collapse;margin-bottom:6px;'><tr><th style='text-align:left;padding:2px 8px 2px 0;'>response</th><td style='text-align:left;padding:2px 0;'>y</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>nobs</th><td style='text-align:left;padding:2px 0;'>32</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>k_params</th><td style='text-align:left;padding:2px 0;'>2</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda</th><td style='text-align:left;padding:2px 0;'>0.43655</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_optimized</th><td style='text-align:left;padding:2px 0;'>True</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>lambda_bounds</th><td style='text-align:left;padding:2px 0;'>(0, 1.11111)</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>log_likelihood</th><td style='text-align:left;padding:2px 0;'>-26.3985</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>sigma2</th><td style='text-align:left;padding:2px 0;'>0.353172</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>R_squared</th><td style='text-align:left;padding:2px 0;'>0.724786</td></tr><tr><th style='text-align:left;padding:2px 8px 2px 0;'>converged</th><td style='text-align:left;padding:2px 0;'>True</td></tr></table><table class="dataframe toytree-pgls-coef">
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
</table><div style='margin-top:6px;'><strong>optimizer_message:</strong> Solution found.</div></div>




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




    converged                             True
    lambda                            0.414236
    lambda_bounds    (0.0, 1.1111111111111112)
    sigma2                            0.315265
    message                    Solution found.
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



For prediction at internal nodes, see [ancestral reconstruction](pcm-ancestral-state-reconstruction.md). A regression with internal predictors requires information about those predictors as well as the response. For counts, binary observations, or bounded proportions, read the family assumptions and current estimator limitations in [PGLM](pcm-pglm.md) before choosing a different response model.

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
