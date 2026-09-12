<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic generalized linear models

Not every comparative response is well described by a Gaussian distribution. Species may differ in a count, the presence of a character, or a proportion bounded between zero and one. A **generalized linear model** separates a response distribution from a link function relating its expected value to predictors. A phylogenetic extension also accounts for relationships among species.

Here we simulate a count response, inspect it on the tree, and use the Poisson/log path to explain coefficients and fitting diagnostics. Smaller examples show why dispersion and response boundaries matter. The family choices and the current approximation should guide whether this implementation is suitable for an analysis.

ToyTree PGLM uses a pruning-based iteratively reweighted least squares (**IRLS**) approximation. Its observation-family objective is not the integrated likelihood of the latent Gaussian model used by the simulator. The binomial/Poisson bias adjustment draws on [Firth (1993)](#references), but its extension under phylogenetic dependence is approximate. Consequently, numerical checks alone do not establish accurate biological-model recovery or calibrated intervals.

The pruning calculations are informed by [Ho and Ané (2014)](#references). Their algorithmic framework explains how tree structure can avoid some dense matrix calculations; it does not imply that every approximation or response-family path here reproduces an estimator from that paper.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
from IPython.display import display

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a latent regression

The simulator draws a latent phylogenetic predictor, applies the inverse link, then samples the response. The latent covariance uses a tree normalized to root height one.


```python
tree = toytree.rtree.unittree(24, seed=40)
data = pd.DataFrame({'x': np.random.default_rng(41).normal(size=tree.ntips)}, index=tree.get_tip_labels())
data['y'] = tree.pcm.simulate_pglm_trait('y ~ x', betas={'Intercept': 0.3, 'x': 0.8}, family='poisson', link='log', lambda_=0.5, sigma2=0.3, data=data, seed=42)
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
      <td>-1.231665</td>
      <td>1</td>
    </tr>
    <tr>
      <th>r1</th>
      <td>0.267119</td>
      <td>0</td>
    </tr>
    <tr>
      <th>r2</th>
      <td>-0.006926</td>
      <td>0</td>
    </tr>
    <tr>
      <th>r3</th>
      <td>0.501535</td>
      <td>4</td>
    </tr>
    <tr>
      <th>r4</th>
      <td>-1.326728</td>
      <td>1</td>
    </tr>
  </tbody>
</table>
</div>



The predictor is centered around zero. We simulated an intercept of 0.3 and slope of 0.8 on the **log scale**, with latent phylogenetic variance 0.3 and covariance lambda 0.5. Conditional on the latent predictor, a one-unit increase in `x` multiplies the expected count by `exp(0.8)`, about 2.23. The latent noise introduces additional variation among species before counts are sampled.

Before fitting, the tree shows observed counts as bars and predictor values as a color strip. The scatter plot helps us see whether a positive relationship is plausible and whether a few large observations dominate it. Zeros are valid Poisson outcomes, unlike the endpoints of a continuous Beta response.


```python
tree.set_node_data('x', data.x, inplace=True)
tree.set_node_data('y', data.y, inplace=True)
canvas, axes, mark = tree.draw(width=820, height=470, layout='d', tip_labels=False,
    scale_bar=True, label='Predictor x in colors; observed counts in bars')
tree.annotate.add_tip_markers(axes, marker='s', size=12, color=('x', 'BlueRed'), yshift=15)
tree.annotate.add_tip_bars(axes, data='y', color='#3288bd', offset=35, depth=100)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="tee8936dc6c4d4c87ad8f3ccf040a24b8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="470.0px" viewBox="0 0 820.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t281fe348dfaa4868ae6aae4d1f5b7c46"><g class="toyplot-coordinates-Cartesian" id="t1ab48baa623c4f15907b4f2c0934687f"><clipPath id="t14fce8a5a08444e8a7911e1d5c9d4ceb"><rect x="46.10084033613445" y="50.0" width="720.0" height="370.0"></rect></clipPath><g clip-path="url(#t14fce8a5a08444e8a7911e1d5c9d4ceb)"></g><g class="toyplot-coordinates-Axis" id="ted8a1591b9f341d5952d26b4b6f115f1" transform="translate(46.10084033613445,420.0)rotate(-90.0)"><line x1="134.78925131797217" y1="0" x2="369.0015611013484" y2="0" style=""></line><g><line x1="134.78925131797217" y1="0" x2="134.78925131797217" y2="5.0" style=""></line><line x1="251.8954062096603" y1="0" x2="251.8954062096603" y2="5.0" style=""></line><line x1="369.0015611013484" y1="0" x2="369.0015611013484" y2="5.0" style=""></line></g><g><g transform="translate(134.78925131797217,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(251.8954062096603,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(369.0015611013484,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t91c4e78fb4e244ecb9411bf9f3e552ac"><clipPath id="t108d062024b1490ca8fd8201a3ffc14c"><rect x="35.0" y="35.0" width="750.0" height="400.0"></rect></clipPath><g clip-path="url(#t108d062024b1490ca8fd8201a3ffc14c)"><g class="toytree-Annotation-TipBars" id="t6386f75a47fb47beac743d6927f7fdc3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 50 320.21075 L 74.201681 320.21075 L 74.201681 330.21075 L 50 330.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 1</title></path><path id="TipBar-1" d="M 80.252101 320.21075 L 104.45378 320.21075 L 104.45378 320.21075 L 80.252101 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 0</title></path><path id="TipBar-2" d="M 110.5042 320.21075 L 134.70588 320.21075 L 134.70588 320.21075 L 110.5042 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 0</title></path><path id="TipBar-3" d="M 140.7563 320.21075 L 164.95798 320.21075 L 164.95798 360.21075 L 140.7563 360.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 4</title></path><path id="TipBar-4" d="M 171.0084 320.21075 L 195.21008 320.21075 L 195.21008 330.21075 L 171.0084 330.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 1</title></path><path id="TipBar-5" d="M 201.2605 320.21075 L 225.46218 320.21075 L 225.46218 380.21075 L 201.2605 380.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 6</title></path><path id="TipBar-6" d="M 231.51261 320.21075 L 255.71429 320.21075 L 255.71429 340.21075 L 231.51261 340.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 2</title></path><path id="TipBar-7" d="M 261.76471 320.21075 L 285.96639 320.21075 L 285.96639 320.21075 L 261.76471 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 0</title></path><path id="TipBar-8" d="M 292.01681 320.21075 L 316.21849 320.21075 L 316.21849 320.21075 L 292.01681 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 0</title></path><path id="TipBar-9" d="M 322.26891 320.21075 L 346.47059 320.21075 L 346.47059 320.21075 L 322.26891 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 0</title></path><path id="TipBar-10" d="M 352.52101 320.21075 L 376.72269 320.21075 L 376.72269 330.21075 L 352.52101 330.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 1</title></path><path id="TipBar-11" d="M 382.77311 320.21075 L 406.97479 320.21075 L 406.97479 340.21075 L 382.77311 340.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 2</title></path><path id="TipBar-12" d="M 413.02521 320.21075 L 437.22689 320.21075 L 437.22689 360.21075 L 413.02521 360.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 4</title></path><path id="TipBar-13" d="M 443.27731 320.21075 L 467.47899 320.21075 L 467.47899 330.21075 L 443.27731 330.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 1</title></path><path id="TipBar-14" d="M 473.52941 320.21075 L 497.73109 320.21075 L 497.73109 320.21075 L 473.52941 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 0</title></path><path id="TipBar-15" d="M 503.78151 320.21075 L 527.98319 320.21075 L 527.98319 420.21075 L 503.78151 420.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 10</title></path><path id="TipBar-16" d="M 534.03361 320.21075 L 558.23529 320.21075 L 558.23529 340.21075 L 534.03361 340.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 2</title></path><path id="TipBar-17" d="M 564.28571 320.21075 L 588.48739 320.21075 L 588.48739 320.21075 L 564.28571 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 0</title></path><path id="TipBar-18" d="M 594.53782 320.21075 L 618.7395 320.21075 L 618.7395 340.21075 L 594.53782 340.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 2</title></path><path id="TipBar-19" d="M 624.78992 320.21075 L 648.9916 320.21075 L 648.9916 330.21075 L 624.78992 330.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 1</title></path><path id="TipBar-20" d="M 655.04202 320.21075 L 679.2437 320.21075 L 679.2437 330.21075 L 655.04202 330.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 1</title></path><path id="TipBar-21" d="M 685.29412 320.21075 L 709.4958 320.21075 L 709.4958 320.21075 L 685.29412 320.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 0</title></path><path id="TipBar-22" d="M 715.54622 320.21075 L 739.7479 320.21075 L 739.7479 350.21075 L 715.54622 350.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 3</title></path><path id="TipBar-23" d="M 745.79832 320.21075 L 770 320.21075 L 770 360.21075 L 745.79832 360.21075 Z" style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 4</title></path></g><g class="toytree-mark-Toytree" id="tf01c54290b1446dc95dab842a5824ad9"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 77.2 184.8 L 62.1 184.8 L 62.1 285.2" id="24,0" style=""></path><path d="M 77.2 184.8 L 92.4 184.8 L 92.4 285.2" id="24,1" style=""></path><path d="M 137.7 184.8 L 122.6 184.8 L 122.6 285.2" id="25,2" style=""></path><path d="M 137.7 184.8 L 152.9 184.8 L 152.9 285.2" id="25,3" style=""></path><path d="M 198.2 151.4 L 183.1 151.4 L 183.1 285.2" id="27,4" style=""></path><path d="M 198.2 151.4 L 213.4 151.4 L 213.4 285.2" id="27,5" style=""></path><path d="M 198.2 84.5 L 243.6 84.5 L 243.6 285.2" id="29,6" style=""></path><path d="M 389.7 84.5 L 273.9 84.5 L 273.9 285.2" id="45,7" style=""></path><path d="M 330.6 184.8 L 304.1 184.8 L 304.1 285.2" id="32,8" style=""></path><path d="M 357.1 218.3 L 334.4 218.3 L 334.4 285.2" id="31,9" style=""></path><path d="M 379.7 251.8 L 364.6 251.8 L 364.6 285.2" id="30,10" style=""></path><path d="M 379.7 251.8 L 394.9 251.8 L 394.9 285.2" id="30,11" style=""></path><path d="M 447.8 184.8 L 425.1 184.8 L 425.1 285.2" id="34,12" style=""></path><path d="M 470.5 218.3 L 455.4 218.3 L 455.4 285.2" id="33,13" style=""></path><path d="M 470.5 218.3 L 485.6 218.3 L 485.6 285.2" id="33,14" style=""></path><path d="M 549.9 184.8 L 515.9 184.8 L 515.9 285.2" id="38,15" style=""></path><path d="M 561.3 251.8 L 546.1 251.8 L 546.1 285.2" id="36,16" style=""></path><path d="M 561.3 251.8 L 576.4 251.8 L 576.4 285.2" id="36,17" style=""></path><path d="M 583.9 218.3 L 606.6 218.3 L 606.6 285.2" id="37,18" style=""></path><path d="M 652.0 218.3 L 636.9 218.3 L 636.9 285.2" id="39,19" style=""></path><path d="M 652.0 218.3 L 667.1 218.3 L 667.1 285.2" id="39,20" style=""></path><path d="M 712.5 251.8 L 697.4 251.8 L 697.4 285.2" id="40,21" style=""></path><path d="M 712.5 251.8 L 727.6 251.8 L 727.6 285.2" id="40,22" style=""></path><path d="M 735.2 218.3 L 757.9 218.3 L 757.9 285.2" id="41,23" style=""></path><path d="M 107.5 151.4 L 77.2 151.4 L 77.2 184.8" id="26,24" style=""></path><path d="M 107.5 151.4 L 137.7 151.4 L 137.7 184.8" id="26,25" style=""></path><path d="M 152.9 117.9 L 107.5 117.9 L 107.5 151.4" id="28,26" style=""></path><path d="M 152.9 117.9 L 198.2 117.9 L 198.2 151.4" id="28,27" style=""></path><path d="M 198.2 84.5 L 152.9 84.5 L 152.9 117.9" id="29,28" style=""></path><path d="M 294.0 51.0 L 198.2 51.0 L 198.2 84.5" id="46,29" style=""></path><path d="M 357.1 218.3 L 379.7 218.3 L 379.7 251.8" id="31,30" style=""></path><path d="M 330.6 184.8 L 357.1 184.8 L 357.1 218.3" id="32,31" style=""></path><path d="M 389.2 151.4 L 330.6 151.4 L 330.6 184.8" id="35,32" style=""></path><path d="M 447.8 184.8 L 470.5 184.8 L 470.5 218.3" id="34,33" style=""></path><path d="M 389.2 151.4 L 447.8 151.4 L 447.8 184.8" id="35,34" style=""></path><path d="M 505.5 117.9 L 389.2 117.9 L 389.2 151.4" id="44,35" style=""></path><path d="M 583.9 218.3 L 561.3 218.3 L 561.3 251.8" id="37,36" style=""></path><path d="M 549.9 184.8 L 583.9 184.8 L 583.9 218.3" id="38,37" style=""></path><path d="M 621.8 151.4 L 549.9 151.4 L 549.9 184.8" id="43,38" style=""></path><path d="M 693.6 184.8 L 652.0 184.8 L 652.0 218.3" id="42,39" style=""></path><path d="M 735.2 218.3 L 712.5 218.3 L 712.5 251.8" id="41,40" style=""></path><path d="M 693.6 184.8 L 735.2 184.8 L 735.2 218.3" id="42,41" style=""></path><path d="M 621.8 151.4 L 693.6 151.4 L 693.6 184.8" id="43,42" style=""></path><path d="M 505.5 117.9 L 621.8 117.9 L 621.8 151.4" id="44,43" style=""></path><path d="M 389.7 84.5 L 505.5 84.5 L 505.5 117.9" id="45,44" style=""></path><path d="M 294.0 51.0 L 389.7 51.0 L 389.7 84.5" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-Annotation-Markers" id="tcc1ef4b4bf5543f798b0dd93933a3b42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(6.2%,27.0%,49.4%);fill-opacity:1.0" transform="translate(62.1008,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-1" style="fill:rgb(96.0%,96.5%,96.7%);fill-opacity:1.0" transform="translate(92.3529,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-2" style="fill:rgb(83.6%,90.6%,94.4%);fill-opacity:1.0" transform="translate(122.605,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-3" style="fill:rgb(98.4%,89.7%,84.5%);fill-opacity:1.0" transform="translate(152.857,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-4" style="fill:rgb(3.0%,20.9%,40.9%);fill-opacity:1.0" transform="translate(183.109,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-5" style="fill:rgb(89.8%,51.2%,40.6%);fill-opacity:1.0" transform="translate(213.361,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-6" style="fill:rgb(88.2%,92.7%,95.3%);fill-opacity:1.0" transform="translate(243.613,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-7" style="fill:rgb(8.2%,30.9%,54.8%);fill-opacity:1.0" transform="translate(273.866,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-8" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0" transform="translate(304.118,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-9" style="fill:rgb(3.7%,22.2%,42.7%);fill-opacity:1.0" transform="translate(334.37,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-10" style="fill:rgb(25.6%,56.7%,76.0%);fill-opacity:1.0" transform="translate(364.622,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-11" style="fill:rgb(87.0%,44.8%,35.7%);fill-opacity:1.0" transform="translate(394.874,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-12" style="fill:rgb(96.2%,67.8%,55.0%);fill-opacity:1.0" transform="translate(425.126,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-13" style="fill:rgb(41.0%,67.0%,81.5%);fill-opacity:1.0" transform="translate(455.378,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-14" style="fill:rgb(40.8%,66.8%,81.4%);fill-opacity:1.0" transform="translate(485.63,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-15" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0" transform="translate(515.882,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-16" style="fill:rgb(96.1%,67.3%,54.3%);fill-opacity:1.0" transform="translate(546.134,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-17" style="fill:rgb(22.1%,52.1%,73.7%);fill-opacity:1.0" transform="translate(576.387,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-18" style="fill:rgb(74.0%,85.7%,91.8%);fill-opacity:1.0" transform="translate(606.639,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-19" style="fill:rgb(51.8%,73.8%,85.2%);fill-opacity:1.0" transform="translate(636.891,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-20" style="fill:rgb(90.8%,94.0%,95.7%);fill-opacity:1.0" transform="translate(667.143,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-21" style="fill:rgb(96.4%,68.8%,56.3%);fill-opacity:1.0" transform="translate(697.395,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-22" style="fill:rgb(64.5%,81.0%,89.1%);fill-opacity:1.0" transform="translate(727.647,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g><g id="Mark-23" style="fill:rgb(97.5%,94.1%,92.1%);fill-opacity:1.0" transform="translate(757.899,300.211)"><rect x="-6.0" y="-6.0" width="12" height="12"></rect></g></g></g><g transform="translate(410.0,42.0)"><text x="-152.88" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor x in colors; observed counts in bars</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t281fe348dfaa4868ae6aae4d1f5b7c46";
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
        })(modules["toyplot.coordinates.Axis"],"ted8a1591b9f341d5952d26b4b6f115f1",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0042629650831552, "min": -0.5755002862259427}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 370.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
canvas = toyplot.Canvas(width=620, height=340)
axes = canvas.cartesian(xlabel='Predictor x', ylabel='Observed count y',
                        label='Count response before fitting')
axes.scatterplot(data.x, data.y, size=8, color='#3288bd')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t3f7cee6d918e47cea07f6de398774238" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="620.0px" height="340.0px" viewBox="0 0 620.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0a8ed9f684a545ec81598b27c9c83fb3"><g class="toyplot-coordinates-Cartesian" id="td19b8731a6d24d22bf0f1d66279a09d4"><clipPath id="t7ad87dffddbd4745827903c8846f48ae"><rect x="40.0" y="40.0" width="540.0" height="260.0"></rect></clipPath><g clip-path="url(#t7ad87dffddbd4745827903c8846f48ae)"><g class="toyplot-mark-Point" id="t2f70bb05ae22449bb5384d9b692c8275"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(73.33967834224003, 262.9032258064516)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(303.68116153803953, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(261.5643844085721, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(339.70757505499046, 193.22580645161287)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(58.72981578609562, 262.9032258064516)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(432.8768286305418, 146.77419354838707)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(277.0376035311565, 239.67741935483872)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(82.69096862780304, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.88685992871795, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(61.82877313443727, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(152.34170527582006, 262.9032258064516)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(444.8417418845702, 239.67741935483872)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(400.10577191933095, 193.22580645161287)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(179.0165226123447, 262.9032258064516)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(178.62614484468088, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(559.1786506620498, 53.87096774193548)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(401.3744232212012, 239.67741935483872)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(139.15927845505126, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(239.62025890007843, 239.67741935483872)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(196.49921647835515, 262.9032258064516)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(285.9185673319634, 262.9032258064516)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(397.741490196927, 286.1290322580645)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.38197189398136, 216.45161290322582)"><circle r="4.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(319.38200046685876, 193.22580645161287)"><circle r="4.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="taed831210af84446ae8ec2b1ca9c5a97" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="3.886859928717951" y1="0" x2="509.1786506620497" y2="0" style=""></line><g><g transform="translate(58.94324464159132,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(212.6288297610609,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(366.3144148805304,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(520.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(260.0,22)"><text x="-31.344000000000005" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor x</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t18f5311a1ef54c27981c679d139801d4" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.870967741935484" y1="0" x2="236.1290322580645" y2="0" style=""></line><g><g transform="translate(3.870967741935484,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(120.00000000000003,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(236.1290322580645,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g></g><g transform="translate(120.0,-22)"><text x="-50.68200000000001" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed count y</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(310.0,42.0)"><text x="-98.007" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Count response before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t3f7cee6d918e47cea07f6de398774238";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t0a8ed9f684a545ec81598b27c9c83fb3";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2f70bb05ae22449bb5384d9b692c8275","data","point",["x", "y0"],[[-1.2316649689147774, 0.2671189477208684, -0.006926123563646536, 0.5015352951547885, -1.3267282928093849, 1.107768166657506, 0.0937548811679036, -1.1708180763562224, -1.3582403949601034, -1.3065640246645707, -0.7176152818724516, 1.1856213579293313, 0.8945337459684365, -0.5440478173910653, -0.5465879239818061, 1.9295877402585404, 0.9027885949894684, -0.8033905796046447, -0.14971196448317786, -0.43029158025002134, 0.15154145753356082, 0.8791498586600328, -0.27489147947244597, 0.36928102698558257], [1.0, 0.0, 0.0, 4.0, 1.0, 6.0, 2.0, 0.0, 0.0, 0.0, 1.0, 2.0, 4.0, 1.0, 0.0, 10.0, 2.0, 0.0, 2.0, 1.0, 1.0, 0.0, 3.0, 4.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"taed831210af84446ae8ec2b1ca9c5a97",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.3835313806156315}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 520.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t18f5311a1ef54c27981c679d139801d4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 10.166666666666666, "min": -0.16666666666666666}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit the count response and interpret the coefficients

The formula `y ~ x` includes an intercept. `family='poisson'` specifies nonnegative integer observations, and `link='log'` ensures positive fitted means. Fixing `lambda_=0.5` lets us focus on the regression calculation; omitting it also asks the fitter to optimize covariance lambda. That adds estimation uncertainty and can expose weak identification, particularly with small datasets.

The result contains coefficient estimates and standard errors on the link scale. Inspect its convergence fields before interpreting them. A finite returned coefficient is not, by itself, evidence that the IRLS updates found a satisfactory solution.


```python
fit = tree.pcm.pglm('y ~ x', data=data, family='poisson', link='log', lambda_=0.5)
pd.DataFrame({'coefficient': fit.params, 'standard_error': fit.bse})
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
      <td>0.373460</td>
      <td>0.305488</td>
    </tr>
    <tr>
      <th>x</th>
      <td>0.896421</td>
      <td>0.170840</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.Series({'converged': fit.converged, 'iterations': fit.irls_iterations, 'message': fit.optimizer_message, 'observation_loglik': fit.log_likelihood, 'penalized_objective': fit.penalized_log_likelihood})
```




    converged                                                          False
    iterations                                                             4
    message                IRLS stalled: no improving step; approximate s...
    observation_loglik                                            -35.969894
    penalized_objective                                           -32.654247
    dtype: object




```python
pd.Series({'estimated_count_ratio_per_unit_x': np.exp(fit.params['x']),
           'generating_conditional_count_ratio': np.exp(0.8),
           'estimated_mean_at_x_zero': np.exp(fit.params['Intercept'])})
```




    estimated_count_ratio_per_unit_x      2.450815
    generating_conditional_count_ratio    2.225541
    estimated_mean_at_x_zero              1.452752
    dtype: float64




```python
x_grid = np.linspace(data.x.min(), data.x.max(), 100)
working_mean = np.exp(fit.params['Intercept'] + fit.params['x'] * x_grid)
canvas = toyplot.Canvas(width=650, height=350)
axes = canvas.cartesian(xlabel='Predictor x', ylabel='Count / fitted working mean',
                        label=f'Returned mean curve; converged = {fit.converged}')
axes.scatterplot(data.x, data.y, color='#3288bd', size=7)
axes.plot(x_grid, working_mean, color='#d53e4f')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t73b87e4af91e482fac0e8811ecba2d9a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="350.0px" viewBox="0 0 650.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5450859e5c7743be9a8733abd3719bc2"><g class="toyplot-coordinates-Cartesian" id="tcaecfce094e640cfb1b4c0a9d606cb17"><clipPath id="t6f22c63f09a944a9947ed42cbb205d53"><rect x="40.0" y="40.0" width="570.0" height="270.0"></rect></clipPath><g clip-path="url(#t6f22c63f09a944a9947ed42cbb205d53)"><g class="toyplot-mark-Point" id="t85b0e3bab4f243668723c9c749f0836f"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(74.00709415180818, 272.27626459143966)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(317.95246445869753, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(273.34828526164347, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(356.106585306965, 199.31906614785993)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(58.534378243480646, 272.27626459143966)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(454.77838228147897, 150.6809338521401)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(289.7353472720496, 247.95719844357978)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(83.91066835784805, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.40539911381314, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(61.81635892458901, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(157.67495305382323, 272.27626459143966)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(467.449939110705, 247.95719844357978)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(420.0718784687512, 199.31906614785993)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(185.9251757351444, 272.27626459143966)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(185.51174239360694, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.5395455701632, 53.40466926070041)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(421.41545587101166, 247.95719844357978)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(143.7139767341459, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(250.10814740649235, 247.95719844357978)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(204.4403913616785, 272.27626459143966)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(299.14081767630296, 272.27626459143966)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(417.5679630980605, 296.59533073929964)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.73365392551028, 223.63813229571983)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(334.58058942116406, 199.31906614785993)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t0c6f0474ed634b34aff99cd8e06653ee"><g class="toyplot-Series"><path d="M 53.40539911381314 286.13943438964105 L 58.810794532564145 285.8234776720035 L 64.21618995131514 285.4979733609238 L 69.62158537006616 285.16263294681994 L 75.0269807888172 284.81715920191505 L 80.4323762075682 284.46124591679103 L 85.83777162631921 284.0945776289804 L 91.24316704507021 283.7168293433576 L 96.64856246382122 283.3276662440806 L 102.05395788257223 282.9267433978282 L 107.45935330132323 282.5137054480695 L 112.86474872007426 282.0881863000948 L 118.27014413882526 281.64980879652916 L 123.67553955757626 281.1981843830401 L 129.08093497632728 280.7329127639439 L 134.4863303950783 280.2535815474049 L 139.89172581382928 279.7597658799135 L 145.2971212325803 279.25102806971915 L 150.7025166513313 278.726917198883 L 156.10791207008234 278.18696872360914 L 161.51330748883336 277.63070406249756 L 166.91870290758436 277.0576301723553 L 172.32409832633536 276.4672391111894 L 177.7294937450864 275.85900758799414 L 183.13488916383739 275.2323964989342 L 188.54028458258838 274.5868504495118 L 193.94568000133938 273.92179726229483 L 199.35107542009044 273.2366474697692 L 204.7564708388414 272.53079379186653 L 210.16186625759244 271.803610597704 L 215.56726167634343 271.05445335105793 L 220.97265709509446 270.2826580390822 L 226.37805251384543 269.48754058376215 L 231.78344793259646 268.6683962355849 L 237.1888433513475 267.82449894888697 L 242.59423877009849 266.9551007383265 L 247.99963418884948 266.0594310159087 L 253.4050296076005 265.1366959079783 L 258.81042502635154 264.18607755157257 L 264.2158204451025 263.20673336951097 L 269.62121586385354 262.1977953235803 L 275.02661128260456 261.1583691451517 L 280.4320067013556 260.0875335425495 L 285.8374021201066 258.98433938446686 L 291.2427975388576 257.8478088587072 L 296.6481929576086 256.67693460550373 L 302.05358837635964 255.47067882464955 L 307.45898379511067 254.2279723556473 L 312.86437921386164 252.94771373006253 L 318.26977463261267 251.6287681952411 L 323.6751700513637 250.26996670852535 L 329.08056547011466 248.87010490107696 L 334.4859608888657 247.42794201038936 L 339.8913563076167 245.94219978054207 L 345.2967517263677 244.41156132922322 L 350.7021471451187 242.83466998051557 L 356.10754256386974 241.21012806241177 L 361.5129379826207 239.53649566799265 L 366.91833340137174 237.81228937917083 L 372.3237288201227 236.03598095186877 L 377.7291242388738 234.20599596146442 L 383.1345196576247 232.3207124073064 L 388.53991507637573 230.37845927505884 L 393.9453104951268 228.37751505560425 L 399.35070591387785 226.31610621918966 L 404.7561013326289 224.19240564346538 L 410.16149675137973 222.0045309940212 L 415.5668921701308 219.75054305598618 L 420.97228758888184 217.42844401521256 L 426.37768300763287 215.03617568752014 L 431.7830784263837 212.57161769443235 L 437.1884738451348 210.0325855837861 L 442.59386926388584 207.41682889355067 L 447.99926468263686 204.72202915713845 L 453.40466010138795 201.94579784844075 L 458.81005552013886 199.08567426476583 L 464.2154509388899 196.13912334580414 L 469.62084635764097 193.10353342668662 L 475.02624177639194 189.97621392314477 L 480.4316371951429 186.75439294672108 L 485.83703261389394 183.4352148479154 L 491.24242803264497 180.0157376850905 L 496.647823451396 176.4929306168924 L 502.053218870147 172.86367121587494 L 507.45861428889793 169.12474270094768 L 512.864009707649 165.272831086193 L 518.2694051264 161.30452224352717 L 523.674800545151 157.21629887659938 L 529.080195963902 153.0045374032494 L 534.485591382653 148.66550474375822 L 539.890986801404 144.1953550120458 L 545.296382220155 139.5901261068845 L 550.701777638906 134.84573620010397 L 556.107173057657 129.95798011867822 L 561.512568476408 124.92252561748461 L 566.9179638951591 119.73490953943475 L 572.3233593139101 114.39053385957052 L 577.7287547326611 108.8846616096215 L 583.1341501514121 103.21241267941011 L 588.5395455701632 97.36875949138275" style="stroke:rgb(83.5%,24.3%,31%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t2fad469ee3dc438b88607fc2f9b661af" transform="translate(50.0,300.0)translate(0,10.0)"><line x1="3.405399113813139" y1="0" x2="538.5395455701631" y2="0" style=""></line><g><g transform="translate(61.71339457429117,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(224.47559638286077,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(387.2377981914304,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(550.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(275.0,22)"><text x="-31.344000000000005" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictor x</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t705f849254164d28bc8b13e99cb703aa" transform="translate(50.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.404669260700389" y1="0" x2="246.59533073929958" y2="0" style=""></line><g><g transform="translate(3.404669260700389,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(124.99999999999997,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(246.59533073929958,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g></g><g transform="translate(125.0,-22)"><text x="-79.00800000000001" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Count / fitted working mean</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-137.13" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Returned mean curve; converged = False</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t73b87e4af91e482fac0e8811ecba2d9a";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t5450859e5c7743be9a8733abd3719bc2";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t85b0e3bab4f243668723c9c749f0836f","data","point",["x", "y0"],[[-1.2316649689147774, 0.2671189477208684, -0.006926123563646536, 0.5015352951547885, -1.3267282928093849, 1.107768166657506, 0.0937548811679036, -1.1708180763562224, -1.3582403949601034, -1.3065640246645707, -0.7176152818724516, 1.1856213579293313, 0.8945337459684365, -0.5440478173910653, -0.5465879239818061, 1.9295877402585404, 0.9027885949894684, -0.8033905796046447, -0.14971196448317786, -0.43029158025002134, 0.15154145753356082, 0.8791498586600328, -0.27489147947244597, 0.36928102698558257], [1.0, 0.0, 0.0, 4.0, 1.0, 6.0, 2.0, 0.0, 0.0, 0.0, 1.0, 2.0, 4.0, 1.0, 0.0, 10.0, 2.0, 0.0, 2.0, 1.0, 1.0, 0.0, 3.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0c6f0474ed634b34aff99cd8e06653ee","data","plot data",["x", "y0"],[[-1.3582403949601034, -1.3250300097558747, -1.291819624551646, -1.2586092393474173, -1.2253988541431884, -1.1921884689389597, -1.158978083734731, -1.1257676985305023, -1.0925573133262736, -1.059346928122045, -1.0261365429178162, -0.9929261577135874, -0.9597157725093587, -0.92650538730513, -0.8932950021009012, -0.8600846168966725, -0.8268742316924438, -0.7936638464882151, -0.7604534612839864, -0.7272430760797576, -0.6940326908755289, -0.6608223056713002, -0.6276119204670714, -0.5944015352628427, -0.561191150058614, -0.5279807648543853, -0.4947703796501566, -0.46155999444592777, -0.42834960924169907, -0.39513922403747037, -0.36192883883324156, -0.32871845362901286, -0.29550806842478416, -0.26229768322055547, -0.22908729801632677, -0.19587691281209807, -0.16266652760786937, -0.12945614240364045, -0.09624575719941175, -0.06303537199518305, -0.029824986790954355, 0.003385398413274343, 0.03659578361750304, 0.06980616882173174, 0.10301655402596066, 0.13622693923018936, 0.16943732443441806, 0.20264770963864676, 0.23585809484287545, 0.26906848004710415, 0.30227886525133285, 0.33548925045556155, 0.36869963565979025, 0.40191002086401917, 0.43512040606824787, 0.46833079127247657, 0.5015411764767053, 0.534751561680934, 0.5679619468851627, 0.6011723320893914, 0.6343827172936203, 0.6675931024978488, 0.7008034877020777, 0.7340138729063062, 0.7672242581105351, 0.800434643314764, 0.8336450285189925, 0.8668554137232214, 0.9000657989274499, 0.9332761841316788, 0.9664865693359073, 0.9996969545401362, 1.0329073397443647, 1.0661177249485936, 1.0993281101528225, 1.132538495357051, 1.16574888056128, 1.1989592657655084, 1.2321696509697373, 1.2653800361739658, 1.2985904213781947, 1.3318008065824236, 1.365011191786652, 1.398221576990881, 1.4314319621951095, 1.4646423473993384, 1.4978527326035669, 1.5310631178077958, 1.5642735030120247, 1.5974838882162532, 1.6306942734204821, 1.6639046586247106, 1.6971150438289395, 1.730325429033168, 1.763535814237397, 1.7967461994416254, 1.8299565846458543, 1.8631669698500832, 1.8963773550543117, 1.9295877402585404], [0.4299464578979608, 0.44293859812721503, 0.45632333539881237, 0.4701125332267647, 0.4843184136172521, 0.4989535679015529, 0.5140309678963267, 0.5295639774011365, 0.5455663640434055, 0.5620523114813037, 0.5790364319753831, 0.5965337793401023, 0.6145598622867212, 0.6331306581693917, 0.652262627146629, 0.6719727267707128, 0.692278427017955, 0.7131977257731488, 0.7347491647819313, 0.7569518460851923, 0.7798254489500999, 0.8033902473127494, 0.8276671277478935, 0.852677607981683, 0.8784438559638266, 0.904988709516074, 0.9323356965744373, 0.9605090560430931, 0.9895337592784484, 1.0194355322224131, 1.050240878204497, 1.0819771014329398, 1.1146723311957, 1.1483555467927484, 1.183056603221766, 1.2188062576400152, 1.2556361966258358, 1.2935790642639315, 1.3326684910793356, 1.372939123845708, 1.4144266562943792, 1.457167860751361, 1.5012006207303654, 1.5465639645107236, 1.5932980997299595, 1.6414444490216864, 1.6910456867304104, 1.7421457767357835, 1.794790011419829, 1.8490250518116849, 1.9048989689454385, 1.962461286467716, 2.02176302453279, 2.082856745024111, 2.145796598142342, 2.2106383704011994, 2.2774395340736278, 2.346259298132143, 2.4171586607284943, 2.4902004632591574, 2.5654494460645827, 2.6429723058115604, 2.7228377546095808, 2.805116580913554, 2.889881712266921, 2.977208279940704, 3.067173685525848, 3.159857669537848, 3.2553423820944594, 3.353712455729172, 3.4550550804049416, 3.5594600807947154, 3.6670199958971974, 3.7778301610584673, 3.8919887924721177, 4.00959707423283, 4.130759248020534, 4.255582705494647, 4.384178083480288, 4.516659362030831, 4.65314396545372, 4.79375286638908, 4.938610693033385, 5.087845839603224, 5.241590580137033, 5.399981185735744, 5.563158045346165, 5.731265790194234, 5.904453421978385, 6.082874444936663, 6.266687001904678, 6.456054014484911, 6.6511433274517255, 6.852127857519953, 7.059185746609034, 7.272500519738444, 7.4922612476944614, 7.718662714612365, 7.951905590622657, 8.192196609714342]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2fad469ee3dc438b88607fc2f9b661af",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -1.3791629376387675}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t705f849254164d28bc8b13e99cb703aa",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 10.14, "min": -0.14}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The red curve is the returned fixed-effect working mean. It illustrates the link function; if the fit did not converge, it should not be presented as a validated fitted relationship. It also excludes the latent random effect used in simulation. In particular, integrating a log-linked Gaussian latent effect shifts the marginal mean, so simulator and fitter coefficients cannot automatically be compared as if both estimated the same exact marginal model.

## Understand the implemented paths

| Family | Link | Dispersion |
| --- | --- | --- |
| Binomial | logit | Bernoulli response |
| Poisson | log | variance equals mean |
| Negative binomial | log | `alpha`, variance `mu + alpha*mu**2` |
| Gamma | log | `dispersion`, variance `dispersion*mu**2` |
| Beta | logit | `phi`, variance `mu*(1-mu)/(1+phi)` |

Gamma inverse-link input is validated but fitting is not implemented. Beta boundary squeezing is optional and changes the modeled data. Missing formula rows are filtered; invalid responses and rank-deficient designs are rejected.

Choose a family from the support of the response and the conditional mean–variance relationship, not from which one produces the smallest reported objective. A Bernoulli response is coded 0/1. Gamma requires strictly positive continuous observations. Beta requires continuous proportions strictly between zero and one under its default policy; it is not the same observation model as successes out of a known number of trials.

### Smaller demonstration: overdispersion in counts

The negative-binomial parameter `alpha` permits variance greater than the mean. Larger alpha allows a quadratic contribution to the variance; the Poisson limit is approached as alpha tends to zero. Fix a known value in `family_params`, or follow the method’s documented dispersion optimization when it is unknown. The following comparison fixes alpha at 0.5 and uses the same observed counts, making the modeling choice explicit. It is a sensitivity example, not evidence that the generating process was negative binomial.


```python
nb_fit = tree.pcm.pglm('y ~ x', data=data, family='negative_binomial', link='log',
    lambda_=0.5, family_params={'alpha': 0.5})
pd.DataFrame({'Poisson': {'slope': fit.params['x'], 'slope_SE': fit.bse['x'], 'converged': fit.converged},
              'negative binomial, alpha=0.5': {'slope': nb_fit.params['x'],
                  'slope_SE': nb_fit.bse['x'], 'converged': nb_fit.converged}}).T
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
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Poisson</th>
      <td>0.896421</td>
      <td>0.17084</td>
      <td>False</td>
    </tr>
    <tr>
      <th>negative binomial, alpha=0.5</th>
      <td>0.86459</td>
      <td>0.22868</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



### Smaller demonstration: boundary proportions

A Beta density models a continuous value inside (0, 1). The default `boundary='error'` catches exact zeros and ones rather than silently altering them. `boundary='squeeze'` moves observed proportions into the interior using a sample-size-dependent transformation; it changes the response being modeled. Use it only with a scientific justification, and report the transformation. If exact absence or complete occupancy is a distinct process, squeezing does not create a model of that process.

We deliberately construct an endpoint below to show the diagnostic. These values are an input-policy illustration, not a simulated evolutionary dataset.


```python
proportions = data.copy()
proportions['p'] = np.linspace(0, 0.9, tree.ntips)
try:
    tree.pcm.pglm('p ~ x', data=proportions, family='beta', link='logit',
        lambda_=0.5, family_params={'phi': 10.0})
except (ValueError, toytree.utils.ToytreeError) as exc:
    print(exc)
```

    family='beta' requires response 'p' strictly between 0 and 1.


## Diagnose convergence and uncertainty

The binomial/Poisson Firth score under phylogenetic dependence is approximate, and Beta IRLS uses a quasi-score. A line search can stall because the score and objective disagree; this is reported as nonconvergence. Do not interpret finite coefficients alone as a successful fit. The penalty and covariance now use the returned coefficients, and Gamma uncertainty includes dispersion. Standard errors condition on lambda/dispersion and need not have latent-model coverage.


```python
short_fit = tree.pcm.pglm('y ~ x', data=data, family='poisson', link='log', lambda_=0.5, max_iter=1)
pd.Series({'converged': short_fit.converged, 'iterations': short_fit.irls_iterations, 'message': short_fit.optimizer_message})
```




    converged                                                False
    iterations                                                   1
    message       IRLS failed to converge; IRLS failed to converge
    dtype: object



The recovery study compares zero and positive latent variance separately. Its nonconvergence rates remain visible; a replacement estimator is outside this audit.

`max_iter` limits updates and `tol` controls the stopping tolerance. Increasing the iteration budget can help an unfinished sequence of successful updates; it does not necessarily resolve a stalled line search. Separation in binary data is another reason to inspect coefficient magnitudes and diagnostics: bias reduction does not make every sparse phylogenetic design informative.

Report the family and link, dispersion handling, fixed or estimated lambda, convergence message, and any response transformation. Treat the conditional standard errors as working uncertainty estimates. For a Gaussian response where the model is appropriate, [PGLS](pgls.md) provides a different, explicitly Gaussian likelihood framework.

## Validation and comparison with R

**Numerical audit.** Each implemented family’s observation log density is checked against an independent SciPy distribution. Final working information is compared with dense calculations. Regression tests exercise dispersion optimization, separation, coefficient-dependent penalties, final-iterate uncertainty, and honest convergence flags. These checks address the implemented approximation; they do not turn it into an exact integrated latent-model likelihood.

**Recovery and limits.** The confirmation study separates zero and positive latent variance for all five family/link paths, with 64 replicates per path at 64 tips and fixed lambda and family dispersion. Convergence fractions across family/latent-variance groups ranged from 0.250 to 0.531. Stalled line searches remain visible as nonconvergence. One positive-latent-variance Beta realization produced a floating-point endpoint rejected by the default strict (0, 1) response policy; it remains a recorded failed task. It was not squeezed or resimulated to improve the summary.

**R comparison.** There is no direct matched R PGLM benchmark here. The simulator–fitter mismatch and convergence results prevent a claim of validated latent-model inference or equal/better performance than an R estimator. Standard errors condition on working covariance and dispersion estimates, and their latent-model interval coverage is an empirical diagnostic. Analyses requiring an integrated GLMM likelihood need an estimator designed and validated for that target.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. A foundational treatment of regression with phylogenetic dependence.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Firth, D. (1993). [Bias reduction of maximum likelihood estimates](https://doi.org/10.1093/biomet/80.1.27). *Biometrika*, 80, 27–38. The origin of the bias-reduction principle; this is not a validation of ToyTree’s approximate phylogenetic extension.

- Ho, L. S. T., & Ané, C. (2014). [A linear-time algorithm for Gaussian and non-Gaussian trait evolution models](https://pubmed.ncbi.nlm.nih.gov/24500037/). *Systematic Biology*, 63, 397–408. Tree-based computation for comparative models.
