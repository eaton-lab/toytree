<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit continuous trait models: BM, OU, and EB

This notebook demonstrates fitting univariate continuous-trait models on a
phylogeny with `toytree.pcm.fit_continuous_ml()`. It focuses on model fitting
and comparison using AIC or AICc, then connects the selected model to ancestral
reconstruction. For simulation details, see [simulate continuous traits](pcm-simulate-continuous.md).

A continuous trait might be body size, a physiological measurement, or a
transformed ecological quantity. Related species tend to share part of their
history, so we model the expected **covariance among taxa**, rather than treat
all tip measurements as independent draws. BM, OU, and EB make different
assumptions about how that covariance accumulates along branches.

## Theory background: what is each model asking?

- **Brownian motion (BM)** is a random walk with constant variance rate
  $\sigma^2$. A branch of duration t adds variance $\sigma^2t$. It is a useful
  reference model for accumulated change without a preferred direction;
  selecting BM does not establish a particular genetic mechanism of neutrality.
- **Ornstein–Uhlenbeck (OU)** adds a pull toward an optimum with strength
  $\alpha$. The influence of the initial state decays as $e^{-\alpha t}$.
  In this fitter the root is conditioned at the fitted optimum $\mu$; it does
  not estimate an independent root state and optimum or multiple regimes.
- **Early burst (EB)** lets the instantaneous variance rate change as
  $\sigma^2e^{rt}$, where time is measured from the root. Negative r describes
  slowing evolution, zero gives BM, and positive r describes acceleration.
  Although the model is named early burst, positive bounds also permit a
  late increase in rate.

These models are fitted by a Gaussian likelihood. For each candidate covariance,
the mean and diffusion scale are estimated; OU and EB additionally search over
alpha or r. Comparing them asks which covariance pattern best describes this
trait on this tree, not which evolutionary story has been proven.

The Brownian comparative framework follows [Felsenstein (1985)](#references); [Hansen (1997)](#references) develops OU adaptation models, and [Harmon et al. (2010)](#references) examine early-burst models in comparative data. The root conventions and parameter ranges used here are specified below.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=4, suppress=True)
```

## Main demonstration: simulate a tree with continuous data "X"

We begin with a birth–death tree and a trait evolving under BM. Branch lengths are in Myr, the root state is 5 trait units, and the
diffusion variance rate is 0.7 trait²/Myr. Keeping these quantities separate
will help when we interpret a fitted mean and rate later.


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=40,
    crown_age=3.0,
    seed=1234,
)
trait = tree.pcm.simulate_continuous_trait(
    model="BM",
    params=0.7,
    root_state=5.0,
    name="X",
    tips_only=True,
    seed=456,
)
tree = tree.set_node_data("X", trait, default=np.nan)
tree.get_node_data(["name", "X"]).head(10)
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
      <th>name</th>
      <th>X</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>r31</td>
      <td>4.908815</td>
    </tr>
    <tr>
      <th>1</th>
      <td>r3</td>
      <td>5.608468</td>
    </tr>
    <tr>
      <th>2</th>
      <td>r20</td>
      <td>5.266785</td>
    </tr>
    <tr>
      <th>3</th>
      <td>r14</td>
      <td>4.925744</td>
    </tr>
    <tr>
      <th>4</th>
      <td>r18</td>
      <td>4.953856</td>
    </tr>
    <tr>
      <th>5</th>
      <td>r24</td>
      <td>5.119485</td>
    </tr>
    <tr>
      <th>6</th>
      <td>r19</td>
      <td>5.627054</td>
    </tr>
    <tr>
      <th>7</th>
      <td>r36</td>
      <td>6.181490</td>
    </tr>
    <tr>
      <th>8</th>
      <td>r7</td>
      <td>6.383417</td>
    </tr>
    <tr>
      <th>9</th>
      <td>r11</td>
      <td>6.042183</td>
    </tr>
  </tbody>
</table>
</div>



### Visualize the observed trait

Closely related tips may share similar colors because some of their evolutionary
increments were inherited from the same ancestors. Other sister tips may differ
substantially. A single BM realization need not look uniformly smooth across
the whole tree. The color scale shows actual trait values, and branch lengths
show elapsed time; neither has been standardized for the plot.


```python
trait_map = toyplot.color.brewer.map(
    "BlueRed",
    domain_min=trait.min(),
    domain_max=trait.max(),
)
# Reserve space to the right for the trait color scale.
canvas = toyplot.Canvas(width=820, height=430)
axes = canvas.cartesian(bounds=(50, 700, 50, 375))
_, axes, mark = tree.draw(axes=axes,
    width=820,
    height=430,
    layout="d",
    node_sizes=9,
    node_colors=("X", trait_map),
    node_mask=(True, False, False),
    tip_labels_style={"font-size": 9},
    scale_bar=True,
    label="Observed trait X on a birth–death tree; time in Myr",
)
canvas.color_scale(trait_map, x1=790, y1=90, x2=790, y2=300, label="X");
```


<div class="toyplot" id="td910fdec8e73433fa7ed9ab8195d63e3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="430.0px" viewBox="0 0 820.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7384af8c1052431891108f98e1bb2e01"><g class="toyplot-coordinates-Cartesian" id="t46fe9359b616432a93a222b741ac9fe4"><clipPath id="tdf46caeb5f754a2bba3e87d25160a3ed"><rect x="34.99799277025582" y="50.0" width="650.0" height="325.0"></rect></clipPath><g clip-path="url(#tdf46caeb5f754a2bba3e87d25160a3ed)"></g><g class="toyplot-coordinates-Axis" id="t1fb9f291fb854220973d0cbccf1db8a6" transform="translate(34.99799277025582,375.0)rotate(-90.0)"><line x1="27.73017620690224" y1="0" x2="319.05888029846767" y2="0" style=""></line><g><line x1="27.73017620690224" y1="0" x2="27.73017620690224" y2="5.0" style=""></line><line x1="124.83974423742403" y1="0" x2="124.83974423742403" y2="5.0" style=""></line><line x1="221.94931226794586" y1="0" x2="221.94931226794586" y2="5.0" style=""></line><line x1="319.05888029846767" y1="0" x2="319.05888029846767" y2="5.0" style=""></line></g><g><g transform="translate(27.73017620690224,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(124.83974423742403,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(221.94931226794586,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(319.05888029846767,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tcf019630b9584a88868f4ac8b0401833"><clipPath id="t139bcaafbc0145ac998f0a9fcb9c07b4"><rect x="40.0" y="40.0" width="670.0" height="345.0"></rect></clipPath><g clip-path="url(#t139bcaafbc0145ac998f0a9fcb9c07b4)"><g class="toytree-mark-Toytree" id="td7a2b334881d49d3abd0057f9bbe8fe5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 64.2 319.5 L 56.0 319.5 L 56.0 347.3" id="40,0" style=""></path><path d="M 64.2 319.5 L 72.4 319.5 L 72.4 347.3" id="40,1" style=""></path><path d="M 103.0 324.2 L 88.7 324.2 L 88.7 347.3" id="43,2" style=""></path><path d="M 117.3 328.8 L 105.1 328.8 L 105.1 347.3" id="42,3" style=""></path><path d="M 129.6 335.7 L 121.4 335.7 L 121.4 347.3" id="41,4" style=""></path><path d="M 129.6 335.7 L 137.8 335.7 L 137.8 347.3" id="41,5" style=""></path><path d="M 162.3 341.6 L 154.2 341.6 L 154.2 347.3" id="45,6" style=""></path><path d="M 162.3 341.6 L 170.5 341.6 L 170.5 347.3" id="45,7" style=""></path><path d="M 174.6 294.9 L 186.9 294.9 L 186.9 347.3" id="46,8" style=""></path><path d="M 188.9 245.4 L 203.2 245.4 L 203.2 347.3" id="47,9" style=""></path><path d="M 177.9 143.5 L 219.6 143.5 L 219.6 347.3" id="49,10" style=""></path><path d="M 248.2 230.6 L 235.9 230.6 L 235.9 347.3" id="51,11" style=""></path><path d="M 260.5 320.8 L 252.3 320.8 L 252.3 347.3" id="50,12" style=""></path><path d="M 260.5 320.8 L 268.7 320.8 L 268.7 347.3" id="50,13" style=""></path><path d="M 293.2 263.1 L 285.0 263.1 L 285.0 347.3" id="52,14" style=""></path><path d="M 293.2 263.1 L 301.4 263.1 L 301.4 347.3" id="52,15" style=""></path><path d="M 335.1 176.8 L 317.7 176.8 L 317.7 347.3" id="58,16" style=""></path><path d="M 352.5 248.6 L 334.1 248.6 L 334.1 347.3" id="57,17" style=""></path><path d="M 358.6 319.3 L 350.5 319.3 L 350.5 347.3" id="55,18" style=""></path><path d="M 358.6 319.3 L 366.8 319.3 L 366.8 347.3" id="55,19" style=""></path><path d="M 370.9 312.3 L 383.2 312.3 L 383.2 347.3" id="56,20" style=""></path><path d="M 407.7 312.2 L 399.5 312.2 L 399.5 347.3" id="59,21" style=""></path><path d="M 407.7 312.2 L 415.9 312.2 L 415.9 347.3" id="59,22" style=""></path><path d="M 420.0 251.5 L 432.3 251.5 L 432.3 347.3" id="60,23" style=""></path><path d="M 462.9 262.9 L 448.6 262.9 L 448.6 347.3" id="63,24" style=""></path><path d="M 477.2 303.7 L 465.0 303.7 L 465.0 347.3" id="62,25" style=""></path><path d="M 489.5 332.0 L 481.3 332.0 L 481.3 347.3" id="61,26" style=""></path><path d="M 489.5 332.0 L 497.7 332.0 L 497.7 347.3" id="61,27" style=""></path><path d="M 526.3 294.5 L 514.1 294.5 L 514.1 347.3" id="65,28" style=""></path><path d="M 538.6 297.0 L 530.4 297.0 L 530.4 347.3" id="64,29" style=""></path><path d="M 538.6 297.0 L 546.8 297.0 L 546.8 347.3" id="64,30" style=""></path><path d="M 571.3 230.6 L 563.1 230.6 L 563.1 347.3" id="70,31" style=""></path><path d="M 571.3 230.6 L 579.5 230.6 L 579.5 347.3" id="70,32" style=""></path><path d="M 616.3 321.9 L 595.8 321.9 L 595.8 347.3" id="74,33" style=""></path><path d="M 620.4 347.0 L 612.2 347.0 L 612.2 347.3" id="71,34" style=""></path><path d="M 620.4 347.0 L 628.6 347.0 L 628.6 347.3" id="71,35" style=""></path><path d="M 653.1 341.6 L 644.9 341.6 L 644.9 347.3" id="72,36" style=""></path><path d="M 653.1 341.6 L 661.3 341.6 L 661.3 347.3" id="72,37" style=""></path><path d="M 685.8 278.8 L 677.6 278.8 L 677.6 347.3" id="75,38" style=""></path><path d="M 685.8 278.8 L 694.0 278.8 L 694.0 347.3" id="75,39" style=""></path><path d="M 83.6 247.7 L 64.2 247.7 L 64.2 319.5" id="44,40" style=""></path><path d="M 117.3 328.8 L 129.6 328.8 L 129.6 335.7" id="42,41" style=""></path><path d="M 103.0 324.2 L 117.3 324.2 L 117.3 328.8" id="43,42" style=""></path><path d="M 83.6 247.7 L 103.0 247.7 L 103.0 324.2" id="44,43" style=""></path><path d="M 136.3 180.4 L 83.6 180.4 L 83.6 247.7" id="48,44" style=""></path><path d="M 174.6 294.9 L 162.3 294.9 L 162.3 341.6" id="46,45" style=""></path><path d="M 188.9 245.4 L 174.6 245.4 L 174.6 294.9" id="47,46" style=""></path><path d="M 136.3 180.4 L 188.9 180.4 L 188.9 245.4" id="48,47" style=""></path><path d="M 177.9 143.5 L 136.3 143.5 L 136.3 180.4" id="49,48" style=""></path><path d="M 224.3 90.3 L 177.9 90.3 L 177.9 143.5" id="54,49" style=""></path><path d="M 248.2 230.6 L 260.5 230.6 L 260.5 320.8" id="51,50" style=""></path><path d="M 270.7 130.0 L 248.2 130.0 L 248.2 230.6" id="53,51" style=""></path><path d="M 270.7 130.0 L 293.2 130.0 L 293.2 263.1" id="53,52" style=""></path><path d="M 224.3 90.3 L 270.7 90.3 L 270.7 130.0" id="54,53" style=""></path><path d="M 310.3 69.3 L 224.3 69.3 L 224.3 90.3" id="69,54" style=""></path><path d="M 370.9 312.3 L 358.6 312.3 L 358.6 319.3" id="56,55" style=""></path><path d="M 352.5 248.6 L 370.9 248.6 L 370.9 312.3" id="57,56" style=""></path><path d="M 335.1 176.8 L 352.5 176.8 L 352.5 248.6" id="58,57" style=""></path><path d="M 396.2 91.7 L 335.1 91.7 L 335.1 176.8" id="68,58" style=""></path><path d="M 420.0 251.5 L 407.7 251.5 L 407.7 312.2" id="60,59" style=""></path><path d="M 457.3 144.4 L 420.0 144.4 L 420.0 251.5" id="67,60" style=""></path><path d="M 477.2 303.7 L 489.5 303.7 L 489.5 332.0" id="62,61" style=""></path><path d="M 462.9 262.9 L 477.2 262.9 L 477.2 303.7" id="63,62" style=""></path><path d="M 494.6 183.0 L 462.9 183.0 L 462.9 262.9" id="66,63" style=""></path><path d="M 526.3 294.5 L 538.6 294.5 L 538.6 297.0" id="65,64" style=""></path><path d="M 494.6 183.0 L 526.3 183.0 L 526.3 294.5" id="66,65" style=""></path><path d="M 457.3 144.4 L 494.6 144.4 L 494.6 183.0" id="67,66" style=""></path><path d="M 396.2 91.7 L 457.3 91.7 L 457.3 144.4" id="68,67" style=""></path><path d="M 310.3 69.3 L 396.2 69.3 L 396.2 91.7" id="69,68" style=""></path><path d="M 460.7 55.9 L 310.3 55.9 L 310.3 69.3" id="78,69" style=""></path><path d="M 611.2 106.6 L 571.3 106.6 L 571.3 230.6" id="77,70" style=""></path><path d="M 636.7 329.9 L 620.4 329.9 L 620.4 347.0" id="73,71" style=""></path><path d="M 636.7 329.9 L 653.1 329.9 L 653.1 341.6" id="73,72" style=""></path><path d="M 616.3 321.9 L 636.7 321.9 L 636.7 329.9" id="74,73" style=""></path><path d="M 651.1 180.3 L 616.3 180.3 L 616.3 321.9" id="76,74" style=""></path><path d="M 651.1 180.3 L 685.8 180.3 L 685.8 278.8" id="76,75" style=""></path><path d="M 611.2 106.6 L 651.1 106.6 L 651.1 180.3" id="77,76" style=""></path><path d="M 460.7 55.9 L 611.2 55.9 L 611.2 106.6" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(59.9%,78.6%,87.8%)" transform="translate(55.998,347.27)"><circle r="4.5"></circle></g><g id="Node-1" style="fill:rgb(86.0%,91.7%,94.9%)" transform="translate(72.3571,347.27)"><circle r="4.5"></circle></g><g id="Node-2" style="fill:rgb(74.6%,86.1%,92.0%)" transform="translate(88.7161,347.27)"><circle r="4.5"></circle></g><g id="Node-3" style="fill:rgb(60.6%,79.0%,88.0%)" transform="translate(105.075,347.27)"><circle r="4.5"></circle></g><g id="Node-4" style="fill:rgb(61.8%,79.5%,88.3%)" transform="translate(121.434,347.27)"><circle r="4.5"></circle></g><g id="Node-5" style="fill:rgb(68.5%,83.0%,90.3%)" transform="translate(137.793,347.27)"><circle r="4.5"></circle></g><g id="Node-6" style="fill:rgb(86.4%,91.9%,94.9%)" transform="translate(154.152,347.27)"><circle r="4.5"></circle></g><g id="Node-7" style="fill:rgb(97.4%,94.5%,92.7%)" transform="translate(170.512,347.27)"><circle r="4.5"></circle></g><g id="Node-8" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(186.871,347.27)"><circle r="4.5"></circle></g><g id="Node-9" style="fill:rgb(96.7%,96.8%,96.8%)" transform="translate(203.23,347.27)"><circle r="4.5"></circle></g><g id="Node-10" style="fill:rgb(47.2%,70.9%,83.6%)" transform="translate(219.589,347.27)"><circle r="4.5"></circle></g><g id="Node-11" style="fill:rgb(97.6%,93.3%,90.7%)" transform="translate(235.948,347.27)"><circle r="4.5"></circle></g><g id="Node-12" style="fill:rgb(64.0%,80.7%,89.0%)" transform="translate(252.307,347.27)"><circle r="4.5"></circle></g><g id="Node-13" style="fill:rgb(41.6%,67.4%,81.7%)" transform="translate(268.666,347.27)"><circle r="4.5"></circle></g><g id="Node-14" style="fill:rgb(88.8%,93.1%,95.4%)" transform="translate(285.025,347.27)"><circle r="4.5"></circle></g><g id="Node-15" style="fill:rgb(76.8%,87.2%,92.6%)" transform="translate(301.384,347.27)"><circle r="4.5"></circle></g><g id="Node-16" style="fill:rgb(60.3%,78.8%,87.9%)" transform="translate(317.743,347.27)"><circle r="4.5"></circle></g><g id="Node-17" style="fill:rgb(97.4%,94.4%,92.7%)" transform="translate(334.102,347.27)"><circle r="4.5"></circle></g><g id="Node-18" style="fill:rgb(96.0%,66.5%,53.3%)" transform="translate(350.461,347.27)"><circle r="4.5"></circle></g><g id="Node-19" style="fill:rgb(98.6%,88.7%,82.9%)" transform="translate(366.82,347.27)"><circle r="4.5"></circle></g><g id="Node-20" style="fill:rgb(97.5%,75.6%,64.9%)" transform="translate(383.18,347.27)"><circle r="4.5"></circle></g><g id="Node-21" style="fill:rgb(95.8%,65.2%,51.6%)" transform="translate(399.539,347.27)"><circle r="4.5"></circle></g><g id="Node-22" style="fill:rgb(98.8%,83.4%,74.9%)" transform="translate(415.898,347.27)"><circle r="4.5"></circle></g><g id="Node-23" style="fill:rgb(98.3%,90.0%,85.1%)" transform="translate(432.257,347.27)"><circle r="4.5"></circle></g><g id="Node-24" style="fill:rgb(97.8%,77.2%,66.9%)" transform="translate(448.616,347.27)"><circle r="4.5"></circle></g><g id="Node-25" style="fill:rgb(73.8%,17.4%,20.6%)" transform="translate(464.975,347.27)"><circle r="4.5"></circle></g><g id="Node-26" style="fill:rgb(47.4%,2.2%,13.3%)" transform="translate(481.334,347.27)"><circle r="4.5"></circle></g><g id="Node-27" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(497.693,347.27)"><circle r="4.5"></circle></g><g id="Node-28" style="fill:rgb(97.8%,92.3%,89.0%)" transform="translate(514.052,347.27)"><circle r="4.5"></circle></g><g id="Node-29" style="fill:rgb(97.8%,92.6%,89.6%)" transform="translate(530.411,347.27)"><circle r="4.5"></circle></g><g id="Node-30" style="fill:rgb(98.8%,87.9%,81.6%)" transform="translate(546.77,347.27)"><circle r="4.5"></circle></g><g id="Node-31" style="fill:rgb(83.4%,90.5%,94.4%)" transform="translate(563.129,347.27)"><circle r="4.5"></circle></g><g id="Node-32" style="fill:rgb(82.1%,89.9%,94.1%)" transform="translate(579.488,347.27)"><circle r="4.5"></circle></g><g id="Node-33" style="fill:rgb(24.4%,55.2%,75.2%)" transform="translate(595.848,347.27)"><circle r="4.5"></circle></g><g id="Node-34" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(612.207,347.27)"><circle r="4.5"></circle></g><g id="Node-35" style="fill:rgb(2.8%,20.5%,40.4%)" transform="translate(628.566,347.27)"><circle r="4.5"></circle></g><g id="Node-36" style="fill:rgb(7.5%,29.5%,52.9%)" transform="translate(644.925,347.27)"><circle r="4.5"></circle></g><g id="Node-37" style="fill:rgb(7.0%,28.5%,51.5%)" transform="translate(661.284,347.27)"><circle r="4.5"></circle></g><g id="Node-38" style="fill:rgb(34.5%,62.8%,79.3%)" transform="translate(677.643,347.27)"><circle r="4.5"></circle></g><g id="Node-39" style="fill:rgb(72.9%,85.2%,91.5%)" transform="translate(694.002,347.27)"><circle r="4.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.998,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(72.3571,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(88.7161,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(105.075,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(121.434,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(137.793,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(154.152,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(170.512,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(186.871,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(203.23,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(219.589,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(235.948,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(252.307,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(268.666,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(285.025,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(301.384,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(317.743,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(334.102,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(350.461,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(366.82,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(383.18,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(399.539,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(415.898,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(432.257,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(448.616,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(464.975,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(481.334,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(497.693,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(514.052,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(530.411,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(546.77,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(563.129,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(579.488,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(595.848,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(612.207,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(628.566,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(644.925,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(661.284,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(677.643,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(694.002,347.27)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g></g><g transform="translate(375.0,42.0)"><text x="-166.488" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed trait X on a birth–death tree; time in Myr</text></g></g><g class="toyplot-coordinates-Numberline" id="tbc65116565fd4833a232f8dfabbea03c"><clipPath id="tf9010b2946ab47d7b09d5dca533b1818"><rect x="0" y="-10.0" width="210.0" height="20.0"></rect></clipPath><g clip-path="url(#tf9010b2946ab47d7b09d5dca533b1818)" transform="translate(790.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="t28ce18dff3bd4049ad1423c5e3d66fa2"><defs><linearGradient id="t0d37782588014d3ba8fe2fa16335ce52" x1="1.261041451079753" x2="210.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015893"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031786"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904759"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507939"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809526"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111115"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412703"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714285"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.1587301587301587"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317468"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619058"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920634"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222218"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873016"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.3333333333333333"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.380952380952381"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984128"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444453"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.46031746031746046"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047633"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349215"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365081"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.523809523809524"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555557"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746034"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206348"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396826"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.761904761904762"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238098"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968256"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698415"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428573"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.8888888888888891"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.904761904761905"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349209"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079363"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="1.261041451079753" y="-5.0" width="208.73895854892024" height="10" style="fill:url(#t0d37782588014d3ba8fe2fa16335ce52);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="tfddfc477dd62480ba1a696813afed25f" transform="translate(790.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="1.261041451079753" y1="0" x2="np.float64(210.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(69.28380214630793,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(138.56760429261587,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7</text></g><g transform="translate(207.85140643892382,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(105.0,22)"><text x="-4.002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t7384af8c1052431891108f98e1bb2e01";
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
        })(modules["toyplot.coordinates.Axis"],"t1fb9f291fb854220973d0cbccf1db8a6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.061179550295858, "min": -0.285555551005917}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 325.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tfddfc477dd62480ba1a696813afed25f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.062022969136104, "min": 3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Fit BM, OU, and EB to the data

A string such as `"X"` reads a stored tree feature. A Series is also accepted,
with exact node names or indices identifying each observation. Reordering
labeled rows is safe; duplicate identities and missing tip values are errors.
The fitter currently handles one trait at a time without measurement error.
Use an error-aware method such as [PGLS](pgls.md) when known response standard
errors need to enter the covariance.

With `model=None`, the default, the return value contains `model_fits` and
`model_table`. We keep both: the table compares candidates, while each fit
object provides parameters and diagnostics. Fitting does not automatically
choose a reconstruction or modify the tree.


```python
result = tree.pcm.fit_continuous_ml(
    data="X",
    model=None,
    bounds_alpha=(0.0, 10.0),
    bounds_r=(-5.0, 5.0),
)
result["model_table"]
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
      <th>AIC</th>
      <th>converged</th>
      <th>nobs</th>
      <th>AICc_defined</th>
      <th>AICc</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>evidence_ratio_vs_best_AIC</th>
      <th>dAICc</th>
      <th>weight_AICc</th>
      <th>evidence_ratio_vs_best_AICc</th>
      <th>weight</th>
      <th>evidence_ratio_vs_best</th>
      <th>rank_by</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BM</td>
      <td>-40.21174</td>
      <td>2</td>
      <td>84.423481</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>84.747805</td>
      <td>0.000000</td>
      <td>0.547071</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.589044</td>
      <td>1.000000</td>
      <td>0.589044</td>
      <td>1.000000</td>
      <td>AICc</td>
    </tr>
    <tr>
      <th>1</th>
      <td>EB</td>
      <td>-40.09373</td>
      <td>3</td>
      <td>86.187460</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>86.854127</td>
      <td>1.763979</td>
      <td>0.226465</td>
      <td>2.415702</td>
      <td>2.106322</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>AICc</td>
    </tr>
    <tr>
      <th>2</th>
      <td>OU</td>
      <td>-40.09373</td>
      <td>3</td>
      <td>86.187460</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>86.854127</td>
      <td>1.763979</td>
      <td>0.226465</td>
      <td>2.415702</td>
      <td>2.106322</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>0.205478</td>
      <td>2.866698</td>
      <td>AICc</td>
    </tr>
  </tbody>
</table>
</div>



### Read the comparison before selecting a model

AICc is often preferred when the number of tips is not large relative to the
parameter count. BM has two fitted parameters; OU and EB each have three.
AICc penalizes that additional flexibility more strongly than AIC in small
samples. Lower values are favored, and differences matter more than the
absolute size of the criterion.

The weights are normalized over successfully fitted candidates with defined
criteria. They are relative support within this set, not a general probability
that a process is true. If several models have similar support, carry that
ambiguity into biological interpretation. In particular, we should not insist
that the generating BM model win every stochastic realization.


```python
best_model_name = result["model_table"].iloc[0]["model"]
best_fit = result["model_fits"][best_model_name]
print(f"The first-ranked model for these observations is {best_model_name}.")

parameter_table = pd.DataFrame(
    {
        name: {
            "mean / root state": fit.mu,
            "diffusion sigma2": fit.sigma2,
            "OU alpha": fit.alpha,
            "EB r": fit.r,
            "converged": fit.converged,
            "boundary": fit.boundary,
        }
        for name, fit in result["model_fits"].items()
    }
).T
parameter_table
```

    The first-ranked model for these observations is BM.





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
      <th>mean / root state</th>
      <th>diffusion sigma2</th>
      <th>OU alpha</th>
      <th>EB r</th>
      <th>converged</th>
      <th>boundary</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM</th>
      <td>5.607678</td>
      <td>0.472733</td>
      <td>None</td>
      <td>None</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>OU</th>
      <td>5.624683</td>
      <td>0.524177</td>
      <td>0.085333</td>
      <td>None</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>EB</th>
      <td>5.624683</td>
      <td>0.314136</td>
      <td>None</td>
      <td>0.170668</td>
      <td>True</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



In this saved realization, BM has the lowest AICc, but neither alternative is overwhelmingly excluded. Notice also that OU and EB have the same optimized likelihood. On this ultrametric tree, the conditioned-root OU covariance can be represented by an accelerating EB covariance after rescaling diffusion: `r = 2 * alpha` and `sigma2_EB = sigma2_OU * exp(-2 * alpha * tree_height)`. We allowed positive r in this demonstration. This equivalence is a reason to interpret the permitted parameter ranges carefully; equal fit does not establish equal biological mechanisms.

## Interpret the fitted parameters

The fitted $\mu$ is a trait value, whereas $\sigma^2$ is a variance per unit time.
For BM, $\sqrt{\sigma^2t}$ is the standard deviation of an evolutionary increment
across a branch of duration t. It is not the standard error of the fitted rate.
Because related tips share history, the estimated mean is a phylogenetically
weighted mean and need not equal the arithmetic mean of the tips.

For OU, the half-life $\log(2)/\alpha$ gives the time for a displacement from
the optimum to halve in expectation. Compare this with the depth of the tree:
a half-life much longer than the tree makes OU difficult to distinguish from
BM. For EB, $e^{rT}$ is the ratio of the instantaneous rate at time T to the
initial rate, so r is best interpreted together with tree age.


```python
bm_fit = result["model_fits"]["BM"]
ou_fit = result["model_fits"]["OU"]
eb_fit = result["model_fits"]["EB"]

pd.Series({
    "arithmetic tip mean": trait.mean(),
    "BM fitted root mean": bm_fit.mu,
    "BM increment SD over 1 Myr": np.sqrt(bm_fit.sigma2),
    "OU half-life (Myr)": np.log(2) / ou_fit.alpha if ou_fit.alpha > 0 else np.inf,
    "EB rate at present / rate at root": np.exp(eb_fit.r * tree.treenode.height),
})
```




    arithmetic tip mean                  5.711051
    BM fitted root mean                  5.607678
    BM increment SD over 1 Myr           0.687556
    OU half-life (Myr)                   8.122850
    EB rate at present / rate at root    1.668632
    dtype: float64




```python
# The fitted EB rate curve makes the meaning of r explicit.
times = np.linspace(0, tree.treenode.height, 100)
canvas = toyplot.Canvas(width=720, height=320)
axes = canvas.cartesian(
    xlabel="Time from root (Myr)",
    ylabel="Instantaneous variance rate (trait²/Myr)",
    label="BM (blue) and EB (orange) fitted rate histories",
)
axes.plot(times, np.full(times.size, bm_fit.sigma2), color="#377eb8")
axes.plot(times, eb_fit.sigma2 * np.exp(eb_fit.r * times), color="#e68632");
```


<div class="toyplot" id="t7dc2d128348940e48ab05460f569c391" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="320.0px" viewBox="0 0 720.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbd336a4bed2c4be3a30b3196c4759538"><g class="toyplot-coordinates-Cartesian" id="t57cd36b91b3b4548872f604565e547a3"><clipPath id="t973233f7c82348fa9d4e275a3a895f8b"><rect x="40.0" y="40.0" width="640.0" height="240.0"></rect></clipPath><g clip-path="url(#t973233f7c82348fa9d4e275a3a895f8b)"><g class="toyplot-mark-Plot" style="fill:none" id="tb9d8dfcc002a4eda91dff13bcbe6b366"><g class="toyplot-Series"><path d="M 50.0 100.48633036016494 L 56.26262626262626 100.48633036016494 L 62.525252525252526 100.48633036016494 L 68.78787878787878 100.48633036016494 L 75.05050505050505 100.48633036016494 L 81.31313131313132 100.48633036016494 L 87.57575757575758 100.48633036016494 L 93.83838383838383 100.48633036016494 L 100.1010101010101 100.48633036016494 L 106.36363636363635 100.48633036016494 L 112.62626262626263 100.48633036016494 L 118.88888888888889 100.48633036016494 L 125.15151515151516 100.48633036016494 L 131.4141414141414 100.48633036016494 L 137.67676767676767 100.48633036016494 L 143.93939393939394 100.48633036016494 L 150.2020202020202 100.48633036016494 L 156.46464646464648 100.48633036016494 L 162.72727272727272 100.48633036016494 L 168.98989898989902 100.48633036016494 L 175.25252525252526 100.48633036016494 L 181.5151515151515 100.48633036016494 L 187.77777777777777 100.48633036016494 L 194.04040404040404 100.48633036016494 L 200.3030303030303 100.48633036016494 L 206.56565656565658 100.48633036016494 L 212.8282828282828 100.48633036016494 L 219.09090909090912 100.48633036016494 L 225.35353535353534 100.48633036016494 L 231.61616161616163 100.48633036016494 L 237.87878787878788 100.48633036016494 L 244.14141414141415 100.48633036016494 L 250.40404040404042 100.48633036016494 L 256.66666666666663 100.48633036016494 L 262.92929292929296 100.48633036016494 L 269.19191919191917 100.48633036016494 L 275.45454545454544 100.48633036016494 L 281.7171717171717 100.48633036016494 L 287.97979797979804 100.48633036016494 L 294.24242424242425 100.48633036016494 L 300.5050505050505 100.48633036016494 L 306.76767676767673 100.48633036016494 L 313.03030303030306 100.48633036016494 L 319.2929292929293 100.48633036016494 L 325.55555555555554 100.48633036016494 L 331.8181818181818 100.48633036016494 L 338.0808080808081 100.48633036016494 L 344.34343434343435 100.48633036016494 L 350.6060606060606 100.48633036016494 L 356.86868686868684 100.48633036016494 L 363.13131313131316 100.48633036016494 L 369.3939393939394 100.48633036016494 L 375.6565656565656 100.48633036016494 L 381.9191919191919 100.48633036016494 L 388.18181818181824 100.48633036016494 L 394.44444444444446 100.48633036016494 L 400.70707070707067 100.48633036016494 L 406.969696969697 100.48633036016494 L 413.23232323232327 100.48633036016494 L 419.4949494949495 100.48633036016494 L 425.75757575757575 100.48633036016494 L 432.0202020202021 100.48633036016494 L 438.28282828282835 100.48633036016494 L 444.54545454545456 100.48633036016494 L 450.80808080808083 100.48633036016494 L 457.07070707070704 100.48633036016494 L 463.3333333333333 100.48633036016494 L 469.59595959595964 100.48633036016494 L 475.85858585858585 100.48633036016494 L 482.12121212121207 100.48633036016494 L 488.3838383838384 100.48633036016494 L 494.6464646464646 100.48633036016494 L 500.9090909090908 100.48633036016494 L 507.1717171717172 100.48633036016494 L 513.4343434343434 100.48633036016494 L 519.6969696969697 100.48633036016494 L 525.9595959595961 100.48633036016494 L 532.2222222222222 100.48633036016494 L 538.4848484848485 100.48633036016494 L 544.7474747474747 100.48633036016494 L 551.010101010101 100.48633036016494 L 557.2727272727274 100.48633036016494 L 563.5353535353535 100.48633036016494 L 569.7979797979798 100.48633036016494 L 576.0606060606061 100.48633036016494 L 582.3232323232323 100.48633036016494 L 588.5858585858585 100.48633036016494 L 594.8484848484848 100.48633036016494 L 601.1111111111111 100.48633036016494 L 607.3737373737375 100.48633036016494 L 613.6363636363636 100.48633036016494 L 619.89898989899 100.48633036016494 L 626.1616161616163 100.48633036016494 L 632.4242424242424 100.48633036016494 L 638.6868686868687 100.48633036016494 L 644.9494949494949 100.48633036016494 L 651.2121212121212 100.48633036016494 L 657.4747474747475 100.48633036016494 L 663.7373737373737 100.48633036016494 L 670.0 100.48633036016494" style="stroke:rgb(21.6%,49.4%,72.2%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4d03b1751aea444b89d58897a484b573"><g class="toyplot-Series"><path d="M 50.0 256.1271043669518 L 56.26262626262626 254.52861516321946 L 62.525252525252526 252.9218375427613 L 68.78787878787878 251.30672852883941 L 75.05050505050505 249.6832449218745 L 81.31313131313132 248.05134329829082 L 87.57575757575758 246.41098000935455 L 93.83838383838383 244.7621111800064 L 100.1010101010101 243.10469270768806 L 106.36363636363635 241.4386802611623 L 112.62626262626263 239.7640292793279 L 118.88888888888889 238.08069497002697 L 125.15151515151516 236.3886323088476 L 131.4141414141414 234.6877960379189 L 137.67676767676767 232.97814066470116 L 143.93939393939394 231.2596204607685 L 150.2020202020202 229.53218946058612 L 156.46464646464648 227.79580146028076 L 162.72727272727272 226.05041001640475 L 168.98989898989902 224.29596844469395 L 175.25252525252526 222.53242981881883 L 181.5151515151515 220.7597469691298 L 187.77777777777777 218.9778724813949 L 194.04040404040404 217.1867586955322 L 200.3030303030303 215.38635770433487 L 206.56565656565658 213.5766213521893 L 212.8282828282828 211.75750123378802 L 219.09090909090912 209.92894869283398 L 225.35353535353534 208.09091482073995 L 231.61616161616163 206.24335045531984 L 237.87878787878788 204.386206179474 L 244.14141414141415 202.5194323198674 L 250.40404040404042 200.642978945601 L 256.66666666666663 198.75679586687613 L 262.92929292929296 196.8608326336521 L 269.19191919191917 194.95503853429736 L 275.45454545454544 193.03936259423182 L 281.7171717171717 191.11375357456492 L 287.97979797979804 189.17815997072407 L 294.24242424242425 187.23253001107742 L 300.5050505050505 185.27681165554912 L 306.76767676767673 183.31095259422767 L 313.03030303030306 181.33490024596614 L 319.2929292929293 179.3486017569761 L 325.55555555555554 177.35200399941422 L 331.8181818181818 175.34505356996084 L 338.0808080808081 173.32769678839173 L 344.34343434343435 171.29987969614234 L 350.6060606060606 169.26154805486453 L 356.86868686868684 167.2126473449757 L 363.13131313131316 165.15312276420073 L 369.3939393939394 163.08291922610636 L 375.6565656565656 161.00198135862706 L 381.9191919191919 158.91025350258508 L 388.18181818181824 156.80767971020063 L 394.44444444444446 154.69420374359623 L 400.70707070707067 152.5697690732919 L 406.969696969697 150.4343188766938 L 413.23232323232327 148.28779603657387 L 419.4949494949495 146.13014313954233 L 425.75757575757575 143.9613024745118 L 432.0202020202021 141.78121603115417 L 438.28282828282835 139.58982549834843 L 444.54545454545456 137.3870722626216 L 450.80808080808083 135.17289740658032 L 457.07070707070704 132.94724170733556 L 463.3333333333333 130.71004563491823 L 469.59595959595964 128.46124935068713 L 475.85858585858585 126.20079270572823 L 482.12121212121207 123.92861523924604 L 488.3838383838384 121.64465617694628 L 494.6464646464646 119.3488544294106 L 500.9090909090908 117.04114859046233 L 507.1717171717172 114.72147693552415 L 513.4343434343434 112.38977741996729 L 519.6969696969697 110.04598767745165 L 525.9595959595961 107.69004501825825 L 532.2222222222222 105.32188642761163 L 538.4848484848485 102.94144856399524 L 544.7474747474747 100.54866775745671 L 551.010101010101 98.14348000790487 L 557.2727272727274 95.72582098339834 L 563.5353535353535 93.29562601842434 L 569.7979797979798 90.85283011216936 L 576.0606060606061 88.39736792678056 L 582.3232323232323 85.92917378561788 L 588.5858585858585 83.44818167149788 L 594.8484848484848 80.9543252249276 L 601.1111111111111 78.44753774232947 L 607.3737373737375 75.9277521742579 L 613.6363636363636 73.394901123605 L 619.89898989899 70.84891684379872 L 626.1616161616163 68.28973123698998 L 632.4242424242424 65.71727585223204 L 638.6868686868687 63.131481883649165 L 644.9494949494949 60.53228016859635 L 651.2121212121212 57.91960118580943 L 657.4747474747475 55.29337505354596 L 663.7373737373737 52.653531527715145 L 670.0 50.0" style="stroke:rgb(90.2%,52.5%,19.6%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t01def3d03a094c3db4307d8241f34a7d" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(620.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(206.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(413.3333333333333,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(620.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(310.0,22)"><text x="-58.668000000000006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Time from root (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t6a67008b126f4d7b8dc9bb74c4211922" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="13.872895633048213" y1="0" x2="np.float64(220.0)" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(98.13628967563727,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(196.27257935127454,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g></g><g transform="translate(110.0,-22)"><text x="-110.69400000000002" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Instantaneous variance rate (trait²/Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(360.0,42.0)"><text x="-152.852" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BM (blue) and EB (orange) fitted rate histories</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t7dc2d128348940e48ab05460f569c391";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tbd336a4bed2c4be3a30b3196c4759538";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb9d8dfcc002a4eda91dff13bcbe6b366","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953, 0.4727329107306953]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4d03b1751aea444b89d58897a484b573","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.3141363563661326, 0.31576520254425455, 0.3174024945447662, 0.31904827616057846, 0.32070259141167556, 0.3223654845462922, 0.3240370000420971, 0.32571718260738264, 0.3274060771822606, 0.32910372893986456, 0.3308101832875574, 0.33252548586814684, 0.3342496825611052, 0.3359828194837975, 0.33772494299271405, 0.3394760996847112, 0.3412363363982572, 0.34300570021468485, 0.3447842384594513, 0.3465719987034035, 0.3483690287640508, 0.35017537670684357, 0.3519910908464594, 0.3538162197480948, 0.3556508122287644, 0.3574949173586069, 0.35934858446219714, 0.36121186311986575, 0.3630848031690251, 0.36496745470550235, 0.36685986808487925, 0.36876209392383924, 0.3706741831015211, 0.3725961867608801, 0.3745281563100556, 0.376470143423746, 0.37842220004459165, 0.380384378384563, 0.38235673092635813, 0.38433931042480607, 0.38633216990827784, 0.3883353626801047, 0.39034894232000433, 0.3923729626855135, 0.39440747791342884, 0.39645254242125444, 0.39850821090865796, 0.40057453835893325, 0.40265158004047125, 0.40473939150823807, 0.40683802860526114, 0.40894754746412254, 0.4110680045084608, 0.4131994564544796, 0.4153419603124652, 0.41749557338831095, 0.4196603532850505, 0.421836357904398, 0.42402364544829707, 0.4262222744204776, 0.42843230362802054, 0.43065379218293054, 0.43288679950371756, 0.4351313853169855, 0.43738760965903023, 0.4396555328774452, 0.4419352156327356, 0.4442267188999407, 0.44653010397026505, 0.44884543245271763, 0.4511727662757598, 0.45351216768896163, 0.45586369926466697, 0.45822742389966714, 0.46060340481688306, 0.4629917055670565, 0.4653923900304495, 0.4678055224185538, 0.47023116727580716, 0.47266938948132076, 0.4751202542506141, 0.4775838271373591, 0.48006017403513396, 0.48254936117918534, 0.4850514551481999, 0.48756652286608554, 0.4900946316037607, 0.49263584898095425, 0.4951902429680141, 0.4977578818877247, 0.5003388344171351, 0.5029331695893954, 0.5055409567956036, 0.5081622657866613, 0.5107971666751395, 0.5134457299371538, 0.5161080264142495, 0.5187841273152961, 0.5214741042183929, 0.5241780290727823]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t01def3d03a094c3db4307d8241f34a7d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 620.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6a67008b126f4d7b8dc9bb74c4211922",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5241780290727823, "min": 0.30000000000000004}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Reconstruct ancestral states under the selected model

We can now plot ancestral states under the selected model. We use
the reconstruction method, keeping model fitting and
conditioning as separate steps. It returns an updated set of conditional
means and variances, with the fitted model in `model_fit`. `inplace=True`
stores `X_anc` and `X_anc_var` on this tree for plotting.

A reconstructed state is not an observed fossil. Its uncertainty is conditional
on the fitted parameters and tree. Observed tips and the conditioned root have
zero conditional variance here; that does not mean we know the evolutionary
root state without parameter-estimation uncertainty.


```python
ancestral = tree.pcm.infer_ancestral_states_continuous_ml(
    data="X",
    model=best_model_name,
    bounds_alpha=(0.0, 10.0),
    bounds_r=(-5.0, 5.0),
    inplace=True,
)
# Reserve space to the right for the trait color scale.
canvas = toyplot.Canvas(width=820, height=430)
axes = canvas.cartesian(bounds=(50, 700, 50, 375))
_, axes, mark = tree.draw(axes=axes,
    width=820,
    height=430,
    layout="d",
    node_sizes=8,
    node_colors=("X_anc", trait_map),
    node_mask=False,
    tip_labels=False,
    scale_bar=True,
    label=f"Conditional ancestral means under {best_model_name}",
)
canvas.color_scale(trait_map, x1=790, y1=90, x2=790, y2=300, label="X");
```


<div class="toyplot" id="t9c21b07d701348e9adf2d43b69cc929a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="430.0px" viewBox="0 0 820.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfd281ff84c2e41e2b10bf70238402d59"><g class="toyplot-coordinates-Cartesian" id="t29b34e0257ac4948a6d88380f8ae7572"><clipPath id="tfccd2252fd1640fc9766d7ed97916c54"><rect x="34.90847201210288" y="50.0" width="650.0" height="325.0"></rect></clipPath><g clip-path="url(#tfccd2252fd1640fc9766d7ed97916c54)"></g><g class="toyplot-coordinates-Axis" id="t88c8f8b7f5af44edb6fd9048c2a2b233" transform="translate(34.90847201210288,375.0)rotate(-90.0)"><line x1="5.319940476190477" y1="0" x2="319.6800595238096" y2="0" style=""></line><g><line x1="5.319940476190477" y1="0" x2="5.319940476190477" y2="5.0" style=""></line><line x1="110.10664682539684" y1="0" x2="110.10664682539684" y2="5.0" style=""></line><line x1="214.8933531746032" y1="0" x2="214.8933531746032" y2="5.0" style=""></line><line x1="319.6800595238096" y1="0" x2="319.6800595238096" y2="5.0" style=""></line></g><g><g transform="translate(5.319940476190477,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(110.10664682539684,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(214.8933531746032,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(319.6800595238096,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te647c82fc30a4ba0b43b1c65701687d8"><clipPath id="t980c73596efd47f6844b4ea90f37b46a"><rect x="40.0" y="40.0" width="670.0" height="345.0"></rect></clipPath><g clip-path="url(#t980c73596efd47f6844b4ea90f37b46a)"><g class="toytree-mark-Toytree" id="tbf098038deca460ebdd8c36e20e84890"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 63.6 339.7 L 55.4 339.7 L 55.4 369.7" id="40,0" style=""></path><path d="M 63.6 339.7 L 71.8 339.7 L 71.8 369.7" id="40,1" style=""></path><path d="M 102.5 344.8 L 88.2 344.8 L 88.2 369.7" id="43,2" style=""></path><path d="M 116.9 349.7 L 104.6 349.7 L 104.6 369.7" id="42,3" style=""></path><path d="M 129.2 357.2 L 121.0 357.2 L 121.0 369.7" id="41,4" style=""></path><path d="M 129.2 357.2 L 137.4 357.2 L 137.4 369.7" id="41,5" style=""></path><path d="M 161.9 363.5 L 153.7 363.5 L 153.7 369.7" id="45,6" style=""></path><path d="M 161.9 363.5 L 170.1 363.5 L 170.1 369.7" id="45,7" style=""></path><path d="M 174.2 313.1 L 186.5 313.1 L 186.5 369.7" id="46,8" style=""></path><path d="M 188.6 259.8 L 202.9 259.8 L 202.9 369.7" id="47,9" style=""></path><path d="M 177.6 149.9 L 219.3 149.9 L 219.3 369.7" id="49,10" style=""></path><path d="M 248.0 243.8 L 235.7 243.8 L 235.7 369.7" id="51,11" style=""></path><path d="M 260.3 341.1 L 252.1 341.1 L 252.1 369.7" id="50,12" style=""></path><path d="M 260.3 341.1 L 268.5 341.1 L 268.5 369.7" id="50,13" style=""></path><path d="M 293.1 278.9 L 284.9 278.9 L 284.9 369.7" id="52,14" style=""></path><path d="M 293.1 278.9 L 301.2 278.9 L 301.2 369.7" id="52,15" style=""></path><path d="M 335.1 185.8 L 317.6 185.8 L 317.6 369.7" id="58,16" style=""></path><path d="M 352.5 263.3 L 334.0 263.3 L 334.0 369.7" id="57,17" style=""></path><path d="M 358.6 339.5 L 350.4 339.5 L 350.4 369.7" id="55,18" style=""></path><path d="M 358.6 339.5 L 366.8 339.5 L 366.8 369.7" id="55,19" style=""></path><path d="M 370.9 331.9 L 383.2 331.9 L 383.2 369.7" id="56,20" style=""></path><path d="M 407.8 331.8 L 399.6 331.8 L 399.6 369.7" id="59,21" style=""></path><path d="M 407.8 331.8 L 416.0 331.8 L 416.0 369.7" id="59,22" style=""></path><path d="M 420.1 266.3 L 432.4 266.3 L 432.4 369.7" id="60,23" style=""></path><path d="M 463.1 278.6 L 448.8 278.6 L 448.8 369.7" id="63,24" style=""></path><path d="M 477.4 322.7 L 465.1 322.7 L 465.1 369.7" id="62,25" style=""></path><path d="M 489.7 353.2 L 481.5 353.2 L 481.5 369.7" id="61,26" style=""></path><path d="M 489.7 353.2 L 497.9 353.2 L 497.9 369.7" id="61,27" style=""></path><path d="M 526.6 312.8 L 514.3 312.8 L 514.3 369.7" id="65,28" style=""></path><path d="M 538.9 315.4 L 530.7 315.4 L 530.7 369.7" id="64,29" style=""></path><path d="M 538.9 315.4 L 547.1 315.4 L 547.1 369.7" id="64,30" style=""></path><path d="M 571.7 243.8 L 563.5 243.8 L 563.5 369.7" id="70,31" style=""></path><path d="M 571.7 243.8 L 579.9 243.8 L 579.9 369.7" id="70,32" style=""></path><path d="M 616.7 342.3 L 596.3 342.3 L 596.3 369.7" id="74,33" style=""></path><path d="M 620.8 369.4 L 612.6 369.4 L 612.6 369.7" id="71,34" style=""></path><path d="M 620.8 369.4 L 629.0 369.4 L 629.0 369.7" id="71,35" style=""></path><path d="M 653.6 363.5 L 645.4 363.5 L 645.4 369.7" id="72,36" style=""></path><path d="M 653.6 363.5 L 661.8 363.5 L 661.8 369.7" id="72,37" style=""></path><path d="M 686.4 295.8 L 678.2 295.8 L 678.2 369.7" id="75,38" style=""></path><path d="M 686.4 295.8 L 694.6 295.8 L 694.6 369.7" id="75,39" style=""></path><path d="M 83.1 262.3 L 63.6 262.3 L 63.6 339.7" id="44,40" style=""></path><path d="M 116.9 349.7 L 129.2 349.7 L 129.2 357.2" id="42,41" style=""></path><path d="M 102.5 344.8 L 116.9 344.8 L 116.9 349.7" id="43,42" style=""></path><path d="M 83.1 262.3 L 102.5 262.3 L 102.5 344.8" id="44,43" style=""></path><path d="M 135.8 189.6 L 83.1 189.6 L 83.1 262.3" id="48,44" style=""></path><path d="M 174.2 313.1 L 161.9 313.1 L 161.9 363.5" id="46,45" style=""></path><path d="M 188.6 259.8 L 174.2 259.8 L 174.2 313.1" id="47,46" style=""></path><path d="M 135.8 189.6 L 188.6 189.6 L 188.6 259.8" id="48,47" style=""></path><path d="M 177.6 149.9 L 135.8 149.9 L 135.8 189.6" id="49,48" style=""></path><path d="M 224.0 92.4 L 177.6 92.4 L 177.6 149.9" id="54,49" style=""></path><path d="M 248.0 243.8 L 260.3 243.8 L 260.3 341.1" id="51,50" style=""></path><path d="M 270.5 135.2 L 248.0 135.2 L 248.0 243.8" id="53,51" style=""></path><path d="M 270.5 135.2 L 293.1 135.2 L 293.1 278.9" id="53,52" style=""></path><path d="M 224.0 92.4 L 270.5 92.4 L 270.5 135.2" id="54,53" style=""></path><path d="M 310.1 69.8 L 224.0 69.8 L 224.0 92.4" id="69,54" style=""></path><path d="M 370.9 331.9 L 358.6 331.9 L 358.6 339.5" id="56,55" style=""></path><path d="M 352.5 263.3 L 370.9 263.3 L 370.9 331.9" id="57,56" style=""></path><path d="M 335.1 185.8 L 352.5 185.8 L 352.5 263.3" id="58,57" style=""></path><path d="M 396.3 93.9 L 335.1 93.9 L 335.1 185.8" id="68,58" style=""></path><path d="M 420.1 266.3 L 407.8 266.3 L 407.8 331.8" id="60,59" style=""></path><path d="M 457.5 150.8 L 420.1 150.8 L 420.1 266.3" id="67,60" style=""></path><path d="M 477.4 322.7 L 489.7 322.7 L 489.7 353.2" id="62,61" style=""></path><path d="M 463.1 278.6 L 477.4 278.6 L 477.4 322.7" id="63,62" style=""></path><path d="M 494.8 192.4 L 463.1 192.4 L 463.1 278.6" id="66,63" style=""></path><path d="M 526.6 312.8 L 538.9 312.8 L 538.9 315.4" id="65,64" style=""></path><path d="M 494.8 192.4 L 526.6 192.4 L 526.6 312.8" id="66,65" style=""></path><path d="M 457.5 150.8 L 494.8 150.8 L 494.8 192.4" id="67,66" style=""></path><path d="M 396.3 93.9 L 457.5 93.9 L 457.5 150.8" id="68,67" style=""></path><path d="M 310.1 69.8 L 396.3 69.8 L 396.3 93.9" id="69,68" style=""></path><path d="M 460.9 55.3 L 310.1 55.3 L 310.1 69.8" id="78,69" style=""></path><path d="M 611.6 110.0 L 571.7 110.0 L 571.7 243.8" id="77,70" style=""></path><path d="M 637.2 351.0 L 620.8 351.0 L 620.8 369.4" id="73,71" style=""></path><path d="M 637.2 351.0 L 653.6 351.0 L 653.6 363.5" id="73,72" style=""></path><path d="M 616.7 342.3 L 637.2 342.3 L 637.2 351.0" id="74,73" style=""></path><path d="M 651.6 189.6 L 616.7 189.6 L 616.7 342.3" id="76,74" style=""></path><path d="M 651.6 189.6 L 686.4 189.6 L 686.4 295.8" id="76,75" style=""></path><path d="M 611.6 110.0 L 651.6 110.0 L 651.6 189.6" id="77,76" style=""></path><path d="M 460.9 55.3 L 611.6 55.3 L 611.6 110.0" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(59.9%,78.6%,87.8%)" transform="translate(55.4085,369.68)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(86.0%,91.7%,94.9%)" transform="translate(71.7978,369.68)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(74.6%,86.1%,92.0%)" transform="translate(88.1871,369.68)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(60.6%,79.0%,88.0%)" transform="translate(104.576,369.68)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(61.8%,79.5%,88.3%)" transform="translate(120.966,369.68)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(68.5%,83.0%,90.3%)" transform="translate(137.355,369.68)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(86.4%,91.9%,94.9%)" transform="translate(153.744,369.68)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(97.4%,94.5%,92.7%)" transform="translate(170.134,369.68)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(186.523,369.68)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(96.7%,96.8%,96.8%)" transform="translate(202.912,369.68)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(47.2%,70.9%,83.6%)" transform="translate(219.302,369.68)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(97.6%,93.3%,90.7%)" transform="translate(235.691,369.68)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(64.0%,80.7%,89.0%)" transform="translate(252.08,369.68)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(41.6%,67.4%,81.7%)" transform="translate(268.469,369.68)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(88.8%,93.1%,95.4%)" transform="translate(284.859,369.68)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(76.8%,87.2%,92.6%)" transform="translate(301.248,369.68)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(60.3%,78.8%,87.9%)" transform="translate(317.637,369.68)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(97.4%,94.4%,92.7%)" transform="translate(334.027,369.68)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(96.0%,66.5%,53.3%)" transform="translate(350.416,369.68)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(98.6%,88.7%,82.9%)" transform="translate(366.805,369.68)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(97.5%,75.6%,64.9%)" transform="translate(383.195,369.68)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(95.8%,65.2%,51.6%)" transform="translate(399.584,369.68)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(98.8%,83.4%,74.9%)" transform="translate(415.973,369.68)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(98.3%,90.0%,85.1%)" transform="translate(432.363,369.68)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(97.8%,77.2%,66.9%)" transform="translate(448.752,369.68)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(73.8%,17.4%,20.6%)" transform="translate(465.141,369.68)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(47.4%,2.2%,13.3%)" transform="translate(481.531,369.68)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(497.92,369.68)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(97.8%,92.3%,89.0%)" transform="translate(514.309,369.68)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(97.8%,92.6%,89.6%)" transform="translate(530.698,369.68)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(98.8%,87.9%,81.6%)" transform="translate(547.088,369.68)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(83.4%,90.5%,94.4%)" transform="translate(563.477,369.68)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(82.1%,89.9%,94.1%)" transform="translate(579.866,369.68)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(24.4%,55.2%,75.2%)" transform="translate(596.256,369.68)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(612.645,369.68)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(2.8%,20.5%,40.4%)" transform="translate(629.034,369.68)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(7.5%,29.5%,52.9%)" transform="translate(645.424,369.68)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(7.0%,28.5%,51.5%)" transform="translate(661.813,369.68)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(34.5%,62.8%,79.3%)" transform="translate(678.202,369.68)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(72.9%,85.2%,91.5%)" transform="translate(694.592,369.68)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(74.6%,86.1%,92.0%)" transform="translate(63.6031,339.721)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(65.7%,81.5%,89.5%)" transform="translate(129.16,357.208)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(66.3%,81.8%,89.6%)" transform="translate(116.868,349.744)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(68.1%,82.8%,90.2%)" transform="translate(102.528,344.759)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(76.7%,87.1%,92.6%)" transform="translate(83.0654,262.251)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(93.5%,95.3%,96.2%)" transform="translate(161.939,363.514)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(96.9%,96.9%,96.9%)" transform="translate(174.231,313.123)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(92.6%,94.9%,96.1%)" transform="translate(188.572,259.777)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(84.5%,91.0%,94.6%)" transform="translate(135.819,189.628)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(83.0%,90.3%,94.3%)" transform="translate(177.56,149.853)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(58.2%,77.8%,87.3%)" transform="translate(260.275,341.094)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(83.4%,90.5%,94.4%)" transform="translate(247.983,243.804)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(84.2%,90.8%,94.5%)" transform="translate(293.053,278.9)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(85.2%,91.3%,94.7%)" transform="translate(270.518,135.188)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(86.2%,91.8%,94.9%)" transform="translate(224.039,92.3799)"><circle r="4.0"></circle></g><g id="Node-55" style="fill:rgb(98.3%,80.3%,70.9%)" transform="translate(358.611,339.462)"><circle r="4.0"></circle></g><g id="Node-56" style="fill:rgb(98.4%,81.0%,71.8%)" transform="translate(370.903,331.904)"><circle r="4.0"></circle></g><g id="Node-57" style="fill:rgb(97.9%,91.8%,88.2%)" transform="translate(352.465,263.257)"><circle r="4.0"></circle></g><g id="Node-58" style="fill:rgb(93.4%,95.2%,96.2%)" transform="translate(335.051,185.787)"><circle r="4.0"></circle></g><g id="Node-59" style="fill:rgb(97.7%,77.0%,66.6%)" transform="translate(407.779,331.824)"><circle r="4.0"></circle></g><g id="Node-60" style="fill:rgb(99.2%,86.0%,78.3%)" transform="translate(420.071,266.336)"><circle r="4.0"></circle></g><g id="Node-61" style="fill:rgb(50.9%,3.4%,13.8%)" transform="translate(489.725,353.163)"><circle r="4.0"></circle></g><g id="Node-62" style="fill:rgb(73.2%,16.3%,20.1%)" transform="translate(477.433,322.707)"><circle r="4.0"></circle></g><g id="Node-63" style="fill:rgb(89.7%,50.8%,40.3%)" transform="translate(463.093,278.628)"><circle r="4.0"></circle></g><g id="Node-64" style="fill:rgb(98.3%,90.1%,85.2%)" transform="translate(538.893,315.43)"><circle r="4.0"></circle></g><g id="Node-65" style="fill:rgb(98.3%,90.1%,85.2%)" transform="translate(526.601,312.771)"><circle r="4.0"></circle></g><g id="Node-66" style="fill:rgb(98.8%,83.3%,74.7%)" transform="translate(494.847,192.438)"><circle r="4.0"></circle></g><g id="Node-67" style="fill:rgb(98.3%,90.0%,85.1%)" transform="translate(457.459,150.824)"><circle r="4.0"></circle></g><g id="Node-68" style="fill:rgb(93.4%,95.2%,96.2%)" transform="translate(396.255,93.871)"><circle r="4.0"></circle></g><g id="Node-69" style="fill:rgb(88.0%,92.7%,95.2%)" transform="translate(310.147,69.7587)"><circle r="4.0"></circle></g><g id="Node-70" style="fill:rgb(80.8%,89.2%,93.8%)" transform="translate(571.672,243.824)"><circle r="4.0"></circle></g><g id="Node-71" style="fill:rgb(2.5%,19.8%,39.4%)" transform="translate(620.84,369.368)"><circle r="4.0"></circle></g><g id="Node-72" style="fill:rgb(7.6%,29.7%,53.1%)" transform="translate(653.618,363.514)"><circle r="4.0"></circle></g><g id="Node-73" style="fill:rgb(9.0%,32.4%,57.0%)" transform="translate(637.229,350.973)"><circle r="4.0"></circle></g><g id="Node-74" style="fill:rgb(13.1%,40.2%,67.6%)" transform="translate(616.742,342.329)"><circle r="4.0"></circle></g><g id="Node-75" style="fill:rgb(54.8%,75.7%,86.2%)" transform="translate(686.397,295.766)"><circle r="4.0"></circle></g><g id="Node-76" style="fill:rgb(52.4%,74.2%,85.4%)" transform="translate(651.57,189.552)"><circle r="4.0"></circle></g><g id="Node-77" style="fill:rgb(75.5%,86.5%,92.3%)" transform="translate(611.621,110.029)"><circle r="4.0"></circle></g><g id="Node-78" style="fill:rgb(85.9%,91.7%,94.9%)" transform="translate(460.884,55.3199)"><circle r="4.0"></circle></g></g></g></g><g transform="translate(375.0,42.0)"><text x="-129.528" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral means under BM</text></g></g><g class="toyplot-coordinates-Numberline" id="t00468042c0054eb7ad7d3f549b046e75"><clipPath id="t376e7b13f6a248f4809b915ea6abcdb3"><rect x="0" y="-10.0" width="210.0" height="20.0"></rect></clipPath><g clip-path="url(#t376e7b13f6a248f4809b915ea6abcdb3)" transform="translate(790.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="t169a817e692d4919a941b4856ffc76f9"><defs><linearGradient id="tef2842fdb4ae42e1b91e8ecfe5423c68" x1="1.261041451079753" x2="210.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015893"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031786"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904759"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507939"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809526"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111115"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412703"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714285"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.1587301587301587"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317468"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619058"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920634"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222218"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873016"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.3333333333333333"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.380952380952381"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984128"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444453"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.46031746031746046"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047633"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349215"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365081"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.523809523809524"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555557"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746034"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206348"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396826"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.761904761904762"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238098"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968256"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698415"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428573"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.8888888888888891"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.904761904761905"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349209"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079363"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="1.261041451079753" y="-5.0" width="208.73895854892024" height="10" style="fill:url(#tef2842fdb4ae42e1b91e8ecfe5423c68);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t54970138b4634c59ab2cbf1c18d07d5f" transform="translate(790.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="1.261041451079753" y1="0" x2="np.float64(210.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(69.28380214630793,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(138.56760429261587,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7</text></g><g transform="translate(207.85140643892382,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(105.0,22)"><text x="-4.002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfd281ff84c2e41e2b10bf70238402d59";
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
        })(modules["toyplot.coordinates.Axis"],"t88c8f8b7f5af44edb6fd9048c2a2b233",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0507692307692302, "min": -0.05076923076923077}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 325.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t54970138b4634c59ab2cbf1c18d07d5f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.062022969136104, "min": 3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Smaller demonstrations: choose candidates and comparison criteria

If the scientific question concerns only BM versus OU, fit those two models
and build a comparison table from that subset. This is also how to compare
by AIC instead of AICc. It avoids assuming a returned key such as `best_fit`:
the result type depends on whether a single model or all models were requested.


```python
bm_only = tree.pcm.fit_continuous_ml("X", model="BM")
ou_only = tree.pcm.fit_continuous_ml("X", model="OU", bounds_alpha=(0, 10))

toytree.pcm.aic_table(
    [bm_only, ou_only],
    nobs=tree.ntips,
    rank_by="AIC",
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
      <th>model</th>
      <th>loglik</th>
      <th>k</th>
      <th>AIC</th>
      <th>converged</th>
      <th>nobs</th>
      <th>AICc_defined</th>
      <th>AICc</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>evidence_ratio_vs_best_AIC</th>
      <th>dAICc</th>
      <th>weight_AICc</th>
      <th>evidence_ratio_vs_best_AICc</th>
      <th>weight</th>
      <th>evidence_ratio_vs_best</th>
      <th>rank_by</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BM</td>
      <td>-40.21174</td>
      <td>2</td>
      <td>84.423481</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>84.747805</td>
      <td>0.000000</td>
      <td>0.707234</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.741381</td>
      <td>1.000000</td>
      <td>0.707234</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>OU</td>
      <td>-40.09373</td>
      <td>3</td>
      <td>86.187460</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>86.854127</td>
      <td>1.763979</td>
      <td>0.292766</td>
      <td>2.415702</td>
      <td>2.106322</td>
      <td>0.258619</td>
      <td>2.866698</td>
      <td>0.292766</td>
      <td>2.415702</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>



### Optimization bounds express a range of candidate behavior

An alpha bound is in inverse time units; an r bound is too. A boundary fit
means the optimum lies at an allowed endpoint, not that the exact endpoint
has a precise biological meaning. Examine whether the bounds permit the
behaviors of interest. If a fit remains at the upper limit after increasing
it, the likelihood may have little information about still faster dynamics.
The following sensitivity check changes the permitted OU attraction range.


```python
bounds_comparison = []
for alpha_bounds in [(0.0, 1.0), (0.0, 10.0)]:
    fit = tree.pcm.fit_continuous_ml("X", model="OU", bounds_alpha=alpha_bounds)
    bounds_comparison.append({
        "bounds": alpha_bounds,
        "alpha": fit.alpha,
        "log likelihood": fit.log_likelihood,
        "boundary": fit.boundary,
        "message": fit.optimizer_message,
    })
pd.DataFrame(bounds_comparison)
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
      <th>bounds</th>
      <th>alpha</th>
      <th>log likelihood</th>
      <th>boundary</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>(0.0, 1.0)</td>
      <td>0.085332</td>
      <td>-40.09373</td>
      <td>False</td>
      <td>Solution found.</td>
    </tr>
    <tr>
      <th>1</th>
      <td>(0.0, 10.0)</td>
      <td>0.085333</td>
      <td>-40.09373</td>
      <td>False</td>
      <td>Solution found.</td>
    </tr>
  </tbody>
</table>
</div>



### Changing the time unit should change rate units

Suppose the same tree is expressed in units ten times smaller, multiplying
every branch duration by ten. Under BM the fitted diffusion rate must be
one-tenth as large to produce the same trait covariance. The likelihood and
fitted mean should remain the same. OU alpha and EB r would also need their
bounds and estimates converted by the inverse factor.


```python
rescaled_tree = tree.mod.edges_scale_to_root_height(tree.treenode.height * 10)
rescaled_fit = rescaled_tree.pcm.fit_continuous_ml("X", model="BM")
pd.Series({
    "original sigma2": bm_only.sigma2,
    "rescaled sigma2 × 10": rescaled_fit.sigma2 * 10,
    "difference in log likelihood": rescaled_fit.log_likelihood - bm_only.log_likelihood,
})
```




    original sigma2                 4.727329e-01
    rescaled sigma2 × 10            4.727329e-01
    difference in log likelihood    7.105427e-15
    dtype: float64



## Practical notes

Tip values must be numeric and complete. Constant traits have no finite
ordinary Gaussian ML optimum, and some zero-branch configurations create a
singular covariance. These produce explicit diagnostics instead of silently
changing the model with diagonal jitter. A tree may be valid for deterministic
simulation yet not yield a full-dimensional density for arbitrary observations.

Finally, model ranking is relative, and OU/EB can be weakly identified on small
or noisy datasets. A fitted OU process need not establish stabilizing selection,
and a negative EB trend need not identify a particular ecological mechanism.
Use the fitted process to make the statistical statement supported by the data,
then connect that statement to independent biological evidence.

## Validation and comparison with R

**Analytic checks.** Independent dense Gaussian calculations check BM covariance, profiled likelihoods, the fitted root mean and diffusion rate, and conditional ancestral moments. Additional tests cover OU/EB limits near BM, permissible optimization boundaries, branch rescaling, and singular-model diagnostics.

**R comparison.** Stored outputs from geiger 2.0.11 match BM, OU, and EB likelihood evaluations on two four-tip trees: one balanced ultrametric and one asymmetric non-ultrametric. The comparison fixes the root at 0.3 and diffusion at 0.7, with OU alpha 0.4 or EB `a=-0.2` (ToyTree `r`). It matches root conditioning and branch units. This establishes agreement for those likelihood evaluations, not parity between default optimizers or between their search bounds.

**Recovery and limits.** The confirmation study includes 64 replicates per model path at 64 tips, cycling tree shapes and branch units. All Gaussian fits converged in that study, but OU alpha and EB r had large upper tails under weak designs. Convergence therefore does not establish identifiability. No matched benchmark has established more accurate estimates, better interval coverage, or faster fitting than R.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. The OU framework for comparative adaptation models; ToyTree here fits the documented single-optimum, conditioned-root model.

- Harmon, L. J., et al. (2010). [Early bursts of body size and shape evolution are rare in comparative data](https://doi.org/10.1111/j.1558-5646.2010.01025.x). *Evolution*, 64, 2385–2396. Comparative use and empirical evaluation of early-burst models.

- [geiger: `fitContinuous` documentation](https://rdrr.io/cran/geiger/man/fitContinuous.html). The R implementation used for the stored BM, OU, and EB likelihood evaluations.
