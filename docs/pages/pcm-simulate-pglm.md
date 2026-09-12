<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate PGLM responses

Use `simulate_pglm_trait` to generate counts, binary observations, positive responses, or proportions from a regression with a latent phylogenetic component. The main Poisson example distinguishes a conditional mean from the observations sampled around it; smaller examples explore other response families. [Grafen (1989) and Pagel (1999)](#references) provide background on phylogenetic regression and covariance transformations, while the latent observation model used here is specified below.

See the [simulation overview](pcm-simulate-traits.md) to choose among the five methods and review shared branch, output, and random-stream conventions. This notebook runs independently from the other simulation examples.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=4, suppress=True)

# Branch lengths represent Myr; every page creates its own example tree.
tree = toytree.rtree.unittree(ntips=28, treeheight=3.0, seed=123)
```

## Set up the predictors

We simulate a continuous predictor and a binary predictor on the same tree. Their values are inputs to the response simulation: the response coefficients describe effects conditional on these supplied values. The regression table uses tip names as its index, whereas the single-trait simulators return numeric node indices.

The tree and response are drawn together in the next example before any fitting. All setup is local to this notebook; the [Gaussian response example](pcm-simulate-pgls.md) uses the same predictor design for comparison.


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
```

## PGLM: separate latent variation from observation sampling

For a non-Gaussian response, `simulate_pglm_trait` first generates a latent linear predictor, $\eta=X\beta+\epsilon$, where the Gaussian residual has phylogenetic covariance. It then applies the inverse link to obtain a mean $\mu$, and samples the observed response from the chosen family. This gives two sources of randomness: variation in the latent predictor and sampling of observations conditional on its mean.

The working tree is normalized to root height one, as in [PGLS simulation](pcm-simulate-pgls.md). `sigma2` therefore sets latent Gaussian variance on that scale, and `lambda_` is Pagel’s covariance transformation, not a penalized-likelihood smoothing parameter. Formula-based row filtering uses the supplied predictors; returned rows are indexed by retained tip names. The default return is a response Series, while `return_latent=True` adds the latent quantities in a DataFrame.

### Counts under a Poisson/log model

We use these predictors with a log-linked count response. A coefficient of 0.5 for `x_cont` multiplies the conditional expected count by `exp(0.5)`, about 1.65, for a one-unit predictor increase. Counts can still be zero when their conditional mean is positive.

`return_latent=True` returns the response along with `eta` and `mu`. This is particularly helpful for understanding the simulation: the bars below show observed counts, while the numerical labels show the conditional means from which those counts were sampled. Those labels are available because this is a simulation; they would not be observed in an empirical dataset.


```python
poisson = tree.pcm.simulate_pglm_trait(
    formula="count ~ x_cont + x_disc",
    betas={"Intercept": 0.3, "x_cont": 0.5, "x_disc": -0.4},
    family="poisson", link="log", data=predictors,
    lambda_=0.7, sigma2=0.3, return_latent=True, seed=16,
)
tree.set_node_data("count", poisson["count"], inplace=True)
canvas, axes, mark = tree.draw(
    width=780, height=620, scale_bar=True,
    label="Poisson counts in bars; conditional means in dark cyan",
)
bars = tree.annotate.add_tip_bars(axes, data="count", depth=130, color="steelblue")
tree.annotate.add_axes_scale_bar_to_mark(axes, mark=bars, label="Observed count")
tree.annotate.add_tip_text(
    axes, labels=[f"{value:.1f}" for value in poisson.mu],
    offset_depth=205, color="darkcyan", font_size=10,
);
```


<div class="toyplot" id="t88291a3910124d3985c5e63d57b0d07b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="620.0px" viewBox="0 0 780.0 620.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t61f09db771ee43218e0d04d429af8aff"><g class="toyplot-coordinates-Cartesian" id="t6c0194b429f142f3a0db4284581fa73e"><clipPath id="ta7123ce5b06443d69da2783ed67ee843"><rect x="50.0" y="64.71798561151081" width="680.0" height="520.0"></rect></clipPath><g clip-path="url(#ta7123ce5b06443d69da2783ed67ee843)"></g><g class="toyplot-coordinates-Axis" id="t01a0f7602b6c44df953413ebc643bbbf" transform="translate(50.0,584.7179856115108)"><line x1="0.9992258914401797" y1="0" x2="461.26945236375707" y2="0" style=""></line><g><line x1="0.9992258914401797" y1="0" x2="0.9992258914401797" y2="-5.0" style=""></line><line x1="77.71093030349299" y1="0" x2="77.71093030349299" y2="-5.0" style=""></line><line x1="154.4226347155458" y1="0" x2="154.4226347155458" y2="-5.0" style=""></line><line x1="231.1343391275986" y1="0" x2="231.1343391275986" y2="-5.0" style=""></line><line x1="307.8460435396514" y1="0" x2="307.8460435396514" y2="-5.0" style=""></line><line x1="384.5577479517042" y1="0" x2="384.5577479517042" y2="-5.0" style=""></line><line x1="461.26945236375707" y1="0" x2="461.26945236375707" y2="-5.0" style=""></line></g><g><g transform="translate(0.9992258914401797,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(77.71093030349299,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(154.4226347155458,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(231.1343391275986,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(307.8460435396514,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(384.5577479517042,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(461.26945236375707,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t90b2f4df3f5c45d5a6de313fa68e37ac"><clipPath id="tc584ca7be3ec4138a7aa5631d19ecd55"><rect x="553.6094523637571" y="64.99999999999996" width="130.0" height="520.0"></rect></clipPath><g clip-path="url(#tc584ca7be3ec4138a7aa5631d19ecd55)"></g><g class="toyplot-coordinates-Axis" id="t1cbbc636d37e4826bfcb6af1e915da94" transform="translate(553.6094523637571,585.0)"><line x1="0" y1="0" x2="130.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="40.625" y1="0" x2="40.625" y2="-5.0" style=""></line><line x1="81.25" y1="0" x2="81.25" y2="-5.0" style=""></line><line x1="121.875" y1="0" x2="121.875" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(40.625,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(81.25,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(121.875,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g></g><g transform="translate(65.0,22)"><text x="-45.678000000000004" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed count</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t6b0c2c78291d4f86922bc51740658ef1"><clipPath id="td6eb162668ce41b6be4f85acbf8a2c18"><rect x="35.0" y="35.0" width="710.0" height="550.0"></rect></clipPath><g clip-path="url(#td6eb162668ce41b6be4f85acbf8a2c18)"><g class="toytree-Annotation-TipBars" id="t3e854f5956cd4c05986429f4cadd9732" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 553.60945 555.03597 L 602.35945 555.03597 L 602.35945 570 L 553.60945 570 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 3</title></path><path id="TipBar-1" d="M 553.60945 536.33094 L 651.10945 536.33094 L 651.10945 551.29496 L 553.60945 551.29496 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 6</title></path><path id="TipBar-2" d="M 553.60945 517.6259 L 634.85945 517.6259 L 634.85945 532.58993 L 553.60945 532.58993 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 5</title></path><path id="TipBar-3" d="M 553.60945 498.92086 L 618.60945 498.92086 L 618.60945 513.88489 L 553.60945 513.88489 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 4</title></path><path id="TipBar-4" d="M 553.60945 480.21583 L 586.10945 480.21583 L 586.10945 495.17986 L 553.60945 495.17986 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 2</title></path><path id="TipBar-5" d="M 553.60945 461.51079 L 569.85945 461.51079 L 569.85945 476.47482 L 553.60945 476.47482 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 1</title></path><path id="TipBar-6" d="M 553.60945 442.80576 L 553.60945 442.80576 L 553.60945 457.76978 L 553.60945 457.76978 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 0</title></path><path id="TipBar-7" d="M 553.60945 424.10072 L 586.10945 424.10072 L 586.10945 439.06475 L 553.60945 439.06475 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 2</title></path><path id="TipBar-8" d="M 553.60945 405.39568 L 586.10945 405.39568 L 586.10945 420.35971 L 553.60945 420.35971 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 2</title></path><path id="TipBar-9" d="M 553.60945 386.69065 L 602.35945 386.69065 L 602.35945 401.65468 L 553.60945 401.65468 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 3</title></path><path id="TipBar-10" d="M 553.60945 367.98561 L 569.85945 367.98561 L 569.85945 382.94964 L 553.60945 382.94964 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 1</title></path><path id="TipBar-11" d="M 553.60945 349.28058 L 586.10945 349.28058 L 586.10945 364.2446 L 553.60945 364.2446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 2</title></path><path id="TipBar-12" d="M 553.60945 330.57554 L 569.85945 330.57554 L 569.85945 345.53957 L 553.60945 345.53957 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 1</title></path><path id="TipBar-13" d="M 553.60945 311.8705 L 553.60945 311.8705 L 553.60945 326.83453 L 553.60945 326.83453 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 0</title></path><path id="TipBar-14" d="M 553.60945 293.16547 L 569.85945 293.16547 L 569.85945 308.1295 L 553.60945 308.1295 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 1</title></path><path id="TipBar-15" d="M 553.60945 274.46043 L 553.60945 274.46043 L 553.60945 289.42446 L 553.60945 289.42446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 0</title></path><path id="TipBar-16" d="M 553.60945 255.7554 L 586.10945 255.7554 L 586.10945 270.71942 L 553.60945 270.71942 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 2</title></path><path id="TipBar-17" d="M 553.60945 237.05036 L 618.60945 237.05036 L 618.60945 252.01439 L 553.60945 252.01439 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 4</title></path><path id="TipBar-18" d="M 553.60945 218.34532 L 569.85945 218.34532 L 569.85945 233.30935 L 553.60945 233.30935 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 1</title></path><path id="TipBar-19" d="M 553.60945 199.64029 L 553.60945 199.64029 L 553.60945 214.60432 L 553.60945 214.60432 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 0</title></path><path id="TipBar-20" d="M 553.60945 180.93525 L 667.35945 180.93525 L 667.35945 195.89928 L 553.60945 195.89928 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 7</title></path><path id="TipBar-21" d="M 553.60945 162.23022 L 651.10945 162.23022 L 651.10945 177.19424 L 553.60945 177.19424 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 6</title></path><path id="TipBar-22" d="M 553.60945 143.52518 L 634.85945 143.52518 L 634.85945 158.48921 L 553.60945 158.48921 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 5</title></path><path id="TipBar-23" d="M 553.60945 124.82014 L 683.60945 124.82014 L 683.60945 139.78417 L 553.60945 139.78417 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 8</title></path><path id="TipBar-24" d="M 553.60945 106.11511 L 569.85945 106.11511 L 569.85945 121.07914 L 553.60945 121.07914 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 1</title></path><path id="TipBar-25" d="M 553.60945 87.410072 L 553.60945 87.410072 L 553.60945 102.3741 L 553.60945 102.3741 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 0</title></path><path id="TipBar-26" d="M 553.60945 68.705036 L 586.10945 68.705036 L 586.10945 83.669065 L 553.60945 83.669065 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 2</title></path><path id="TipBar-27" d="M 553.60945 50 L 586.10945 50 L 586.10945 64.964029 L 553.60945 64.964029 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 2</title></path></g><g class="toytree-mark-Toytree" id="t340552a89b3e4a77a259faca30f37e05"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 396.2 553.2 L 396.2 562.5 L 511.3 562.5" id="28,0" style=""></path><path d="M 396.2 553.2 L 396.2 543.8 L 511.3 543.8" id="28,1" style=""></path><path d="M 338.7 539.1 L 338.7 525.1 L 511.3 525.1" id="29,2" style=""></path><path d="M 281.1 522.8 L 281.1 506.4 L 511.3 506.4" id="30,3" style=""></path><path d="M 223.6 505.2 L 223.6 487.7 L 511.3 487.7" id="31,4" style=""></path><path d="M 166.1 487.1 L 166.1 469.0 L 511.3 469.0" id="32,5" style=""></path><path d="M 281.1 440.9 L 281.1 450.3 L 511.3 450.3" id="33,6" style=""></path><path d="M 281.1 440.9 L 281.1 431.6 L 511.3 431.6" id="33,7" style=""></path><path d="M 281.1 403.5 L 281.1 412.9 L 511.3 412.9" id="34,8" style=""></path><path d="M 281.1 403.5 L 281.1 394.2 L 511.3 394.2" id="34,9" style=""></path><path d="M 396.2 366.1 L 396.2 375.5 L 511.3 375.5" id="36,10" style=""></path><path d="M 396.2 366.1 L 396.2 356.8 L 511.3 356.8" id="36,11" style=""></path><path d="M 338.7 352.1 L 338.7 338.1 L 511.3 338.1" id="37,12" style=""></path><path d="M 281.1 335.7 L 281.1 319.4 L 511.3 319.4" id="38,13" style=""></path><path d="M 338.7 284.3 L 338.7 300.6 L 511.3 300.6" id="41,14" style=""></path><path d="M 396.2 267.9 L 396.2 281.9 L 511.3 281.9" id="40,15" style=""></path><path d="M 453.7 253.9 L 453.7 263.2 L 511.3 263.2" id="39,16" style=""></path><path d="M 453.7 253.9 L 453.7 244.5 L 511.3 244.5" id="39,17" style=""></path><path d="M 338.7 216.5 L 338.7 225.8 L 511.3 225.8" id="42,18" style=""></path><path d="M 338.7 216.5 L 338.7 207.1 L 511.3 207.1" id="42,19" style=""></path><path d="M 281.1 179.1 L 281.1 188.4 L 511.3 188.4" id="47,20" style=""></path><path d="M 281.1 179.1 L 281.1 169.7 L 511.3 169.7" id="47,21" style=""></path><path d="M 281.1 141.7 L 281.1 151.0 L 511.3 151.0" id="48,22" style=""></path><path d="M 281.1 141.7 L 281.1 132.3 L 511.3 132.3" id="48,23" style=""></path><path d="M 166.1 137.0 L 166.1 113.6 L 511.3 113.6" id="50,24" style=""></path><path d="M 166.1 80.9 L 166.1 94.9 L 511.3 94.9" id="52,25" style=""></path><path d="M 223.6 66.8 L 223.6 76.2 L 511.3 76.2" id="51,26" style=""></path><path d="M 223.6 66.8 L 223.6 57.5 L 511.3 57.5" id="51,27" style=""></path><path d="M 338.7 539.1 L 338.7 553.2 L 396.2 553.2" id="29,28" style=""></path><path d="M 281.1 522.8 L 281.1 539.1 L 338.7 539.1" id="30,29" style=""></path><path d="M 223.6 505.2 L 223.6 522.8 L 281.1 522.8" id="31,30" style=""></path><path d="M 166.1 487.1 L 166.1 505.2 L 223.6 505.2" id="32,31" style=""></path><path d="M 108.5 422.4 L 108.5 487.1 L 166.1 487.1" id="46,32" style=""></path><path d="M 223.6 422.2 L 223.6 440.9 L 281.1 440.9" id="35,33" style=""></path><path d="M 223.6 422.2 L 223.6 403.5 L 281.1 403.5" id="35,34" style=""></path><path d="M 166.1 357.6 L 166.1 422.2 L 223.6 422.2" id="45,35" style=""></path><path d="M 338.7 352.1 L 338.7 366.1 L 396.2 366.1" id="37,36" style=""></path><path d="M 281.1 335.7 L 281.1 352.1 L 338.7 352.1" id="38,37" style=""></path><path d="M 223.6 293.0 L 223.6 335.7 L 281.1 335.7" id="44,38" style=""></path><path d="M 396.2 267.9 L 396.2 253.9 L 453.7 253.9" id="40,39" style=""></path><path d="M 338.7 284.3 L 338.7 267.9 L 396.2 267.9" id="41,40" style=""></path><path d="M 281.1 250.4 L 281.1 284.3 L 338.7 284.3" id="43,41" style=""></path><path d="M 281.1 250.4 L 281.1 216.5 L 338.7 216.5" id="43,42" style=""></path><path d="M 223.6 293.0 L 223.6 250.4 L 281.1 250.4" id="44,43" style=""></path><path d="M 166.1 357.6 L 166.1 293.0 L 223.6 293.0" id="45,44" style=""></path><path d="M 108.5 422.4 L 108.5 357.6 L 166.1 357.6" id="46,45" style=""></path><path d="M 51.0 265.6 L 51.0 422.4 L 108.5 422.4" id="54,46" style=""></path><path d="M 223.6 160.4 L 223.6 179.1 L 281.1 179.1" id="49,47" style=""></path><path d="M 223.6 160.4 L 223.6 141.7 L 281.1 141.7" id="49,48" style=""></path><path d="M 166.1 137.0 L 166.1 160.4 L 223.6 160.4" id="50,49" style=""></path><path d="M 108.5 108.9 L 108.5 137.0 L 166.1 137.0" id="53,50" style=""></path><path d="M 166.1 80.9 L 166.1 66.8 L 223.6 66.8" id="52,51" style=""></path><path d="M 108.5 108.9 L 108.5 80.9 L 166.1 80.9" id="53,52" style=""></path><path d="M 51.0 265.6 L 51.0 108.9 L 108.5 108.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(511.269,562.518)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(511.269,543.813)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(511.269,525.108)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(511.269,506.403)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(511.269,487.698)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(511.269,468.993)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(511.269,450.288)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(511.269,431.583)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(511.269,412.878)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(511.269,394.173)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(511.269,375.468)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(511.269,356.763)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(511.269,338.058)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(511.269,319.353)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(511.269,300.647)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(511.269,281.942)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(511.269,263.237)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(511.269,244.532)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(511.269,225.827)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(511.269,207.122)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(511.269,188.417)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(511.269,169.712)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(511.269,151.007)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(511.269,132.302)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(511.269,113.597)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(511.269,94.8921)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(511.269,76.1871)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(511.269,57.482)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toytree-Annotation-TipLabels" id="t4281433dac2044208803d72e109313af"><g class="toytree-Annotation-TipLabel" transform="translate(511.269,562.518)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">4.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,543.813)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">4.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,525.108)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">8.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,506.403)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">3.6</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,487.698)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">3.4</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,468.993)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">2.6</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,450.288)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,431.583)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.2</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,412.878)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,394.173)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">2.0</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,375.468)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,356.763)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.3</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,338.058)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,319.353)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,300.647)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,281.942)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.0</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,263.237)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.6</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,244.532)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">2.9</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,225.827)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.8</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,207.122)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.3</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,188.417)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">7.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,169.712)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">5.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,151.007)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">3.0</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,132.302)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">9.9</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,113.597)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.9</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,94.8921)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,76.1871)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.8</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,57.482)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.8</text></g></g></g><g transform="translate(390.0,42.0)"><text x="-185.556" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Poisson counts in bars; conditional means in dark cyan</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t61f09db771ee43218e0d04d429af8aff";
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
        })(modules["toyplot.coordinates.Axis"],"t01a0f7602b6c44df953413ebc643bbbf",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.4256660656458864, "min": -3.0065128646214982}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 680.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1cbbc636d37e4826bfcb6af1e915da94",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 130.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
poisson.head()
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
      <th>count</th>
      <th>eta</th>
      <th>mu</th>
    </tr>
    <tr>
      <th>name</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>r0</th>
      <td>3</td>
      <td>1.543395</td>
      <td>4.680456</td>
    </tr>
    <tr>
      <th>r1</th>
      <td>6</td>
      <td>1.544968</td>
      <td>4.687821</td>
    </tr>
    <tr>
      <th>r2</th>
      <td>5</td>
      <td>2.087159</td>
      <td>8.061979</td>
    </tr>
    <tr>
      <th>r3</th>
      <td>4</td>
      <td>1.290894</td>
      <td>3.636036</td>
    </tr>
    <tr>
      <th>r4</th>
      <td>2</td>
      <td>1.216596</td>
      <td>3.375677</td>
    </tr>
  </tbody>
</table>
</div>



The current [PGLM fitter](pcm-pglm.md) uses approximate pruning/IRLS updates. Its objective is not the exact integrated likelihood of this latent generator. The following handoff is useful for examining the returned diagnostics, but a finite coefficient or a close estimate does not establish successful latent-model inference. The analysis notebook describes the observed convergence and uncertainty limitations.


```python
count_data = predictors.assign(count=poisson["count"])
pglm_fit = tree.pcm.pglm(
    "count ~ x_cont + x_disc", data=count_data,
    family="poisson", link="log", lambda_=0.7,
)
pd.Series({"converged": pglm_fit.converged, "iterations": pglm_fit.irls_iterations,
           "message": pglm_fit.optimizer_message})
```




    converged                               True
    iterations                                 9
    message       IRLS converged; IRLS converged
    dtype: object



### Binary, overdispersed, positive, and proportion responses

The family specifies the support and conditional variance of the observations. The link determines how a linear predictor becomes an allowed mean. Required dispersion parameters belong in `family_params`.

| Family | Link | Observations and conditional variance |
| --- | --- | --- |
| `binomial` / `bernoulli` | `logit` | A single 0/1 outcome; variance `mu * (1 - mu)` |
| `poisson` | `log` | Nonnegative integers; variance `mu` |
| `negative_binomial` | `log` | Nonnegative integers; `alpha` gives variance `mu + alpha * mu**2` |
| `gamma` | `log` or `inverse` | Positive continuous values; `dispersion` gives variance `dispersion * mu**2` |
| `beta` | `logit` | Continuous proportions in (0, 1); `phi` gives variance `mu * (1 - mu) / (1 + phi)` |

The small examples below use `sigma2=0` to isolate **observation sampling** around the fixed-effect mean. Unlike Gaussian PGLS, zero latent variance does not make these responses deterministic. Each panel shows sampled observations against their generating conditional means. The common coefficient values do not imply comparable effects on the response scale when the links differ.


```python
family_examples = [
    ("binomial", "logit", None),
    ("negative_binomial", "log", {"alpha": 0.7}),
    ("gamma", "log", {"dispersion": 0.4}),
    ("beta", "logit", {"phi": 12.0}),
]
canvas = toyplot.Canvas(width=780, height=650)
for panel, (family, link, parameters) in enumerate(family_examples):
    sample = tree.pcm.simulate_pglm_trait(
        formula="response ~ x_cont", betas={"Intercept": 0.2, "x_cont": 0.5},
        family=family, link=link, family_params=parameters,
        data=predictors, sigma2=0.0, return_latent=True, seed=60 + panel,
    )
    axes = canvas.cartesian(grid=(2, 2, panel), xlabel="Conditional mean mu",
                            ylabel="Sampled response", label=f"{family} / {link}")
    axes.scatterplot(sample.mu, sample.response, color="darkcyan", size=6);
```


<div class="toyplot" id="t44d6941599574fc3853012878f53442f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="650.0px" viewBox="0 0 780.0 650.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0b1558b9470e4de1af130be743163ea0"><g class="toyplot-coordinates-Cartesian" id="t0f9476017885408d9df5a7d3366eb2f1"><clipPath id="t368c2623bc714433bcb13faa839ebd3c"><rect x="40.0" y="40.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#t368c2623bc714433bcb13faa839ebd3c)"><g class="toyplot-mark-Point" id="te1949d7eebf643ebbef9aa2f994671ca"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(300.9948502198132, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.34269945778976, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(279.53916860613964, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(255.84004539274, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.34590781324937, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.49787863593085, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(198.60039060480534, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.02346808785947, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.57056383081198, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.00760964845446, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(129.6460949013281, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(78.87899621662413, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.44758775288568, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(86.00261478506972, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.1474266136983, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(149.31035610081705, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.009923197026, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.07596319912665, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(217.79916236201356, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(158.12943977408125, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(247.95110936316863, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(263.65060306274614, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(259.2131381896837, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.6958695500997, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(234.06636245199448, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.56991314218239, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.48305270412692, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(107.01648289598172, 52.92207792207795)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t75ee96de480b4c6693135c47bfe7ad8e" transform="translate(50.0,275.0)translate(0,10.0)"><line x1="2.5699131421823984" y1="0" x2="250.9948502198132" y2="0" style=""></line><g><g transform="translate(5.196957066437442,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(100.13130471095829,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.06565235547913,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(290.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="ta128077e19864612a940f2c76d71deef" transform="translate(50.0,275.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.922077922077922" y1="0" x2="222.07792207792204" y2="0" style=""></line><g><g transform="translate(2.922077922077922,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(112.49999999999997,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(222.07792207792204,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(195.0,42.0)"><text x="-49.399" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">binomial / logit</text></g></g><g class="toyplot-coordinates-Cartesian" id="t349f1bbdcd5e44ceaf046f74d22e5c80"><clipPath id="tf0adcbbb29d94ebabde488c12d32fa5f"><rect x="430.0" y="40.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#tf0adcbbb29d94ebabde488c12d32fa5f)"><g class="toyplot-mark-Point" id="t0c34abdee2f247b48b249852f7c07245"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(721.479498044193, 142.6180021953897)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(619.9969151676037, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.1564467971446, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(553.1673831119787, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(620.0087248137579, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(503.74467193128925, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(494.31254712848875, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(531.4028669671568, 68.52360043907792)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(506.1144974640778, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(498.4197951050434, 216.71240395170142)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(465.94633224104854, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(454.6372123234747, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(464.8080505075982, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(455.95143348269704, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(498.51377397002193, 179.66520307354557)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(471.9447788539502, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(498.4213485874525, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(520.1127861438622, 216.71240395170142)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(507.9078818081794, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(475.05630031652356, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(540.7069472728182, 198.1888035126235)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(568.0407670892675, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(559.2378334242429, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(629.0267601910951, 87.04720087815588)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(523.2838896088651, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(450.34806928434006, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(518.493671445524, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(460.2964397732137, 272.2832052689352)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t86eeeba63c224b9ba3e9358bad1fd3c3" transform="translate(440.0,275.0)translate(0,10.0)"><line x1="10.348069284340015" y1="0" x2="281.479498044193" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(96.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(193.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(290.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t655662303aa24466b1fa0ab145efd3c3" transform="translate(440.0,275.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.716794731064764" y1="0" x2="206.47639956092206" y2="0" style=""></line><g><g transform="translate(2.716794731064764,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(76.8111964873765,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(150.90559824368827,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(225.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(585.0,42.0)"><text x="-77.41300000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">negative_binomial / log</text></g></g><g class="toyplot-coordinates-Cartesian" id="tdba56f029587456dab1eb94011493c81"><clipPath id="t68eb87a0d57448cb9a64f1129a534aa3"><rect x="40.0" y="365.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#t68eb87a0d57448cb9a64f1129a534aa3)"><g class="toyplot-mark-Point" id="tb2fc25a702e44dc4b11d1655409bbb02"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.47949804419295, 535.172227171473)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.99691516760373, 534.8047079096672)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.15644679714453, 556.887063915621)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(163.16738311197872, 551.5225733594156)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(230.00872481375788, 569.3576135642032)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(113.74467193128925, 586.9755254454617)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(104.31254712848879, 587.3926946017149)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(141.4028669671569, 497.1530537305648)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(116.11449746407777, 567.606091763842)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.41979510504345, 577.3984311441344)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(75.9463322410486, 581.6079619831304)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(64.63721232347478, 563.3341495739662)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(74.80805050759821, 579.8190142802615)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(65.95143348269703, 597.2225802299109)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.51377397002193, 578.4188369969612)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(81.94477885395015, 577.0955124697047)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.42134858745247, 583.1456940295317)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(130.11278614386225, 566.3962444521889)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(117.90788180817937, 559.7258300343672)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(85.05630031652356, 585.069391791705)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.70694727281824, 476.9158541281728)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(178.04076708926752, 388.91609747323156)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.23783342424292, 515.4032251455802)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(239.02676019109512, 445.24196284495986)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(133.28388960886514, 542.9098475761225)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(60.34806928434001, 593.729907894337)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(128.493671445524, 568.9096716512109)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(70.2964397732137, 593.1903251047147)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="te302486526994bd2b6ffcb0159550d0a" transform="translate(50.0,600.0)translate(0,10.0)"><line x1="10.348069284340015" y1="0" x2="281.479498044193" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(96.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(193.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(290.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tcc3660d146ba4b8fa1da91b0f0fe0e3e" transform="translate(50.0,600.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.777419770089059" y1="0" x2="211.08390252676847" y2="0" style=""></line><g><g transform="translate(0.5583174667076901,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(75.37221164447179,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(150.1861058222359,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(225.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(195.0,367.0)"><text x="-40.845" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">gamma / log</text></g></g><g class="toyplot-coordinates-Cartesian" id="t661c62d253c84cd28e9499d9f0a22ff0"><clipPath id="tbdc7f0b8efd0478aacc1788a23efe43f"><rect x="430.0" y="365.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#tbdc7f0b8efd0478aacc1788a23efe43f)"><g class="toyplot-mark-Point" id="ta3a23cb61e4e43dda86a37248ebb7f67"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(690.9948502198132, 377.6070336160313)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(672.3426994577898, 425.00685785997143)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(669.5391686061396, 416.5769571645456)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(645.84004539274, 392.3963206468871)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(672.3459078132494, 398.9591908077331)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(602.4978786359309, 455.87499867161745)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.6003906048053, 480.0195296061439)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(631.0234680878596, 426.18075308900836)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(605.570563830812, 437.5345333241872)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.0076096484545, 444.13506227278316)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(519.6460949013281, 544.3815666787467)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(468.87899621662416, 553.8320085693961)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.4475877528856, 469.7689357399138)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.00261478506974, 489.0382579492792)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.1474266136983, 469.87221718959444)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.310356100817, 463.7225539757686)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.009923197026, 484.9285978512526)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(621.0759631991266, 426.57714688978933)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(607.7991623620136, 503.0372588988658)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(548.1294397740812, 447.87573886275743)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(637.9511093631686, 422.4055478543704)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(653.6506030627461, 389.71120333150554)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(649.2131381896837, 402.8492134232269)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(674.6958695500996, 398.7031055523451)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(624.0663624519945, 477.6677789586058)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(442.5699131421824, 545.3784659403232)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(619.483052704127, 403.05099167695636)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.01648289598177, 573.1345548183752)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tf799fedf386b45dd8ad7b39de0210ddc" transform="translate(440.0,600.0)translate(0,10.0)"><line x1="2.5699131421823984" y1="0" x2="250.9948502198132" y2="0" style=""></line><g><g transform="translate(5.196957066437442,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(100.13130471095829,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.06565235547913,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(290.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t2882b67408a44befb0f3f369586eec33" transform="translate(440.0,600.0)rotate(-90.0)translate(0,-10.0)"><line x1="26.865445181624814" y1="0" x2="222.39296638396874" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(111.75653070001223,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(223.51306140002447,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(585.0,367.0)"><text x="-35.007" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">beta / logit</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t44d6941599574fc3853012878f53442f";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t0b1558b9470e4de1af130be743163ea0";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te1949d7eebf643ebbef9aa2f994671ca","data","point",["x", "y0"],[[0.89728388421059, 0.8481653322196239, 0.8407825173554299, 0.778373274016706, 0.8481737810991369, 0.6642360627960033, 0.6276384340769324, 0.7393553166795976, 0.672327668392712, 0.644511197209094, 0.4460542724580135, 0.31236425418664976, 0.4349979286461731, 0.33112358298911804, 0.6448793910417608, 0.4978381148906841, 0.6445172897051952, 0.7131595689456451, 0.6781964571569917, 0.5210622795162394, 0.7575985591076425, 0.7989415874454046, 0.7872559726411653, 0.8543621675871594, 0.7210344828389426, 0.24308194560389265, 0.7089648003120513, 0.38646147868309244], [1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t75ee96de480b4c6693135c47bfe7ad8e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.23631433934244403}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta128077e19864612a940f2c76d71deef",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0133333333333334, "min": -0.013333333333333334}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0c34abdee2f247b48b249852f7c07245","data","point",["x", "y0"],[[8.735570628957714, 5.586111160373909, 5.28071731439414, 3.5120912000269255, 5.586477666633865, 1.9782829220055282, 1.685561807435859, 2.836640698980731, 2.0518292316437927, 1.813028123949624, 0.8052310005842667, 0.4542583134871481, 0.7699050157530483, 0.4950444873940458, 1.8159447094144736, 0.9913896885708668, 1.813076335472663, 2.486258880326759, 2.1074859871503944, 1.0879541477541799, 3.1253880188116003, 3.973678978632441, 3.700484485579953, 5.86634773006847, 2.584672436137194, 0.3211469777898625, 2.436010493136952, 0.6298895102031837], [7.0, 0.0, 2.0, 2.0, 1.0, 0.0, 0.0, 11.0, 1.0, 3.0, 1.0, 1.0, 1.0, 0.0, 5.0, 0.0, 1.0, 3.0, 0.0, 2.0, 4.0, 0.0, 1.0, 10.0, 0.0, 1.0, 2.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t86eeeba63c224b9ba3e9358bad1fd3c3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t655662303aa24466b1fa0ab145efd3c3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.0, "min": -0.14666666666666667}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb2fc25a702e44dc4b11d1655409bbb02","data","point",["x", "y0"],[[8.735570628957714, 5.586111160373909, 5.28071731439414, 3.5120912000269255, 5.586477666633865, 1.9782829220055282, 1.685561807435859, 2.836640698980731, 2.0518292316437927, 1.813028123949624, 0.8052310005842667, 0.4542583134871481, 0.7699050157530483, 0.4950444873940458, 1.8159447094144736, 0.9913896885708668, 1.813076335472663, 2.486258880326759, 2.1074859871503944, 1.0879541477541799, 3.1253880188116003, 3.973678978632441, 3.700484485579953, 5.86634773006847, 2.584672436137194, 0.3211469777898625, 2.436010493136952, 0.6298895102031837], [3.436230987207253, 3.4558807736991883, 2.27522542893212, 2.562043304951724, 1.6084749657654098, 0.6665156104939567, 0.644211242523912, 5.468964284077027, 1.7021218381605034, 1.1785645771509359, 0.9534977825261973, 1.930525518349925, 1.049145668391789, 0.11864653365636042, 1.1240075532696672, 1.194760428349917, 0.8712813940704611, 1.766807539924852, 2.1234479469579206, 0.7684289609327082, 6.550966488336395, 11.255961870389172, 4.493200537751967, 8.244442901044074, 3.022531340119551, 0.30538576833782627, 1.6324246300846095, 0.3342351041759126]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te302486526994bd2b6ffcb0159550d0a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tcc3660d146ba4b8fa1da91b0f0fe0e3e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.0, "min": -0.02985100416674373}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta3a23cb61e4e43dda86a37248ebb7f67","data","point",["x", "y0"],[[0.89728388421059, 0.8481653322196239, 0.8407825173554299, 0.778373274016706, 0.8481737810991369, 0.6642360627960033, 0.6276384340769324, 0.7393553166795976, 0.672327668392712, 0.644511197209094, 0.4460542724580135, 0.31236425418664976, 0.4349979286461731, 0.33112358298911804, 0.6448793910417608, 0.4978381148906841, 0.6445172897051952, 0.7131595689456451, 0.6781964571569917, 0.5210622795162394, 0.7575985591076425, 0.7989415874454046, 0.7872559726411653, 0.8543621675871594, 0.7210344828389426, 0.24308194560389265, 0.7089648003120513, 0.38646147868309244], [0.994988682052674, 0.7829213247938154, 0.8206367971810811, 0.9288212422698721, 0.8994588859058281, 0.644816908799974, 0.5367940005041826, 0.7776693040766188, 0.7268723610968133, 0.6973415188844967, 0.24883750852354947, 0.206556123125066, 0.5826552750177307, 0.4964441064682611, 0.5821931926274054, 0.6097068563717345, 0.514830772877306, 0.7758958336659949, 0.4338124156762302, 0.6806056889220609, 0.7945596155912621, 0.940834487932397, 0.8820548801124851, 0.9006046142752749, 0.5473157598716547, 0.24437736979459962, 0.8811521218912628, 0.12019630984134456]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf799fedf386b45dd8ad7b39de0210ddc",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.23631433934244403}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2882b67408a44befb0f3f369586eec33",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.006652580348825, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Larger negative-binomial alpha allows more dispersion in counts. Larger Beta phi concentrates proportions around their mean. A Gamma inverse link requires a positive linear predictor so that its inverse is a valid mean; arbitrary Gaussian latent noise can violate that requirement. Gamma/inverse simulation is supported, but the current PGLM fitter does not implement that fitting path. Beta endpoints can also occur through floating-point saturation under extreme parameters; strict endpoint handling in the fitter is discussed on [the PGLM page](pcm-pglm.md).

These distinctions matter when designing recovery studies. Before expecting a fitter to recover a simulator’s parameters, match the link, family dispersion, root normalization, predictors, and the statistical quantity that the estimator targets.

## Validation, limitations, and comparison with R

The [simulation validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation) checks latent covariance, response-family moments, zero latent variance, formula alignment, and reproducible streams against independent expectations. Its recorded binomial recovery experiment exposed differences between this latent generator and the approximate fitter; it was reported as diagnostic evidence rather than treated as an exact likelihood-matching gate.

The [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) audits the implemented family/link paths and reports convergence, bias, and interval coverage, separating zero and positive latent variance. The [PGLM analysis page](pcm-pglm.md) explains the approximate IRLS objective, reported stalls, and uncertainty limitations. These remain relevant even if a simulator produces valid observations for the requested family.

No direct R benchmark of this generator or demonstration of better PGLM inference than an R implementation is established. Agreement in Gaussian covariance calculations elsewhere is not evidence that this approximate estimator equals a fitted latent phylogenetic GLMM.

## References

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. Regression with phylogenetic dependence.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.
