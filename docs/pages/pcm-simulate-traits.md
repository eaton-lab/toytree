<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate traits for comparative inference

Trait simulation in phylogenetic comparative methods (PCM) is an explicit *data-generating model* for evolutionary hypotheses. We specify how change accumulates on a tree, generate observations with known parameters, and ask what those observations look like or how well an analysis recovers their origin. This simulation-to-inference loop is useful for method validation, power analysis, and conceptual understanding.

For example, we might ask how strongly related species resemble one another under Brownian motion, whether a rapidly evolving discrete character retains much information about its history, or how residual phylogenetic covariance affects a regression. A simulator lets us isolate these choices. A single realization is a useful demonstration; repeated independent realizations are needed to measure bias, uncertainty, or statistical power.

This notebook works through the five public trait simulators, with separate examples for continuous models, categorical states, correlated traits, Gaussian regression, and non-Gaussian responses. Each example first displays the simulated data and then points to the appropriate analysis.

## Choose the data-generating model

A continuous trait, such as log body size, can take any real value. A discrete trait, such as habitat class, occupies one of a finite set of states. A regression simulator adds another distinction: it generates a response **conditional on supplied predictors**, rather than treating the response as a single freely evolving trait.

| Simulator | What you specify | What you can analyze next |
| --- | --- | --- |
| `simulate_continuous_trait` | BM diffusion, OU attraction, or an EB rate trend | [Continuous fitting](pcm-fit-continuous.md), [signal](phylogenetic_signal.md), [PIC](pcm-pic.md), [ancestral states](pcm-ancestral-state-reconstruction.md) |
| `simulate_discrete_trait` | ER, SYM, or ARD transition rates and a root prior | [CTMC fitting](pcm-fit-discrete.md), [ancestral states](pcm-ancestral-state-reconstruction.md), [stochastic mapping](pcm-stochastic-mapping.md) |
| `simulate_multivariate_continuous_trait` | Diffusion covariance among traits, optionally with OU or EB parameters | [Covariance concepts](pcm-covariance.md), [PIC](pcm-pic.md), and carefully specified [PGLS](pgls.md) questions |
| `simulate_pgls_trait` | A formula, coefficients, and Gaussian residual covariance | [PGLS fitting](pgls.md) |
| `simulate_pglm_trait` | A formula, coefficients, latent covariance, and a response family/link | [PGLM fitting and its current limitations](pcm-pglm.md) |

The continuous framework builds on [Felsenstein (1985), Hansen (1997), and Harmon et al. (2010)](#references). The discrete examples use CTMC models; regression examples distinguish the trait mean from residual phylogenetic structure, following the comparative-regression framework of [Grafen (1989) and Pagel (1999)](#references).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=4, suppress=True)

# One tree shared by the examples; branch lengths represent Myr.
tree = toytree.rtree.unittree(ntips=28, treeheight=3.0, seed=123)
```

## Brownian motion: changes accumulate along branches

Brownian motion (BM) is a useful starting model when changes have no preferred direction and their variance accumulates in proportion to elapsed time. Across a branch of length $t$, the increment is normally distributed with mean zero and variance $sigma^2 t$. The parameter `params` is **the variance rate** $sigma^2$, not its square root. If branches are measured in Myr and the trait in log-size units, the rate is in log-size²/Myr.

Here we simulate a trait called `size` with rate 1.0 and root state 5. The name could represent a transformed size measurement; BM itself does not constrain observations to be positive. The model does not produce a directional trend in expectation, but an individual realization can look as though a trend occurred.

`inplace=True` saves the values as a tree feature while still returning a Series. The default `tips_only=False` retains simulated internal states, so we can display the known node values as well as the tips. The colors below show those states; the bars give tip values their own quantitative scale. Canvas objects render automatically in notebook output cells, as described in [drawing basics](drawing-basics.md).


```python
bm = tree.pcm.simulate_continuous_trait(
    model="bm",
    params=1.0,
    root_state=5.0,
    name="size",
    inplace=True,
    seed=10,
)

# Keep node states visible and add a separate scale for observed tip values.
canvas, axes, mark = tree.draw(
    width=700, height=620, node_colors=("size", "BlueRed"),
    node_sizes=8, node_mask=False, scale_bar=True,
    label="BM realization: simulated node states and tip values",
)
bars = tree.annotate.add_tip_bars(axes, data="size", color="steelblue", depth=130)
tree.annotate.add_axes_scale_bar_to_mark(axes, mark=bars, label="Size (trait units)");
```


<div class="toyplot" id="tf67d6ec164774529bd3856236ed91ee3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="620.0px" viewBox="0 0 700.0 620.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5e5e002f45f04e2b8b74ee53e31f9f01"><g class="toyplot-coordinates-Cartesian" id="t1e0b52f42f6041cc85290f3bd589ce8e"><clipPath id="t0dfef39e50a54400a4c162f56b60c0ae"><rect x="50.0" y="64.71798561151081" width="600.0" height="520.0"></rect></clipPath><g clip-path="url(#t0dfef39e50a54400a4c162f56b60c0ae)"></g><g class="toyplot-coordinates-Axis" id="te0f8a72d7e7a450383034733af34f679" transform="translate(50.0,584.7179856115108)"><line x1="5.491141216356005" y1="0" x2="427.93758595876426" y2="0" style=""></line><g><line x1="5.491141216356005" y1="0" x2="5.491141216356005" y2="-5.0" style=""></line><line x1="75.89888200675739" y1="0" x2="75.89888200675739" y2="-5.0" style=""></line><line x1="146.30662279715875" y1="0" x2="146.30662279715875" y2="-5.0" style=""></line><line x1="216.71436358756014" y1="0" x2="216.71436358756014" y2="-5.0" style=""></line><line x1="287.12210437796153" y1="0" x2="287.12210437796153" y2="-5.0" style=""></line><line x1="357.5298451683629" y1="0" x2="357.5298451683629" y2="-5.0" style=""></line><line x1="427.93758595876426" y1="0" x2="427.93758595876426" y2="-5.0" style=""></line></g><g><g transform="translate(5.491141216356005,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(75.89888200675739,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(146.30662279715875,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(216.71436358756014,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(287.12210437796153,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(357.5298451683629,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(427.93758595876426,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2588ea2d6edf489f959c025af8fc9d60"><clipPath id="t483cd6aed4b648918223808c66129b5c"><rect x="520.2775859587642" y="64.99999999999996" width="130.0" height="520.0"></rect></clipPath><g clip-path="url(#t483cd6aed4b648918223808c66129b5c)"></g><g class="toyplot-coordinates-Axis" id="t1e7f32c39fa44c8b8efa72a0a85e37b0" transform="translate(520.2775859587642,585.0)"><line x1="0" y1="0" x2="np.float64(130.0)" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="35.22813287806356" y1="0" x2="35.22813287806356" y2="-5.0" style=""></line><line x1="70.45626575612712" y1="0" x2="70.45626575612712" y2="-5.0" style=""></line><line x1="105.68439863419067" y1="0" x2="105.68439863419067" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(35.22813287806356,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(70.45626575612712,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(105.68439863419067,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g></g><g transform="translate(65.0,22)"><text x="-45.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size (trait units)</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t484ccc916a4a47d4b2cca0c677d83fa1"><clipPath id="t7be232031d8644f6894203be4a99ed43"><rect x="35.0" y="35.0" width="630.0" height="550.0"></rect></clipPath><g clip-path="url(#t7be232031d8644f6894203be4a99ed43)"><g class="toytree-Annotation-TipBars" id="t63017c4f927741d9bf668eb6d9c9133e" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 520.27759 555.03597 L 576.83119 555.03597 L 576.83119 570 L 520.27759 570 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 3.21070662624</title></path><path id="TipBar-1" d="M 520.27759 536.33094 L 577.55616 536.33094 L 577.55616 551.29496 L 520.27759 551.29496 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 3.25186542323</title></path><path id="TipBar-2" d="M 520.27759 517.6259 L 612.6128 517.6259 L 612.6128 532.58993 L 520.27759 532.58993 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 5.24212934357</title></path><path id="TipBar-3" d="M 520.27759 498.92086 L 575.71675 498.92086 L 575.71675 513.88489 L 520.27759 513.88489 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 3.14743702262</title></path><path id="TipBar-4" d="M 520.27759 480.21583 L 594.02855 480.21583 L 594.02855 495.17986 L 520.27759 495.17986 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 4.18704921527</title></path><path id="TipBar-5" d="M 520.27759 461.51079 L 621.60519 461.51079 L 621.60519 476.47482 L 520.27759 476.47482 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 5.75265271085</title></path><path id="TipBar-6" d="M 520.27759 442.80576 L 581.27709 442.80576 L 581.27709 457.76978 L 520.27759 457.76978 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 3.46311316332</title></path><path id="TipBar-7" d="M 520.27759 424.10072 L 614.16581 424.10072 L 614.16581 439.06475 L 520.27759 439.06475 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 5.33029779361</title></path><path id="TipBar-8" d="M 520.27759 405.39568 L 650.27759 405.39568 L 650.27759 420.35971 L 520.27759 420.35971 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 7.38046495112</title></path><path id="TipBar-9" d="M 520.27759 386.69065 L 614.84993 386.69065 L 614.84993 401.65468 L 520.27759 401.65468 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 5.36913774102</title></path><path id="TipBar-10" d="M 520.27759 367.98561 L 596.64934 367.98561 L 596.64934 382.94964 L 520.27759 382.94964 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 4.33583892894</title></path><path id="TipBar-11" d="M 520.27759 349.28058 L 600.65226 349.28058 L 600.65226 364.2446 L 520.27759 364.2446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 4.56309593808</title></path><path id="TipBar-12" d="M 520.27759 330.57554 L 595.14974 330.57554 L 595.14974 345.53957 L 520.27759 345.53957 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 4.25070212833</title></path><path id="TipBar-13" d="M 520.27759 311.8705 L 591.2963 311.8705 L 591.2963 326.83453 L 520.27759 326.83453 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 4.03193188476</title></path><path id="TipBar-14" d="M 520.27759 293.16547 L 601.22001 293.16547 L 601.22001 308.1295 L 520.27759 308.1295 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 4.59532841652</title></path><path id="TipBar-15" d="M 520.27759 274.46043 L 614.68946 274.46043 L 614.68946 289.42446 L 520.27759 289.42446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 5.36002687981</title></path><path id="TipBar-16" d="M 520.27759 255.7554 L 597.9525 255.7554 L 597.9525 270.71942 L 520.27759 270.71942 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 4.40982269324</title></path><path id="TipBar-17" d="M 520.27759 237.05036 L 596.95314 237.05036 L 596.95314 252.01439 L 520.27759 252.01439 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 4.35308622016</title></path><path id="TipBar-18" d="M 520.27759 218.34532 L 629.74758 218.34532 L 629.74758 233.30935 L 520.27759 233.30935 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 6.2149189179</title></path><path id="TipBar-19" d="M 520.27759 199.64029 L 602.36824 199.64029 L 602.36824 214.60432 L 520.27759 214.60432 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 4.66051693206</title></path><path id="TipBar-20" d="M 520.27759 180.93525 L 601.94237 180.93525 L 601.94237 195.89928 L 520.27759 195.89928 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 4.63633878348</title></path><path id="TipBar-21" d="M 520.27759 162.23022 L 609.39694 162.23022 L 609.39694 177.19424 L 520.27759 177.19424 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 5.05955610173</title></path><path id="TipBar-22" d="M 520.27759 143.52518 L 558.20921 143.52518 L 558.20921 158.48921 L 520.27759 158.48921 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 2.15348469848</title></path><path id="TipBar-23" d="M 520.27759 124.82014 L 592.87403 124.82014 L 592.87403 139.78417 L 520.27759 139.78417 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 4.12150404892</title></path><path id="TipBar-24" d="M 520.27759 106.11511 L 615.973 106.11511 L 615.973 121.07914 L 520.27759 121.07914 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 5.4328975281</title></path><path id="TipBar-25" d="M 520.27759 87.410072 L 614.61736 87.410072 L 614.61736 102.3741 L 520.27759 102.3741 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 5.3559338584</title></path><path id="TipBar-26" d="M 520.27759 68.705036 L 604.64791 68.705036 L 604.64791 83.669065 L 520.27759 83.669065 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 4.78994022258</title></path><path id="TipBar-27" d="M 520.27759 50 L 569.9829 50 L 569.9829 64.964029 L 520.27759 64.964029 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 2.82191020914</title></path></g><g class="toytree-mark-Toytree" id="t1e9ed967d2f747ef8d625bb37b931a21"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 553.2 L 372.3 562.5 L 477.9 562.5" id="28,0" style=""></path><path d="M 372.3 553.2 L 372.3 543.8 L 477.9 543.8" id="28,1" style=""></path><path d="M 319.5 539.1 L 319.5 525.1 L 477.9 525.1" id="29,2" style=""></path><path d="M 266.7 522.8 L 266.7 506.4 L 477.9 506.4" id="30,3" style=""></path><path d="M 213.9 505.2 L 213.9 487.7 L 477.9 487.7" id="31,4" style=""></path><path d="M 161.1 487.1 L 161.1 469.0 L 477.9 469.0" id="32,5" style=""></path><path d="M 266.7 440.9 L 266.7 450.3 L 477.9 450.3" id="33,6" style=""></path><path d="M 266.7 440.9 L 266.7 431.6 L 477.9 431.6" id="33,7" style=""></path><path d="M 266.7 403.5 L 266.7 412.9 L 477.9 412.9" id="34,8" style=""></path><path d="M 266.7 403.5 L 266.7 394.2 L 477.9 394.2" id="34,9" style=""></path><path d="M 372.3 366.1 L 372.3 375.5 L 477.9 375.5" id="36,10" style=""></path><path d="M 372.3 366.1 L 372.3 356.8 L 477.9 356.8" id="36,11" style=""></path><path d="M 319.5 352.1 L 319.5 338.1 L 477.9 338.1" id="37,12" style=""></path><path d="M 266.7 335.7 L 266.7 319.4 L 477.9 319.4" id="38,13" style=""></path><path d="M 319.5 284.3 L 319.5 300.6 L 477.9 300.6" id="41,14" style=""></path><path d="M 372.3 267.9 L 372.3 281.9 L 477.9 281.9" id="40,15" style=""></path><path d="M 425.1 253.9 L 425.1 263.2 L 477.9 263.2" id="39,16" style=""></path><path d="M 425.1 253.9 L 425.1 244.5 L 477.9 244.5" id="39,17" style=""></path><path d="M 319.5 216.5 L 319.5 225.8 L 477.9 225.8" id="42,18" style=""></path><path d="M 319.5 216.5 L 319.5 207.1 L 477.9 207.1" id="42,19" style=""></path><path d="M 266.7 179.1 L 266.7 188.4 L 477.9 188.4" id="47,20" style=""></path><path d="M 266.7 179.1 L 266.7 169.7 L 477.9 169.7" id="47,21" style=""></path><path d="M 266.7 141.7 L 266.7 151.0 L 477.9 151.0" id="48,22" style=""></path><path d="M 266.7 141.7 L 266.7 132.3 L 477.9 132.3" id="48,23" style=""></path><path d="M 161.1 137.0 L 161.1 113.6 L 477.9 113.6" id="50,24" style=""></path><path d="M 161.1 80.9 L 161.1 94.9 L 477.9 94.9" id="52,25" style=""></path><path d="M 213.9 66.8 L 213.9 76.2 L 477.9 76.2" id="51,26" style=""></path><path d="M 213.9 66.8 L 213.9 57.5 L 477.9 57.5" id="51,27" style=""></path><path d="M 319.5 539.1 L 319.5 553.2 L 372.3 553.2" id="29,28" style=""></path><path d="M 266.7 522.8 L 266.7 539.1 L 319.5 539.1" id="30,29" style=""></path><path d="M 213.9 505.2 L 213.9 522.8 L 266.7 522.8" id="31,30" style=""></path><path d="M 161.1 487.1 L 161.1 505.2 L 213.9 505.2" id="32,31" style=""></path><path d="M 108.3 422.4 L 108.3 487.1 L 161.1 487.1" id="46,32" style=""></path><path d="M 213.9 422.2 L 213.9 440.9 L 266.7 440.9" id="35,33" style=""></path><path d="M 213.9 422.2 L 213.9 403.5 L 266.7 403.5" id="35,34" style=""></path><path d="M 161.1 357.6 L 161.1 422.2 L 213.9 422.2" id="45,35" style=""></path><path d="M 319.5 352.1 L 319.5 366.1 L 372.3 366.1" id="37,36" style=""></path><path d="M 266.7 335.7 L 266.7 352.1 L 319.5 352.1" id="38,37" style=""></path><path d="M 213.9 293.0 L 213.9 335.7 L 266.7 335.7" id="44,38" style=""></path><path d="M 372.3 267.9 L 372.3 253.9 L 425.1 253.9" id="40,39" style=""></path><path d="M 319.5 284.3 L 319.5 267.9 L 372.3 267.9" id="41,40" style=""></path><path d="M 266.7 250.4 L 266.7 284.3 L 319.5 284.3" id="43,41" style=""></path><path d="M 266.7 250.4 L 266.7 216.5 L 319.5 216.5" id="43,42" style=""></path><path d="M 213.9 293.0 L 213.9 250.4 L 266.7 250.4" id="44,43" style=""></path><path d="M 161.1 357.6 L 161.1 293.0 L 213.9 293.0" id="45,44" style=""></path><path d="M 108.3 422.4 L 108.3 357.6 L 161.1 357.6" id="46,45" style=""></path><path d="M 55.5 265.6 L 55.5 422.4 L 108.3 422.4" id="54,46" style=""></path><path d="M 213.9 160.4 L 213.9 179.1 L 266.7 179.1" id="49,47" style=""></path><path d="M 213.9 160.4 L 213.9 141.7 L 266.7 141.7" id="49,48" style=""></path><path d="M 161.1 137.0 L 161.1 160.4 L 213.9 160.4" id="50,49" style=""></path><path d="M 108.3 108.9 L 108.3 137.0 L 161.1 137.0" id="53,50" style=""></path><path d="M 161.1 80.9 L 161.1 66.8 L 213.9 66.8" id="52,51" style=""></path><path d="M 108.3 108.9 L 108.3 80.9 L 161.1 80.9" id="53,52" style=""></path><path d="M 55.5 265.6 L 55.5 108.9 L 108.3 108.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(27.0%,58.1%,76.7%)" transform="translate(477.938,562.518)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(29.4%,59.6%,77.5%)" transform="translate(477.938,543.813)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(99.0%,86.9%,79.8%)" transform="translate(477.938,525.108)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(25.0%,55.9%,75.6%)" transform="translate(477.938,506.403)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(79.3%,88.4%,93.3%)" transform="translate(477.938,487.698)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(96.1%,67.1%,54.1%)" transform="translate(477.938,468.993)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(41.9%,67.6%,81.8%)" transform="translate(477.938,450.288)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(98.9%,84.2%,75.9%)" transform="translate(477.938,431.583)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(477.938,412.878)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(98.7%,82.7%,73.9%)" transform="translate(477.938,394.173)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(84.6%,91.0%,94.6%)" transform="translate(477.938,375.468)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(91.1%,94.1%,95.8%)" transform="translate(477.938,356.763)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(82.1%,89.9%,94.2%)" transform="translate(477.938,338.058)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(71.9%,84.7%,91.3%)" transform="translate(477.938,319.353)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(92.0%,94.5%,96.0%)" transform="translate(477.938,300.647)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(98.7%,83.0%,74.4%)" transform="translate(477.938,281.942)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(86.7%,92.0%,95.0%)" transform="translate(477.938,263.237)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(85.1%,91.3%,94.7%)" transform="translate(477.938,244.532)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(86.6%,43.9%,35.0%)" transform="translate(477.938,225.827)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(93.8%,95.4%,96.3%)" transform="translate(477.938,207.122)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(477.938,188.417)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(98.2%,90.7%,86.3%)" transform="translate(477.938,169.712)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(477.938,151.007)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(76.2%,86.9%,92.5%)" transform="translate(477.938,132.302)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(98.2%,80.1%,70.6%)" transform="translate(477.938,113.597)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(98.8%,83.2%,74.6%)" transform="translate(477.938,94.8921)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(97.0%,96.4%,96.0%)" transform="translate(477.938,76.1871)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(16.7%,44.9%,70.0%)" transform="translate(477.938,57.482)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(47.1%,70.8%,83.6%)" transform="translate(372.326,553.165)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(94.8%,95.9%,96.5%)" transform="translate(319.52,539.137)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(96.9%,96.7%,96.6%)" transform="translate(266.714,522.77)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(85.8%,91.6%,94.8%)" transform="translate(213.909,505.234)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(97.2%,95.2%,94.1%)" transform="translate(161.103,487.113)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(98.4%,89.8%,84.7%)" transform="translate(266.714,440.935)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(92.2%,56.6%,44.8%)" transform="translate(266.714,403.525)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(96.4%,68.9%,56.4%)" transform="translate(213.909,422.23)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(65.6%,81.5%,89.5%)" transform="translate(372.326,366.115)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(98.1%,91.3%,87.3%)" transform="translate(319.52,352.086)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(97.2%,95.2%,94.0%)" transform="translate(266.714,335.719)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(81.8%,89.7%,94.1%)" transform="translate(425.132,253.885)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(97.2%,95.4%,94.4%)" transform="translate(372.326,267.914)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(97.3%,94.8%,93.2%)" transform="translate(319.52,284.281)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(91.5%,94.3%,95.9%)" transform="translate(319.52,216.475)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(98.3%,90.3%,85.7%)" transform="translate(266.714,250.378)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(97.5%,75.7%,65.1%)" transform="translate(213.909,293.049)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(95.6%,64.5%,50.8%)" transform="translate(161.103,357.639)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(97.6%,76.3%,65.8%)" transform="translate(108.297,422.376)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(97.2%,95.1%,93.8%)" transform="translate(266.714,179.065)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(86.8%,92.1%,95.0%)" transform="translate(266.714,141.655)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(84.6%,91.0%,94.6%)" transform="translate(213.909,160.36)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(88.9%,93.1%,95.4%)" transform="translate(161.103,136.978)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(38.3%,65.3%,80.6%)" transform="translate(213.909,66.8345)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(64.8%,81.1%,89.2%)" transform="translate(161.103,80.8633)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(84.2%,90.9%,94.5%)" transform="translate(108.297,108.921)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(97.9%,92.0%,88.5%)" transform="translate(55.4911,265.649)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(477.938,562.518)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(477.938,543.813)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(477.938,525.108)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(477.938,506.403)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(477.938,487.698)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(477.938,468.993)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(477.938,450.288)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(477.938,431.583)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(477.938,412.878)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(477.938,394.173)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(477.938,375.468)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(477.938,356.763)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(477.938,338.058)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(477.938,319.353)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(477.938,300.647)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(477.938,281.942)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(477.938,263.237)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(477.938,244.532)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(477.938,225.827)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(477.938,207.122)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(477.938,188.417)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(477.938,169.712)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(477.938,151.007)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(477.938,132.302)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(477.938,113.597)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(477.938,94.8921)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(477.938,76.1871)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(477.938,57.482)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-173.88" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BM realization: simulated node states and tip values</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t5e5e002f45f04e2b8b74ee53e31f9f01";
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
        })(modules["toyplot.coordinates.Axis"],"te0f8a72d7e7a450383034733af34f679",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.2218998373591674, "min": -3.038995294797931}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1e7f32c39fa44c8b8efa72a0a85e37b0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.380464951121526, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 130.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Relatives share the increments along their common ancestral path, so their traits are correlated. The [phylogenetic covariance](pcm-covariance.md) notebook explains this relationship in matrix form. Tip values are not independent samples from the distribution at the root, and their arithmetic mean need not equal the generating root state.

### From a known simulation to a fitted model

We know the simulated internal states here, but the next fit deliberately receives only the tips. This reproduces a common empirical setting. The estimated diffusion rate and root mean will differ from their generating values because the dataset is finite. For a complete model comparison, including diagnostics and ancestral uncertainty, see [continuous fitting](pcm-fit-continuous.md). [PIC](pcm-pic.md) and [phylogenetic signal](phylogenetic_signal.md) offer complementary ways to describe the same trait.


```python
bm_fit = tree.pcm.fit_continuous_ml(bm.iloc[:tree.ntips], model="BM")
pd.DataFrame(
    {"generating value": [5.0, 1.0], "estimate from tips": [bm_fit.mu, bm_fit.sigma2]},
    index=["root mean", "diffusion variance per Myr"],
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
      <th>generating value</th>
      <th>estimate from tips</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root mean</th>
      <td>5.0</td>
      <td>4.590151</td>
    </tr>
    <tr>
      <th>diffusion variance per Myr</th>
      <td>1.0</td>
      <td>0.573690</td>
    </tr>
  </tbody>
</table>
</div>



### Tip-only output and returned data

The continuous, discrete, and multivariate trait simulators return numeric **node-indexed** data. `tips_only=True` restricts the rows to tip indices; it does not relabel them with species names. `inplace=False`, the default, lets you keep a realization outside the tree, which is convenient when collecting replicates. With `inplace=True`, tip-only simulation stores missing values at internal nodes rather than inventing ancestral observations.

This small example returns the trait without changing tree features. Notice that the two result lengths differ even though the same tip values are generated by the same seed and parameters.


```python
bm_tips = tree.pcm.simulate_continuous_trait(
    model="bm", params=1.0, root_state=5.0,
    name="size", tips_only=True, inplace=False, seed=10,
)
pd.Series({"all-node rows": len(bm), "tip-only rows": len(bm_tips),
           "tip values agree": np.allclose(bm.iloc[:tree.ntips], bm_tips)})
```




    all-node rows         55
    tip-only rows         28
    tip values agree    True
    dtype: object



## Ornstein–Uhlenbeck: attraction toward an optimum

The OU model adds attraction toward a trait optimum $	heta$. Its diffusion component still has variance rate $sigma^2$, while `alpha` controls how quickly the expected state approaches the optimum. The expected deviation after time $t$ is its initial deviation multiplied by $e^{-alpha t}$. A useful interpretation is the half-life $log(2)/alpha$: the time required to halve an expected deviation.

For OU, `params=(sigma2, alpha)`. In this example, `(1.0, 1.2)` gives a half-life of about 0.58 Myr. We set the root to 5 and leave `optimum` at its default, which is the root state. This matches the conditioned-root, single-optimum convention in [the OU fitter](pcm-fit-continuous.md). It is a specific statistical model inspired by adaptation models such as [Hansen (1997)](#references), not proof of stabilizing selection whenever an OU model fits well.

The two tile rows compare BM and OU values on a common color scale. Similarity or dispersion in one realization can suggest what the models do, but cannot establish which process generated an empirical trait.


```python
ou = tree.pcm.simulate_continuous_trait(
    model="ou", params=(1.0, 1.2), root_state=5.0,
    name="size_ou", inplace=True, seed=20,
)
common_map = toyplot.color.brewer.map(
    "BlueRed", domain_min=min(bm.min(), ou.min()), domain_max=max(bm.max(), ou.max()),
)
canvas = toyplot.Canvas(width=820, height=470)
axes = canvas.cartesian(bounds=(80, 700, 50, 415))
_, axes, mark = tree.draw(
    axes=axes, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="BM and OU tip values on one color scale",
)
tree.annotate.add_tip_tiles(axes, offset=45, depth=20, color=("size", common_map))
tree.annotate.add_tip_tiles(axes, offset=70, depth=20, color=("size_ou", common_map))
label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
axes.text(0, 0, "BM", style={"baseline-shift": -55, **label_style})
axes.text(0, 0, "OU", style={"baseline-shift": -80, **label_style})
canvas.color_scale(common_map, x1=785, y1=80, x2=785, y2=280, label="Trait value");
```


<div class="toyplot" id="tcb5fcb5c91e541d58bccb07b46af0343" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="470.0px" viewBox="0 0 820.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9b5e6d9087c2406e847af40c42f3238e"><g class="toyplot-coordinates-Cartesian" id="tfb5944b20aa045ca99a980c12bdd0a25"><clipPath id="t8fd4c42427974b2f8df4ad700e298777"><rect x="91.99983034322153" y="50.0" width="620.0" height="365.0"></rect></clipPath><g clip-path="url(#t8fd4c42427974b2f8df4ad700e298777)"></g><g class="toyplot-coordinates-Axis" id="t42b23465bc9a4a56914396d8cf9389a2" transform="translate(91.99983034322153,415.0)rotate(-90.0)"><line x1="89.7387159744549" y1="0" x2="364.00290315583936" y2="0" style=""></line><g><line x1="89.7387159744549" y1="0" x2="89.7387159744549" y2="5.0" style=""></line><line x1="181.16011170158305" y1="0" x2="181.16011170158305" y2="5.0" style=""></line><line x1="272.5815074287112" y1="0" x2="272.5815074287112" y2="5.0" style=""></line><line x1="364.00290315583936" y1="0" x2="364.00290315583936" y2="5.0" style=""></line></g><g><g transform="translate(89.7387159744549,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(181.16011170158305,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(272.5815074287112,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(364.00290315583936,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t80fe8f5fad6e407d8cdd4c88c2e55b0b"><clipPath id="td330210de3b04975aaf4c369b271586f"><rect x="70.0" y="40.0" width="640.0" height="385.0"></rect></clipPath><g clip-path="url(#td330210de3b04975aaf4c369b271586f)"><g class="toytree-Annotation-TipTiles" id="taf2bb34e230e401c910921516795c1fb" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 102.3271 370.26128 L 123.67256 370.26128 L 123.67256 390.26128 L 102.3271 390.26128 Z" style="fill:rgb(27.0%,58.1%,76.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 123.67256 370.26128 L 145.01802 370.26128 L 145.01802 390.26128 L 123.67256 390.26128 Z" style="fill:rgb(29.4%,59.6%,77.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 145.01802 370.26128 L 166.36348 370.26128 L 166.36348 390.26128 L 145.01802 390.26128 Z" style="fill:rgb(99.0%,86.9%,79.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 166.36348 370.26128 L 187.70894 370.26128 L 187.70894 390.26128 L 166.36348 390.26128 Z" style="fill:rgb(25.0%,55.9%,75.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 187.70894 370.26128 L 209.0544 370.26128 L 209.0544 390.26128 L 187.70894 390.26128 Z" style="fill:rgb(79.3%,88.4%,93.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.0544 370.26128 L 230.39986 370.26128 L 230.39986 390.26128 L 209.0544 390.26128 Z" style="fill:rgb(96.1%,67.1%,54.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 230.39986 370.26128 L 251.74532 370.26128 L 251.74532 390.26128 L 230.39986 390.26128 Z" style="fill:rgb(41.9%,67.6%,81.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 251.74532 370.26128 L 273.09079 370.26128 L 273.09079 390.26128 L 251.74532 390.26128 Z" style="fill:rgb(98.9%,84.2%,75.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 273.09079 370.26128 L 294.43625 370.26128 L 294.43625 390.26128 L 273.09079 390.26128 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.43625 370.26128 L 315.78171 370.26128 L 315.78171 390.26128 L 294.43625 390.26128 Z" style="fill:rgb(98.7%,82.7%,73.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 315.78171 370.26128 L 337.12717 370.26128 L 337.12717 390.26128 L 315.78171 390.26128 Z" style="fill:rgb(84.6%,91.0%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 337.12717 370.26128 L 358.47263 370.26128 L 358.47263 390.26128 L 337.12717 390.26128 Z" style="fill:rgb(91.1%,94.1%,95.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 358.47263 370.26128 L 379.81809 370.26128 L 379.81809 390.26128 L 358.47263 390.26128 Z" style="fill:rgb(82.1%,89.9%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 379.81809 370.26128 L 401.16355 370.26128 L 401.16355 390.26128 L 379.81809 390.26128 Z" style="fill:rgb(71.9%,84.7%,91.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 401.16355 370.26128 L 422.50901 370.26128 L 422.50901 390.26128 L 401.16355 390.26128 Z" style="fill:rgb(92.0%,94.5%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 422.50901 370.26128 L 443.85447 370.26128 L 443.85447 390.26128 L 422.50901 390.26128 Z" style="fill:rgb(98.7%,83.0%,74.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 443.85447 370.26128 L 465.19993 370.26128 L 465.19993 390.26128 L 443.85447 390.26128 Z" style="fill:rgb(86.7%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 465.19993 370.26128 L 486.54539 370.26128 L 486.54539 390.26128 L 465.19993 390.26128 Z" style="fill:rgb(85.1%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 486.54539 370.26128 L 507.89085 370.26128 L 507.89085 390.26128 L 486.54539 390.26128 Z" style="fill:rgb(86.6%,43.9%,35.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 507.89085 370.26128 L 529.23631 370.26128 L 529.23631 390.26128 L 507.89085 390.26128 Z" style="fill:rgb(93.8%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 529.23631 370.26128 L 550.58177 370.26128 L 550.58177 390.26128 L 529.23631 390.26128 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 550.58177 370.26128 L 571.92724 370.26128 L 571.92724 390.26128 L 550.58177 390.26128 Z" style="fill:rgb(98.2%,90.7%,86.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 571.92724 370.26128 L 593.2727 370.26128 L 593.2727 390.26128 L 571.92724 390.26128 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 593.2727 370.26128 L 614.61816 370.26128 L 614.61816 390.26128 L 593.2727 390.26128 Z" style="fill:rgb(76.2%,86.9%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 614.61816 370.26128 L 635.96362 370.26128 L 635.96362 390.26128 L 614.61816 390.26128 Z" style="fill:rgb(98.2%,80.1%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 635.96362 370.26128 L 657.30908 370.26128 L 657.30908 390.26128 L 635.96362 390.26128 Z" style="fill:rgb(98.8%,83.2%,74.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 657.30908 370.26128 L 678.65454 370.26128 L 678.65454 390.26128 L 657.30908 390.26128 Z" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 678.65454 370.26128 L 700 370.26128 L 700 390.26128 L 678.65454 390.26128 Z" style="fill:rgb(16.7%,44.9%,70.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="tbfb4451b269f47c79dd2c3e4244d45fd" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 102.3271 395.26128 L 123.67256 395.26128 L 123.67256 415.26128 L 102.3271 415.26128 Z" style="fill:rgb(98.9%,83.7%,75.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 123.67256 395.26128 L 145.01802 395.26128 L 145.01802 415.26128 L 123.67256 415.26128 Z" style="fill:rgb(97.1%,95.7%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 145.01802 395.26128 L 166.36348 395.26128 L 166.36348 415.26128 L 145.01802 415.26128 Z" style="fill:rgb(94.7%,62.5%,49.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 166.36348 395.26128 L 187.70894 395.26128 L 187.70894 415.26128 L 166.36348 415.26128 Z" style="fill:rgb(98.9%,83.8%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 187.70894 395.26128 L 209.0544 395.26128 L 209.0544 415.26128 L 187.70894 415.26128 Z" style="fill:rgb(89.2%,93.2%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.0544 395.26128 L 230.39986 395.26128 L 230.39986 415.26128 L 209.0544 415.26128 Z" style="fill:rgb(65.6%,81.5%,89.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 230.39986 395.26128 L 251.74532 395.26128 L 251.74532 415.26128 L 230.39986 415.26128 Z" style="fill:rgb(98.0%,78.8%,69.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 251.74532 395.26128 L 273.09079 395.26128 L 273.09079 415.26128 L 251.74532 415.26128 Z" style="fill:rgb(89.2%,93.2%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 273.09079 395.26128 L 294.43625 395.26128 L 294.43625 415.26128 L 273.09079 415.26128 Z" style="fill:rgb(97.2%,95.4%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.43625 395.26128 L 315.78171 395.26128 L 315.78171 415.26128 L 294.43625 415.26128 Z" style="fill:rgb(93.0%,95.0%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 315.78171 395.26128 L 337.12717 395.26128 L 337.12717 415.26128 L 315.78171 415.26128 Z" style="fill:rgb(29.4%,59.6%,77.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 337.12717 395.26128 L 358.47263 395.26128 L 358.47263 415.26128 L 337.12717 415.26128 Z" style="fill:rgb(98.5%,81.8%,72.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 358.47263 395.26128 L 379.81809 395.26128 L 379.81809 415.26128 L 358.47263 415.26128 Z" style="fill:rgb(92.8%,58.0%,45.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 379.81809 395.26128 L 401.16355 395.26128 L 401.16355 415.26128 L 379.81809 415.26128 Z" style="fill:rgb(98.9%,87.1%,80.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 401.16355 395.26128 L 422.50901 395.26128 L 422.50901 415.26128 L 401.16355 415.26128 Z" style="fill:rgb(29.9%,59.9%,77.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 422.50901 395.26128 L 443.85447 395.26128 L 443.85447 415.26128 L 422.50901 415.26128 Z" style="fill:rgb(84.3%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 443.85447 395.26128 L 465.19993 395.26128 L 465.19993 415.26128 L 443.85447 415.26128 Z" style="fill:rgb(68.0%,82.7%,90.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 465.19993 395.26128 L 486.54539 395.26128 L 486.54539 415.26128 L 465.19993 415.26128 Z" style="fill:rgb(90.0%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 486.54539 395.26128 L 507.89085 395.26128 L 507.89085 415.26128 L 486.54539 415.26128 Z" style="fill:rgb(91.4%,54.8%,43.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 507.89085 395.26128 L 529.23631 395.26128 L 529.23631 415.26128 L 507.89085 415.26128 Z" style="fill:rgb(98.4%,81.0%,71.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 529.23631 395.26128 L 550.58177 395.26128 L 550.58177 415.26128 L 529.23631 415.26128 Z" style="fill:rgb(39.9%,66.3%,81.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 550.58177 395.26128 L 571.92724 395.26128 L 571.92724 415.26128 L 550.58177 415.26128 Z" style="fill:rgb(98.2%,90.7%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 571.92724 395.26128 L 593.2727 395.26128 L 593.2727 415.26128 L 571.92724 415.26128 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 593.2727 395.26128 L 614.61816 395.26128 L 614.61816 415.26128 L 593.2727 415.26128 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 614.61816 395.26128 L 635.96362 395.26128 L 635.96362 415.26128 L 614.61816 415.26128 Z" style="fill:rgb(65.6%,81.5%,89.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 635.96362 395.26128 L 657.30908 395.26128 L 657.30908 415.26128 L 635.96362 415.26128 Z" style="fill:rgb(98.4%,89.7%,84.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 657.30908 395.26128 L 678.65454 395.26128 L 678.65454 415.26128 L 657.30908 415.26128 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 678.65454 395.26128 L 700 395.26128 L 700 415.26128 L 678.65454 415.26128 Z" style="fill:rgb(80.0%,88.8%,93.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="te56d367cad584fefaeaf1567a808e04c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 123.7 256.7 L 113.0 256.7 L 113.0 325.3" id="28,0" style=""></path><path d="M 123.7 256.7 L 134.3 256.7 L 134.3 325.3" id="28,1" style=""></path><path d="M 139.7 222.4 L 155.7 222.4 L 155.7 325.3" id="29,2" style=""></path><path d="M 158.4 188.1 L 177.0 188.1 L 177.0 325.3" id="30,3" style=""></path><path d="M 178.4 153.8 L 198.4 153.8 L 198.4 325.3" id="31,4" style=""></path><path d="M 199.0 119.6 L 219.7 119.6 L 219.7 325.3" id="32,5" style=""></path><path d="M 251.7 188.1 L 241.1 188.1 L 241.1 325.3" id="33,6" style=""></path><path d="M 251.7 188.1 L 262.4 188.1 L 262.4 325.3" id="33,7" style=""></path><path d="M 294.4 188.1 L 283.8 188.1 L 283.8 325.3" id="34,8" style=""></path><path d="M 294.4 188.1 L 305.1 188.1 L 305.1 325.3" id="34,9" style=""></path><path d="M 337.1 256.7 L 326.5 256.7 L 326.5 325.3" id="36,10" style=""></path><path d="M 337.1 256.7 L 347.8 256.7 L 347.8 325.3" id="36,11" style=""></path><path d="M 353.1 222.4 L 369.1 222.4 L 369.1 325.3" id="37,12" style=""></path><path d="M 371.8 188.1 L 390.5 188.1 L 390.5 325.3" id="38,13" style=""></path><path d="M 430.5 222.4 L 411.8 222.4 L 411.8 325.3" id="41,14" style=""></path><path d="M 449.2 256.7 L 433.2 256.7 L 433.2 325.3" id="40,15" style=""></path><path d="M 465.2 291.0 L 454.5 291.0 L 454.5 325.3" id="39,16" style=""></path><path d="M 465.2 291.0 L 475.9 291.0 L 475.9 325.3" id="39,17" style=""></path><path d="M 507.9 222.4 L 497.2 222.4 L 497.2 325.3" id="42,18" style=""></path><path d="M 507.9 222.4 L 518.6 222.4 L 518.6 325.3" id="42,19" style=""></path><path d="M 550.6 188.1 L 539.9 188.1 L 539.9 325.3" id="47,20" style=""></path><path d="M 550.6 188.1 L 561.3 188.1 L 561.3 325.3" id="47,21" style=""></path><path d="M 593.3 188.1 L 582.6 188.1 L 582.6 325.3" id="48,22" style=""></path><path d="M 593.3 188.1 L 603.9 188.1 L 603.9 325.3" id="48,23" style=""></path><path d="M 598.6 119.6 L 625.3 119.6 L 625.3 325.3" id="50,24" style=""></path><path d="M 662.6 119.6 L 646.6 119.6 L 646.6 325.3" id="52,25" style=""></path><path d="M 678.7 153.8 L 668.0 153.8 L 668.0 325.3" id="51,26" style=""></path><path d="M 678.7 153.8 L 689.3 153.8 L 689.3 325.3" id="51,27" style=""></path><path d="M 139.7 222.4 L 123.7 222.4 L 123.7 256.7" id="29,28" style=""></path><path d="M 158.4 188.1 L 139.7 188.1 L 139.7 222.4" id="30,29" style=""></path><path d="M 178.4 153.8 L 158.4 153.8 L 158.4 188.1" id="31,30" style=""></path><path d="M 199.0 119.6 L 178.4 119.6 L 178.4 153.8" id="32,31" style=""></path><path d="M 272.9 85.3 L 199.0 85.3 L 199.0 119.6" id="46,32" style=""></path><path d="M 273.1 153.8 L 251.7 153.8 L 251.7 188.1" id="35,33" style=""></path><path d="M 273.1 153.8 L 294.4 153.8 L 294.4 188.1" id="35,34" style=""></path><path d="M 346.8 119.6 L 273.1 119.6 L 273.1 153.8" id="45,35" style=""></path><path d="M 353.1 222.4 L 337.1 222.4 L 337.1 256.7" id="37,36" style=""></path><path d="M 371.8 188.1 L 353.1 188.1 L 353.1 222.4" id="38,37" style=""></path><path d="M 420.5 153.8 L 371.8 153.8 L 371.8 188.1" id="44,38" style=""></path><path d="M 449.2 256.7 L 465.2 256.7 L 465.2 291.0" id="40,39" style=""></path><path d="M 430.5 222.4 L 449.2 222.4 L 449.2 256.7" id="41,40" style=""></path><path d="M 469.2 188.1 L 430.5 188.1 L 430.5 222.4" id="43,41" style=""></path><path d="M 469.2 188.1 L 507.9 188.1 L 507.9 222.4" id="43,42" style=""></path><path d="M 420.5 153.8 L 469.2 153.8 L 469.2 188.1" id="44,43" style=""></path><path d="M 346.8 119.6 L 420.5 119.6 L 420.5 153.8" id="45,44" style=""></path><path d="M 272.9 85.3 L 346.8 85.3 L 346.8 119.6" id="46,45" style=""></path><path d="M 451.8 51.0 L 272.9 51.0 L 272.9 85.3" id="54,46" style=""></path><path d="M 571.9 153.8 L 550.6 153.8 L 550.6 188.1" id="49,47" style=""></path><path d="M 571.9 153.8 L 593.3 153.8 L 593.3 188.1" id="49,48" style=""></path><path d="M 598.6 119.6 L 571.9 119.6 L 571.9 153.8" id="50,49" style=""></path><path d="M 630.6 85.3 L 598.6 85.3 L 598.6 119.6" id="53,50" style=""></path><path d="M 662.6 119.6 L 678.7 119.6 L 678.7 153.8" id="52,51" style=""></path><path d="M 630.6 85.3 L 662.6 85.3 L 662.6 119.6" id="53,52" style=""></path><path d="M 451.8 51.0 L 630.6 51.0 L 630.6 85.3" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(113,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(134.345,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(155.691,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(177.036,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(198.382,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(219.727,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(241.073,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(262.418,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(283.764,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(305.109,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(326.454,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(347.8,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(369.145,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(390.491,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(411.836,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(433.182,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(454.527,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475.873,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(497.218,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(518.564,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(539.909,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(561.255,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(582.6,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(603.945,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(625.291,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(646.636,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(667.982,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(689.327,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="taf3ed3e1a847447885b68f82d33070ea"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(112.99983034322153,325.26128402554514)"><text x="-33.0" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g></g></g><g class="toyplot-mark-Text" id="t5093581a480a41778dcf48a774b6157d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(112.99983034322153,325.26128402554514)"><text x="-33.0" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">OU</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-135.373" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BM and OU tip values on one color scale</text></g></g><g class="toyplot-coordinates-Numberline" id="tad6e84e4f92c420f937e82de24aead7d"><clipPath id="t309c3d7cdc2d47149d3b36685b7508ef"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#t309c3d7cdc2d47149d3b36685b7508ef)" transform="translate(785.0,80.0)rotate(90.0)"><g class="toyplot-color-Map" id="t9c2911f44a3f4e3aa584aabea758e8e7"><defs><linearGradient id="t965f6679fba7445982e6143a6e550f5a" x1="5.1161566159034475" x2="179.34883170405087" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015903"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031717"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.047619047619047616"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206353"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507935"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809523"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111116"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412703"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015875"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317457"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619047"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920637"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222224"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523817"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.25396825396825395"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.26984126984126977"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428564"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.3492063492063492"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253968"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444436"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047616"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285716"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.634920634920635"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666665"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396828"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126984"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047621"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777779"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507936"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238096"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968256"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698414"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428573"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619049"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809527"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="5.1161566159034475" y="-5.0" width="174.23267508814743" height="10" style="fill:url(#t965f6679fba7445982e6143a6e550f5a);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="tf7bdc4b77cc64f08980eb61faf2afec2" transform="translate(785.0,80.0)rotate(90.0)translate(0,10.0)"><line x1="5.1161566159034475" y1="0" x2="179.34883170405087" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(66.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(133.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(200.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(100.0,22)"><text x="-30.012" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t9b5e6d9087c2406e847af40c42f3238e";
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
        })(modules["toyplot.coordinates.Axis"],"t42b23465bc9a4a56914396d8cf9389a2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.010906602729374, "min": -0.9815942456435947}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 365.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf7bdc4b77cc64f08980eb61faf2afec2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 2.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


A stronger pull reduces the influence of older deviations. At `alpha=0`, OU becomes BM. Changing the optimum moves the expected trait value but is distinct from changing the diffusion rate.

### Start away from the optimum

Use `optimum` explicitly when the lineage begins away from its long-term target. Below, the root is still 5 but the optimum is 2. The curve shows the **expected** trajectory, not a sampled history. The points are simulated node values plotted against elapsed time from the root; they fluctuate around that expectation and share ancestry.

This broader simulation does not match the fitter’s default assumption that root and optimum coincide. Fitting the default OU model to it would be a model-misspecification experiment, not an exact recovery check.


```python
ou_shift = tree.pcm.simulate_continuous_trait(
    model="ou", params=(1.0, 1.2), root_state=5.0, optimum=2.0,
    name="shifted_ou", seed=21,
)
elapsed = tree.treenode.height - tree.get_node_data("height").to_numpy()
time_grid = np.linspace(0, tree.treenode.height, 100)
expected = 2.0 + (5.0 - 2.0) * np.exp(-1.2 * time_grid)
canvas = toyplot.Canvas(width=650, height=330)
axes = canvas.cartesian(xlabel="Elapsed time from root (Myr)", ylabel="Trait value",
                        label="OU: expected trajectory and simulated node values")
axes.plot(time_grid, expected, color="darkcyan")
axes.scatterplot(elapsed, ou_shift, color="salmon", opacity=0.7, size=6);
```


<div class="toyplot" id="te390f8706eab46f9959bc119c95ad687" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="330.0px" viewBox="0 0 650.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tcd6178ab80c74a4bb2f588cf0334282b"><g class="toyplot-coordinates-Cartesian" id="t3ab41ce6f45d4d9691a91dcd56064fea"><clipPath id="t8864d454e1834519bc3aab597f0e4833"><rect x="40.0" y="40.0" width="570.0" height="250.0"></rect></clipPath><g clip-path="url(#t8864d454e1834519bc3aab597f0e4833)"><g class="toyplot-mark-Plot" style="fill:none" id="t5c904c38850f40208e41d9d2c60f34da"><g class="toyplot-Series"><path d="M 52.96762589928058 52.923728813559336 L 58.463229416466824 58.977908120017965 L 63.95883293365308 64.81589013441992 L 69.45443645083932 70.44539535309123 L 74.95003996802558 75.87386857018353 L 80.44564348521183 81.10848872311473 L 85.94124700239809 86.15617838642504 L 91.43685051958434 91.0236129266031 L 96.9324540367706 95.71722932998975 L 102.42805755395682 100.24323471543335 L 107.92366107114309 104.60761454295492 L 113.41926458832934 108.81614052927782 L 118.91486810551558 112.87437828069116 L 124.41047162270183 116.78769465334034 L 129.9060751398881 120.56126485067799 L 135.40167865707434 124.20007926746251 L 140.8972821742606 127.70895008935443 L 146.39288569144685 131.09251765683823 L 151.88848920863308 134.35525660188586 L 157.38409272581936 137.5014817654776 L 162.87969624300558 140.53535390380574 L 168.37529976019184 143.46088519070696 L 173.87090327737812 146.28194452360114 L 179.36650679456437 149.0022626399521 L 184.8621103117506 151.62543705101834 L 190.35771382893685 154.15493679941642 L 195.85331734612308 156.59410704679055 L 201.34892086330933 158.94617349765429 L 206.84452438049559 161.21424666525468 L 212.34012789768184 163.40132598510127 L 217.83573141486812 165.5103037815986 L 223.33133493205435 167.54396909302898 L 228.8269384492406 169.50501135994332 L 234.32254196642685 171.39602398183817 L 239.8181454836131 173.21950774682216 L 245.31374900079933 174.97787413880758 L 250.8093525179856 176.6734485266009 L 256.30495603517187 178.3084732391095 L 261.8005595523581 179.88511053073134 L 267.2961630695444 181.4054454408495 L 272.7917665867306 182.87148855121265 L 278.2873701039169 184.28517864484888 L 283.7829736211031 185.64838527002797 L 289.2785771382894 186.9629112126638 L 294.7741806554757 188.23049488042636 L 300.2697841726619 189.4528126017157 L 305.7653876898481 190.63148084253888 L 311.26099120703435 191.76805834422134 L 316.7565947242207 192.86404818477948 L 322.2521982414069 193.92089976668095 L 327.74780175859314 194.94001073362094 L 333.24340527577937 195.9227288188498 L 338.73900879296565 196.87035362749617 L 344.23461231015193 197.78413835524228 L 349.73021582733816 198.665291445625 L 355.2258193445244 199.5149781881536 L 360.7214228617106 200.3343222593584 L 366.2170263788969 201.12440720880775 L 371.7126298960831 201.88627789205864 L 377.2082334132694 202.62094185243618 L 382.7038369304556 203.32937065346925 L 388.19944044764196 204.01250116374382 L 393.6950439648282 204.6712367958745 L 399.1906474820144 205.30644870123086 L 404.68625099920064 205.9189769220003 L 410.1818545163869 206.5096315021101 L 415.6774580335732 207.07919355847773 L 421.1730615507594 207.62841631400676 L 426.66866506794565 208.15802609369373 L 432.16426858513194 208.66872328516368 L 437.65987210231816 209.16118326490465 L 443.15547561950444 209.6360572914261 L 448.65107913669067 210.09397336652174 L 454.14668265387695 210.53553706577685 L 459.64228617106323 210.9613323394177 L 465.1378896882495 211.371922284562 L 470.63349320543574 211.7678498898924 L 476.12909672262197 212.14963875373692 L 481.62470023980825 212.51779377650695 L 487.1203037569945 212.87280182840766 L 492.6159072741807 213.215132393304 L 498.1115107913669 213.54523818959473 L 503.6071143085532 213.8635557689137 L 509.1027178257395 214.17050609345225 L 514.5983213429257 214.46649509266464 L 520.093924860112 214.75191420009332 L 525.5895283772982 215.02714087102424 L 531.0851318944844 215.29253908165606 L 536.5807354116708 215.54845981044423 L 542.076338928857 215.79524150225572 L 547.5719424460432 216.03321051594878 L 553.0675459632295 216.2626815559695 L 558.5631494804156 216.48395808853576 L 564.058752997602 216.6973327429588 L 569.5543565147883 216.90308769863412 L 575.0499600319745 217.10149505821218 L 580.5455635491608 217.29281720744328 L 586.0411670663469 217.4773071621719 L 591.5367705835332 217.6552089029404 L 597.0323741007194 217.8267576976432" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t7c3145667e1b4c698d22d139abb76feb"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 252.52765161416605)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 164.56302483815423)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 174.99465269212536)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 230.77035166235245)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 228.30896641322235)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 215.86228597052923)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 223.2868800807628)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 268.7666690572297)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 226.99579557614175)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 253.82369873311617)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 154.53569254742982)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 194.17520861279948)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 161.937299639654)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 205.79079736066842)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 248.0359505381155)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 236.72130167902174)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 235.8016673692338)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 205.74194662535828)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 215.44565172226464)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 191.49040643005998)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 181.6144827189209)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 260.5771043832403)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 249.1613629595797)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 200.11903322150488)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 197.0633933505222)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 242.7297509838182)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 162.34584369002513)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 215.31640251746614)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(461.01618705035975, 196.76846559496875)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 221.50289420987676)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 214.4811249238768)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 210.06967388889515)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 166.89615091001065)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 205.57489644285698)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 187.11610983474216)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 223.6732315369325)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(461.01618705035975, 125.05189017605838)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 123.01172680761947)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 162.7105387008009)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(529.0242805755396, 213.62146981622067)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(461.01618705035975, 277.0762711864407)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 238.88233834119484)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 173.3205757768713)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 173.52432506641694)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 171.45424835694533)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 179.2175060126818)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(120.97571942446044, 144.78655673377904)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 195.9635760998527)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 195.87988822427903)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 145.51891394691367)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 99.7075646464914)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 197.5389544516051)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 104.65150833170372)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(120.97571942446044, 104.27676180148478)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.96762589928058, 52.923728813559336)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tc7e8e237eed141a39c217207ecce4031" transform="translate(50.0,280.0)translate(0,10.0)"><line x1="2.9676258992805757" y1="0" x2="547.0323741007195" y2="0" style=""></line><g><g transform="translate(2.9676258992805757,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(184.32254196642688,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(365.6774580335732,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(547.0323741007195,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(275.0,22)"><text x="-81.678" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Elapsed time from root (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t2beefaad2c924734ba3fd6b48d43743b" transform="translate(50.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.923728813559322" y1="0" x2="227.07627118644066" y2="0" style=""></line><g><g transform="translate(1.0291162871950847,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(57.5409050120065,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(114.05269373681789,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(170.5644824616293,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(227.07627118644066,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g><g transform="translate(115.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-170.387" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU: expected trajectory and simulated node values</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "te390f8706eab46f9959bc119c95ad687";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tcd6178ab80c74a4bb2f588cf0334282b";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5c904c38850f40208e41d9d2c60f34da","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [5.0, 4.892868736894173, 4.789563176299897, 4.689946700769727, 4.593887571522789, 4.501258754225542, 4.411937750993978, 4.325806438395108, 4.242750911233464, 4.16266133191607, 4.085431785196636, 4.010960138106918, 3.939147904889964, 3.869900116756671, 3.8031251962933794, 3.7387348363544284, 3.676643883279511, 3.61677022428138, 3.559034678854995, 3.5033608940644876, 3.449675243569476, 3.397906730257195, 3.3479868923516647, 3.299849712875754, 3.253431532346379, 3.208670964587399, 3.16550881554887, 3.123888005025295, 3.083753491169346, 3.0450521977012386, 3.007732943717487, 2.9717463760062177, 2.9370449037795328, 2.9035826357366066, 2.871315319374288, 2.840200282464947, 2.810196376624166, 2.781263922893662, 2.7533646592674583, 2.7264616900919205, 2.70051943727274, 2.6755035932243363, 2.6513810754994536, 2.6281199830389577, 2.605689553983966, 2.5840601249945303, 2.56320309202106, 2.543090872476619, 2.523696868760064, 2.5049954330817865, 2.4869618335455446, 2.469572221441523, 2.452803599707377, 2.436633792515538, 2.421041415946579, 2.406005849709838, 2.391507209873915, 2.3775263225709713, 2.364044698640063, 2.351044509175966, 2.3385085619511705, 2.3264202786798487, 2.3147636730937395, 2.303523329800952, 2.292684383899731, 2.2822325013202214, 2.2721538598682374, 2.2624351309459674, 2.2530634619254393, 2.244026459151437, 2.235312171551392, 2.2269090748305667, 2.2188060562316423, 2.2109923998385423, 2.2034577724050646, 2.1961922096895807, 2.1891861032777244, 2.182430187875654, 2.17591552905707, 2.1696335114477985, 2.1635758273323056, 2.157734465667075, 2.15210170148633, 2.1466700856860714, 2.1414324351729417, 2.1363818233648715, 2.1315115710309533, 2.1268152374584277, 2.1222866119350985, 2.1179197055359187, 2.1137087432028756, 2.109648156107709, 2.105732574287361, 2.1019568195424156, 2.0983158985891386, 2.094804996456059, 2.091419470116365, 2.088154842347688, 2.085006795811154, 2.0819711673418775]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7c3145667e1b4c698d22d139abb76feb","data","point",["x", "y0"],[[3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 2.25, 1.875, 1.5, 1.125, 0.75, 1.5, 1.5, 1.125, 2.25, 1.875, 1.5, 2.625, 2.25, 1.875, 1.875, 1.5, 1.125, 0.75, 0.375, 1.5, 1.5, 1.125, 0.75, 1.125, 0.75, 0.375, 0.0], [1.4679241746780705, 3.0244954452206203, 2.839903378868434, 1.8529287983639795, 1.8964840512531773, 2.1167333253170937, 1.985351992717833, 1.1805678936348198, 1.9197211645478074, 1.4449900728172829, 3.2019333306068587, 2.500495330503953, 3.0709587630123543, 2.294952575443907, 1.5474067247336574, 1.7476242211960555, 1.76389753921588, 2.295817009863918, 2.124105844532393, 2.5480040405151216, 2.7227626870557695, 1.3254857038614465, 1.5274920760053274, 2.3953168404432446, 2.4493876801730283, 1.6413021698086, 3.0637294032700786, 2.1263929638700567, 2.4546065515308197, 2.0169203771406536, 2.14117355412277, 2.2192360457643554, 2.983209792713357, 2.2987730334878527, 2.625409068634454, 1.9785153403150746, 3.72366168210083, 3.759763235678857, 3.057275970826953, 2.1563855147960074, 1.033525969874891, 1.709383763568773, 2.8695268778414733, 2.8659214479985455, 2.9025523307963277, 2.7651782035405037, 3.374448411683569, 2.468849411530094, 2.470330303879497, 3.3614890410874465, 4.172140240317827, 2.440972425377278, 4.084655066042292, 4.091286364372696, 5.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc7e8e237eed141a39c217207ecce4031",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.016363636363636, "min": -0.016363636363636365}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2beefaad2c924734ba3fd6b48d43743b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.051736617784241, "min": 0.9817893520906505}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Early burst: the variance rate changes through time

Early-burst (EB) simulation uses an instantaneous variance rate $sigma^2 e^{rt}$, where time is measured forward from the root. Supply `params=(sigma2, r)`. Negative `r` means that change is fastest early and slows toward the present; zero reproduces BM; positive `r` describes acceleration rather than an early burst.

Here the starting rate is 1.0 and `r=-0.8` per Myr. By the present, three Myr from the root, the rate is about 9% of its initial value. This changes the **variance of increments**, not the expected trait mean. The root remains at 5 in expectation. The biological early-burst hypothesis and its empirical limitations are discussed by [Harmon et al. (2010)](#references).

We first show the simulated values on the tree, then plot the rate function that produced them. The node colors describe one realization; the rate curve is a model specification and does not itself depend on the sampled trait values.


```python
eb = tree.pcm.simulate_continuous_trait(
    model="eb", params=(1.0, -0.8), root_state=5.0,
    name="size_eb", inplace=True, seed=30,
)
canvas, axes, mark = tree.draw(
    width=780, height=440, layout="d", scale_bar=True,
    node_colors=("size_eb", "BlueRed"), node_sizes=8, node_mask=False,
    tip_labels_style={"font-size": 10}, label="An early-burst realization",
)
tree.annotate.add_tip_tiles(axes, offset=45, depth=22, color=("size_eb", "BlueRed"));
```


<div class="toyplot" id="t2abd2e86c7f24329a69e2951225060c2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="440.0px" viewBox="0 0 780.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3ff5024285874dc4b213b3be53270c6d"><g class="toyplot-coordinates-Cartesian" id="tb998f2a671cd4a9c8d9bfd6ea040de76"><clipPath id="t5b77f59526d547d4bc664a8f5db91aff"><rect x="41.14285714285714" y="50.0" width="680.0" height="340.0"></rect></clipPath><g clip-path="url(#t5b77f59526d547d4bc664a8f5db91aff)"></g><g class="toyplot-coordinates-Axis" id="tbdd34ac4dbde4440ba9b1be6504687fe" transform="translate(41.14285714285714,390.0)rotate(-90.0)"><line x1="66.890969618148" y1="0" x2="334.5089502552267" y2="0" style=""></line><g><line x1="66.890969618148" y1="0" x2="66.890969618148" y2="5.0" style=""></line><line x1="156.0969631638409" y1="0" x2="156.0969631638409" y2="5.0" style=""></line><line x1="245.3029567095338" y1="0" x2="245.3029567095338" y2="5.0" style=""></line><line x1="334.5089502552267" y1="0" x2="334.5089502552267" y2="5.0" style=""></line></g><g><g transform="translate(66.890969618148,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(156.0969631638409,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(245.3029567095338,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(334.5089502552267,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t41e89f07c495463a8580fa900c3133c6"><clipPath id="te02fadc29208411eac5538d830d41e5c"><rect x="35.0" y="35.0" width="710.0" height="370.0"></rect></clipPath><g clip-path="url(#te02fadc29208411eac5538d830d41e5c)"><g class="toytree-Annotation-TipTiles" id="t202a6f2a9ea6429aa2787e14f7b42225" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 368.10903 L 74.285714 368.10903 L 74.285714 390.10903 L 50 390.10903 Z" style="fill:rgb(14.8%,42.5%,68.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 74.285714 368.10903 L 98.571429 368.10903 L 98.571429 390.10903 L 74.285714 390.10903 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 98.571429 368.10903 L 122.85714 368.10903 L 122.85714 390.10903 L 98.571429 390.10903 Z" style="fill:rgb(31.7%,61.1%,78.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 122.85714 368.10903 L 147.14286 368.10903 L 147.14286 390.10903 L 122.85714 390.10903 Z" style="fill:rgb(58.6%,77.9%,87.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 147.14286 368.10903 L 171.42857 368.10903 L 171.42857 390.10903 L 147.14286 390.10903 Z" style="fill:rgb(83.0%,90.3%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 171.42857 368.10903 L 195.71429 368.10903 L 195.71429 390.10903 L 171.42857 390.10903 Z" style="fill:rgb(88.2%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 195.71429 368.10903 L 220 368.10903 L 220 390.10903 L 195.71429 390.10903 Z" style="fill:rgb(98.3%,90.0%,85.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 220 368.10903 L 244.28571 368.10903 L 244.28571 390.10903 L 220 390.10903 Z" style="fill:rgb(94.4%,61.8%,48.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 244.28571 368.10903 L 268.57143 368.10903 L 268.57143 390.10903 L 244.28571 390.10903 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 268.57143 368.10903 L 292.85714 368.10903 L 292.85714 390.10903 L 268.57143 390.10903 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 292.85714 368.10903 L 317.14286 368.10903 L 317.14286 390.10903 L 292.85714 390.10903 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 317.14286 368.10903 L 341.42857 368.10903 L 341.42857 390.10903 L 317.14286 390.10903 Z" style="fill:rgb(48.1%,2.5%,13.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 341.42857 368.10903 L 365.71429 368.10903 L 365.71429 390.10903 L 341.42857 390.10903 Z" style="fill:rgb(85.3%,40.9%,32.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 365.71429 368.10903 L 390 368.10903 L 390 390.10903 L 365.71429 390.10903 Z" style="fill:rgb(97.7%,92.9%,90.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 390 368.10903 L 414.28571 368.10903 L 414.28571 390.10903 L 390 390.10903 Z" style="fill:rgb(98.1%,79.0%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 414.28571 368.10903 L 438.57143 368.10903 L 438.57143 390.10903 L 414.28571 390.10903 Z" style="fill:rgb(68.4%,9.0%,16.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 438.57143 368.10903 L 462.85714 368.10903 L 462.85714 390.10903 L 438.57143 390.10903 Z" style="fill:rgb(86.4%,43.3%,34.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 462.85714 368.10903 L 487.14286 368.10903 L 487.14286 390.10903 L 462.85714 390.10903 Z" style="fill:rgb(73.7%,17.3%,20.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 487.14286 368.10903 L 511.42857 368.10903 L 511.42857 390.10903 L 487.14286 390.10903 Z" style="fill:rgb(96.0%,66.5%,53.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 511.42857 368.10903 L 535.71429 368.10903 L 535.71429 390.10903 L 511.42857 390.10903 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 535.71429 368.10903 L 560 368.10903 L 560 390.10903 L 535.71429 390.10903 Z" style="fill:rgb(59.7%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 560 368.10903 L 584.28571 368.10903 L 584.28571 390.10903 L 560 390.10903 Z" style="fill:rgb(30.9%,60.6%,78.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 584.28571 368.10903 L 608.57143 368.10903 L 608.57143 390.10903 L 584.28571 390.10903 Z" style="fill:rgb(93.0%,58.4%,46.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 608.57143 368.10903 L 632.85714 368.10903 L 632.85714 390.10903 L 608.57143 390.10903 Z" style="fill:rgb(97.1%,73.0%,61.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.85714 368.10903 L 657.14286 368.10903 L 657.14286 390.10903 L 632.85714 390.10903 Z" style="fill:rgb(63.3%,80.3%,88.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 657.14286 368.10903 L 681.42857 368.10903 L 681.42857 390.10903 L 657.14286 390.10903 Z" style="fill:rgb(98.0%,91.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 681.42857 368.10903 L 705.71429 368.10903 L 705.71429 390.10903 L 681.42857 390.10903 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 705.71429 368.10903 L 730 368.10903 L 730 390.10903 L 705.71429 390.10903 Z" style="fill:rgb(97.0%,96.4%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t26ffe725de8e40c0ad56e34adb4db89f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 74.3 256.2 L 62.1 256.2 L 62.1 323.1" id="28,0" style=""></path><path d="M 74.3 256.2 L 86.4 256.2 L 86.4 323.1" id="28,1" style=""></path><path d="M 92.5 222.8 L 110.7 222.8 L 110.7 323.1" id="29,2" style=""></path><path d="M 113.8 189.3 L 135.0 189.3 L 135.0 323.1" id="30,3" style=""></path><path d="M 136.5 155.8 L 159.3 155.8 L 159.3 323.1" id="31,4" style=""></path><path d="M 160.0 122.4 L 183.6 122.4 L 183.6 323.1" id="32,5" style=""></path><path d="M 220.0 189.3 L 207.9 189.3 L 207.9 323.1" id="33,6" style=""></path><path d="M 220.0 189.3 L 232.1 189.3 L 232.1 323.1" id="33,7" style=""></path><path d="M 268.6 189.3 L 256.4 189.3 L 256.4 323.1" id="34,8" style=""></path><path d="M 268.6 189.3 L 280.7 189.3 L 280.7 323.1" id="34,9" style=""></path><path d="M 317.1 256.2 L 305.0 256.2 L 305.0 323.1" id="36,10" style=""></path><path d="M 317.1 256.2 L 329.3 256.2 L 329.3 323.1" id="36,11" style=""></path><path d="M 335.4 222.8 L 353.6 222.8 L 353.6 323.1" id="37,12" style=""></path><path d="M 356.6 189.3 L 377.9 189.3 L 377.9 323.1" id="38,13" style=""></path><path d="M 423.4 222.8 L 402.1 222.8 L 402.1 323.1" id="41,14" style=""></path><path d="M 444.6 256.2 L 426.4 256.2 L 426.4 323.1" id="40,15" style=""></path><path d="M 462.9 289.7 L 450.7 289.7 L 450.7 323.1" id="39,16" style=""></path><path d="M 462.9 289.7 L 475.0 289.7 L 475.0 323.1" id="39,17" style=""></path><path d="M 511.4 222.8 L 499.3 222.8 L 499.3 323.1" id="42,18" style=""></path><path d="M 511.4 222.8 L 523.6 222.8 L 523.6 323.1" id="42,19" style=""></path><path d="M 560.0 189.3 L 547.9 189.3 L 547.9 323.1" id="47,20" style=""></path><path d="M 560.0 189.3 L 572.1 189.3 L 572.1 323.1" id="47,21" style=""></path><path d="M 608.6 189.3 L 596.4 189.3 L 596.4 323.1" id="48,22" style=""></path><path d="M 608.6 189.3 L 620.7 189.3 L 620.7 323.1" id="48,23" style=""></path><path d="M 614.6 122.4 L 645.0 122.4 L 645.0 323.1" id="50,24" style=""></path><path d="M 687.5 122.4 L 669.3 122.4 L 669.3 323.1" id="52,25" style=""></path><path d="M 705.7 155.8 L 693.6 155.8 L 693.6 323.1" id="51,26" style=""></path><path d="M 705.7 155.8 L 717.9 155.8 L 717.9 323.1" id="51,27" style=""></path><path d="M 92.5 222.8 L 74.3 222.8 L 74.3 256.2" id="29,28" style=""></path><path d="M 113.8 189.3 L 92.5 189.3 L 92.5 222.8" id="30,29" style=""></path><path d="M 136.5 155.8 L 113.8 155.8 L 113.8 189.3" id="31,30" style=""></path><path d="M 160.0 122.4 L 136.5 122.4 L 136.5 155.8" id="32,31" style=""></path><path d="M 244.1 88.9 L 160.0 88.9 L 160.0 122.4" id="46,32" style=""></path><path d="M 244.3 155.8 L 220.0 155.8 L 220.0 189.3" id="35,33" style=""></path><path d="M 244.3 155.8 L 268.6 155.8 L 268.6 189.3" id="35,34" style=""></path><path d="M 328.1 122.4 L 244.3 122.4 L 244.3 155.8" id="45,35" style=""></path><path d="M 335.4 222.8 L 317.1 222.8 L 317.1 256.2" id="37,36" style=""></path><path d="M 356.6 189.3 L 335.4 189.3 L 335.4 222.8" id="38,37" style=""></path><path d="M 412.0 155.8 L 356.6 155.8 L 356.6 189.3" id="44,38" style=""></path><path d="M 444.6 256.2 L 462.9 256.2 L 462.9 289.7" id="40,39" style=""></path><path d="M 423.4 222.8 L 444.6 222.8 L 444.6 256.2" id="41,40" style=""></path><path d="M 467.4 189.3 L 423.4 189.3 L 423.4 222.8" id="43,41" style=""></path><path d="M 467.4 189.3 L 511.4 189.3 L 511.4 222.8" id="43,42" style=""></path><path d="M 412.0 155.8 L 467.4 155.8 L 467.4 189.3" id="44,43" style=""></path><path d="M 328.1 122.4 L 412.0 122.4 L 412.0 155.8" id="45,44" style=""></path><path d="M 244.1 88.9 L 328.1 88.9 L 328.1 122.4" id="46,45" style=""></path><path d="M 447.6 55.5 L 244.1 55.5 L 244.1 88.9" id="54,46" style=""></path><path d="M 584.3 155.8 L 560.0 155.8 L 560.0 189.3" id="49,47" style=""></path><path d="M 584.3 155.8 L 608.6 155.8 L 608.6 189.3" id="49,48" style=""></path><path d="M 614.6 122.4 L 584.3 122.4 L 584.3 155.8" id="50,49" style=""></path><path d="M 651.1 88.9 L 614.6 88.9 L 614.6 122.4" id="53,50" style=""></path><path d="M 687.5 122.4 L 705.7 122.4 L 705.7 155.8" id="52,51" style=""></path><path d="M 651.1 88.9 L 687.5 88.9 L 687.5 122.4" id="53,52" style=""></path><path d="M 447.6 55.5 L 651.1 55.5 L 651.1 88.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(14.8%,42.5%,68.7%)" transform="translate(62.1429,323.109)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(86.4286,323.109)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(31.7%,61.1%,78.3%)" transform="translate(110.714,323.109)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(58.6%,77.9%,87.4%)" transform="translate(135,323.109)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(83.0%,90.3%,94.3%)" transform="translate(159.286,323.109)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(88.2%,92.8%,95.3%)" transform="translate(183.571,323.109)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(98.3%,90.0%,85.1%)" transform="translate(207.857,323.109)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(94.4%,61.8%,48.7%)" transform="translate(232.143,323.109)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(91.5%,94.3%,95.9%)" transform="translate(256.429,323.109)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(98.5%,89.1%,83.5%)" transform="translate(280.714,323.109)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(305,323.109)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(48.1%,2.5%,13.4%)" transform="translate(329.286,323.109)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(85.3%,40.9%,32.7%)" transform="translate(353.571,323.109)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(97.7%,92.9%,90.1%)" transform="translate(377.857,323.109)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(98.1%,79.0%,69.3%)" transform="translate(402.143,323.109)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(68.4%,9.0%,16.6%)" transform="translate(426.429,323.109)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(86.4%,43.3%,34.6%)" transform="translate(450.714,323.109)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(73.7%,17.3%,20.6%)" transform="translate(475,323.109)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(96.0%,66.5%,53.3%)" transform="translate(499.286,323.109)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(523.571,323.109)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(59.7%,78.5%,87.8%)" transform="translate(547.857,323.109)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(30.9%,60.6%,78.1%)" transform="translate(572.143,323.109)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(93.0%,58.4%,46.2%)" transform="translate(596.429,323.109)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(97.1%,73.0%,61.6%)" transform="translate(620.714,323.109)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(63.3%,80.3%,88.8%)" transform="translate(645,323.109)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(98.0%,91.6%,87.8%)" transform="translate(669.286,323.109)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(97.8%,77.3%,67.1%)" transform="translate(693.571,323.109)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(97.0%,96.4%,96.2%)" transform="translate(717.857,323.109)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(9.1%,32.7%,57.3%)" transform="translate(74.2857,256.205)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(25.1%,56.1%,75.7%)" transform="translate(92.5,222.752)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(47.1%,70.8%,83.6%)" transform="translate(113.75,189.3)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(63.0%,80.2%,88.7%)" transform="translate(136.518,155.848)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(52.6%,74.3%,85.5%)" transform="translate(160.045,122.396)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(98.7%,88.5%,82.5%)" transform="translate(220,189.3)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(97.1%,95.5%,94.6%)" transform="translate(268.571,189.3)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(97.6%,93.3%,90.8%)" transform="translate(244.286,155.848)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(50.3%,3.2%,13.7%)" transform="translate(317.143,256.205)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(80.8%,31.3%,27.2%)" transform="translate(335.357,222.752)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(94.7%,62.5%,49.3%)" transform="translate(356.607,189.3)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(87.5%,46.0%,36.6%)" transform="translate(462.857,289.657)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(92.8%,58.1%,45.9%)" transform="translate(444.643,256.205)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(93.8%,60.4%,47.7%)" transform="translate(423.393,222.752)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(94.9%,62.9%,49.6%)" transform="translate(511.429,222.752)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(96.7%,71.0%,59.0%)" transform="translate(467.411,189.3)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(96.7%,70.9%,58.9%)" transform="translate(412.009,155.848)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(97.9%,92.1%,88.7%)" transform="translate(328.147,122.396)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(97.5%,94.1%,92.1%)" transform="translate(244.096,88.9433)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(79.7%,88.7%,93.5%)" transform="translate(560,189.3)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(90.3%,52.2%,41.4%)" transform="translate(608.571,189.3)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(95.7%,96.3%,96.7%)" transform="translate(584.286,155.848)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(97.5%,93.8%,91.6%)" transform="translate(614.643,122.396)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(97.9%,91.9%,88.3%)" transform="translate(705.714,155.848)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(96.9%,71.8%,60.0%)" transform="translate(687.5,122.396)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(98.2%,90.4%,85.8%)" transform="translate(651.071,88.9433)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(55.2%,76.0%,86.4%)" transform="translate(447.584,55.491)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(62.1429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(86.4286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(110.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(135,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(159.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(183.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(207.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(232.143,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(256.429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(280.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(305,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(329.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(353.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(377.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(402.143,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(426.429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(450.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(499.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(523.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(547.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(572.143,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(596.429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(620.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(645,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(669.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(693.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(717.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-84.021" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">An early-burst realization</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t3ff5024285874dc4b213b3be53270c6d";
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
        })(modules["toyplot.coordinates.Axis"],"tbdd34ac4dbde4440ba9b1be6504687fe",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.061554717643055, "min": -0.7498483785608561}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
canvas = toyplot.Canvas(width=650, height=320)
axes = canvas.cartesian(xlabel="Elapsed time from root (Myr)",
                        ylabel="Diffusion variance per Myr", label="The specified EB rate declines through time")
axes.plot(time_grid, np.exp(-0.8 * time_grid), color="darkcyan");
```


<div class="toyplot" id="te090857fb25e438bafe2fc2945e1bb5d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="320.0px" viewBox="0 0 650.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tdf21034f21464c689b0b7e44306e7af1"><g class="toyplot-coordinates-Cartesian" id="ta9546f5d25c04c5a9a45aada9788f151"><clipPath id="tfed4fde9b41d4792b1e65b58484cf392"><rect x="40.0" y="40.0" width="570.0" height="240.0"></rect></clipPath><g clip-path="url(#tfed4fde9b41d4792b1e65b58484cf392)"><g class="toyplot-mark-Plot" style="fill:none" id="t4d0ec3a46b534f72bba50b63ff2b0434"><g class="toyplot-Series"><path d="M 50.0 50.0 L 55.55555555555556 55.26920611361506 L 61.111111111111114 60.412209804194845 L 66.66666666666667 65.43203373800759 L 72.22222222222223 70.33162818563255 L 77.77777777777777 75.11387275590451 L 83.33333333333334 79.78157808832881 L 88.88888888888889 84.33748750496147 L 94.44444444444446 88.78427862272505 L 100.0 93.12456492710822 L 105.55555555555554 97.36089730817369 L 111.11111111111111 101.49576555977728 L 116.66666666666667 105.53159984287933 L 122.22222222222223 109.47077211380835 L 127.77777777777777 113.31559751831665 L 133.33333333333331 117.06833575224668 L 138.8888888888889 120.73119238960842 L 144.44444444444446 124.30632017884798 L 150.0 127.79582030806932 L 155.55555555555554 131.20174363995267 L 161.11111111111111 134.5260919170957 L 166.66666666666669 137.77081893848555 L 172.22222222222223 140.937831707793 L 177.77777777777777 144.02899155416443 L 183.33333333333334 147.0461152261692 L 188.8888888888889 149.99097595954643 L 194.44444444444443 152.86530451937796 L 200.00000000000003 155.67079021730038 L 205.55555555555554 158.40908190435388 L 211.11111111111111 161.08178894005164 L 216.66666666666666 163.69048213823845 L 222.22222222222223 166.23669469029596 L 227.7777777777778 168.721923066236 L 233.33333333333334 171.14762789421124 L 238.88888888888889 173.51523481896203 L 244.44444444444446 175.8261353397013 L 249.99999999999997 178.0816876279322 L 255.55555555555557 180.28321732567804 L 261.11111111111114 182.43201832459354 L 266.6666666666667 184.52935352641617 L 272.22222222222223 186.57645558520363 L 277.77777777777777 188.57452763179404 L 283.33333333333337 190.52474398091468 L 288.88888888888886 192.42825082135505 L 294.44444444444446 194.28616688960926 L 300.0 196.0995841273843 L 305.55555555555554 197.8695683233601 L 311.11111111111114 199.59715973957938 L 316.6666666666667 201.28337372283428 L 322.22222222222223 202.9292013014099 L 327.7777777777778 204.53560976753562 L 333.3333333333333 206.10354324588553 L 338.88888888888886 207.6339232484634 L 344.4444444444444 209.12764921619694 L 350.00000000000006 210.5855990475612 L 355.5555555555556 212.0086296145401 L 361.1111111111111 213.39757726623094 L 366.6666666666667 214.75325832038638 L 372.22222222222223 216.07646954318426 L 377.77777777777777 217.3679886175059 L 383.3333333333333 218.62857459999904 L 388.8888888888889 219.85896836719363 L 394.44444444444446 221.05989305093252 L 400.0 222.2320544633734 L 405.5555555555556 223.3761415118117 L 411.1111111111111 224.49282660356755 L 416.6666666666667 225.58276604117583 L 422.22222222222223 226.64660040811086 L 427.77777777777777 227.68495494527255 L 433.33333333333326 228.6984399184556 L 438.8888888888889 229.68765097701703 L 444.4444444444444 230.6531695039538 L 449.99999999999994 231.5955629575953 L 455.5555555555556 232.51538520511252 L 461.11111111111114 233.41317684803855 L 466.66666666666674 234.2894655399934 L 472.22222222222223 235.14476629679857 L 477.77777777777777 235.97958179916395 L 483.33333333333337 236.7944026881257 L 488.8888888888889 237.58970785340736 L 494.4444444444444 238.36596471487502 L 500.0 239.1236294972509 L 505.5555555555556 239.86314749824786 L 511.1111111111111 240.58495335028124 L 516.6666666666667 241.28947127591292 L 522.2222222222222 241.9771153371769 L 527.7777777777777 242.64828967893362 L 533.3333333333333 243.3033887663954 L 538.8888888888889 243.9427976169632 L 544.4444444444446 244.56689202651046 L 550.0 245.17603879024747 L 555.5555555555555 245.77059591829553 L 561.1111111111112 246.3509128460981 L 566.6666666666666 246.91733063979245 L 572.2222222222223 247.47018219666228 L 577.7777777777777 248.00979244078948 L 583.3333333333334 248.53647851401973 L 588.8888888888889 249.0505499623544 L 594.4444444444445 249.55230891787824 L 600.0 250.04205027632923" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t0c261343bc2044659d51d2834f987ef3" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(550.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(183.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(366.66666666666663,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(550.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(275.0,22)"><text x="-81.678" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Elapsed time from root (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t82a73f2bbff741c69ad85ddaa8ae0b27" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="19.957949723670744" y1="0" x2="np.float64(220.0)" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(110.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(220.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(110.0,-22)"><text x="-75.354" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Diffusion variance per Myr</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-145.87300000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The specified EB rate declines through time</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "te090857fb25e438bafe2fc2945e1bb5d";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tdf21034f21464c689b0b7e44306e7af1";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4d0ec3a46b534f72bba50b63ff2b0434","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [1.0, 0.9760490631199316, 0.9526717736172962, 0.9298543920999655, 0.9075835082471247, 0.8858460329277068, 0.8646291905075963, 0.8439205113410843, 0.8237078244421588, 0.8039792503313262, 0.7847231940537559, 0.7659283383646487, 0.7475836370778213, 0.7296783085735984, 0.712201829462197, 0.6951439283988787, 0.6784945800472344, 0.6622439991870546, 0.6463826349633213, 0.6309011652729425, 0.6157904912859287, 0.601041732097793, 0.5866462195100317, 0.5725954929356162, 0.5588812944265036, 0.5454955638202434, 0.5324304340028275, 0.5196782262849983, 0.5072314458893005, 0.4950827775452199, 0.4832250811898254, 0.47165138777138194, 0.4603548951534729, 0.44932896411722156, 0.4385671144592635, 0.4280630211831759, 0.4178105107821263, 0.40780355761055437, 0.3980362803427566, 0.3885029385162901, 0.3791979291581653, 0.37011578349184543, 0.36125116372311517, 0.35259885990293155, 0.3441537868654123, 0.33591098123916235, 0.3278655985301813, 0.32001291027463913, 0.3123483012598442, 0.30486726681177306, 0.2975654101475653, 0.29043843979142936, 0.2834821670524392, 0.2766925035627412, 0.2700654588747219, 0.2635971381157267, 0.2572837396989503, 0.2511215530891528, 0.24510695662188972, 0.23923641537497317, 0.23350647909091332, 0.22791378014911987, 0.22245503158667052, 0.21712702516648455, 0.21192662949176502, 0.20685078816560212, 0.20189651799465538, 0.1970609072358598, 0.19234111388512473, 0.18773436400702, 0.1832379501044681, 0.1788492295274829, 0.17456562292002129, 0.17038461270403396, 0.16630374159982475, 0.16232061118184815, 0.15843288046909754, 0.15463826454925478, 0.15093453323579226, 0.14731950975723923, 0.14379106947784095, 0.14034713864885964, 0.1369856931897826, 0.1337047574987217, 0.13050240329130494, 0.1273767484673777, 0.12432595600484717, 0.12134823288002095, 0.11844182901380365, 0.11560503624313422, 0.11283618731705687, 0.11013365491683844, 0.10749585069955404, 0.10492122436457975, 0.10240826274244423, 0.09995548890550246, 0.09756146129991038, 0.09522477289838902, 0.09294405037328084, 0.09071795328941247]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0c261343bc2044659d51d2834f987ef3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t82a73f2bbff741c69ad85ddaa8ae0b27",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


To analyze this trait, use [continuous BM/OU/EB fitting](pcm-fit-continuous.md). Set fitting bounds that include the simulated parameter. A fit restricted to negative `r` cannot recover an accelerating simulation with positive `r`. Branch units matter too: expressing the same history in years requires the diffusion rate and `r` to be converted from their per-Myr values.

### A smaller extension: different rates on different edges

Time-dependent EB rates and **regime-specific** rates are different assumptions. A regime model can assign a faster BM rate to one clade even if all branches occur at similar times. Supply a dictionary of parameters and a `regime` feature or Series. Regimes are keyed by the **child node**: the label stored on a node applies to the branch entering that node. Every non-root edge needs a regime whose parameters are supplied.

Below, one root-descendant clade has rate 2.0 and the other edges have rate 0.2. Edge colors identify the specified regime; tip tiles show the resulting trait. This simulator also accepts regime dictionaries for OU/EB, with their corresponding parameter tuples and, for OU, optional regime optima. The current single-regime continuous fitter does not estimate these regime models. A global BM fit would be a deliberate simplification.


```python
regimes = pd.Series("slow", index=range(tree.nnodes), name="regime")
fast_nodes = [node.idx for node in tree.treenode.children[0].traverse()]
regimes.loc[fast_nodes] = "fast"
tree.set_node_data("regime", regimes, inplace=True)
regime_trait = tree.pcm.simulate_continuous_trait(
    model="bm", params={"slow": 0.2, "fast": 2.0}, regime="regime",
    root_state=5.0, name="regime_trait", inplace=True, seed=31,
)
edge_colors = ["salmon" if value == "fast" else "darkcyan" for value in regimes]
canvas, axes, mark = tree.draw(
    width=780, height=440, layout="d", scale_bar=True, edge_colors=edge_colors,
    tip_labels_style={"font-size": 10}, label="Fast clade in salmon; slow edges in dark cyan",
)
tree.annotate.add_tip_tiles(axes, offset=45, depth=22, color=("regime_trait", "BlueRed"));
```


<div class="toyplot" id="t339440857bf244929502bafeb3fbf215" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="440.0px" viewBox="0 0 780.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1fde1c13e27a4b8085a96809af3d6dcc"><g class="toyplot-coordinates-Cartesian" id="td438b8d4304b4356afcb6c1fd67e5fd4"><clipPath id="taa25664f54214c278afcc0663e9f3a5f"><rect x="41.14285714285714" y="50.0" width="680.0" height="340.0"></rect></clipPath><g clip-path="url(#taa25664f54214c278afcc0663e9f3a5f)"></g><g class="toyplot-coordinates-Axis" id="t4e7d86c33cb74cac929e5875f78d0d61" transform="translate(41.14285714285714,390.0)rotate(-90.0)"><line x1="66.57051282051277" y1="0" x2="339.0064102564103" y2="0" style=""></line><g><line x1="66.57051282051277" y1="0" x2="66.57051282051277" y2="5.0" style=""></line><line x1="157.3824786324786" y1="0" x2="157.3824786324786" y2="5.0" style=""></line><line x1="248.19444444444443" y1="0" x2="248.19444444444443" y2="5.0" style=""></line><line x1="339.0064102564103" y1="0" x2="339.0064102564103" y2="5.0" style=""></line></g><g><g transform="translate(66.57051282051277,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(157.3824786324786,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(248.19444444444443,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(339.0064102564103,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t903f82a3e1ab4c91928e09edbb783364"><clipPath id="tdb821da1e9564421a4a882aa70998e48"><rect x="35.0" y="35.0" width="710.0" height="370.0"></rect></clipPath><g clip-path="url(#tdb821da1e9564421a4a882aa70998e48)"><g class="toytree-Annotation-TipTiles" id="t6ba2189f3dc1462eb9511b2089c6a8a2" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 368.42949 L 74.285714 368.42949 L 74.285714 390.42949 L 50 390.42949 Z" style="fill:rgb(46.3%,70.3%,83.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 74.285714 368.42949 L 98.571429 368.42949 L 98.571429 390.42949 L 74.285714 390.42949 Z" style="fill:rgb(23.0%,53.4%,74.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 98.571429 368.42949 L 122.85714 368.42949 L 122.85714 390.42949 L 98.571429 390.42949 Z" style="fill:rgb(84.7%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 122.85714 368.42949 L 147.14286 368.42949 L 147.14286 390.42949 L 122.85714 390.42949 Z" style="fill:rgb(50.9%,73.3%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 147.14286 368.42949 L 171.42857 368.42949 L 171.42857 390.42949 L 147.14286 390.42949 Z" style="fill:rgb(94.8%,62.6%,49.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 171.42857 368.42949 L 195.71429 368.42949 L 195.71429 390.42949 L 171.42857 390.42949 Z" style="fill:rgb(90.3%,52.2%,41.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 195.71429 368.42949 L 220 368.42949 L 220 390.42949 L 195.71429 390.42949 Z" style="fill:rgb(90.3%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 220 368.42949 L 244.28571 368.42949 L 244.28571 390.42949 L 220 390.42949 Z" style="fill:rgb(70.4%,84.0%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 244.28571 368.42949 L 268.57143 368.42949 L 268.57143 390.42949 L 244.28571 390.42949 Z" style="fill:rgb(70.4%,83.9%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 268.57143 368.42949 L 292.85714 368.42949 L 292.85714 390.42949 L 268.57143 390.42949 Z" style="fill:rgb(97.3%,74.3%,63.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 292.85714 368.42949 L 317.14286 368.42949 L 317.14286 390.42949 L 292.85714 390.42949 Z" style="fill:rgb(69.1%,83.3%,90.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 317.14286 368.42949 L 341.42857 368.42949 L 341.42857 390.42949 L 317.14286 390.42949 Z" style="fill:rgb(95.0%,96.0%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 341.42857 368.42949 L 365.71429 368.42949 L 365.71429 390.42949 L 341.42857 390.42949 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 365.71429 368.42949 L 390 368.42949 L 390 390.42949 L 365.71429 390.42949 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 390 368.42949 L 414.28571 368.42949 L 414.28571 390.42949 L 390 390.42949 Z" style="fill:rgb(69.5%,83.5%,90.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 414.28571 368.42949 L 438.57143 368.42949 L 438.57143 390.42949 L 414.28571 390.42949 Z" style="fill:rgb(58.1%,5.7%,15.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 438.57143 368.42949 L 462.85714 368.42949 L 462.85714 390.42949 L 438.57143 390.42949 Z" style="fill:rgb(82.4%,34.5%,28.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 462.85714 368.42949 L 487.14286 368.42949 L 487.14286 390.42949 L 462.85714 390.42949 Z" style="fill:rgb(77.3%,24.5%,24.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 487.14286 368.42949 L 511.42857 368.42949 L 511.42857 390.42949 L 487.14286 390.42949 Z" style="fill:rgb(76.9%,23.5%,23.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 511.42857 368.42949 L 535.71429 368.42949 L 535.71429 390.42949 L 511.42857 390.42949 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 535.71429 368.42949 L 560 368.42949 L 560 390.42949 L 535.71429 390.42949 Z" style="fill:rgb(97.7%,93.2%,90.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 560 368.42949 L 584.28571 368.42949 L 584.28571 390.42949 L 560 390.42949 Z" style="fill:rgb(93.2%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 584.28571 368.42949 L 608.57143 368.42949 L 608.57143 390.42949 L 584.28571 390.42949 Z" style="fill:rgb(91.9%,94.5%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 608.57143 368.42949 L 632.85714 368.42949 L 632.85714 390.42949 L 608.57143 390.42949 Z" style="fill:rgb(92.9%,95.0%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.85714 368.42949 L 657.14286 368.42949 L 657.14286 390.42949 L 632.85714 390.42949 Z" style="fill:rgb(97.4%,94.1%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 657.14286 368.42949 L 681.42857 368.42949 L 681.42857 390.42949 L 657.14286 390.42949 Z" style="fill:rgb(98.7%,88.3%,82.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 681.42857 368.42949 L 705.71429 368.42949 L 705.71429 390.42949 L 681.42857 390.42949 Z" style="fill:rgb(97.1%,95.7%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 705.71429 368.42949 L 730 368.42949 L 730 390.42949 L 705.71429 390.42949 Z" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t7694a1f1166b41baa21c3b1a0c994191"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 74.3 255.3 L 62.1 255.3 L 62.1 323.4" id="28,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 74.3 255.3 L 86.4 255.3 L 86.4 323.4" id="28,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 92.5 221.3 L 110.7 221.3 L 110.7 323.4" id="29,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 113.8 187.2 L 135.0 187.2 L 135.0 323.4" id="30,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 136.5 153.2 L 159.3 153.2 L 159.3 323.4" id="31,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.0 119.1 L 183.6 119.1 L 183.6 323.4" id="32,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 220.0 187.2 L 207.9 187.2 L 207.9 323.4" id="33,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 220.0 187.2 L 232.1 187.2 L 232.1 323.4" id="33,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 268.6 187.2 L 256.4 187.2 L 256.4 323.4" id="34,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 268.6 187.2 L 280.7 187.2 L 280.7 323.4" id="34,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 317.1 255.3 L 305.0 255.3 L 305.0 323.4" id="36,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 317.1 255.3 L 329.3 255.3 L 329.3 323.4" id="36,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 335.4 221.3 L 353.6 221.3 L 353.6 323.4" id="37,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 356.6 187.2 L 377.9 187.2 L 377.9 323.4" id="38,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 423.4 221.3 L 402.1 221.3 L 402.1 323.4" id="41,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 444.6 255.3 L 426.4 255.3 L 426.4 323.4" id="40,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 462.9 289.4 L 450.7 289.4 L 450.7 323.4" id="39,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 462.9 289.4 L 475.0 289.4 L 475.0 323.4" id="39,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 511.4 221.3 L 499.3 221.3 L 499.3 323.4" id="42,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 511.4 221.3 L 523.6 221.3 L 523.6 323.4" id="42,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 560.0 187.2 L 547.9 187.2 L 547.9 323.4" id="47,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 560.0 187.2 L 572.1 187.2 L 572.1 323.4" id="47,21" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 608.6 187.2 L 596.4 187.2 L 596.4 323.4" id="48,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 608.6 187.2 L 620.7 187.2 L 620.7 323.4" id="48,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 614.6 119.1 L 645.0 119.1 L 645.0 323.4" id="50,24" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 687.5 119.1 L 669.3 119.1 L 669.3 323.4" id="52,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 705.7 153.2 L 693.6 153.2 L 693.6 323.4" id="51,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 705.7 153.2 L 717.9 153.2 L 717.9 323.4" id="51,27" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 92.5 221.3 L 74.3 221.3 L 74.3 255.3" id="29,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 113.8 187.2 L 92.5 187.2 L 92.5 221.3" id="30,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 136.5 153.2 L 113.8 153.2 L 113.8 187.2" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.0 119.1 L 136.5 119.1 L 136.5 153.2" id="32,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.1 85.0 L 160.0 85.0 L 160.0 119.1" id="46,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.3 153.2 L 220.0 153.2 L 220.0 187.2" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.3 153.2 L 268.6 153.2 L 268.6 187.2" id="35,34" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 328.1 119.1 L 244.3 119.1 L 244.3 153.2" id="45,35" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 335.4 221.3 L 317.1 221.3 L 317.1 255.3" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 356.6 187.2 L 335.4 187.2 L 335.4 221.3" id="38,37" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 412.0 153.2 L 356.6 153.2 L 356.6 187.2" id="44,38" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 444.6 255.3 L 462.9 255.3 L 462.9 289.4" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 423.4 221.3 L 444.6 221.3 L 444.6 255.3" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 467.4 187.2 L 423.4 187.2 L 423.4 221.3" id="43,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 467.4 187.2 L 511.4 187.2 L 511.4 221.3" id="43,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 412.0 153.2 L 467.4 153.2 L 467.4 187.2" id="44,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 328.1 119.1 L 412.0 119.1 L 412.0 153.2" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.1 85.0 L 328.1 85.0 L 328.1 119.1" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 447.6 51.0 L 244.1 51.0 L 244.1 85.0" id="54,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 584.3 153.2 L 560.0 153.2 L 560.0 187.2" id="49,47" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 584.3 153.2 L 608.6 153.2 L 608.6 187.2" id="49,48" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 614.6 119.1 L 584.3 119.1 L 584.3 153.2" id="50,49" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 651.1 85.0 L 614.6 85.0 L 614.6 119.1" id="53,50" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 687.5 119.1 L 705.7 119.1 L 705.7 153.2" id="52,51" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 651.1 85.0 L 687.5 85.0 L 687.5 119.1" id="53,52" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 447.6 51.0 L 651.1 51.0 L 651.1 85.0" id="54,53" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(62.1429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(86.4286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(110.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(135,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(159.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(183.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(207.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(232.143,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(256.429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(280.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(305,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(329.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(353.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(377.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(402.143,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(426.429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(450.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(499.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(523.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(547.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(572.143,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(596.429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(620.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(645,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(669.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(693.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(717.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-153.671" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fast clade in salmon; slow edges in dark cyan</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1fde1c13e27a4b8085a96809af3d6dcc";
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
        })(modules["toyplot.coordinates.Axis"],"t4e7d86c33cb74cac929e5875f78d0d61",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0109411764705882, "min": -0.7330588235294111}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Discrete traits: transition rates among named states

A discrete-state CTMC evolves on a finite state space; [Lewis (2001)](#references) gives background on Markov models for discrete morphological characters. Its matrix $Q$ contains instantaneous transition rates: $q_{ij}$ is the rate of moving from state i to state j, and $q_{ii}$ is minus the sum of rates leaving state i. The probability matrix for a branch of duration t is $P(t)=e^{Qt}$. A rate is therefore not a probability, and a branch can contain several changes even when its endpoints have the same state.

`model="ER"` shares one off-diagonal rate; `"SYM"` shares a rate in both directions for each pair; `"ARD"` allows every direction to differ. `relative_rates` supplies the matrix of off-diagonal values, which is multiplied by `rate_scalar`. Diagonal input entries are ignored. For controlled simulations, explicit rates make the generating model reproducible and interpretable. If rates are omitted, ER uses unit relative rates, while SYM/ARD sample valid relative rates from the supplied random stream.

### Equal rates on a three-state character

We simulate A, B, and C with off-diagonal rates of 0.4 per Myr. Each state has two possible destinations, so the total rate of leaving it is 0.8 per Myr and the mean waiting time is 1.25 Myr. `state_names` fixes the order used by the model. With the default root prior, this ER root is sampled uniformly from the three states.


```python
state_names = ["A", "B", "C"]
state_colors = {"A": "#66c2a5", "B": "#fc8d62", "C": "#8da0cb"}
states_er = tree.pcm.simulate_discrete_trait(
    nstates=3, model="ER", rate_scalar=0.4,
    state_names=state_names, name="state_er", inplace=True, seed=40,
)
canvas, axes, mark = tree.draw(
    width=780, height=440, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, node_mask=False, node_sizes=9,
    node_colors=[state_colors[node.state_er] for node in tree],
    label="ER realization: A green, B orange, C blue",
)
tree.annotate.add_tip_tiles(
    axes, offset=45, depth=22, color=[state_colors[value] for value in states_er.iloc[:tree.ntips]],
);
```


<div class="toyplot" id="te03d63fd1d4143ce86cf2ae4a8365e3d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="440.0px" viewBox="0 0 780.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc67fbfaf83bd427691fbca119eded5e0"><g class="toyplot-coordinates-Cartesian" id="teed0fb6fa2a94740b2ce4adac391b482"><clipPath id="t759f04bd7d034b01b7156d54f39d2421"><rect x="41.14285714285714" y="50.0" width="680.0" height="340.0"></rect></clipPath><g clip-path="url(#t759f04bd7d034b01b7156d54f39d2421)"></g><g class="toyplot-coordinates-Axis" id="tf571a323262f4392ae656fad90183741" transform="translate(41.14285714285714,390.0)rotate(-90.0)"><line x1="66.88813837625823" y1="0" x2="334.0100174588425" y2="0" style=""></line><g><line x1="66.88813837625823" y1="0" x2="66.88813837625823" y2="5.0" style=""></line><line x1="155.92876473711965" y1="0" x2="155.92876473711965" y2="5.0" style=""></line><line x1="244.96939109798112" y1="0" x2="244.96939109798112" y2="5.0" style=""></line><line x1="334.0100174588425" y1="0" x2="334.0100174588425" y2="5.0" style=""></line></g><g><g transform="translate(66.88813837625823,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(155.92876473711965,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(244.96939109798112,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(334.0100174588425,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta3179154f55a47f2973c970fbdd466b5"><clipPath id="t835d667257624e40942d27d79f194969"><rect x="35.0" y="35.0" width="710.0" height="370.0"></rect></clipPath><g clip-path="url(#t835d667257624e40942d27d79f194969)"><g class="toytree-Annotation-TipTiles" id="t64a37e160c4e4e798d0d9327eb64f076" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 368.11186 L 74.285714 368.11186 L 74.285714 390.11186 L 50 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 74.285714 368.11186 L 98.571429 368.11186 L 98.571429 390.11186 L 74.285714 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 98.571429 368.11186 L 122.85714 368.11186 L 122.85714 390.11186 L 98.571429 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 122.85714 368.11186 L 147.14286 368.11186 L 147.14286 390.11186 L 122.85714 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 147.14286 368.11186 L 171.42857 368.11186 L 171.42857 390.11186 L 147.14286 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 171.42857 368.11186 L 195.71429 368.11186 L 195.71429 390.11186 L 171.42857 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 195.71429 368.11186 L 220 368.11186 L 220 390.11186 L 195.71429 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 220 368.11186 L 244.28571 368.11186 L 244.28571 390.11186 L 220 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 244.28571 368.11186 L 268.57143 368.11186 L 268.57143 390.11186 L 244.28571 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 268.57143 368.11186 L 292.85714 368.11186 L 292.85714 390.11186 L 268.57143 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 292.85714 368.11186 L 317.14286 368.11186 L 317.14286 390.11186 L 292.85714 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 317.14286 368.11186 L 341.42857 368.11186 L 341.42857 390.11186 L 317.14286 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 341.42857 368.11186 L 365.71429 368.11186 L 365.71429 390.11186 L 341.42857 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 365.71429 368.11186 L 390 368.11186 L 390 390.11186 L 365.71429 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 390 368.11186 L 414.28571 368.11186 L 414.28571 390.11186 L 390 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 414.28571 368.11186 L 438.57143 368.11186 L 438.57143 390.11186 L 414.28571 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 438.57143 368.11186 L 462.85714 368.11186 L 462.85714 390.11186 L 438.57143 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 462.85714 368.11186 L 487.14286 368.11186 L 487.14286 390.11186 L 462.85714 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 487.14286 368.11186 L 511.42857 368.11186 L 511.42857 390.11186 L 487.14286 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 511.42857 368.11186 L 535.71429 368.11186 L 535.71429 390.11186 L 511.42857 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 535.71429 368.11186 L 560 368.11186 L 560 390.11186 L 535.71429 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 560 368.11186 L 584.28571 368.11186 L 584.28571 390.11186 L 560 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 584.28571 368.11186 L 608.57143 368.11186 L 608.57143 390.11186 L 584.28571 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 608.57143 368.11186 L 632.85714 368.11186 L 632.85714 390.11186 L 608.57143 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.85714 368.11186 L 657.14286 368.11186 L 657.14286 390.11186 L 632.85714 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 657.14286 368.11186 L 681.42857 368.11186 L 681.42857 390.11186 L 657.14286 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 681.42857 368.11186 L 705.71429 368.11186 L 705.71429 390.11186 L 681.42857 390.11186 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 705.71429 368.11186 L 730 368.11186 L 730 390.11186 L 705.71429 390.11186 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t88ba846a49be434d81a0d3bd530eb67c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 74.3 256.3 L 62.1 256.3 L 62.1 323.1" id="28,0" style=""></path><path d="M 74.3 256.3 L 86.4 256.3 L 86.4 323.1" id="28,1" style=""></path><path d="M 92.5 222.9 L 110.7 222.9 L 110.7 323.1" id="29,2" style=""></path><path d="M 113.8 189.6 L 135.0 189.6 L 135.0 323.1" id="30,3" style=""></path><path d="M 136.5 156.2 L 159.3 156.2 L 159.3 323.1" id="31,4" style=""></path><path d="M 160.0 122.8 L 183.6 122.8 L 183.6 323.1" id="32,5" style=""></path><path d="M 220.0 189.6 L 207.9 189.6 L 207.9 323.1" id="33,6" style=""></path><path d="M 220.0 189.6 L 232.1 189.6 L 232.1 323.1" id="33,7" style=""></path><path d="M 268.6 189.6 L 256.4 189.6 L 256.4 323.1" id="34,8" style=""></path><path d="M 268.6 189.6 L 280.7 189.6 L 280.7 323.1" id="34,9" style=""></path><path d="M 317.1 256.3 L 305.0 256.3 L 305.0 323.1" id="36,10" style=""></path><path d="M 317.1 256.3 L 329.3 256.3 L 329.3 323.1" id="36,11" style=""></path><path d="M 335.4 222.9 L 353.6 222.9 L 353.6 323.1" id="37,12" style=""></path><path d="M 356.6 189.6 L 377.9 189.6 L 377.9 323.1" id="38,13" style=""></path><path d="M 423.4 222.9 L 402.1 222.9 L 402.1 323.1" id="41,14" style=""></path><path d="M 444.6 256.3 L 426.4 256.3 L 426.4 323.1" id="40,15" style=""></path><path d="M 462.9 289.7 L 450.7 289.7 L 450.7 323.1" id="39,16" style=""></path><path d="M 462.9 289.7 L 475.0 289.7 L 475.0 323.1" id="39,17" style=""></path><path d="M 511.4 222.9 L 499.3 222.9 L 499.3 323.1" id="42,18" style=""></path><path d="M 511.4 222.9 L 523.6 222.9 L 523.6 323.1" id="42,19" style=""></path><path d="M 560.0 189.6 L 547.9 189.6 L 547.9 323.1" id="47,20" style=""></path><path d="M 560.0 189.6 L 572.1 189.6 L 572.1 323.1" id="47,21" style=""></path><path d="M 608.6 189.6 L 596.4 189.6 L 596.4 323.1" id="48,22" style=""></path><path d="M 608.6 189.6 L 620.7 189.6 L 620.7 323.1" id="48,23" style=""></path><path d="M 614.6 122.8 L 645.0 122.8 L 645.0 323.1" id="50,24" style=""></path><path d="M 687.5 122.8 L 669.3 122.8 L 669.3 323.1" id="52,25" style=""></path><path d="M 705.7 156.2 L 693.6 156.2 L 693.6 323.1" id="51,26" style=""></path><path d="M 705.7 156.2 L 717.9 156.2 L 717.9 323.1" id="51,27" style=""></path><path d="M 92.5 222.9 L 74.3 222.9 L 74.3 256.3" id="29,28" style=""></path><path d="M 113.8 189.6 L 92.5 189.6 L 92.5 222.9" id="30,29" style=""></path><path d="M 136.5 156.2 L 113.8 156.2 L 113.8 189.6" id="31,30" style=""></path><path d="M 160.0 122.8 L 136.5 122.8 L 136.5 156.2" id="32,31" style=""></path><path d="M 244.1 89.4 L 160.0 89.4 L 160.0 122.8" id="46,32" style=""></path><path d="M 244.3 156.2 L 220.0 156.2 L 220.0 189.6" id="35,33" style=""></path><path d="M 244.3 156.2 L 268.6 156.2 L 268.6 189.6" id="35,34" style=""></path><path d="M 328.1 122.8 L 244.3 122.8 L 244.3 156.2" id="45,35" style=""></path><path d="M 335.4 222.9 L 317.1 222.9 L 317.1 256.3" id="37,36" style=""></path><path d="M 356.6 189.6 L 335.4 189.6 L 335.4 222.9" id="38,37" style=""></path><path d="M 412.0 156.2 L 356.6 156.2 L 356.6 189.6" id="44,38" style=""></path><path d="M 444.6 256.3 L 462.9 256.3 L 462.9 289.7" id="40,39" style=""></path><path d="M 423.4 222.9 L 444.6 222.9 L 444.6 256.3" id="41,40" style=""></path><path d="M 467.4 189.6 L 423.4 189.6 L 423.4 222.9" id="43,41" style=""></path><path d="M 467.4 189.6 L 511.4 189.6 L 511.4 222.9" id="43,42" style=""></path><path d="M 412.0 156.2 L 467.4 156.2 L 467.4 189.6" id="44,43" style=""></path><path d="M 328.1 122.8 L 412.0 122.8 L 412.0 156.2" id="45,44" style=""></path><path d="M 244.1 89.4 L 328.1 89.4 L 328.1 122.8" id="46,45" style=""></path><path d="M 447.6 56.0 L 244.1 56.0 L 244.1 89.4" id="54,46" style=""></path><path d="M 584.3 156.2 L 560.0 156.2 L 560.0 189.6" id="49,47" style=""></path><path d="M 584.3 156.2 L 608.6 156.2 L 608.6 189.6" id="49,48" style=""></path><path d="M 614.6 122.8 L 584.3 122.8 L 584.3 156.2" id="50,49" style=""></path><path d="M 651.1 89.4 L 614.6 89.4 L 614.6 122.8" id="53,50" style=""></path><path d="M 687.5 122.8 L 705.7 122.8 L 705.7 156.2" id="52,51" style=""></path><path d="M 651.1 89.4 L 687.5 89.4 L 687.5 122.8" id="53,52" style=""></path><path d="M 447.6 56.0 L 651.1 56.0 L 651.1 89.4" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(62.1429,323.112)"><circle r="4.5"></circle></g><g id="Node-1" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(86.4286,323.112)"><circle r="4.5"></circle></g><g id="Node-2" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(110.714,323.112)"><circle r="4.5"></circle></g><g id="Node-3" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(135,323.112)"><circle r="4.5"></circle></g><g id="Node-4" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(159.286,323.112)"><circle r="4.5"></circle></g><g id="Node-5" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(183.571,323.112)"><circle r="4.5"></circle></g><g id="Node-6" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(207.857,323.112)"><circle r="4.5"></circle></g><g id="Node-7" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(232.143,323.112)"><circle r="4.5"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(256.429,323.112)"><circle r="4.5"></circle></g><g id="Node-9" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(280.714,323.112)"><circle r="4.5"></circle></g><g id="Node-10" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(305,323.112)"><circle r="4.5"></circle></g><g id="Node-11" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(329.286,323.112)"><circle r="4.5"></circle></g><g id="Node-12" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(353.571,323.112)"><circle r="4.5"></circle></g><g id="Node-13" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(377.857,323.112)"><circle r="4.5"></circle></g><g id="Node-14" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(402.143,323.112)"><circle r="4.5"></circle></g><g id="Node-15" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(426.429,323.112)"><circle r="4.5"></circle></g><g id="Node-16" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(450.714,323.112)"><circle r="4.5"></circle></g><g id="Node-17" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(475,323.112)"><circle r="4.5"></circle></g><g id="Node-18" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(499.286,323.112)"><circle r="4.5"></circle></g><g id="Node-19" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(523.571,323.112)"><circle r="4.5"></circle></g><g id="Node-20" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(547.857,323.112)"><circle r="4.5"></circle></g><g id="Node-21" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(572.143,323.112)"><circle r="4.5"></circle></g><g id="Node-22" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(596.429,323.112)"><circle r="4.5"></circle></g><g id="Node-23" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(620.714,323.112)"><circle r="4.5"></circle></g><g id="Node-24" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(645,323.112)"><circle r="4.5"></circle></g><g id="Node-25" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(669.286,323.112)"><circle r="4.5"></circle></g><g id="Node-26" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(693.571,323.112)"><circle r="4.5"></circle></g><g id="Node-27" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(717.857,323.112)"><circle r="4.5"></circle></g><g id="Node-28" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(74.2857,256.331)"><circle r="4.5"></circle></g><g id="Node-29" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(92.5,222.941)"><circle r="4.5"></circle></g><g id="Node-30" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(113.75,189.551)"><circle r="4.5"></circle></g><g id="Node-31" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(136.518,156.161)"><circle r="4.5"></circle></g><g id="Node-32" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(160.045,122.77)"><circle r="4.5"></circle></g><g id="Node-33" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(220,189.551)"><circle r="4.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(268.571,189.551)"><circle r="4.5"></circle></g><g id="Node-35" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(244.286,156.161)"><circle r="4.5"></circle></g><g id="Node-36" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(317.143,256.331)"><circle r="4.5"></circle></g><g id="Node-37" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(335.357,222.941)"><circle r="4.5"></circle></g><g id="Node-38" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(356.607,189.551)"><circle r="4.5"></circle></g><g id="Node-39" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(462.857,289.722)"><circle r="4.5"></circle></g><g id="Node-40" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(444.643,256.331)"><circle r="4.5"></circle></g><g id="Node-41" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(423.393,222.941)"><circle r="4.5"></circle></g><g id="Node-42" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(511.429,222.941)"><circle r="4.5"></circle></g><g id="Node-43" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(467.411,189.551)"><circle r="4.5"></circle></g><g id="Node-44" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(412.009,156.161)"><circle r="4.5"></circle></g><g id="Node-45" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(328.147,122.77)"><circle r="4.5"></circle></g><g id="Node-46" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(244.096,89.3802)"><circle r="4.5"></circle></g><g id="Node-47" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(560,189.551)"><circle r="4.5"></circle></g><g id="Node-48" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(608.571,189.551)"><circle r="4.5"></circle></g><g id="Node-49" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(584.286,156.161)"><circle r="4.5"></circle></g><g id="Node-50" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(614.643,122.77)"><circle r="4.5"></circle></g><g id="Node-51" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(705.714,156.161)"><circle r="4.5"></circle></g><g id="Node-52" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(687.5,122.77)"><circle r="4.5"></circle></g><g id="Node-53" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(651.071,89.3802)"><circle r="4.5"></circle></g><g id="Node-54" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(447.584,55.99)"><circle r="4.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(62.1429,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(86.4286,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(110.714,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(135,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(159.286,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(183.571,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(207.857,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(232.143,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(256.429,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(280.714,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(305,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(329.286,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(353.571,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(377.857,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(402.143,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(426.429,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(450.714,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(499.286,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(523.571,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(547.857,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(572.143,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(596.429,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(620.714,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(645,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(669.286,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(693.571,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(717.857,323.112)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-136.143" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">ER realization: A green, B orange, C blue</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc67fbfaf83bd427691fbca119eded5e0";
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
        })(modules["toyplot.coordinates.Axis"],"tf571a323262f4392ae656fad90183741",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.067272466355767, "min": -0.7512092076393958}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The plot shows states at nodes, not the full sequence of changes along each branch. To estimate rates from the observed tips and compare ER/SYM/ARD, continue to [discrete fitting](pcm-fit-discrete.md). The next call is a minimal simulation-to-fit handoff; its estimates are expected to vary across realizations.


```python
er_fit = tree.pcm.fit_discrete_ctmc(states_er.iloc[:tree.ntips], nstates=3,
                                      state_names=state_names, model="ER")
pd.Series({"generating q_AB": 0.4, "estimated q_AB": er_fit.qmatrix[0, 1],
           "converged": er_fit.converged, "boundary": er_fit.boundary})
```




    generating q_AB         0.4
    estimated q_AB     0.173155
    converged              True
    boundary              False
    dtype: object



### Explicit ARD rates and a different root prior

The ARD example below specifies every transition rate. The entered matrix is directional: A→B has rate 2.0, while B→A has rate 1.0. With `rate_scalar=1.0`, these are direct per-Myr rates. The total exit rate from A is 2.5, giving a mean waiting time of 0.4 Myr. The diagonal of Q is reconstructed from those exits.

The vector `[0.5, 0.3, 0.2]` controls **only the initial root draw**. It does not set stationary frequencies or multiply the entries of Q. Stationary frequencies are determined by Q itself. A one-hot vector, such as `[1, 0, 0]`, fixes the root to A. Reducible ARD models require an explicit root prior; [the irreversible example in discrete fitting](pcm-fit-discrete.md#second-demonstration-irreversible-evolution-and-dollos-law) demonstrates why this matters.


```python
rates = np.array([
    [0.0, 2.0, 0.5],
    [1.0, 0.0, 1.2],
    [0.8, 0.3, 0.0],
])
root_prior = np.array([0.5, 0.3, 0.2])
states_ard = tree.pcm.simulate_discrete_trait(
    nstates=3, model="ARD", relative_rates=rates, rate_scalar=1.0,
    root_prior=root_prior, state_names=state_names,
    name="state", inplace=True, seed=11,
)
canvas, axes, mark = tree.draw(
    layout="c", width=560, height=560, tip_labels_style={"font-size": 10},
    node_colors=[state_colors[node.state] for node in tree], node_sizes=8, node_mask=False,
    label="Directional ARD evolution: the same A/B/C palette",
)
tree.annotate.add_tip_tiles(
    axes, offset=35, depth=20, color=[state_colors[value] for value in states_ard.iloc[:tree.ntips]],
);
```


<div class="toyplot" id="tb0d4cc0a354d471f87d520c9d1dff8ba" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="560.0px" viewBox="0 0 560.0 560.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0336a5b6ff3544b6a247430eefb0853b"><g class="toyplot-coordinates-Cartesian" id="ta858f54a352347168226f8a575ffe835"><clipPath id="tb865f0a3fbfd4762a7b3e611c1fea98c"><rect x="35.0" y="35.0" width="490.0" height="490.0"></rect></clipPath><g clip-path="url(#tb865f0a3fbfd4762a7b3e611c1fea98c)"><g class="toytree-Annotation-TipTiles" id="t09396c5fbe424038aacf2481ba62ba21" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 508.68989 254.23284 L 509.39828 261.57595 L 509.87093 268.93799 L 510.10738 276.3114 L 510.10738 283.6886 L 509.87093 291.06201 L 509.39828 298.42405 L 508.68989 305.76716 L 488.81565 303.52787 L 489.46247 296.82291 L 489.89405 290.10067 L 490.10995 283.36804 L 490.10995 276.63196 L 489.89405 269.89933 L 489.46247 263.17709 L 488.81565 256.47213 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 497.22243 203.99059 L 499.54704 210.99196 L 501.64606 218.06424 L 503.51732 225.20017 L 505.1589 232.39241 L 506.56912 239.63357 L 507.74652 246.9162 L 508.68989 254.23284 L 488.81565 256.47213 L 487.95426 249.79134 L 486.87918 243.1416 L 485.59152 236.52974 L 484.0926 229.96254 L 482.38396 223.44676 L 480.46736 216.98909 L 478.34476 210.59617 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 474.86252 157.55976 L 478.68681 163.86832 L 482.30693 170.29621 L 485.71917 176.83683 L 488.92001 183.48346 L 491.90618 190.22927 L 494.6746 197.06732 L 497.22243 203.99059 L 478.34476 210.59617 L 476.01835 204.27456 L 473.49052 198.03077 L 470.76387 191.87121 L 467.84119 185.80221 L 464.72549 179.83 L 461.41997 173.96072 L 457.92804 168.2004 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 442.7314 117.2686 L 447.86358 122.56801 L 452.82328 128.02919 L 457.60539 133.64653 L 462.205 139.41426 L 466.61738 145.32644 L 470.838 151.37702 L 474.86252 157.55976 L 457.92804 168.2004 L 454.25327 162.55497 L 450.39944 157.03022 L 446.37052 151.63183 L 442.17064 146.36534 L 437.80411 141.23618 L 433.27544 136.2496 L 428.58926 131.41074 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 402.44024 85.137478 L 408.62298 89.161998 L 414.67356 93.382617 L 420.58574 97.794998 L 426.35347 102.39461 L 431.97081 107.17672 L 437.43199 112.13642 L 442.7314 117.2686 L 428.58926 131.41074 L 423.7504 126.72456 L 418.76382 122.19589 L 413.63466 117.82936 L 408.36817 113.62948 L 402.96978 109.60056 L 397.44503 105.74673 L 391.7996 102.07196 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 356.00941 62.777572 L 362.93268 65.325399 L 369.77073 68.093819 L 376.51654 71.079987 L 383.16317 74.280834 L 389.70379 77.693071 L 396.13168 81.313192 L 402.44024 85.137478 L 391.7996 102.07196 L 386.03928 98.580025 L 380.17 95.274509 L 374.19779 92.158812 L 368.12879 89.236134 L 361.96923 86.509478 L 355.72544 83.981647 L 349.40383 81.655239 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 305.76716 51.310106 L 313.0838 52.253481 L 320.36643 53.430882 L 327.60759 54.841097 L 334.79983 56.482678 L 341.93576 58.353939 L 349.00804 60.452956 L 356.00941 62.777572 L 349.40383 81.655239 L 343.01091 79.532643 L 336.55324 77.61604 L 330.03746 75.907401 L 323.47026 74.408481 L 316.8584 73.12082 L 310.20866 72.045742 L 303.52787 71.18435 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 254.23284 51.310106 L 261.57595 50.601725 L 268.93799 50.129066 L 276.3114 49.892615 L 283.6886 49.892615 L 291.06201 50.129066 L 298.42405 50.601725 L 305.76716 51.310106 L 303.52787 71.18435 L 296.82291 70.537531 L 290.10067 70.105948 L 283.36804 69.890046 L 276.63196 69.890046 L 269.89933 70.105948 L 263.17709 70.537531 L 256.47213 71.18435 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 203.99059 62.777572 L 210.99196 60.452956 L 218.06424 58.353939 L 225.20017 56.482678 L 232.39241 54.841097 L 239.63357 53.430882 L 246.9162 52.253481 L 254.23284 51.310106 L 256.47213 71.18435 L 249.79134 72.045742 L 243.1416 73.12082 L 236.52974 74.408481 L 229.96254 75.907401 L 223.44676 77.61604 L 216.98909 79.532643 L 210.59617 81.655239 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 157.55976 85.137478 L 163.86832 81.313192 L 170.29621 77.693071 L 176.83683 74.280834 L 183.48346 71.079987 L 190.22927 68.093819 L 197.06732 65.325399 L 203.99059 62.777572 L 210.59617 81.655239 L 204.27456 83.981647 L 198.03077 86.509478 L 191.87121 89.236134 L 185.80221 92.158812 L 179.83 95.274509 L 173.96072 98.580025 L 168.2004 102.07196 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 117.2686 117.2686 L 122.56801 112.13642 L 128.02919 107.17672 L 133.64653 102.39461 L 139.41426 97.794998 L 145.32644 93.382617 L 151.37702 89.161998 L 157.55976 85.137478 L 168.2004 102.07196 L 162.55497 105.74673 L 157.03022 109.60056 L 151.63183 113.62948 L 146.36534 117.82936 L 141.23618 122.19589 L 136.2496 126.72456 L 131.41074 131.41074 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 85.137478 157.55976 L 89.161998 151.37702 L 93.382617 145.32644 L 97.794998 139.41426 L 102.39461 133.64653 L 107.17672 128.02919 L 112.13642 122.56801 L 117.2686 117.2686 L 131.41074 131.41074 L 126.72456 136.2496 L 122.19589 141.23618 L 117.82936 146.36534 L 113.62948 151.63183 L 109.60056 157.03022 L 105.74673 162.55497 L 102.07196 168.2004 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 62.777572 203.99059 L 65.325399 197.06732 L 68.093819 190.22927 L 71.079987 183.48346 L 74.280834 176.83683 L 77.693071 170.29621 L 81.313192 163.86832 L 85.137478 157.55976 L 102.07196 168.2004 L 98.580025 173.96072 L 95.274509 179.83 L 92.158812 185.80221 L 89.236134 191.87121 L 86.509478 198.03077 L 83.981647 204.27456 L 81.655239 210.59617 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 51.310106 254.23284 L 52.253481 246.9162 L 53.430882 239.63357 L 54.841097 232.39241 L 56.482678 225.20017 L 58.353939 218.06424 L 60.452956 210.99196 L 62.777572 203.99059 L 81.655239 210.59617 L 79.532643 216.98909 L 77.61604 223.44676 L 75.907401 229.96254 L 74.408481 236.52974 L 73.12082 243.1416 L 72.045742 249.79134 L 71.18435 256.47213 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 51.310106 305.76716 L 50.601725 298.42405 L 50.129066 291.06201 L 49.892615 283.6886 L 49.892615 276.3114 L 50.129066 268.93799 L 50.601725 261.57595 L 51.310106 254.23284 L 71.18435 256.47213 L 70.537531 263.17709 L 70.105948 269.89933 L 69.890046 276.63196 L 69.890046 283.36804 L 70.105948 290.10067 L 70.537531 296.82291 L 71.18435 303.52787 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 62.777572 356.00941 L 60.452956 349.00804 L 58.353939 341.93576 L 56.482678 334.79983 L 54.841097 327.60759 L 53.430882 320.36643 L 52.253481 313.0838 L 51.310106 305.76716 L 71.18435 303.52787 L 72.045742 310.20866 L 73.12082 316.8584 L 74.408481 323.47026 L 75.907401 330.03746 L 77.61604 336.55324 L 79.532643 343.01091 L 81.655239 349.40383 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 85.137478 402.44024 L 81.313192 396.13168 L 77.693071 389.70379 L 74.280834 383.16317 L 71.079987 376.51654 L 68.093819 369.77073 L 65.325399 362.93268 L 62.777572 356.00941 L 81.655239 349.40383 L 83.981647 355.72544 L 86.509478 361.96923 L 89.236134 368.12879 L 92.158812 374.19779 L 95.274509 380.17 L 98.580025 386.03928 L 102.07196 391.7996 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 117.2686 442.7314 L 112.13642 437.43199 L 107.17672 431.97081 L 102.39461 426.35347 L 97.794998 420.58574 L 93.382617 414.67356 L 89.161998 408.62298 L 85.137478 402.44024 L 102.07196 391.7996 L 105.74673 397.44503 L 109.60056 402.96978 L 113.62948 408.36817 L 117.82936 413.63466 L 122.19589 418.76382 L 126.72456 423.7504 L 131.41074 428.58926 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 157.55976 474.86252 L 151.37702 470.838 L 145.32644 466.61738 L 139.41426 462.205 L 133.64653 457.60539 L 128.02919 452.82328 L 122.56801 447.86358 L 117.2686 442.7314 L 131.41074 428.58926 L 136.2496 433.27544 L 141.23618 437.80411 L 146.36534 442.17064 L 151.63183 446.37052 L 157.03022 450.39944 L 162.55497 454.25327 L 168.2004 457.92804 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 203.99059 497.22243 L 197.06732 494.6746 L 190.22927 491.90618 L 183.48346 488.92001 L 176.83683 485.71917 L 170.29621 482.30693 L 163.86832 478.68681 L 157.55976 474.86252 L 168.2004 457.92804 L 173.96072 461.41997 L 179.83 464.72549 L 185.80221 467.84119 L 191.87121 470.76387 L 198.03077 473.49052 L 204.27456 476.01835 L 210.59617 478.34476 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 254.23284 508.68989 L 246.9162 507.74652 L 239.63357 506.56912 L 232.39241 505.1589 L 225.20017 503.51732 L 218.06424 501.64606 L 210.99196 499.54704 L 203.99059 497.22243 L 210.59617 478.34476 L 216.98909 480.46736 L 223.44676 482.38396 L 229.96254 484.0926 L 236.52974 485.59152 L 243.1416 486.87918 L 249.79134 487.95426 L 256.47213 488.81565 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 305.76716 508.68989 L 298.42405 509.39828 L 291.06201 509.87093 L 283.6886 510.10738 L 276.3114 510.10738 L 268.93799 509.87093 L 261.57595 509.39828 L 254.23284 508.68989 L 256.47213 488.81565 L 263.17709 489.46247 L 269.89933 489.89405 L 276.63196 490.10995 L 283.36804 490.10995 L 290.10067 489.89405 L 296.82291 489.46247 L 303.52787 488.81565 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 356.00941 497.22243 L 349.00804 499.54704 L 341.93576 501.64606 L 334.79983 503.51732 L 327.60759 505.1589 L 320.36643 506.56912 L 313.0838 507.74652 L 305.76716 508.68989 L 303.52787 488.81565 L 310.20866 487.95426 L 316.8584 486.87918 L 323.47026 485.59152 L 330.03746 484.0926 L 336.55324 482.38396 L 343.01091 480.46736 L 349.40383 478.34476 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 402.44024 474.86252 L 396.13168 478.68681 L 389.70379 482.30693 L 383.16317 485.71917 L 376.51654 488.92001 L 369.77073 491.90618 L 362.93268 494.6746 L 356.00941 497.22243 L 349.40383 478.34476 L 355.72544 476.01835 L 361.96923 473.49052 L 368.12879 470.76387 L 374.19779 467.84119 L 380.17 464.72549 L 386.03928 461.41997 L 391.7996 457.92804 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 442.7314 442.7314 L 437.43199 447.86358 L 431.97081 452.82328 L 426.35347 457.60539 L 420.58574 462.205 L 414.67356 466.61738 L 408.62298 470.838 L 402.44024 474.86252 L 391.7996 457.92804 L 397.44503 454.25327 L 402.96978 450.39944 L 408.36817 446.37052 L 413.63466 442.17064 L 418.76382 437.80411 L 423.7504 433.27544 L 428.58926 428.58926 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 474.86252 402.44024 L 470.838 408.62298 L 466.61738 414.67356 L 462.205 420.58574 L 457.60539 426.35347 L 452.82328 431.97081 L 447.86358 437.43199 L 442.7314 442.7314 L 428.58926 428.58926 L 433.27544 423.7504 L 437.80411 418.76382 L 442.17064 413.63466 L 446.37052 408.36817 L 450.39944 402.96978 L 454.25327 397.44503 L 457.92804 391.7996 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 497.22243 356.00941 L 494.6746 362.93268 L 491.90618 369.77073 L 488.92001 376.51654 L 485.71917 383.16317 L 482.30693 389.70379 L 478.68681 396.13168 L 474.86252 402.44024 L 457.92804 391.7996 L 461.41997 386.03928 L 464.72549 380.17 L 467.84119 374.19779 L 470.76387 368.12879 L 473.49052 361.96923 L 476.01835 355.72544 L 478.34476 349.40383 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 508.68989 305.76716 L 507.74652 313.0838 L 506.56912 320.36643 L 505.1589 327.60759 L 503.51732 334.79983 L 501.64606 341.93576 L 499.54704 349.00804 L 497.22243 356.00941 L 478.34476 349.40383 L 480.46736 343.01091 L 482.38396 336.55324 L 484.0926 330.03746 L 485.59152 323.47026 L 486.87918 316.8584 L 487.95426 310.20866 L 488.81565 303.52787 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t9e5f35b86b8e4fcba4ddd65e35401360"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 455.1 280.0 L 411.4 280.0 A 131.4 131.4 0 0 0 410.5 265.3" id="28,0" style=""></path><path d="M 450.7 241.0 L 408.1 250.8 A 131.4 131.4 0 0 1 410.5 265.3" id="28,1" style=""></path><path d="M 437.8 204.0 L 378.6 232.5 A 109.5 109.5 0 0 1 385.2 249.7" id="29,2" style=""></path><path d="M 416.9 170.8 L 348.5 225.4 A 87.6 87.6 0 0 1 357.8 239.8" id="30,3" style=""></path><path d="M 389.2 143.1 L 320.9 228.7 A 65.7 65.7 0 0 1 330.8 238.3" id="31,4" style=""></path><path d="M 356.0 122.2 L 299.0 240.6 A 43.8 43.8 0 0 1 307.1 245.6" id="32,5" style=""></path><path d="M 319.0 109.3 L 299.5 194.6 A 87.6 87.6 0 0 0 289.8 193.0" id="33,6" style=""></path><path d="M 280.0 104.9 L 280.0 192.4 A 87.6 87.6 0 0 1 289.8 193.0" id="33,7" style=""></path><path d="M 241.0 109.3 L 260.5 194.6 A 87.6 87.6 0 0 0 251.1 197.3" id="34,8" style=""></path><path d="M 204.0 122.2 L 242.0 201.1 A 87.6 87.6 0 0 1 251.1 197.3" id="34,9" style=""></path><path d="M 170.8 143.1 L 198.1 177.3 A 131.4 131.4 0 0 0 187.1 187.1" id="36,10" style=""></path><path d="M 143.1 170.8 L 177.3 198.1 A 131.4 131.4 0 0 1 187.1 187.1" id="36,11" style=""></path><path d="M 122.2 204.0 L 181.4 232.5 A 109.5 109.5 0 0 1 190.7 216.7" id="37,12" style=""></path><path d="M 109.3 241.0 L 194.6 260.5 A 87.6 87.6 0 0 1 200.1 244.2" id="38,13" style=""></path><path d="M 104.9 280.0 L 170.5 280.0 A 109.5 109.5 0 0 0 172.6 301.4" id="41,14" style=""></path><path d="M 109.3 319.0 L 151.9 309.2 A 131.4 131.4 0 0 0 158.6 330.3" id="40,15" style=""></path><path d="M 122.2 356.0 L 141.9 346.5 A 153.2 153.2 0 0 0 150.2 361.5" id="39,16" style=""></path><path d="M 143.1 389.2 L 160.2 375.5 A 153.2 153.2 0 0 1 150.2 361.5" id="39,17" style=""></path><path d="M 170.8 416.9 L 211.8 365.6 A 109.5 109.5 0 0 0 221.8 372.7" id="42,18" style=""></path><path d="M 204.0 437.8 L 232.5 378.6 A 109.5 109.5 0 0 1 221.8 372.7" id="42,19" style=""></path><path d="M 241.0 450.7 L 260.5 365.4 A 87.6 87.6 0 0 0 270.2 367.0" id="47,20" style=""></path><path d="M 280.0 455.1 L 280.0 367.6 A 87.6 87.6 0 0 1 270.2 367.0" id="47,21" style=""></path><path d="M 319.0 450.7 L 299.5 365.4 A 87.6 87.6 0 0 0 308.9 362.7" id="48,22" style=""></path><path d="M 356.0 437.8 L 318.0 358.9 A 87.6 87.6 0 0 1 308.9 362.7" id="48,23" style=""></path><path d="M 389.2 416.9 L 307.3 314.2 A 43.8 43.8 0 0 1 296.8 320.5" id="50,24" style=""></path><path d="M 416.9 389.2 L 314.2 307.3 A 43.8 43.8 0 0 0 318.3 301.2" id="52,25" style=""></path><path d="M 437.8 356.0 L 339.2 308.5 A 65.7 65.7 0 0 0 342.0 301.7" id="51,26" style=""></path><path d="M 450.7 319.0 L 344.0 294.6 A 65.7 65.7 0 0 1 342.0 301.7" id="51,27" style=""></path><path d="M 410.5 265.3 L 388.8 267.7 A 109.5 109.5 0 0 0 385.2 249.7" id="29,28" style=""></path><path d="M 385.2 249.7 L 364.1 255.8 A 87.6 87.6 0 0 0 357.8 239.8" id="30,29" style=""></path><path d="M 357.8 239.8 L 338.3 249.9 A 65.7 65.7 0 0 0 330.8 238.3" id="31,30" style=""></path><path d="M 330.8 238.3 L 313.8 252.2 A 43.8 43.8 0 0 0 307.1 245.6" id="32,31" style=""></path><path d="M 307.1 245.6 L 293.5 262.8 A 21.9 21.9 0 0 0 277.6 258.2" id="46,32" style=""></path><path d="M 289.8 193.0 L 287.4 214.7 A 65.7 65.7 0 0 0 272.6 214.7" id="35,33" style=""></path><path d="M 251.1 197.3 L 258.3 218.0 A 65.7 65.7 0 0 1 272.6 214.7" id="35,34" style=""></path><path d="M 272.6 214.7 L 275.1 236.5 A 43.8 43.8 0 0 0 246.1 252.3" id="45,35" style=""></path><path d="M 187.1 187.1 L 202.6 202.6 A 109.5 109.5 0 0 0 190.7 216.7" id="37,36" style=""></path><path d="M 190.7 216.7 L 208.6 229.3 A 87.6 87.6 0 0 0 200.1 244.2" id="38,37" style=""></path><path d="M 200.1 244.2 L 220.1 253.2 A 65.7 65.7 0 0 0 214.6 286.0" id="44,38" style=""></path><path d="M 150.2 361.5 L 168.8 349.9 A 131.4 131.4 0 0 1 158.6 330.3" id="40,39" style=""></path><path d="M 158.6 330.3 L 178.9 321.9 A 109.5 109.5 0 0 1 172.6 301.4" id="41,40" style=""></path><path d="M 172.6 301.4 L 194.1 297.1 A 87.6 87.6 0 0 0 207.9 329.7" id="43,41" style=""></path><path d="M 221.8 372.7 L 233.4 354.1 A 87.6 87.6 0 0 1 207.9 329.7" id="43,42" style=""></path><path d="M 207.9 329.7 L 225.9 317.3 A 65.7 65.7 0 0 1 214.6 286.0" id="44,43" style=""></path><path d="M 214.6 286.0 L 236.4 284.0 A 43.8 43.8 0 0 1 246.1 252.3" id="45,44" style=""></path><path d="M 246.1 252.3 L 263.0 266.2 A 21.9 21.9 0 0 1 277.6 258.2" id="46,45" style=""></path><path d="M 277.6 258.2 L 280.0 280.0 A 0.0 0.0 0 0 1 280.0 280.0" id="54,46" style=""></path><path d="M 270.2 367.0 L 272.6 345.3 A 65.7 65.7 0 0 0 287.4 345.3" id="49,47" style=""></path><path d="M 308.9 362.7 L 301.7 342.0 A 65.7 65.7 0 0 1 287.4 345.3" id="49,48" style=""></path><path d="M 287.4 345.3 L 284.9 323.5 A 43.8 43.8 0 0 0 296.8 320.5" id="50,49" style=""></path><path d="M 296.8 320.5 L 288.4 300.2 A 21.9 21.9 0 0 0 294.6 296.3" id="53,50" style=""></path><path d="M 342.0 301.7 L 321.3 294.5 A 43.8 43.8 0 0 1 318.3 301.2" id="52,51" style=""></path><path d="M 318.3 301.2 L 299.2 290.6 A 21.9 21.9 0 0 1 294.6 296.3" id="53,52" style=""></path><path d="M 294.6 296.3 L 280.0 280.0 A 0.0 0.0 0 0 0 280.0 280.0" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(455.137,280)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(450.746,241.028)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(437.793,204.011)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(416.928,170.804)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(389.196,143.072)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(355.989,122.207)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(318.972,109.254)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(280,104.863)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(241.028,109.254)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(204.011,122.207)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(170.804,143.072)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(143.072,170.804)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(122.207,204.011)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(109.254,241.028)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(104.863,280)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(109.254,318.972)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(122.207,355.989)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(143.072,389.196)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(170.804,416.928)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(204.011,437.793)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(241.028,450.746)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(280,455.137)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(318.972,450.746)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(355.989,437.793)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(389.196,416.928)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(416.928,389.196)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(437.793,355.989)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(450.746,318.972)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(410.527,265.293)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(385.183,249.697)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(357.8,239.808)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(330.769,238.335)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(307.058,245.578)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(289.805,192.982)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(251.078,197.346)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(272.647,214.737)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(187.12,187.12)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(190.728,216.658)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(200.069,244.233)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(150.244,361.531)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(158.646,330.267)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(172.643,301.355)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(221.763,372.683)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(207.879,329.667)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(214.596,285.979)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(246.057,252.342)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(277.587,258.241)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(270.195,367.018)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(308.922,362.654)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(287.353,345.263)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(296.756,320.451)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(341.991,301.692)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(318.321,301.179)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(294.588,296.324)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(280,280)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(455.137,280)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(450.746,241.028)rotate(-12.8571)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(437.793,204.011)rotate(-25.7143)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(416.928,170.804)rotate(-38.5714)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(389.196,143.072)rotate(-51.4286)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(355.989,122.207)rotate(-64.2857)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(318.972,109.254)rotate(-77.1429)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(280,104.863)rotate(-90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(241.028,109.254)rotate(77.1429)"><text x="-23.89" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(204.011,122.207)rotate(64.2857)"><text x="-23.89" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(170.804,143.072)rotate(51.4286)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(143.072,170.804)rotate(38.5714)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(122.207,204.011)rotate(25.7143)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(109.254,241.028)rotate(12.8571)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(104.863,280)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(109.254,318.972)rotate(-12.8571)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(122.207,355.989)rotate(-25.7143)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(143.072,389.196)rotate(-38.5714)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(170.804,416.928)rotate(-51.4286)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(204.011,437.793)rotate(-64.2857)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(241.028,450.746)rotate(-77.1429)"><text x="-29.450000000000003" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(280,455.137)rotate(-270)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(318.972,450.746)rotate(-282.857)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(355.989,437.793)rotate(-295.714)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(389.196,416.928)rotate(-308.571)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(416.928,389.196)rotate(-321.429)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(437.793,355.989)rotate(-334.286)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(450.746,318.972)rotate(-347.143)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(280.0,42.0)"><text x="-166.47400000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Directional ARD evolution: the same A/B/C palette</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
Q = rates.copy()
np.fill_diagonal(Q, -rates.sum(axis=1))
pd.DataFrame(Q, index=state_names, columns=state_names).rename_axis(index="from", columns="to")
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
      <th>to</th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>from</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>-2.5</td>
      <td>2.0</td>
      <td>0.5</td>
    </tr>
    <tr>
      <th>B</th>
      <td>1.0</td>
      <td>-2.2</td>
      <td>1.2</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.8</td>
      <td>0.3</td>
      <td>-1.1</td>
    </tr>
  </tbody>
</table>
</div>



For a SYM simulation, use a symmetric off-diagonal matrix with `model="SYM"`; it can have a different rate for each unordered pair while requiring A→B and B→A to agree. [The CTMC analysis notebook](pcm-fit-discrete.md) explains the parameter counts and model comparisons.

If you retain only tips, ancestral states can be reconstructed with [discrete ancestral inference](pcm-ancestral-state-reconstruction.md). If you need complete branch histories **conditional on observations and fitted rates**, use [stochastic mapping](pcm-stochastic-mapping.md). That conditional procedure answers a different question from generating a new trait forward from the root.

## Multivariate traits: correlated evolutionary increments

`simulate_multivariate_continuous_trait` generates several traits jointly and returns a DataFrame with one column per trait. Under multivariate BM, `params` is a diffusion covariance matrix $R$. Diagonal entries are variance rates; off-diagonal entries describe covariance in evolutionary increments, in trait-i × trait-j units per time. R must be symmetric and positive semidefinite. A singular matrix is allowed by the simulator and represents a deterministic relationship in some direction.

Consider the two-trait diffusion matrix below. Its increment correlation is $0.4/\sqrt{1.0\times0.7}$, about 0.48. This is a correlation of **increments**, not a guarantee that a single tip scatter plot will have that correlation. Shared ancestry and sampling both influence the visible association.

Here `inplace=False` returns the DataFrame first. We then explicitly store its columns for drawing. This shows how to work with simulated data separately from the tree while preserving node identities.


```python
R = np.array([[1.0, 0.4], [0.4, 0.7]])
traits_mv = tree.pcm.simulate_multivariate_continuous_trait(
    model="bm", params=R, root_states=[0.0, 0.0],
    names=["trait1", "trait2"], tips_only=True, inplace=False, seed=12,
)
for name in traits_mv:
    tree.set_node_data(name, traits_mv[name], inplace=True)
canvas, axes, mark = tree.draw(
    width=780, height=470, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="Two correlated traits: separate color mappings",
)
tree.annotate.add_tip_tiles(axes, offset=45, depth=20, color=("trait1", "BlueRed"))
tree.annotate.add_tip_tiles(axes, offset=70, depth=20, color=("trait2", "BlueRed"))
axes.text(0, 0, "Trait 1", style={"baseline-shift": -55, **label_style})
axes.text(0, 0, "Trait 2", style={"baseline-shift": -80, **label_style});
```


<div class="toyplot" id="t8c9a9990a3d943a49d59df04be39c6fa" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="470.0px" viewBox="0 0 780.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0aefab66e9064acc998329389f6b3eb2"><g class="toyplot-coordinates-Cartesian" id="t32881ac4ba4c4efa83ffc99d90525fe6"><clipPath id="t2f36d72f40794f2198b806adc6a47a91"><rect x="78.0070603002466" y="50.0" width="680.0" height="370.0"></rect></clipPath><g clip-path="url(#t2f36d72f40794f2198b806adc6a47a91)"></g><g class="toyplot-coordinates-Axis" id="t50edfb877d3c40abb151b273af416309" transform="translate(78.0070603002466,420.0)rotate(-90.0)"><line x1="89.7514609334483" y1="0" x2="369.00276154518394" y2="0" style=""></line><g><line x1="89.7514609334483" y1="0" x2="89.7514609334483" y2="5.0" style=""></line><line x1="182.83522780402689" y1="0" x2="182.83522780402689" y2="5.0" style=""></line><line x1="275.9189946746054" y1="0" x2="275.9189946746054" y2="5.0" style=""></line><line x1="369.00276154518394" y1="0" x2="369.00276154518394" y2="5.0" style=""></line></g><g><g transform="translate(89.7514609334483,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(182.83522780402689,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(275.9189946746054,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(369.00276154518394,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t31215759836a40619ddb23ec5bc60dbc"><clipPath id="te89cec6ff20042febcaef449774c8254"><rect x="35.0" y="35.0" width="710.0" height="400.0"></rect></clipPath><g clip-path="url(#te89cec6ff20042febcaef449774c8254)"><g class="toytree-Annotation-TipTiles" id="t5e4831529b8e4e8e8a186aa8448e0de1" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 87.534461 375.24854 L 110.47966 375.24854 L 110.47966 395.24854 L 87.534461 395.24854 Z" style="fill:rgb(92.7%,94.9%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 110.47966 375.24854 L 133.42486 375.24854 L 133.42486 395.24854 L 110.47966 395.24854 Z" style="fill:rgb(98.4%,89.8%,84.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 133.42486 375.24854 L 156.37005 375.24854 L 156.37005 395.24854 L 133.42486 395.24854 Z" style="fill:rgb(97.3%,94.7%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 156.37005 375.24854 L 179.31525 375.24854 L 179.31525 395.24854 L 156.37005 395.24854 Z" style="fill:rgb(73.3%,16.4%,20.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 179.31525 375.24854 L 202.26045 375.24854 L 202.26045 395.24854 L 179.31525 395.24854 Z" style="fill:rgb(98.2%,90.4%,85.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.26045 375.24854 L 225.20565 375.24854 L 225.20565 395.24854 L 202.26045 395.24854 Z" style="fill:rgb(50.2%,72.8%,84.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 225.20565 375.24854 L 248.15085 375.24854 L 248.15085 395.24854 L 225.20565 395.24854 Z" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 248.15085 375.24854 L 271.09604 375.24854 L 271.09604 395.24854 L 248.15085 395.24854 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 271.09604 375.24854 L 294.04124 375.24854 L 294.04124 395.24854 L 271.09604 395.24854 Z" style="fill:rgb(34.4%,62.8%,79.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.04124 375.24854 L 316.98644 375.24854 L 316.98644 395.24854 L 294.04124 395.24854 Z" style="fill:rgb(77.5%,87.6%,92.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 316.98644 375.24854 L 339.93164 375.24854 L 339.93164 395.24854 L 316.98644 395.24854 Z" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 339.93164 375.24854 L 362.87684 375.24854 L 362.87684 395.24854 L 339.93164 395.24854 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 362.87684 375.24854 L 385.82203 375.24854 L 385.82203 395.24854 L 362.87684 395.24854 Z" style="fill:rgb(68.7%,83.1%,90.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 385.82203 375.24854 L 408.76723 375.24854 L 408.76723 395.24854 L 385.82203 395.24854 Z" style="fill:rgb(37.4%,64.7%,80.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 408.76723 375.24854 L 431.71243 375.24854 L 431.71243 395.24854 L 408.76723 395.24854 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 431.71243 375.24854 L 454.65763 375.24854 L 454.65763 395.24854 L 431.71243 395.24854 Z" style="fill:rgb(93.7%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 454.65763 375.24854 L 477.60282 375.24854 L 477.60282 395.24854 L 454.65763 395.24854 Z" style="fill:rgb(78.4%,88.0%,93.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 477.60282 375.24854 L 500.54802 375.24854 L 500.54802 395.24854 L 477.60282 395.24854 Z" style="fill:rgb(92.5%,94.8%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 500.54802 375.24854 L 523.49322 375.24854 L 523.49322 395.24854 L 500.54802 395.24854 Z" style="fill:rgb(94.3%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 523.49322 375.24854 L 546.43842 375.24854 L 546.43842 395.24854 L 523.49322 395.24854 Z" style="fill:rgb(91.3%,54.5%,43.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 546.43842 375.24854 L 569.38362 375.24854 L 569.38362 395.24854 L 546.43842 395.24854 Z" style="fill:rgb(98.6%,82.2%,73.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 569.38362 375.24854 L 592.32881 375.24854 L 592.32881 395.24854 L 569.38362 395.24854 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 592.32881 375.24854 L 615.27401 375.24854 L 615.27401 395.24854 L 592.32881 395.24854 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 615.27401 375.24854 L 638.21921 375.24854 L 638.21921 395.24854 L 615.27401 395.24854 Z" style="fill:rgb(97.3%,94.9%,93.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 638.21921 375.24854 L 661.16441 375.24854 L 661.16441 395.24854 L 638.21921 395.24854 Z" style="fill:rgb(27.6%,58.5%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 661.16441 375.24854 L 684.1096 375.24854 L 684.1096 395.24854 L 661.16441 395.24854 Z" style="fill:rgb(15.7%,43.7%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 684.1096 375.24854 L 707.0548 375.24854 L 707.0548 395.24854 L 684.1096 395.24854 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 707.0548 375.24854 L 730 375.24854 L 730 395.24854 L 707.0548 395.24854 Z" style="fill:rgb(25.4%,56.5%,75.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t00d2cb8d4ca740d38621be0904a2311b" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 87.534461 400.24854 L 110.47966 400.24854 L 110.47966 420.24854 L 87.534461 420.24854 Z" style="fill:rgb(87.3%,45.5%,36.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 110.47966 400.24854 L 133.42486 400.24854 L 133.42486 420.24854 L 110.47966 420.24854 Z" style="fill:rgb(96.1%,67.2%,54.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 133.42486 400.24854 L 156.37005 400.24854 L 156.37005 420.24854 L 133.42486 420.24854 Z" style="fill:rgb(89.9%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 156.37005 400.24854 L 179.31525 400.24854 L 179.31525 420.24854 L 156.37005 420.24854 Z" style="fill:rgb(79.4%,28.6%,25.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 179.31525 400.24854 L 202.26045 400.24854 L 202.26045 420.24854 L 179.31525 420.24854 Z" style="fill:rgb(90.3%,52.3%,41.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.26045 400.24854 L 225.20565 400.24854 L 225.20565 420.24854 L 202.26045 420.24854 Z" style="fill:rgb(83.4%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 225.20565 400.24854 L 248.15085 400.24854 L 248.15085 420.24854 L 225.20565 420.24854 Z" style="fill:rgb(25.6%,56.7%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 248.15085 400.24854 L 271.09604 400.24854 L 271.09604 420.24854 L 248.15085 420.24854 Z" style="fill:rgb(96.8%,71.1%,59.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 271.09604 400.24854 L 294.04124 400.24854 L 294.04124 420.24854 L 271.09604 420.24854 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.04124 400.24854 L 316.98644 400.24854 L 316.98644 420.24854 L 294.04124 420.24854 Z" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 316.98644 400.24854 L 339.93164 400.24854 L 339.93164 420.24854 L 316.98644 420.24854 Z" style="fill:rgb(90.4%,52.5%,41.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 339.93164 400.24854 L 362.87684 400.24854 L 362.87684 420.24854 L 339.93164 420.24854 Z" style="fill:rgb(48.7%,71.8%,84.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 362.87684 400.24854 L 385.82203 400.24854 L 385.82203 420.24854 L 362.87684 420.24854 Z" style="fill:rgb(99.0%,84.7%,76.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 385.82203 400.24854 L 408.76723 400.24854 L 408.76723 420.24854 L 385.82203 420.24854 Z" style="fill:rgb(97.8%,77.4%,67.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 408.76723 400.24854 L 431.71243 400.24854 L 431.71243 420.24854 L 408.76723 420.24854 Z" style="fill:rgb(58.5%,5.8%,15.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 431.71243 400.24854 L 454.65763 400.24854 L 454.65763 420.24854 L 431.71243 420.24854 Z" style="fill:rgb(90.6%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 454.65763 400.24854 L 477.60282 400.24854 L 477.60282 420.24854 L 454.65763 420.24854 Z" style="fill:rgb(72.5%,85.0%,91.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 477.60282 400.24854 L 500.54802 400.24854 L 500.54802 420.24854 L 477.60282 420.24854 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 500.54802 400.24854 L 523.49322 400.24854 L 523.49322 420.24854 L 500.54802 420.24854 Z" style="fill:rgb(88.7%,48.7%,38.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 523.49322 400.24854 L 546.43842 400.24854 L 546.43842 420.24854 L 523.49322 420.24854 Z" style="fill:rgb(92.5%,57.4%,45.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 546.43842 400.24854 L 569.38362 400.24854 L 569.38362 420.24854 L 546.43842 420.24854 Z" style="fill:rgb(78.1%,25.9%,24.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 569.38362 400.24854 L 592.32881 400.24854 L 592.32881 420.24854 L 569.38362 420.24854 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 592.32881 400.24854 L 615.27401 400.24854 L 615.27401 420.24854 L 592.32881 420.24854 Z" style="fill:rgb(83.5%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 615.27401 400.24854 L 638.21921 400.24854 L 638.21921 420.24854 L 615.27401 420.24854 Z" style="fill:rgb(97.7%,76.8%,66.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 638.21921 400.24854 L 661.16441 400.24854 L 661.16441 420.24854 L 638.21921 420.24854 Z" style="fill:rgb(92.0%,56.2%,44.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 661.16441 400.24854 L 684.1096 400.24854 L 684.1096 420.24854 L 661.16441 420.24854 Z" style="fill:rgb(98.0%,91.5%,87.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 684.1096 400.24854 L 707.0548 400.24854 L 707.0548 420.24854 L 684.1096 420.24854 Z" style="fill:rgb(67.7%,82.6%,90.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 707.0548 400.24854 L 730 400.24854 L 730 420.24854 L 707.0548 420.24854 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t9f89a8626f574042b30ddb3ebcd9f502"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 110.5 260.4 L 99.0 260.4 L 99.0 330.2" id="28,0" style=""></path><path d="M 110.5 260.4 L 122.0 260.4 L 122.0 330.2" id="28,1" style=""></path><path d="M 127.7 225.5 L 144.9 225.5 L 144.9 330.2" id="29,2" style=""></path><path d="M 147.8 190.6 L 167.8 190.6 L 167.8 330.2" id="30,3" style=""></path><path d="M 169.3 155.7 L 190.8 155.7 L 190.8 330.2" id="31,4" style=""></path><path d="M 191.5 120.8 L 213.7 120.8 L 213.7 330.2" id="32,5" style=""></path><path d="M 248.2 190.6 L 236.7 190.6 L 236.7 330.2" id="33,6" style=""></path><path d="M 248.2 190.6 L 259.6 190.6 L 259.6 330.2" id="33,7" style=""></path><path d="M 294.0 190.6 L 282.6 190.6 L 282.6 330.2" id="34,8" style=""></path><path d="M 294.0 190.6 L 305.5 190.6 L 305.5 330.2" id="34,9" style=""></path><path d="M 339.9 260.4 L 328.5 260.4 L 328.5 330.2" id="36,10" style=""></path><path d="M 339.9 260.4 L 351.4 260.4 L 351.4 330.2" id="36,11" style=""></path><path d="M 357.1 225.5 L 374.3 225.5 L 374.3 330.2" id="37,12" style=""></path><path d="M 377.2 190.6 L 397.3 190.6 L 397.3 330.2" id="38,13" style=""></path><path d="M 440.3 225.5 L 420.2 225.5 L 420.2 330.2" id="41,14" style=""></path><path d="M 460.4 260.4 L 443.2 260.4 L 443.2 330.2" id="40,15" style=""></path><path d="M 477.6 295.3 L 466.1 295.3 L 466.1 330.2" id="39,16" style=""></path><path d="M 477.6 295.3 L 489.1 295.3 L 489.1 330.2" id="39,17" style=""></path><path d="M 523.5 225.5 L 512.0 225.5 L 512.0 330.2" id="42,18" style=""></path><path d="M 523.5 225.5 L 535.0 225.5 L 535.0 330.2" id="42,19" style=""></path><path d="M 569.4 190.6 L 557.9 190.6 L 557.9 330.2" id="47,20" style=""></path><path d="M 569.4 190.6 L 580.9 190.6 L 580.9 330.2" id="47,21" style=""></path><path d="M 615.3 190.6 L 603.8 190.6 L 603.8 330.2" id="48,22" style=""></path><path d="M 615.3 190.6 L 626.7 190.6 L 626.7 330.2" id="48,23" style=""></path><path d="M 621.0 120.8 L 649.7 120.8 L 649.7 330.2" id="50,24" style=""></path><path d="M 689.8 120.8 L 672.6 120.8 L 672.6 330.2" id="52,25" style=""></path><path d="M 707.1 155.7 L 695.6 155.7 L 695.6 330.2" id="51,26" style=""></path><path d="M 707.1 155.7 L 718.5 155.7 L 718.5 330.2" id="51,27" style=""></path><path d="M 127.7 225.5 L 110.5 225.5 L 110.5 260.4" id="29,28" style=""></path><path d="M 147.8 190.6 L 127.7 190.6 L 127.7 225.5" id="30,29" style=""></path><path d="M 169.3 155.7 L 147.8 155.7 L 147.8 190.6" id="31,30" style=""></path><path d="M 191.5 120.8 L 169.3 120.8 L 169.3 155.7" id="32,31" style=""></path><path d="M 270.9 85.9 L 191.5 85.9 L 191.5 120.8" id="46,32" style=""></path><path d="M 271.1 155.7 L 248.2 155.7 L 248.2 190.6" id="35,33" style=""></path><path d="M 271.1 155.7 L 294.0 155.7 L 294.0 190.6" id="35,34" style=""></path><path d="M 350.3 120.8 L 271.1 120.8 L 271.1 155.7" id="45,35" style=""></path><path d="M 357.1 225.5 L 339.9 225.5 L 339.9 260.4" id="37,36" style=""></path><path d="M 377.2 190.6 L 357.1 190.6 L 357.1 225.5" id="38,37" style=""></path><path d="M 429.6 155.7 L 377.2 155.7 L 377.2 190.6" id="44,38" style=""></path><path d="M 460.4 260.4 L 477.6 260.4 L 477.6 295.3" id="40,39" style=""></path><path d="M 440.3 225.5 L 460.4 225.5 L 460.4 260.4" id="41,40" style=""></path><path d="M 481.9 190.6 L 440.3 190.6 L 440.3 225.5" id="43,41" style=""></path><path d="M 481.9 190.6 L 523.5 190.6 L 523.5 225.5" id="43,42" style=""></path><path d="M 429.6 155.7 L 481.9 155.7 L 481.9 190.6" id="44,43" style=""></path><path d="M 350.3 120.8 L 429.6 120.8 L 429.6 155.7" id="45,44" style=""></path><path d="M 270.9 85.9 L 350.3 85.9 L 350.3 120.8" id="46,45" style=""></path><path d="M 463.2 51.0 L 270.9 51.0 L 270.9 85.9" id="54,46" style=""></path><path d="M 592.3 155.7 L 569.4 155.7 L 569.4 190.6" id="49,47" style=""></path><path d="M 592.3 155.7 L 615.3 155.7 L 615.3 190.6" id="49,48" style=""></path><path d="M 621.0 120.8 L 592.3 120.8 L 592.3 155.7" id="50,49" style=""></path><path d="M 655.4 85.9 L 621.0 85.9 L 621.0 120.8" id="53,50" style=""></path><path d="M 689.8 120.8 L 707.1 120.8 L 707.1 155.7" id="52,51" style=""></path><path d="M 655.4 85.9 L 689.8 85.9 L 689.8 120.8" id="53,52" style=""></path><path d="M 463.2 51.0 L 655.4 51.0 L 655.4 85.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0071,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(121.952,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(144.897,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(167.843,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(190.788,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(213.733,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(236.678,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(259.623,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(282.569,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(305.514,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(328.459,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(351.404,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(374.349,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(397.295,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(420.24,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(443.185,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(466.13,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(489.075,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(512.021,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(534.966,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(557.911,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(580.856,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(603.801,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(626.747,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(649.692,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(672.637,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(695.582,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(718.527,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="t65410bc46996438a8663c94689a4b0a7"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.0070603002466,330.24853906655176)"><text x="-49.008" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="t9ea62d6dbf0840abb4e440c360fc5403"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.0070603002466,330.24853906655176)"><text x="-49.008" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-155.988" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Two correlated traits: separate color mappings</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t0aefab66e9064acc998329389f6b3eb2";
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
        })(modules["toyplot.coordinates.Axis"],"t50edfb877d3c40abb151b273af416309",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0107133444245178, "min": -0.9642009982066647}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 370.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
canvas = toyplot.Canvas(width=620, height=340)
axes = canvas.cartesian(xlabel="Trait 1", ylabel="Trait 2", label="Tip association from one joint BM realization")
axes.scatterplot(traits_mv.trait1, traits_mv.trait2, color="darkcyan", size=7);
```


<div class="toyplot" id="t436a54db8fc7431f9ee8fc568f1eee6f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="620.0px" height="340.0px" viewBox="0 0 620.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb711406ab6514885a90c8342693dba65"><g class="toyplot-coordinates-Cartesian" id="t625927ed83584e6db968ac0d842aea37"><clipPath id="tbf03a987d2974675a504ce6da0343349"><rect x="40.0" y="40.0" width="540.0" height="260.0"></rect></clipPath><g clip-path="url(#tbf03a987d2974675a504ce6da0343349)"><g class="toyplot-mark-Point" id="te5084dd603e542e8a5db3c10335ab3ab"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.44194597712686, 106.79722798481194)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(328.46166723261445, 126.14938246576179)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(307.1234979428196, 180.87424294931535)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.6746123397702, 92.57110732393275)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.82936895677943, 112.70432972213857)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.57487326896313, 191.06972212518133)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(251.521072462674, 241.15613562761985)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(273.8135456782131, 130.39527173681918)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.26598448596133, 169.45075310815707)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.53274466354065, 183.97782714951057)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(320.43364963657154, 112.8556182545928)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(285.7206767514634, 223.0811722630102)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(224.56796851977032, 145.40930030685044)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(171.88793119796546, 137.30316812706639)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(344.8774096777867, 67.78611578576498)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(287.59173341521887, 179.75780912378053)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(243.15234825029523, 202.291353878268)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(283.9123824793454, 164.34983633296255)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(289.56043718325134, 109.56375799029587)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(410.99409996004965, 117.05528400676742)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(353.72222322733785, 90.36593647251047)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(536.0783981176803, 53.40080971659929)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.42091513189246, 190.86393927196156)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(306.43602117189204, 136.7122600646524)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(156.73401934597752, 116.0293854417429)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(116.92700573757571, 158.55573841138758)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(59.39427767186922, 206.7816957112604)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.61142350697708, 286.5991902834008)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tc51b839e1e9a41389cc225d8dab6529a" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="9.394277671869213" y1="0" x2="486.0783981176803" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-4</text></g><g transform="translate(130.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(260.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(390.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(520.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(260.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t0001a04523884a5a91d1c4455b96df92" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.4008097165991997" y1="0" x2="236.5991902834007" y2="0" style=""></line><g><g transform="translate(3.669814276787651,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(62.22610323443277,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(120.7823921920779,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(179.33868114972304,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(237.89497010736818,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(120.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(310.0,42.0)"><text x="-148.97400000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip association from one joint BM realization</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t436a54db8fc7431f9ee8fc568f1eee6f";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tb711406ab6514885a90c8342693dba65";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te5084dd603e542e8a5db3c10335ab3ab","data","point",["x", "y0"],[[-0.39320083112112514, 0.28402564973253, -0.044253877802775246, 2.564224805227233, 0.24352875318122236, -1.821925026631336, -0.8996758082665539, -0.5567146818736446, -2.1959079309852103, -1.0533423897916823, 0.1605176867164852, -0.3735280499774863, -1.3143389458496877, -2.124801058492839, 0.5365755335044111, -0.3447425628427868, -1.028425411533919, -0.4013479618562243, -0.314454812565364, 1.5537553840007634, 0.67264958811289, 3.478129201810466, -0.11660130566319216, -0.054830443509353344, -2.357938163908038, -2.9703537578834505, -3.855472651202012, -2.436747330661891], [1.0659893400734461, 0.7355012776392365, -0.19906717705120808, 1.308937124403994, 0.9651103082481994, -0.373181338951744, -1.2285363212093618, 0.6629917428541934, -0.003981558674314156, -0.2520688999308822, 0.9625266654807476, -0.9198595985829743, 0.4065883942592856, 0.5450215553096271, 1.7322049232922607, -0.1800011835361075, -0.5648197086784101, 0.08312978096136697, 1.0187436888422867, 0.8908065167668787, 1.3465961169849159, 1.9778712099582565, -0.3696670647912247, 0.5551128379529209, 0.9083263866781458, 0.18207898052157034, -0.6415039028601882, -2.0045939482330075]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc51b839e1e9a41389cc225d8dab6529a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.0, "min": -4.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 520.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0001a04523884a5a91d1c4455b96df92",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0359488268485464, "min": -2.062671565123297}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


[Phylogenetic covariance](pcm-covariance.md) describes dependence among species, while R describes dependence among traits. Both structures are present here. [PIC](pcm-pic.md) can compare standardized evolutionary differences in the two traits. A [PGLS](pgls.md) regression asks about a conditional response relationship; choosing a predictor after joint simulation does not make its coefficient a separately supplied generating beta. There is no joint multivariate BM/OU/EB fitting counterpart demonstrated here, and fitting each column separately does not recover the full matrix R.

### Multivariate OU and EB parameter shapes

The same interface also supports `params=(R, A)` for OU, where A is a matrix of attraction rates, and `params=(R, r)` for EB, where r is a vector with one time-scaling rate per trait. The OU optimum vector defaults to `root_states`; `optimum_states` can set it explicitly. A may couple trait dynamics as well as pull each trait toward its optimum. Below we use a diagonal A so the two attraction strengths are easy to interpret.

These smaller examples display tip associations under OU and EB. R remains the initial diffusion covariance, but the time-dependent covariance of the realized trait values changes with A or r. The panels should not be read as a recovery test of those matrix parameters.


```python
A = np.diag([0.8, 1.5])
r_vector = np.array([-0.8, -0.3])
mv_ou = tree.pcm.simulate_multivariate_continuous_trait(
    model="ou", params=(R, A), root_states=[0.0, 0.0],
    names=["trait1", "trait2"], tips_only=True, seed=50,
)
mv_eb = tree.pcm.simulate_multivariate_continuous_trait(
    model="eb", params=(R, r_vector), root_states=[0.0, 0.0],
    names=["trait1", "trait2"], tips_only=True, seed=51,
)
canvas = toyplot.Canvas(width=760, height=330)
for column, (title, values) in enumerate([("Multivariate OU", mv_ou), ("Multivariate EB", mv_eb)]):
    axes = canvas.cartesian(grid=(1, 2, column), xlabel="Trait 1", ylabel="Trait 2", label=title)
    axes.scatterplot(values.trait1, values.trait2, color="darkcyan", size=6);
```


<div class="toyplot" id="t9210ee01342545eaba2ab515b3408fbc" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="330.0px" viewBox="0 0 760.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6227d92704d64d42bd79f2ea026df811"><g class="toyplot-coordinates-Cartesian" id="t16f6522b754b43bead56176954a6fecb"><clipPath id="t19218833f5a04ddc8747438f373f79c3"><rect x="40.0" y="40.0" width="300.0" height="250.0"></rect></clipPath><g clip-path="url(#t19218833f5a04ddc8747438f373f79c3)"><g class="toyplot-mark-Point" id="t09196bba318f4efca8e5b7fffe5a7e97"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(272.07417356822964, 179.11391728872493)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(166.66455342641717, 105.19237825459211)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.28096717688513, 210.97303639351378)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(138.105169311346, 137.7231858164828)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.66693021001277, 57.855265475301124)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(235.45715029337043, 63.35226862221472)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.3990089423869, 114.97421804175218)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.79984339950468, 163.0319153830613)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(252.3410054798547, 90.19106279505209)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.4149566435674, 181.13164536709394)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(67.87339142445889, 111.14726355047523)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.77901658058707, 134.31330375263195)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(251.44399034368112, 52.90409824020624)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(248.34889929584637, 79.09442037159131)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(179.33307057626547, 87.84696575737092)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(327.06293706293707, 158.45560939320066)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.90573778408282, 206.98735271761902)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(207.8905836400409, 162.50352329937456)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.74172953121513, 190.12110973563912)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.76733285761622, 155.83606911065226)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(182.05395070588872, 197.8475260142617)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(155.71744005158413, 267.561178163967)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(142.86546178905206, 174.03472678665673)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(190.15805203259094, 117.87716744184627)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.3595022152744, 196.5987812121729)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.31920643387554, 89.72124156182252)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.937062937062926, 275.5516299893498)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(254.33355359455507, 97.98537537133768)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t6e434fe7669b40dc8eff789d5210e8eb" transform="translate(50.0,280.0)translate(0,10.0)"><line x1="2.9370629370629255" y1="0" x2="277.06293706293707" y2="0" style=""></line><g><g transform="translate(45.04144200797139,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(139.5876868945439,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(234.13393178111642,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(140.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tc483f4c3738544019b8d73934c9f0773" transform="translate(50.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="4.448370010650201" y1="0" x2="227.09590175979378" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-8.615" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.0</text></g><g transform="translate(65.40092044154372,-6)"><text x="-8.615" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5</text></g><g transform="translate(130.80184088308744,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(196.20276132463115,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g></g><g transform="translate(115.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(190.0,42.0)"><text x="-51.345" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Multivariate OU</text></g></g><g class="toyplot-coordinates-Cartesian" id="td68ffd04771e48ffa40cd048ec96d97e"><clipPath id="t3ab685ae03df4eaf82f7d7b6963178c4"><rect x="420.0" y="40.0" width="300.0" height="250.0"></rect></clipPath><g clip-path="url(#t3ab685ae03df4eaf82f7d7b6963178c4)"><g class="toyplot-mark-Point" id="t11db14d598ae439c86bdd8d2aef407f2"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(632.1391447907589, 64.98263219845433)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(616.7439622414436, 52.923728813559315)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(639.4013976296119, 88.04204224770824)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(651.7490610097778, 62.67952848995535)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(543.1328504999312, 126.31873865318855)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(682.8782136535797, 99.98409506778992)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(432.6806877772464, 175.43130589674257)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(442.8825600546237, 199.13109625281834)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(486.8026982254877, 144.3624572459278)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(475.0158850154056, 176.21641397998619)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(511.57465869690924, 189.89327067716056)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.6083661497904, 221.6301345969188)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(518.0155927181772, 277.0762711864407)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(487.87980908493296, 232.63472859686803)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(526.150224546402, 123.00548810477748)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(467.52820670035425, 130.26018376188912)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(503.2303806284123, 133.2768914673085)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(536.7402507316804, 159.95130795704077)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(564.8783715572629, 112.43784242954095)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(575.8593628150938, 185.33197488608613)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(490.1096825666443, 168.0203397045699)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(533.7160108951101, 83.25616272133402)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(524.0645748037189, 134.7257268652872)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.2559755097561, 125.63435734882535)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(598.8751856783888, 65.68673387597988)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(516.7330932738748, 123.23654769822838)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(504.6250561907275, 154.84408433466953)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(509.0976994815749, 226.23431664989752)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="td9e71aabc3454924ae589c45e750e67e" transform="translate(430.0,280.0)translate(0,10.0)"><line x1="2.6806877772464244" y1="0" x2="252.87821365357973" y2="0" style=""></line><g><g transform="translate(20.19162796682723,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(85.14372097512042,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(150.09581398341362,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(215.0479069917068,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(280.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(140.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tbfa1d4b96c6b4930b55e93ac81e0e76e" transform="translate(430.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.9237288135593116" y1="0" x2="227.0762711864407" y2="0" style=""></line><g><g transform="translate(13.327082264448773,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(121.18395182146628,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(229.04082137848377,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(115.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(570.0,42.0)"><text x="-50.568000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Multivariate EB</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t9210ee01342545eaba2ab515b3408fbc";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t6227d92704d64d42bd79f2ea026df811";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t09196bba318f4efca8e5b7fffe5a7e97","data","point",["x", "y0"],[[0.8724459313285796, -0.24245419260836543, 0.5467512786399696, -0.5445220764183882, 0.3075663486197187, 0.48515373036609016, 0.9181890000178314, 0.383009992077471, 0.6637314751167135, 0.4424001164636825, -1.2873519790881818, 0.20298352101732917, 0.6542438943328365, 0.6215076280586128, -0.10846138131219163, 1.4540529910344164, -0.007212862988680457, 0.19358671269763328, -0.15702323641874427, 0.5518954880299312, -0.07968308204829727, -0.35824000079108387, -0.4941732499428685, 0.006032657761620569, -0.5841393779893316, 0.8115765954680351, -1.445331055944329, 0.68480632708033], [-0.22871052861214308, 0.3364308985655138, -0.47227834760992776, 0.08772791898767124, 0.6983303371338254, 0.6563049106581623, 0.2616472432199959, -0.10576117409932737, 0.45111824056514527, -0.244136367153456, 0.29090489330687463, 0.11379698682975668, 0.7361827649105899, 0.535953762363184, 0.4690392195196872, -0.07077461764901713, -0.4418071887257249, -0.10172153612390303, -0.3128621917126079, -0.05074783312623811, -0.3719318212106251, -0.9049033121242457, -0.18987934345620916, 0.2394537528188265, -0.3623849769639533, 0.45471009546609803, -0.9659915336006148, 0.39152953352812214]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6e434fe7669b40dc8eff789d5210e8eb",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.4851178201091886, "min": -1.4763958850191012}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc483f4c3738544019b8d73934c9f0773",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.7583850383694316, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t11db14d598ae439c86bdd8d2aef407f2","data","point",["x", "y0"],[[1.8012571788979974, 1.5642335229035744, 1.9130665525840103, 2.103170717180976, 0.4309195936339889, 2.582433989572017, -1.2695977816657114, -1.1125301368082208, -0.43633732859099966, -0.6178066648997935, -0.05494914964103578, -0.03903422827354128, 0.044215230180344886, -0.4197541699958206, 0.1694557182302998, -0.7330866808046748, -0.18341734338240662, 0.3324993661682681, 0.7657128243087146, 0.9347757559132253, -0.3854231210883339, 0.28593828250643705, 0.13734513262658654, 0.001728266626010333, 1.2891265057860013, 0.02446991659762965, -0.16194497047308248, -0.09308432128235683], [2.174952239144935, 2.454463953012178, 1.640461247890462, 2.2283355729547836, 0.7532508049514125, 1.3636579976865277, -0.3851228435066294, -0.9344571245175181, 0.33501785727623834, -0.40332075909763726, -0.7203347970849038, -1.455959334726913, -2.741137942664603, -1.7110333519208707, 0.8300481976909527, 0.6618925742497286, 0.5919687085328434, -0.026314035053346452, 1.074994247920281, -0.6146091300548779, -0.21334504616718997, 1.751392511379529, 0.558386346001619, 0.7691139879636314, 2.158631960232304, 0.8246924981791856, 0.09206562039528751, -1.5626790567040283]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td9e71aabc3454924ae589c45e750e67e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -1.3108695506432584}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tbfa1d4b96c6b4930b55e93ac81e0e76e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5222326733905707, "min": -2.8089066630429955}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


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


<div class="toyplot" id="t6538b35763db42ffaecdf673b47f5601" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="500.0px" viewBox="0 0 820.0 500.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="taa3c7ab476aa42d3b0f69cf4f4c3a761"><g class="toyplot-coordinates-Cartesian" id="tae91dac5b635455b800fdb9ad219b9a3"><clipPath id="t684ba740a68540c48da17958de5db31b"><rect x="79.35194060740452" y="50.0" width="720.0" height="400.0"></rect></clipPath><g clip-path="url(#t684ba740a68540c48da17958de5db31b)"></g><g class="toyplot-coordinates-Axis" id="t2766dd83be40441da71ecfd78b682e54" transform="translate(79.35194060740452,450.0)rotate(-90.0)"><line x1="114.83242679196286" y1="0" x2="399.00145715833077" y2="0" style=""></line><g><line x1="114.83242679196286" y1="0" x2="114.83242679196286" y2="5.0" style=""></line><line x1="209.5554369140855" y1="0" x2="209.5554369140855" y2="5.0" style=""></line><line x1="304.27844703620815" y1="0" x2="304.27844703620815" y2="5.0" style=""></line><line x1="399.00145715833077" y1="0" x2="399.00145715833077" y2="5.0" style=""></line></g><g><g transform="translate(114.83242679196286,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(209.5554369140855,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(304.27844703620815,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(399.00145715833077,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tc4da87051d52413d88ac373292a4379d"><clipPath id="tba04a59b63be4867a06f544e6adb770c"><rect x="35.0" y="35.0" width="750.0" height="430.0"></rect></clipPath><g clip-path="url(#tba04a59b63be4867a06f544e6adb770c)"><g class="toytree-Annotation-TipTiles" id="te3f0ca206cfc474ca73ce723f9b9926f" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 88.176521 380.16757 L 112.52736 380.16757 L 112.52736 400.16757 L 88.176521 400.16757 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 112.52736 380.16757 L 136.8782 380.16757 L 136.8782 400.16757 L 112.52736 400.16757 Z" style="fill:rgb(74.8%,19.4%,21.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 136.8782 380.16757 L 161.22904 380.16757 L 161.22904 400.16757 L 136.8782 400.16757 Z" style="fill:rgb(77.2%,24.2%,23.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 161.22904 380.16757 L 185.57988 380.16757 L 185.57988 400.16757 L 161.22904 400.16757 Z" style="fill:rgb(92.8%,58.2%,46.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 185.57988 380.16757 L 209.93071 380.16757 L 209.93071 400.16757 L 185.57988 400.16757 Z" style="fill:rgb(74.8%,19.4%,21.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.93071 380.16757 L 234.28155 380.16757 L 234.28155 400.16757 L 209.93071 400.16757 Z" style="fill:rgb(98.0%,91.3%,87.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 234.28155 380.16757 L 258.63239 380.16757 L 258.63239 400.16757 L 234.28155 400.16757 Z" style="fill:rgb(96.9%,96.7%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 258.63239 380.16757 L 282.98323 380.16757 L 282.98323 400.16757 L 258.63239 400.16757 Z" style="fill:rgb(97.1%,73.3%,61.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.98323 380.16757 L 307.33407 380.16757 L 307.33407 400.16757 L 282.98323 400.16757 Z" style="fill:rgb(98.3%,90.1%,85.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 307.33407 380.16757 L 331.68491 380.16757 L 331.68491 400.16757 L 307.33407 400.16757 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 331.68491 380.16757 L 356.03575 380.16757 L 356.03575 400.16757 L 331.68491 400.16757 Z" style="fill:rgb(50.5%,73.0%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 356.03575 380.16757 L 380.38658 380.16757 L 380.38658 400.16757 L 356.03575 400.16757 Z" style="fill:rgb(13.6%,40.9%,67.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 380.38658 380.16757 L 404.73742 380.16757 L 404.73742 400.16757 L 380.38658 400.16757 Z" style="fill:rgb(46.3%,70.3%,83.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.73742 380.16757 L 429.08826 380.16757 L 429.08826 400.16757 L 404.73742 400.16757 Z" style="fill:rgb(17.1%,45.5%,70.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 429.08826 380.16757 L 453.4391 380.16757 L 453.4391 400.16757 L 429.08826 400.16757 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 453.4391 380.16757 L 477.78994 380.16757 L 477.78994 400.16757 L 453.4391 400.16757 Z" style="fill:rgb(67.4%,82.4%,90.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.78994 380.16757 L 502.14078 380.16757 L 502.14078 400.16757 L 477.78994 400.16757 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 502.14078 380.16757 L 526.49161 380.16757 L 526.49161 400.16757 L 502.14078 400.16757 Z" style="fill:rgb(98.5%,81.7%,72.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.49161 380.16757 L 550.84245 380.16757 L 550.84245 400.16757 L 526.49161 400.16757 Z" style="fill:rgb(98.5%,89.2%,83.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.84245 380.16757 L 575.19329 380.16757 L 575.19329 400.16757 L 550.84245 400.16757 Z" style="fill:rgb(74.4%,86.0%,92.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 575.19329 380.16757 L 599.54413 380.16757 L 599.54413 400.16757 L 575.19329 400.16757 Z" style="fill:rgb(96.1%,67.1%,54.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.54413 380.16757 L 623.89497 380.16757 L 623.89497 400.16757 L 599.54413 400.16757 Z" style="fill:rgb(88.4%,48.1%,38.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.89497 380.16757 L 648.24581 380.16757 L 648.24581 400.16757 L 623.89497 400.16757 Z" style="fill:rgb(91.0%,53.9%,42.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.24581 380.16757 L 672.59665 380.16757 L 672.59665 400.16757 L 648.24581 400.16757 Z" style="fill:rgb(72.7%,15.2%,19.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.59665 380.16757 L 696.94748 380.16757 L 696.94748 400.16757 L 672.59665 400.16757 Z" style="fill:rgb(98.1%,79.2%,69.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.94748 380.16757 L 721.29832 380.16757 L 721.29832 400.16757 L 696.94748 400.16757 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.29832 380.16757 L 745.64916 380.16757 L 745.64916 400.16757 L 721.29832 400.16757 Z" style="fill:rgb(98.7%,83.0%,74.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.64916 380.16757 L 770 380.16757 L 770 400.16757 L 745.64916 400.16757 Z" style="fill:rgb(27.5%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="ta3d95820b6164bf89d90feea1ff23fe4" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 88.176521 405.16757 L 112.52736 405.16757 L 112.52736 425.16757 L 88.176521 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 112.52736 405.16757 L 136.8782 405.16757 L 136.8782 425.16757 L 112.52736 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 136.8782 405.16757 L 161.22904 405.16757 L 161.22904 425.16757 L 136.8782 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 161.22904 405.16757 L 185.57988 405.16757 L 185.57988 425.16757 L 161.22904 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 185.57988 405.16757 L 209.93071 405.16757 L 209.93071 425.16757 L 185.57988 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.93071 405.16757 L 234.28155 405.16757 L 234.28155 425.16757 L 209.93071 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 234.28155 405.16757 L 258.63239 405.16757 L 258.63239 425.16757 L 234.28155 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 258.63239 405.16757 L 282.98323 405.16757 L 282.98323 425.16757 L 258.63239 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.98323 405.16757 L 307.33407 405.16757 L 307.33407 425.16757 L 282.98323 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 307.33407 405.16757 L 331.68491 405.16757 L 331.68491 425.16757 L 307.33407 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 331.68491 405.16757 L 356.03575 405.16757 L 356.03575 425.16757 L 331.68491 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 356.03575 405.16757 L 380.38658 405.16757 L 380.38658 425.16757 L 356.03575 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 380.38658 405.16757 L 404.73742 405.16757 L 404.73742 425.16757 L 380.38658 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.73742 405.16757 L 429.08826 405.16757 L 429.08826 425.16757 L 404.73742 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 429.08826 405.16757 L 453.4391 405.16757 L 453.4391 425.16757 L 429.08826 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 453.4391 405.16757 L 477.78994 405.16757 L 477.78994 425.16757 L 453.4391 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.78994 405.16757 L 502.14078 405.16757 L 502.14078 425.16757 L 477.78994 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 502.14078 405.16757 L 526.49161 405.16757 L 526.49161 425.16757 L 502.14078 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.49161 405.16757 L 550.84245 405.16757 L 550.84245 425.16757 L 526.49161 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.84245 405.16757 L 575.19329 405.16757 L 575.19329 425.16757 L 550.84245 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 575.19329 405.16757 L 599.54413 405.16757 L 599.54413 425.16757 L 575.19329 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.54413 405.16757 L 623.89497 405.16757 L 623.89497 425.16757 L 599.54413 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.89497 405.16757 L 648.24581 405.16757 L 648.24581 425.16757 L 623.89497 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.24581 405.16757 L 672.59665 405.16757 L 672.59665 425.16757 L 648.24581 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.59665 405.16757 L 696.94748 405.16757 L 696.94748 425.16757 L 672.59665 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.94748 405.16757 L 721.29832 405.16757 L 721.29832 425.16757 L 696.94748 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.29832 405.16757 L 745.64916 405.16757 L 745.64916 425.16757 L 721.29832 425.16757 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.64916 405.16757 L 770 405.16757 L 770 425.16757 L 745.64916 425.16757 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t1ac6d417263d4b8cb167869470d7b18f" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 88.176521 430.16757 L 112.52736 430.16757 L 112.52736 450.16757 L 88.176521 450.16757 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 112.52736 430.16757 L 136.8782 430.16757 L 136.8782 450.16757 L 112.52736 450.16757 Z" style="fill:rgb(85.4%,40.9%,32.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 136.8782 430.16757 L 161.22904 430.16757 L 161.22904 450.16757 L 136.8782 450.16757 Z" style="fill:rgb(74.1%,18.1%,20.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 161.22904 430.16757 L 185.57988 430.16757 L 185.57988 450.16757 L 161.22904 450.16757 Z" style="fill:rgb(88.0%,47.1%,37.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 185.57988 430.16757 L 209.93071 430.16757 L 209.93071 450.16757 L 185.57988 450.16757 Z" style="fill:rgb(94.5%,62.0%,48.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.93071 430.16757 L 234.28155 430.16757 L 234.28155 450.16757 L 209.93071 450.16757 Z" style="fill:rgb(98.1%,90.9%,86.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 234.28155 430.16757 L 258.63239 430.16757 L 258.63239 450.16757 L 234.28155 450.16757 Z" style="fill:rgb(97.1%,95.5%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 258.63239 430.16757 L 282.98323 430.16757 L 282.98323 450.16757 L 258.63239 450.16757 Z" style="fill:rgb(98.9%,83.8%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.98323 430.16757 L 307.33407 430.16757 L 307.33407 450.16757 L 282.98323 450.16757 Z" style="fill:rgb(97.9%,77.9%,67.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 307.33407 430.16757 L 331.68491 430.16757 L 331.68491 450.16757 L 307.33407 450.16757 Z" style="fill:rgb(97.0%,96.0%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 331.68491 430.16757 L 356.03575 430.16757 L 356.03575 450.16757 L 331.68491 450.16757 Z" style="fill:rgb(82.7%,90.1%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 356.03575 430.16757 L 380.38658 430.16757 L 380.38658 450.16757 L 356.03575 450.16757 Z" style="fill:rgb(37.7%,64.9%,80.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 380.38658 430.16757 L 404.73742 430.16757 L 404.73742 450.16757 L 380.38658 450.16757 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.73742 430.16757 L 429.08826 430.16757 L 429.08826 450.16757 L 404.73742 450.16757 Z" style="fill:rgb(23.5%,53.9%,74.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 429.08826 430.16757 L 453.4391 430.16757 L 453.4391 450.16757 L 429.08826 450.16757 Z" style="fill:rgb(98.4%,89.7%,84.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 453.4391 430.16757 L 477.78994 430.16757 L 477.78994 450.16757 L 453.4391 450.16757 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.78994 430.16757 L 502.14078 430.16757 L 502.14078 450.16757 L 477.78994 450.16757 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 502.14078 430.16757 L 526.49161 430.16757 L 526.49161 450.16757 L 502.14078 450.16757 Z" style="fill:rgb(88.8%,48.8%,38.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.49161 430.16757 L 550.84245 430.16757 L 550.84245 450.16757 L 526.49161 450.16757 Z" style="fill:rgb(97.1%,95.6%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.84245 430.16757 L 575.19329 430.16757 L 575.19329 450.16757 L 550.84245 450.16757 Z" style="fill:rgb(92.1%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 575.19329 430.16757 L 599.54413 430.16757 L 599.54413 450.16757 L 575.19329 450.16757 Z" style="fill:rgb(99.1%,86.5%,79.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.54413 430.16757 L 623.89497 430.16757 L 623.89497 450.16757 L 599.54413 450.16757 Z" style="fill:rgb(98.2%,79.9%,70.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.89497 430.16757 L 648.24581 430.16757 L 648.24581 450.16757 L 623.89497 450.16757 Z" style="fill:rgb(98.5%,81.8%,72.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.24581 430.16757 L 672.59665 430.16757 L 672.59665 450.16757 L 648.24581 450.16757 Z" style="fill:rgb(80.9%,31.5%,27.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.59665 430.16757 L 696.94748 430.16757 L 696.94748 450.16757 L 672.59665 450.16757 Z" style="fill:rgb(80.8%,89.2%,93.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.94748 430.16757 L 721.29832 430.16757 L 721.29832 450.16757 L 696.94748 450.16757 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.29832 430.16757 L 745.64916 430.16757 L 745.64916 450.16757 L 721.29832 450.16757 Z" style="fill:rgb(97.3%,94.9%,93.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.64916 430.16757 L 770 430.16757 L 770 450.16757 L 745.64916 450.16757 Z" style="fill:rgb(22.6%,52.7%,74.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="tfeb440beb17246f2bdf6f77ad7b84df1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 112.5 264.1 L 100.4 264.1 L 100.4 335.2" id="28,0" style=""></path><path d="M 112.5 264.1 L 124.7 264.1 L 124.7 335.2" id="28,1" style=""></path><path d="M 130.8 228.6 L 149.1 228.6 L 149.1 335.2" id="29,2" style=""></path><path d="M 152.1 193.1 L 173.4 193.1 L 173.4 335.2" id="30,3" style=""></path><path d="M 174.9 157.6 L 197.8 157.6 L 197.8 335.2" id="31,4" style=""></path><path d="M 198.5 122.0 L 222.1 122.0 L 222.1 335.2" id="32,5" style=""></path><path d="M 258.6 193.1 L 246.5 193.1 L 246.5 335.2" id="33,6" style=""></path><path d="M 258.6 193.1 L 270.8 193.1 L 270.8 335.2" id="33,7" style=""></path><path d="M 307.3 193.1 L 295.2 193.1 L 295.2 335.2" id="34,8" style=""></path><path d="M 307.3 193.1 L 319.5 193.1 L 319.5 335.2" id="34,9" style=""></path><path d="M 356.0 264.1 L 343.9 264.1 L 343.9 335.2" id="36,10" style=""></path><path d="M 356.0 264.1 L 368.2 264.1 L 368.2 335.2" id="36,11" style=""></path><path d="M 374.3 228.6 L 392.6 228.6 L 392.6 335.2" id="37,12" style=""></path><path d="M 395.6 193.1 L 416.9 193.1 L 416.9 335.2" id="38,13" style=""></path><path d="M 462.6 228.6 L 441.3 228.6 L 441.3 335.2" id="41,14" style=""></path><path d="M 483.9 264.1 L 465.6 264.1 L 465.6 335.2" id="40,15" style=""></path><path d="M 502.1 299.6 L 490.0 299.6 L 490.0 335.2" id="39,16" style=""></path><path d="M 502.1 299.6 L 514.3 299.6 L 514.3 335.2" id="39,17" style=""></path><path d="M 550.8 228.6 L 538.7 228.6 L 538.7 335.2" id="42,18" style=""></path><path d="M 550.8 228.6 L 563.0 228.6 L 563.0 335.2" id="42,19" style=""></path><path d="M 599.5 193.1 L 587.4 193.1 L 587.4 335.2" id="47,20" style=""></path><path d="M 599.5 193.1 L 611.7 193.1 L 611.7 335.2" id="47,21" style=""></path><path d="M 648.2 193.1 L 636.1 193.1 L 636.1 335.2" id="48,22" style=""></path><path d="M 648.2 193.1 L 660.4 193.1 L 660.4 335.2" id="48,23" style=""></path><path d="M 654.3 122.0 L 684.8 122.0 L 684.8 335.2" id="50,24" style=""></path><path d="M 727.4 122.0 L 709.1 122.0 L 709.1 335.2" id="52,25" style=""></path><path d="M 745.6 157.6 L 733.5 157.6 L 733.5 335.2" id="51,26" style=""></path><path d="M 745.6 157.6 L 757.8 157.6 L 757.8 335.2" id="51,27" style=""></path><path d="M 130.8 228.6 L 112.5 228.6 L 112.5 264.1" id="29,28" style=""></path><path d="M 152.1 193.1 L 130.8 193.1 L 130.8 228.6" id="30,29" style=""></path><path d="M 174.9 157.6 L 152.1 157.6 L 152.1 193.1" id="31,30" style=""></path><path d="M 198.5 122.0 L 174.9 122.0 L 174.9 157.6" id="32,31" style=""></path><path d="M 282.8 86.5 L 198.5 86.5 L 198.5 122.0" id="46,32" style=""></path><path d="M 283.0 157.6 L 258.6 157.6 L 258.6 193.1" id="35,33" style=""></path><path d="M 283.0 157.6 L 307.3 157.6 L 307.3 193.1" id="35,34" style=""></path><path d="M 367.1 122.0 L 283.0 122.0 L 283.0 157.6" id="45,35" style=""></path><path d="M 374.3 228.6 L 356.0 228.6 L 356.0 264.1" id="37,36" style=""></path><path d="M 395.6 193.1 L 374.3 193.1 L 374.3 228.6" id="38,37" style=""></path><path d="M 451.2 157.6 L 395.6 157.6 L 395.6 193.1" id="44,38" style=""></path><path d="M 483.9 264.1 L 502.1 264.1 L 502.1 299.6" id="40,39" style=""></path><path d="M 462.6 228.6 L 483.9 228.6 L 483.9 264.1" id="41,40" style=""></path><path d="M 506.7 193.1 L 462.6 193.1 L 462.6 228.6" id="43,41" style=""></path><path d="M 506.7 193.1 L 550.8 193.1 L 550.8 228.6" id="43,42" style=""></path><path d="M 451.2 157.6 L 506.7 157.6 L 506.7 193.1" id="44,43" style=""></path><path d="M 367.1 122.0 L 451.2 122.0 L 451.2 157.6" id="45,44" style=""></path><path d="M 282.8 86.5 L 367.1 86.5 L 367.1 122.0" id="46,45" style=""></path><path d="M 486.8 51.0 L 282.8 51.0 L 282.8 86.5" id="54,46" style=""></path><path d="M 623.9 157.6 L 599.5 157.6 L 599.5 193.1" id="49,47" style=""></path><path d="M 623.9 157.6 L 648.2 157.6 L 648.2 193.1" id="49,48" style=""></path><path d="M 654.3 122.0 L 623.9 122.0 L 623.9 157.6" id="50,49" style=""></path><path d="M 690.9 86.5 L 654.3 86.5 L 654.3 122.0" id="53,50" style=""></path><path d="M 727.4 122.0 L 745.6 122.0 L 745.6 157.6" id="52,51" style=""></path><path d="M 690.9 86.5 L 727.4 86.5 L 727.4 122.0" id="53,52" style=""></path><path d="M 486.8 51.0 L 690.9 51.0 L 690.9 86.5" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(100.352,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(124.703,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(149.054,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(173.404,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(197.755,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(222.106,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(246.457,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(270.808,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(295.159,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(319.509,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(343.86,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(368.211,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(392.562,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(416.913,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(441.264,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(465.615,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(489.965,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(514.316,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(538.667,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(563.018,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(587.369,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(611.72,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(636.07,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(660.421,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(684.772,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(709.123,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(733.474,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(757.825,335.168)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="t106562eed9164737b5c7361b7494d5fb"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(100.35194060740452,335.1675732080372)"><text x="-50.352000000000004" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">x_cont</text></g></g></g><g class="toyplot-mark-Text" id="tfc78c5e6d94b47868e57ccc7b7296edf"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(100.35194060740452,335.1675732080372)"><text x="-49.008" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">x_disc</text></g></g></g><g class="toyplot-mark-Text" id="t44ed2a9197ce44e2bd4473bd48ac1898"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(100.35194060740452,335.1675732080372)"><text x="-21.0" y="108.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">y</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-202.678" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Predictors and Gaussian response: separate color mappings</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "taa3c7ab476aa42d3b0f69cf4f4c3a761";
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
        })(modules["toyplot.coordinates.Axis"],"t2766dd83be40441da71ecfd78b682e54",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0105417135749994, "min": -1.2122970611249997}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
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



## PGLM: separate latent variation from observation sampling

For a non-Gaussian response, `simulate_pglm_trait` first generates a latent linear predictor, $\eta=X\beta+\epsilon$, where the Gaussian residual has phylogenetic covariance. It then applies the inverse link to obtain a mean $\mu$, and samples the observed response from the chosen family. This gives two sources of randomness: variation in the latent predictor and sampling of observations conditional on its mean.

### Counts under a Poisson/log model

We use the same predictors with a log-linked count response. A coefficient of 0.5 for `x_cont` multiplies the conditional expected count by `exp(0.5)`, about 1.65, for a one-unit predictor increase. Counts can still be zero when their conditional mean is positive.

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


<div class="toyplot" id="td7ccb502bae4415a9a05da5915e32233" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="620.0px" viewBox="0 0 780.0 620.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t79c32a54cc0c43dbaec6d7f841b9e6e7"><g class="toyplot-coordinates-Cartesian" id="t9487fc4b61994383a439a372cc6b1197"><clipPath id="t4a039a9c4a8d45ae965c0cf721ac0be3"><rect x="50.0" y="64.71798561151081" width="680.0" height="520.0"></rect></clipPath><g clip-path="url(#t4a039a9c4a8d45ae965c0cf721ac0be3)"></g><g class="toyplot-coordinates-Axis" id="tf7d92540b9a345beaef819c32a7945f4" transform="translate(50.0,584.7179856115108)"><line x1="0.9992258914401797" y1="0" x2="461.26945236375707" y2="0" style=""></line><g><line x1="0.9992258914401797" y1="0" x2="0.9992258914401797" y2="-5.0" style=""></line><line x1="77.71093030349299" y1="0" x2="77.71093030349299" y2="-5.0" style=""></line><line x1="154.4226347155458" y1="0" x2="154.4226347155458" y2="-5.0" style=""></line><line x1="231.1343391275986" y1="0" x2="231.1343391275986" y2="-5.0" style=""></line><line x1="307.8460435396514" y1="0" x2="307.8460435396514" y2="-5.0" style=""></line><line x1="384.5577479517042" y1="0" x2="384.5577479517042" y2="-5.0" style=""></line><line x1="461.26945236375707" y1="0" x2="461.26945236375707" y2="-5.0" style=""></line></g><g><g transform="translate(0.9992258914401797,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(77.71093030349299,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(154.4226347155458,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(231.1343391275986,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(307.8460435396514,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(384.5577479517042,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(461.26945236375707,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tad4280a235c841a482a21394d85c5671"><clipPath id="tcb95bbe8803248e086fa998bb962a2ca"><rect x="553.6094523637571" y="64.99999999999996" width="130.0" height="520.0"></rect></clipPath><g clip-path="url(#tcb95bbe8803248e086fa998bb962a2ca)"></g><g class="toyplot-coordinates-Axis" id="te50eb337929d4d9ea5c31ee20b8292aa" transform="translate(553.6094523637571,585.0)"><line x1="0" y1="0" x2="np.float64(130.0)" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="40.625" y1="0" x2="40.625" y2="-5.0" style=""></line><line x1="81.25" y1="0" x2="81.25" y2="-5.0" style=""></line><line x1="121.875" y1="0" x2="121.875" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(40.625,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(81.25,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(121.875,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g></g><g transform="translate(65.0,22)"><text x="-45.678000000000004" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed count</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t6d879882c21d4bbcbb995ca0a232255d"><clipPath id="t2a352fcda0b649f0a23b453c8fded6e5"><rect x="35.0" y="35.0" width="710.0" height="550.0"></rect></clipPath><g clip-path="url(#t2a352fcda0b649f0a23b453c8fded6e5)"><g class="toytree-Annotation-TipBars" id="t9177ad9b4a474ec6bec77e397ed1e8d1" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 553.60945 555.03597 L 602.35945 555.03597 L 602.35945 570 L 553.60945 570 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 3</title></path><path id="TipBar-1" d="M 553.60945 536.33094 L 651.10945 536.33094 L 651.10945 551.29496 L 553.60945 551.29496 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 6</title></path><path id="TipBar-2" d="M 553.60945 517.6259 L 634.85945 517.6259 L 634.85945 532.58993 L 553.60945 532.58993 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 5</title></path><path id="TipBar-3" d="M 553.60945 498.92086 L 618.60945 498.92086 L 618.60945 513.88489 L 553.60945 513.88489 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 4</title></path><path id="TipBar-4" d="M 553.60945 480.21583 L 586.10945 480.21583 L 586.10945 495.17986 L 553.60945 495.17986 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 2</title></path><path id="TipBar-5" d="M 553.60945 461.51079 L 569.85945 461.51079 L 569.85945 476.47482 L 553.60945 476.47482 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 1</title></path><path id="TipBar-6" d="M 553.60945 442.80576 L 553.60945 442.80576 L 553.60945 457.76978 L 553.60945 457.76978 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 0</title></path><path id="TipBar-7" d="M 553.60945 424.10072 L 586.10945 424.10072 L 586.10945 439.06475 L 553.60945 439.06475 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 2</title></path><path id="TipBar-8" d="M 553.60945 405.39568 L 586.10945 405.39568 L 586.10945 420.35971 L 553.60945 420.35971 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 2</title></path><path id="TipBar-9" d="M 553.60945 386.69065 L 602.35945 386.69065 L 602.35945 401.65468 L 553.60945 401.65468 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 3</title></path><path id="TipBar-10" d="M 553.60945 367.98561 L 569.85945 367.98561 L 569.85945 382.94964 L 553.60945 382.94964 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 1</title></path><path id="TipBar-11" d="M 553.60945 349.28058 L 586.10945 349.28058 L 586.10945 364.2446 L 553.60945 364.2446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 2</title></path><path id="TipBar-12" d="M 553.60945 330.57554 L 569.85945 330.57554 L 569.85945 345.53957 L 553.60945 345.53957 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 1</title></path><path id="TipBar-13" d="M 553.60945 311.8705 L 553.60945 311.8705 L 553.60945 326.83453 L 553.60945 326.83453 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 0</title></path><path id="TipBar-14" d="M 553.60945 293.16547 L 569.85945 293.16547 L 569.85945 308.1295 L 553.60945 308.1295 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 1</title></path><path id="TipBar-15" d="M 553.60945 274.46043 L 553.60945 274.46043 L 553.60945 289.42446 L 553.60945 289.42446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 0</title></path><path id="TipBar-16" d="M 553.60945 255.7554 L 586.10945 255.7554 L 586.10945 270.71942 L 553.60945 270.71942 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 2</title></path><path id="TipBar-17" d="M 553.60945 237.05036 L 618.60945 237.05036 L 618.60945 252.01439 L 553.60945 252.01439 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 4</title></path><path id="TipBar-18" d="M 553.60945 218.34532 L 569.85945 218.34532 L 569.85945 233.30935 L 553.60945 233.30935 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 1</title></path><path id="TipBar-19" d="M 553.60945 199.64029 L 553.60945 199.64029 L 553.60945 214.60432 L 553.60945 214.60432 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 0</title></path><path id="TipBar-20" d="M 553.60945 180.93525 L 667.35945 180.93525 L 667.35945 195.89928 L 553.60945 195.89928 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 7</title></path><path id="TipBar-21" d="M 553.60945 162.23022 L 651.10945 162.23022 L 651.10945 177.19424 L 553.60945 177.19424 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 6</title></path><path id="TipBar-22" d="M 553.60945 143.52518 L 634.85945 143.52518 L 634.85945 158.48921 L 553.60945 158.48921 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 5</title></path><path id="TipBar-23" d="M 553.60945 124.82014 L 683.60945 124.82014 L 683.60945 139.78417 L 553.60945 139.78417 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 8</title></path><path id="TipBar-24" d="M 553.60945 106.11511 L 569.85945 106.11511 L 569.85945 121.07914 L 553.60945 121.07914 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 1</title></path><path id="TipBar-25" d="M 553.60945 87.410072 L 553.60945 87.410072 L 553.60945 102.3741 L 553.60945 102.3741 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 0</title></path><path id="TipBar-26" d="M 553.60945 68.705036 L 586.10945 68.705036 L 586.10945 83.669065 L 553.60945 83.669065 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 2</title></path><path id="TipBar-27" d="M 553.60945 50 L 586.10945 50 L 586.10945 64.964029 L 553.60945 64.964029 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 2</title></path></g><g class="toytree-mark-Toytree" id="tcc42a33a3a9a4cb09d2f974bcce46b33"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 396.2 553.2 L 396.2 562.5 L 511.3 562.5" id="28,0" style=""></path><path d="M 396.2 553.2 L 396.2 543.8 L 511.3 543.8" id="28,1" style=""></path><path d="M 338.7 539.1 L 338.7 525.1 L 511.3 525.1" id="29,2" style=""></path><path d="M 281.1 522.8 L 281.1 506.4 L 511.3 506.4" id="30,3" style=""></path><path d="M 223.6 505.2 L 223.6 487.7 L 511.3 487.7" id="31,4" style=""></path><path d="M 166.1 487.1 L 166.1 469.0 L 511.3 469.0" id="32,5" style=""></path><path d="M 281.1 440.9 L 281.1 450.3 L 511.3 450.3" id="33,6" style=""></path><path d="M 281.1 440.9 L 281.1 431.6 L 511.3 431.6" id="33,7" style=""></path><path d="M 281.1 403.5 L 281.1 412.9 L 511.3 412.9" id="34,8" style=""></path><path d="M 281.1 403.5 L 281.1 394.2 L 511.3 394.2" id="34,9" style=""></path><path d="M 396.2 366.1 L 396.2 375.5 L 511.3 375.5" id="36,10" style=""></path><path d="M 396.2 366.1 L 396.2 356.8 L 511.3 356.8" id="36,11" style=""></path><path d="M 338.7 352.1 L 338.7 338.1 L 511.3 338.1" id="37,12" style=""></path><path d="M 281.1 335.7 L 281.1 319.4 L 511.3 319.4" id="38,13" style=""></path><path d="M 338.7 284.3 L 338.7 300.6 L 511.3 300.6" id="41,14" style=""></path><path d="M 396.2 267.9 L 396.2 281.9 L 511.3 281.9" id="40,15" style=""></path><path d="M 453.7 253.9 L 453.7 263.2 L 511.3 263.2" id="39,16" style=""></path><path d="M 453.7 253.9 L 453.7 244.5 L 511.3 244.5" id="39,17" style=""></path><path d="M 338.7 216.5 L 338.7 225.8 L 511.3 225.8" id="42,18" style=""></path><path d="M 338.7 216.5 L 338.7 207.1 L 511.3 207.1" id="42,19" style=""></path><path d="M 281.1 179.1 L 281.1 188.4 L 511.3 188.4" id="47,20" style=""></path><path d="M 281.1 179.1 L 281.1 169.7 L 511.3 169.7" id="47,21" style=""></path><path d="M 281.1 141.7 L 281.1 151.0 L 511.3 151.0" id="48,22" style=""></path><path d="M 281.1 141.7 L 281.1 132.3 L 511.3 132.3" id="48,23" style=""></path><path d="M 166.1 137.0 L 166.1 113.6 L 511.3 113.6" id="50,24" style=""></path><path d="M 166.1 80.9 L 166.1 94.9 L 511.3 94.9" id="52,25" style=""></path><path d="M 223.6 66.8 L 223.6 76.2 L 511.3 76.2" id="51,26" style=""></path><path d="M 223.6 66.8 L 223.6 57.5 L 511.3 57.5" id="51,27" style=""></path><path d="M 338.7 539.1 L 338.7 553.2 L 396.2 553.2" id="29,28" style=""></path><path d="M 281.1 522.8 L 281.1 539.1 L 338.7 539.1" id="30,29" style=""></path><path d="M 223.6 505.2 L 223.6 522.8 L 281.1 522.8" id="31,30" style=""></path><path d="M 166.1 487.1 L 166.1 505.2 L 223.6 505.2" id="32,31" style=""></path><path d="M 108.5 422.4 L 108.5 487.1 L 166.1 487.1" id="46,32" style=""></path><path d="M 223.6 422.2 L 223.6 440.9 L 281.1 440.9" id="35,33" style=""></path><path d="M 223.6 422.2 L 223.6 403.5 L 281.1 403.5" id="35,34" style=""></path><path d="M 166.1 357.6 L 166.1 422.2 L 223.6 422.2" id="45,35" style=""></path><path d="M 338.7 352.1 L 338.7 366.1 L 396.2 366.1" id="37,36" style=""></path><path d="M 281.1 335.7 L 281.1 352.1 L 338.7 352.1" id="38,37" style=""></path><path d="M 223.6 293.0 L 223.6 335.7 L 281.1 335.7" id="44,38" style=""></path><path d="M 396.2 267.9 L 396.2 253.9 L 453.7 253.9" id="40,39" style=""></path><path d="M 338.7 284.3 L 338.7 267.9 L 396.2 267.9" id="41,40" style=""></path><path d="M 281.1 250.4 L 281.1 284.3 L 338.7 284.3" id="43,41" style=""></path><path d="M 281.1 250.4 L 281.1 216.5 L 338.7 216.5" id="43,42" style=""></path><path d="M 223.6 293.0 L 223.6 250.4 L 281.1 250.4" id="44,43" style=""></path><path d="M 166.1 357.6 L 166.1 293.0 L 223.6 293.0" id="45,44" style=""></path><path d="M 108.5 422.4 L 108.5 357.6 L 166.1 357.6" id="46,45" style=""></path><path d="M 51.0 265.6 L 51.0 422.4 L 108.5 422.4" id="54,46" style=""></path><path d="M 223.6 160.4 L 223.6 179.1 L 281.1 179.1" id="49,47" style=""></path><path d="M 223.6 160.4 L 223.6 141.7 L 281.1 141.7" id="49,48" style=""></path><path d="M 166.1 137.0 L 166.1 160.4 L 223.6 160.4" id="50,49" style=""></path><path d="M 108.5 108.9 L 108.5 137.0 L 166.1 137.0" id="53,50" style=""></path><path d="M 166.1 80.9 L 166.1 66.8 L 223.6 66.8" id="52,51" style=""></path><path d="M 108.5 108.9 L 108.5 80.9 L 166.1 80.9" id="53,52" style=""></path><path d="M 51.0 265.6 L 51.0 108.9 L 108.5 108.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(511.269,562.518)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(511.269,543.813)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(511.269,525.108)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(511.269,506.403)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(511.269,487.698)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(511.269,468.993)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(511.269,450.288)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(511.269,431.583)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(511.269,412.878)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(511.269,394.173)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(511.269,375.468)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(511.269,356.763)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(511.269,338.058)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(511.269,319.353)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(511.269,300.647)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(511.269,281.942)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(511.269,263.237)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(511.269,244.532)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(511.269,225.827)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(511.269,207.122)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(511.269,188.417)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(511.269,169.712)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(511.269,151.007)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(511.269,132.302)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(511.269,113.597)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(511.269,94.8921)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(511.269,76.1871)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(511.269,57.482)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toytree-Annotation-TipLabels" id="t9eb57a06ddbf4eeb9d70b2caf4feb3c5"><g class="toytree-Annotation-TipLabel" transform="translate(511.269,562.518)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">4.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,543.813)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">4.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,525.108)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">8.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,506.403)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">3.6</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,487.698)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">3.4</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,468.993)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">2.6</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,450.288)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,431.583)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.2</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,412.878)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,394.173)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">2.0</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,375.468)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,356.763)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.3</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,338.058)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,319.353)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,300.647)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.7</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,281.942)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.0</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,263.237)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.6</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,244.532)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">2.9</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,225.827)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.8</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,207.122)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.3</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,188.417)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">7.1</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,169.712)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">5.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,151.007)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">3.0</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,132.302)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">9.9</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,113.597)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.9</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,94.8921)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.5</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,76.1871)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">1.8</text></g><g class="toytree-Annotation-TipLabel" transform="translate(511.269,57.482)"><text x="205.0" y="2.5549999999999997" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">0.8</text></g></g></g><g transform="translate(390.0,42.0)"><text x="-185.556" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Poisson counts in bars; conditional means in dark cyan</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t79c32a54cc0c43dbaec6d7f841b9e6e7";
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
        })(modules["toyplot.coordinates.Axis"],"tf7d92540b9a345beaef819c32a7945f4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.4256660656458864, "min": -3.0065128646214982}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 680.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te50eb337929d4d9ea5c31ee20b8292aa",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 130.0, "min": 0.0}, "scale": "linear"}]);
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


<div class="toyplot" id="tfea79a314fed4fa8bc4f409886888193" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="650.0px" viewBox="0 0 780.0 650.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t616786c98ddb434caafdb3ee909a23f8"><g class="toyplot-coordinates-Cartesian" id="td5513e2990ba438a9e80b70983bf6d2c"><clipPath id="tf4207d88a92f499e9ad221f1e69cbe22"><rect x="40.0" y="40.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#tf4207d88a92f499e9ad221f1e69cbe22)"><g class="toyplot-mark-Point" id="tca9f555a931a413da15b62ddd98d5b34"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(300.9948502198132, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.34269945778976, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(279.53916860613964, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(255.84004539274, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.34590781324937, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(212.49787863593085, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(198.60039060480534, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.02346808785947, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(215.57056383081198, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.00760964845446, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(129.6460949013281, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(78.87899621662413, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(125.44758775288568, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(86.00261478506972, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.1474266136983, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(149.31035610081705, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(205.009923197026, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.07596319912665, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(217.79916236201356, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(158.12943977408125, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(247.95110936316863, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(263.65060306274614, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(259.2131381896837, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.6958695500997, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(234.06636245199448, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.56991314218239, 52.92207792207795)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.48305270412692, 272.0779220779221)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(107.01648289598172, 52.92207792207795)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t799b44045b5448ec96e010af7834e759" transform="translate(50.0,275.0)translate(0,10.0)"><line x1="2.5699131421823984" y1="0" x2="250.9948502198132" y2="0" style=""></line><g><g transform="translate(5.196957066437442,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(100.13130471095829,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.06565235547913,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(290.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t88fc1419e4c943a89649c12e2e1819c7" transform="translate(50.0,275.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.922077922077922" y1="0" x2="222.07792207792204" y2="0" style=""></line><g><g transform="translate(2.922077922077922,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(112.49999999999997,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(222.07792207792204,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(195.0,42.0)"><text x="-49.399" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">binomial / logit</text></g></g><g class="toyplot-coordinates-Cartesian" id="t457bb3f7071f455a9a41c479eb168949"><clipPath id="t04e50dbb6f25469abc0f628e465c5987"><rect x="430.0" y="40.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#t04e50dbb6f25469abc0f628e465c5987)"><g class="toyplot-mark-Point" id="t18ef7b705b634da1ae32805e10c0f7a2"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(721.479498044193, 142.6180021953897)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(619.9969151676037, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(610.1564467971446, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(553.1673831119787, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(620.0087248137579, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(503.74467193128925, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(494.31254712848875, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(531.4028669671568, 68.52360043907792)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(506.1144974640778, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(498.4197951050434, 216.71240395170142)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(465.94633224104854, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(454.6372123234747, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(464.8080505075982, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(455.95143348269704, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(498.51377397002193, 179.66520307354557)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(471.9447788539502, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(498.4213485874525, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(520.1127861438622, 216.71240395170142)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(507.9078818081794, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(475.05630031652356, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(540.7069472728182, 198.1888035126235)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(568.0407670892675, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(559.2378334242429, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(629.0267601910951, 87.04720087815588)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(523.2838896088651, 272.2832052689352)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(450.34806928434006, 253.75960482985732)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(518.493671445524, 235.23600439077939)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(460.2964397732137, 272.2832052689352)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="te347a3575c304c3bbf43747230ec2e9f" transform="translate(440.0,275.0)translate(0,10.0)"><line x1="10.348069284340015" y1="0" x2="281.479498044193" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(96.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(193.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(290.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t31032cba9d2d4a969fb898fbe572fd22" transform="translate(440.0,275.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.716794731064764" y1="0" x2="206.47639956092206" y2="0" style=""></line><g><g transform="translate(2.716794731064764,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(76.8111964873765,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(150.90559824368827,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(225.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(585.0,42.0)"><text x="-77.41300000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">negative_binomial / log</text></g></g><g class="toyplot-coordinates-Cartesian" id="tdd1158a49a664797a82964c944c87c42"><clipPath id="t964576ffde644ab6983f002be1e8eefb"><rect x="40.0" y="365.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#t964576ffde644ab6983f002be1e8eefb)"><g class="toyplot-mark-Point" id="t51ae47ef60cb45e7aceb681bb0a74600"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.47949804419295, 535.172227171473)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(229.99691516760373, 534.8047079096672)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.15644679714453, 556.887063915621)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(163.16738311197872, 551.5225733594156)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(230.00872481375788, 569.3576135642032)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(113.74467193128925, 586.9755254454617)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(104.31254712848879, 587.3926946017149)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(141.4028669671569, 497.1530537305648)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(116.11449746407777, 567.606091763842)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.41979510504345, 577.3984311441344)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(75.9463322410486, 581.6079619831304)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(64.63721232347478, 563.3341495739662)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(74.80805050759821, 579.8190142802615)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(65.95143348269703, 597.2225802299109)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.51377397002193, 578.4188369969612)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(81.94477885395015, 577.0955124697047)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.42134858745247, 583.1456940295317)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(130.11278614386225, 566.3962444521889)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(117.90788180817937, 559.7258300343672)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(85.05630031652356, 585.069391791705)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.70694727281824, 476.9158541281728)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(178.04076708926752, 388.91609747323156)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(169.23783342424292, 515.4032251455802)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(239.02676019109512, 445.24196284495986)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(133.28388960886514, 542.9098475761225)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(60.34806928434001, 593.729907894337)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(128.493671445524, 568.9096716512109)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(70.2964397732137, 593.1903251047147)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t9b1cf03c92534e6995a0804370cd34ad" transform="translate(50.0,600.0)translate(0,10.0)"><line x1="10.348069284340015" y1="0" x2="281.479498044193" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(96.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(193.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(290.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tde421eb64462433bb970f5fdf136de01" transform="translate(50.0,600.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.777419770089059" y1="0" x2="211.08390252676847" y2="0" style=""></line><g><g transform="translate(0.5583174667076901,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(75.37221164447179,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(150.1861058222359,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(225.0,-6)"><text x="-5.56" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(195.0,367.0)"><text x="-40.845" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">gamma / log</text></g></g><g class="toyplot-coordinates-Cartesian" id="tf687767019274135853ee21c1b392c35"><clipPath id="td5629b7758c040b8ab59ac3175f0368e"><rect x="430.0" y="365.0" width="310.0" height="245.0"></rect></clipPath><g clip-path="url(#td5629b7758c040b8ab59ac3175f0368e)"><g class="toyplot-mark-Point" id="t0f446146c6ae4c2a8dd6f6f62fc87c57"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(690.9948502198132, 377.6070336160313)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(672.3426994577898, 425.00685785997143)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(669.5391686061396, 416.5769571645456)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(645.84004539274, 392.3963206468871)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(672.3459078132494, 398.9591908077331)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(602.4978786359309, 455.87499867161745)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(588.6003906048053, 480.0195296061439)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(631.0234680878596, 426.18075308900836)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(605.570563830812, 437.5345333241872)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.0076096484545, 444.13506227278316)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(519.6460949013281, 544.3815666787467)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(468.87899621662416, 553.8320085693961)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.4475877528856, 469.7689357399138)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.00261478506974, 489.0382579492792)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.1474266136983, 469.87221718959444)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(539.310356100817, 463.7225539757686)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(595.009923197026, 484.9285978512526)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(621.0759631991266, 426.57714688978933)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(607.7991623620136, 503.0372588988658)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(548.1294397740812, 447.87573886275743)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(637.9511093631686, 422.4055478543704)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(653.6506030627461, 389.71120333150554)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(649.2131381896837, 402.8492134232269)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(674.6958695500996, 398.7031055523451)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(624.0663624519945, 477.6677789586058)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(442.5699131421824, 545.3784659403232)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(619.483052704127, 403.05099167695636)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(497.01648289598177, 573.1345548183752)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t856b2a3645e44baea9c7d8bf7d2bacc4" transform="translate(440.0,600.0)translate(0,10.0)"><line x1="2.5699131421823984" y1="0" x2="250.9948502198132" y2="0" style=""></line><g><g transform="translate(5.196957066437442,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(100.13130471095829,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.06565235547913,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(290.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(145.0,22)"><text x="-61.00800000000001" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional mean mu</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t46c455dfe30e4400a4a781effafa9db7" transform="translate(440.0,600.0)rotate(-90.0)translate(0,-10.0)"><line x1="26.865445181624814" y1="0" x2="222.39296638396874" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(111.75653070001223,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(223.51306140002447,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(112.5,-22)"><text x="-53.352" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Sampled response</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(585.0,367.0)"><text x="-35.007" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">beta / logit</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tfea79a314fed4fa8bc4f409886888193";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t616786c98ddb434caafdb3ee909a23f8";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tca9f555a931a413da15b62ddd98d5b34","data","point",["x", "y0"],[[0.89728388421059, 0.8481653322196239, 0.8407825173554299, 0.778373274016706, 0.8481737810991369, 0.6642360627960033, 0.6276384340769324, 0.7393553166795976, 0.672327668392712, 0.644511197209094, 0.4460542724580135, 0.31236425418664976, 0.4349979286461731, 0.33112358298911804, 0.6448793910417608, 0.4978381148906841, 0.6445172897051952, 0.7131595689456451, 0.6781964571569917, 0.5210622795162394, 0.7575985591076425, 0.7989415874454046, 0.7872559726411653, 0.8543621675871594, 0.7210344828389426, 0.24308194560389265, 0.7089648003120513, 0.38646147868309244], [1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t799b44045b5448ec96e010af7834e759",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.23631433934244403}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t88fc1419e4c943a89649c12e2e1819c7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0133333333333334, "min": -0.013333333333333334}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t18ef7b705b634da1ae32805e10c0f7a2","data","point",["x", "y0"],[[8.735570628957714, 5.586111160373909, 5.28071731439414, 3.5120912000269255, 5.586477666633865, 1.9782829220055282, 1.685561807435859, 2.836640698980731, 2.0518292316437927, 1.813028123949624, 0.8052310005842667, 0.4542583134871481, 0.7699050157530483, 0.4950444873940458, 1.8159447094144736, 0.9913896885708668, 1.813076335472663, 2.486258880326759, 2.1074859871503944, 1.0879541477541799, 3.1253880188116003, 3.973678978632441, 3.700484485579953, 5.86634773006847, 2.584672436137194, 0.3211469777898625, 2.436010493136952, 0.6298895102031837], [7.0, 0.0, 2.0, 2.0, 1.0, 0.0, 0.0, 11.0, 1.0, 3.0, 1.0, 1.0, 1.0, 0.0, 5.0, 0.0, 1.0, 3.0, 0.0, 2.0, 4.0, 0.0, 1.0, 10.0, 0.0, 1.0, 2.0, 0.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te347a3575c304c3bbf43747230ec2e9f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t31032cba9d2d4a969fb898fbe572fd22",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.0, "min": -0.14666666666666667}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t51ae47ef60cb45e7aceb681bb0a74600","data","point",["x", "y0"],[[8.735570628957714, 5.586111160373909, 5.28071731439414, 3.5120912000269255, 5.586477666633865, 1.9782829220055282, 1.685561807435859, 2.836640698980731, 2.0518292316437927, 1.813028123949624, 0.8052310005842667, 0.4542583134871481, 0.7699050157530483, 0.4950444873940458, 1.8159447094144736, 0.9913896885708668, 1.813076335472663, 2.486258880326759, 2.1074859871503944, 1.0879541477541799, 3.1253880188116003, 3.973678978632441, 3.700484485579953, 5.86634773006847, 2.584672436137194, 0.3211469777898625, 2.436010493136952, 0.6298895102031837], [3.436230987207253, 3.4558807736991883, 2.27522542893212, 2.562043304951724, 1.6084749657654098, 0.6665156104939567, 0.644211242523912, 5.468964284077027, 1.7021218381605034, 1.1785645771509359, 0.9534977825261973, 1.930525518349925, 1.049145668391789, 0.11864653365636042, 1.1240075532696672, 1.194760428349917, 0.8712813940704611, 1.766807539924852, 2.1234479469579206, 0.7684289609327082, 6.550966488336395, 11.255961870389172, 4.493200537751967, 8.244442901044074, 3.022531340119551, 0.30538576833782627, 1.6324246300846095, 0.3342351041759126]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t9b1cf03c92534e6995a0804370cd34ad",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 9.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tde421eb64462433bb970f5fdf136de01",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.0, "min": -0.02985100416674373}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0f446146c6ae4c2a8dd6f6f62fc87c57","data","point",["x", "y0"],[[0.89728388421059, 0.8481653322196239, 0.8407825173554299, 0.778373274016706, 0.8481737810991369, 0.6642360627960033, 0.6276384340769324, 0.7393553166795976, 0.672327668392712, 0.644511197209094, 0.4460542724580135, 0.31236425418664976, 0.4349979286461731, 0.33112358298911804, 0.6448793910417608, 0.4978381148906841, 0.6445172897051952, 0.7131595689456451, 0.6781964571569917, 0.5210622795162394, 0.7575985591076425, 0.7989415874454046, 0.7872559726411653, 0.8543621675871594, 0.7210344828389426, 0.24308194560389265, 0.7089648003120513, 0.38646147868309244], [0.994988682052674, 0.7829213247938154, 0.8206367971810811, 0.9288212422698721, 0.8994588859058281, 0.644816908799974, 0.5367940005041826, 0.7776693040766188, 0.7268723610968133, 0.6973415188844967, 0.24883750852354947, 0.206556123125066, 0.5826552750177307, 0.4964441064682611, 0.5821931926274054, 0.6097068563717345, 0.514830772877306, 0.7758958336659949, 0.4338124156762302, 0.6806056889220609, 0.7945596155912621, 0.940834487932397, 0.8820548801124851, 0.9006046142752749, 0.5473157598716547, 0.24437736979459962, 0.8811521218912628, 0.12019630984134456]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t856b2a3645e44baea9c7d8bf7d2bacc4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.23631433934244403}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t46c455dfe30e4400a4a781effafa9db7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.006652580348825, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 225.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Larger negative-binomial alpha allows more dispersion in counts. Larger Beta phi concentrates proportions around their mean. A Gamma inverse link requires a positive linear predictor so that its inverse is a valid mean; arbitrary Gaussian latent noise can violate that requirement. Gamma/inverse simulation is supported, but the current PGLM fitter does not implement that fitting path. Beta endpoints can also occur through floating-point saturation under extreme parameters; strict endpoint handling in the fitter is discussed on [the PGLM page](pcm-pglm.md).

These distinctions matter when designing recovery studies. Before expecting a fitter to recover a simulator’s parameters, match the link, family dispersion, root normalization, predictors, and the statistical quantity that the estimator targets.

## Reproducible realizations and small simulation studies

Each trait-simulator call generates one realization. `seed` accepts an integer, a NumPy `SeedSequence`, a `Generator`, or `None`. Repeating an integer seed restarts that stream; passing the same Generator consumes it in place, so successive calls ordinarily produce different realizations. A seed is for reproducibility, not a reason to select a visually favorable dataset.

For repeated simulations, spawn independent streams from a parent `SeedSequence`. The small study below generates twelve BM tip datasets on this fixed tree and fits each one. The plot compares their estimated variance rates with the known rate of 1.0. Twelve replicates illustrate sampling variability; they do not provide a precise estimate of bias, coverage, or power. The fixed tree also leaves tree-to-tree variation unexplored.


```python
streams = np.random.SeedSequence(2026).spawn(12)
recovery = []
for replicate, stream in enumerate(streams):
    values = tree.pcm.simulate_continuous_trait(
        model="bm", params=1.0, root_state=5.0,
        tips_only=True, name="replicate", seed=stream,
    )
    fit = tree.pcm.fit_continuous_ml(values, model="BM")
    recovery.append({"replicate": replicate + 1, "sigma2": fit.sigma2,
                     "converged": fit.converged})
recovery = pd.DataFrame(recovery)
canvas = toyplot.Canvas(width=650, height=320)
axes = canvas.cartesian(xlabel="Independent realization", ylabel="Estimated diffusion variance per Myr",
                        label="Twelve BM fits; generating rate shown in salmon")
axes.plot([1, len(recovery)], [1.0, 1.0], color="salmon")
axes.scatterplot(recovery.replicate, recovery.sigma2, color="darkcyan", size=7);
```


<div class="toyplot" id="taa75b6e1a9b24106a48e69c42f952fbc" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="320.0px" viewBox="0 0 650.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6c50f7edb39a474abc6af7dd863b2b2a"><g class="toyplot-coordinates-Cartesian" id="taf347bcef031464d9fabe232eefcadae"><clipPath id="t34af611ae34f4c4e834510cd3097e2ad"><rect x="40.0" y="40.0" width="570.0" height="240.0"></rect></clipPath><g clip-path="url(#t34af611ae34f4c4e834510cd3097e2ad)"><g class="toyplot-mark-Plot" style="fill:none" id="t25de8679677b47cf9a44a8b6b4331636"><g class="toyplot-Series"><path d="M 95.56752278376139 122.2787273751477 L 596.8102734051366 122.2787273751477" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t1220b264bef54887947ae1136995e1fc"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(95.56752278376139, 156.27676165654682)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(141.13504556752278, 223.71095756880226)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(186.70256835128416, 124.58249290295593)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(232.27009113504556, 163.38560493555877)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(277.83761391880694, 149.168359535782)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(323.4051367025683, 205.22064983015537)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(368.97265948632975, 138.9749493169913)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.5401822700911, 206.3154359733789)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(460.1077050538525, 147.82959111390616)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(505.67522783761393, 61.59844302780054)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(551.2427506213752, 259.35775193724743)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(596.8102734051366, 266.73644094226984)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tc9cf2573be7344febcecad15b9870db0" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="45.56752278376139" y1="0" x2="546.8102734051366" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(182.27009113504556,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(364.5401822700911,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(546.8102734051366,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(275.0,22)"><text x="-67.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Independent realization</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tb743f29d7d1540b2b6fe8a6b3a6ff15b" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.26355905773019" y1="0" x2="208.40155697219944" y2="0" style=""></line><g><g transform="translate(3.163817874556893,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(75.4425452497046,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(147.7212726248523,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(220.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.2</text></g></g><g transform="translate(110.0,-22)"><text x="-105.02999999999999" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated diffusion variance per Myr</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-162.204" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Twelve BM fits; generating rate shown in salmon</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "taa75b6e1a9b24106a48e69c42f952fbc";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t6c50f7edb39a474abc6af7dd863b2b2a";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t25de8679677b47cf9a44a8b6b4331636","data","plot data",["x", "y0"],[[1.0, 12.0], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1220b264bef54887947ae1136995e1fc","data","point",["x", "y0"],[[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0], [0.8824064994083965, 0.6491629215218758, 0.9920316612803273, 0.8578182023493082, 0.906993270575071, 0.7131177959715765, 0.9422505675314905, 0.7093311142500609, 0.9116238460932564, 1.2098829301199465, 0.5258666362143473, 0.5003449880303495]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc9cf2573be7344febcecad15b9870db0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.07, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb743f29d7d1540b2b6fe8a6b3a6ff15b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.25, "min": 0.4890568844061969}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Validation, limitations, and comparison with R

The [simulation validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation) documents checks against independently calculated transition means, variances, and covariance matrices. These include scalar and multivariate BM/OU/EB, CTMC transition frequencies against matrix exponentials, PGLS residual covariance, and response-family moments. Tests also cover deterministic zero-variance/zero-branch cases, invalid matrices and branches, output alignment, and reproducible random streams.

The stored simulation confirmation study used 100 independently generated 128-tip datasets for its specified model paths. That record describes the implementation and fitting behavior at its recorded revision; it is not a guarantee for every parameter regime. The subsequent [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) broadens tree shapes and branch scales and reports weak identification, imperfect interval coverage, and PGLM nonconvergence explicitly. Use the provenance of each study when interpreting its results.

No direct R benchmark of these random generators is claimed here. Selected downstream calculations agree with stored ape, phytools, and geiger reference evaluations under matched conventions, as described in the linked analysis notebooks. That is different from establishing agreement for every simulator or superior statistical performance to R. Matching individual seeded draws across libraries is also not required for two generators to sample the same probability distribution.

Simulation requires finite, nonnegative branches. Zero branches represent no elapsed evolutionary change. A model may be valid for simulation but unsuitable for an ordinary Gaussian likelihood—for example, singular diffusion can generate deterministic relationships that a nonsingular fitter cannot accommodate. Keep observation identity explicit when moving between node-indexed traits and tip-name-indexed regression tables, and distinguish known simulated internal states from observations supplied to an analysis.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative models and independent contrasts.
- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models in comparative adaptation studies.
- Harmon, L. J., et al. (2010). [Early bursts of body size and shape evolution are rare in comparative data](https://doi.org/10.1111/j.1558-5646.2010.01025.x). *Evolution*, 64, 2385–2396. Early-burst hypotheses and empirical model comparisons.
- Lewis, P. O. (2001). [A likelihood approach to estimating phylogeny from discrete morphological character data](https://pubmed.ncbi.nlm.nih.gov/12116640/). *Systematic Biology*, 50, 913–925. Discrete-character Markov modeling; its phylogeny-estimation context differs from simulating on a supplied tree here.
- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. Regression with phylogenetic dependence.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.
