<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate continuous traits

Use `simulate_continuous_trait` to generate a real-valued trait under Brownian motion (BM), Ornstein–Uhlenbeck (OU), or early-burst (EB) evolution. Start with the BM example to see how shared ancestry produces resemblance, then explore attraction toward an optimum, changing rates through time, and different rates among clades. These models build on [Felsenstein (1985), Hansen (1997), and Harmon et al. (2010)](#references).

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


<div class="toyplot" id="te04728094b3d469bafc2406fbca2768c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="620.0px" viewBox="0 0 700.0 620.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8be82bc2a9cd4803a03be9a525eb4a93"><g class="toyplot-coordinates-Cartesian" id="tdcb2535c45d6487281833946f7b84e81"><clipPath id="tf137e78eb41a4f6baa80cfb589147fe5"><rect x="50.0" y="64.71798561151081" width="600.0" height="520.0"></rect></clipPath><g clip-path="url(#tf137e78eb41a4f6baa80cfb589147fe5)"></g><g class="toyplot-coordinates-Axis" id="t25b9591121a240ebb94a47996d974784" transform="translate(50.0,584.7179856115108)"><line x1="5.491141216356005" y1="0" x2="427.93758595876426" y2="0" style=""></line><g><line x1="5.491141216356005" y1="0" x2="5.491141216356005" y2="-5.0" style=""></line><line x1="75.89888200675739" y1="0" x2="75.89888200675739" y2="-5.0" style=""></line><line x1="146.30662279715875" y1="0" x2="146.30662279715875" y2="-5.0" style=""></line><line x1="216.71436358756014" y1="0" x2="216.71436358756014" y2="-5.0" style=""></line><line x1="287.12210437796153" y1="0" x2="287.12210437796153" y2="-5.0" style=""></line><line x1="357.5298451683629" y1="0" x2="357.5298451683629" y2="-5.0" style=""></line><line x1="427.93758595876426" y1="0" x2="427.93758595876426" y2="-5.0" style=""></line></g><g><g transform="translate(5.491141216356005,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(75.89888200675739,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(146.30662279715875,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(216.71436358756014,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(287.12210437796153,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(357.5298451683629,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(427.93758595876426,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta52a95cad01945c68c5402dffc0707d5"><clipPath id="tc2ce60de9f414556ba17eb30b7ddc603"><rect x="520.2775859587642" y="64.99999999999996" width="130.0" height="520.0"></rect></clipPath><g clip-path="url(#tc2ce60de9f414556ba17eb30b7ddc603)"></g><g class="toyplot-coordinates-Axis" id="tc279f449cf5549bd97d448e2a37c70be" transform="translate(520.2775859587642,585.0)"><line x1="0" y1="0" x2="130.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="35.22813287806356" y1="0" x2="35.22813287806356" y2="-5.0" style=""></line><line x1="70.45626575612712" y1="0" x2="70.45626575612712" y2="-5.0" style=""></line><line x1="105.68439863419067" y1="0" x2="105.68439863419067" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(35.22813287806356,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(70.45626575612712,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(105.68439863419067,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g></g><g transform="translate(65.0,22)"><text x="-45.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size (trait units)</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf4778483d88f463ba6c44c5ea34d4860"><clipPath id="taa799a40d645422a886a956bd2351b09"><rect x="35.0" y="35.0" width="630.0" height="550.0"></rect></clipPath><g clip-path="url(#taa799a40d645422a886a956bd2351b09)"><g class="toytree-Annotation-TipBars" id="teb6aff3df8b14bd5bc8e9d549569d704" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 520.27759 555.03597 L 576.83119 555.03597 L 576.83119 570 L 520.27759 570 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 3.21070662624</title></path><path id="TipBar-1" d="M 520.27759 536.33094 L 577.55616 536.33094 L 577.55616 551.29496 L 520.27759 551.29496 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 3.25186542323</title></path><path id="TipBar-2" d="M 520.27759 517.6259 L 612.6128 517.6259 L 612.6128 532.58993 L 520.27759 532.58993 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 5.24212934357</title></path><path id="TipBar-3" d="M 520.27759 498.92086 L 575.71675 498.92086 L 575.71675 513.88489 L 520.27759 513.88489 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 3.14743702262</title></path><path id="TipBar-4" d="M 520.27759 480.21583 L 594.02855 480.21583 L 594.02855 495.17986 L 520.27759 495.17986 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 4.18704921527</title></path><path id="TipBar-5" d="M 520.27759 461.51079 L 621.60519 461.51079 L 621.60519 476.47482 L 520.27759 476.47482 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 5.75265271085</title></path><path id="TipBar-6" d="M 520.27759 442.80576 L 581.27709 442.80576 L 581.27709 457.76978 L 520.27759 457.76978 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r6: 3.46311316332</title></path><path id="TipBar-7" d="M 520.27759 424.10072 L 614.16581 424.10072 L 614.16581 439.06475 L 520.27759 439.06475 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r7: 5.33029779361</title></path><path id="TipBar-8" d="M 520.27759 405.39568 L 650.27759 405.39568 L 650.27759 420.35971 L 520.27759 420.35971 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r8: 7.38046495112</title></path><path id="TipBar-9" d="M 520.27759 386.69065 L 614.84993 386.69065 L 614.84993 401.65468 L 520.27759 401.65468 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r9: 5.36913774102</title></path><path id="TipBar-10" d="M 520.27759 367.98561 L 596.64934 367.98561 L 596.64934 382.94964 L 520.27759 382.94964 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r10: 4.33583892894</title></path><path id="TipBar-11" d="M 520.27759 349.28058 L 600.65226 349.28058 L 600.65226 364.2446 L 520.27759 364.2446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r11: 4.56309593808</title></path><path id="TipBar-12" d="M 520.27759 330.57554 L 595.14974 330.57554 L 595.14974 345.53957 L 520.27759 345.53957 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r12: 4.25070212833</title></path><path id="TipBar-13" d="M 520.27759 311.8705 L 591.2963 311.8705 L 591.2963 326.83453 L 520.27759 326.83453 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r13: 4.03193188476</title></path><path id="TipBar-14" d="M 520.27759 293.16547 L 601.22001 293.16547 L 601.22001 308.1295 L 520.27759 308.1295 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r14: 4.59532841652</title></path><path id="TipBar-15" d="M 520.27759 274.46043 L 614.68946 274.46043 L 614.68946 289.42446 L 520.27759 289.42446 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r15: 5.36002687981</title></path><path id="TipBar-16" d="M 520.27759 255.7554 L 597.9525 255.7554 L 597.9525 270.71942 L 520.27759 270.71942 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r16: 4.40982269324</title></path><path id="TipBar-17" d="M 520.27759 237.05036 L 596.95314 237.05036 L 596.95314 252.01439 L 520.27759 252.01439 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r17: 4.35308622016</title></path><path id="TipBar-18" d="M 520.27759 218.34532 L 629.74758 218.34532 L 629.74758 233.30935 L 520.27759 233.30935 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r18: 6.2149189179</title></path><path id="TipBar-19" d="M 520.27759 199.64029 L 602.36824 199.64029 L 602.36824 214.60432 L 520.27759 214.60432 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r19: 4.66051693206</title></path><path id="TipBar-20" d="M 520.27759 180.93525 L 601.94237 180.93525 L 601.94237 195.89928 L 520.27759 195.89928 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r20: 4.63633878348</title></path><path id="TipBar-21" d="M 520.27759 162.23022 L 609.39694 162.23022 L 609.39694 177.19424 L 520.27759 177.19424 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r21: 5.05955610173</title></path><path id="TipBar-22" d="M 520.27759 143.52518 L 558.20921 143.52518 L 558.20921 158.48921 L 520.27759 158.48921 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r22: 2.15348469848</title></path><path id="TipBar-23" d="M 520.27759 124.82014 L 592.87403 124.82014 L 592.87403 139.78417 L 520.27759 139.78417 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r23: 4.12150404892</title></path><path id="TipBar-24" d="M 520.27759 106.11511 L 615.973 106.11511 L 615.973 121.07914 L 520.27759 121.07914 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r24: 5.4328975281</title></path><path id="TipBar-25" d="M 520.27759 87.410072 L 614.61736 87.410072 L 614.61736 102.3741 L 520.27759 102.3741 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r25: 5.3559338584</title></path><path id="TipBar-26" d="M 520.27759 68.705036 L 604.64791 68.705036 L 604.64791 83.669065 L 520.27759 83.669065 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r26: 4.78994022258</title></path><path id="TipBar-27" d="M 520.27759 50 L 569.9829 50 L 569.9829 64.964029 L 520.27759 64.964029 Z" style="fill:rgb(27.5%,51.0%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r27: 2.82191020914</title></path></g><g class="toytree-mark-Toytree" id="t43d8b5f82d54480d9c86c9bc9128bbe6"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 553.2 L 372.3 562.5 L 477.9 562.5" id="28,0" style=""></path><path d="M 372.3 553.2 L 372.3 543.8 L 477.9 543.8" id="28,1" style=""></path><path d="M 319.5 539.1 L 319.5 525.1 L 477.9 525.1" id="29,2" style=""></path><path d="M 266.7 522.8 L 266.7 506.4 L 477.9 506.4" id="30,3" style=""></path><path d="M 213.9 505.2 L 213.9 487.7 L 477.9 487.7" id="31,4" style=""></path><path d="M 161.1 487.1 L 161.1 469.0 L 477.9 469.0" id="32,5" style=""></path><path d="M 266.7 440.9 L 266.7 450.3 L 477.9 450.3" id="33,6" style=""></path><path d="M 266.7 440.9 L 266.7 431.6 L 477.9 431.6" id="33,7" style=""></path><path d="M 266.7 403.5 L 266.7 412.9 L 477.9 412.9" id="34,8" style=""></path><path d="M 266.7 403.5 L 266.7 394.2 L 477.9 394.2" id="34,9" style=""></path><path d="M 372.3 366.1 L 372.3 375.5 L 477.9 375.5" id="36,10" style=""></path><path d="M 372.3 366.1 L 372.3 356.8 L 477.9 356.8" id="36,11" style=""></path><path d="M 319.5 352.1 L 319.5 338.1 L 477.9 338.1" id="37,12" style=""></path><path d="M 266.7 335.7 L 266.7 319.4 L 477.9 319.4" id="38,13" style=""></path><path d="M 319.5 284.3 L 319.5 300.6 L 477.9 300.6" id="41,14" style=""></path><path d="M 372.3 267.9 L 372.3 281.9 L 477.9 281.9" id="40,15" style=""></path><path d="M 425.1 253.9 L 425.1 263.2 L 477.9 263.2" id="39,16" style=""></path><path d="M 425.1 253.9 L 425.1 244.5 L 477.9 244.5" id="39,17" style=""></path><path d="M 319.5 216.5 L 319.5 225.8 L 477.9 225.8" id="42,18" style=""></path><path d="M 319.5 216.5 L 319.5 207.1 L 477.9 207.1" id="42,19" style=""></path><path d="M 266.7 179.1 L 266.7 188.4 L 477.9 188.4" id="47,20" style=""></path><path d="M 266.7 179.1 L 266.7 169.7 L 477.9 169.7" id="47,21" style=""></path><path d="M 266.7 141.7 L 266.7 151.0 L 477.9 151.0" id="48,22" style=""></path><path d="M 266.7 141.7 L 266.7 132.3 L 477.9 132.3" id="48,23" style=""></path><path d="M 161.1 137.0 L 161.1 113.6 L 477.9 113.6" id="50,24" style=""></path><path d="M 161.1 80.9 L 161.1 94.9 L 477.9 94.9" id="52,25" style=""></path><path d="M 213.9 66.8 L 213.9 76.2 L 477.9 76.2" id="51,26" style=""></path><path d="M 213.9 66.8 L 213.9 57.5 L 477.9 57.5" id="51,27" style=""></path><path d="M 319.5 539.1 L 319.5 553.2 L 372.3 553.2" id="29,28" style=""></path><path d="M 266.7 522.8 L 266.7 539.1 L 319.5 539.1" id="30,29" style=""></path><path d="M 213.9 505.2 L 213.9 522.8 L 266.7 522.8" id="31,30" style=""></path><path d="M 161.1 487.1 L 161.1 505.2 L 213.9 505.2" id="32,31" style=""></path><path d="M 108.3 422.4 L 108.3 487.1 L 161.1 487.1" id="46,32" style=""></path><path d="M 213.9 422.2 L 213.9 440.9 L 266.7 440.9" id="35,33" style=""></path><path d="M 213.9 422.2 L 213.9 403.5 L 266.7 403.5" id="35,34" style=""></path><path d="M 161.1 357.6 L 161.1 422.2 L 213.9 422.2" id="45,35" style=""></path><path d="M 319.5 352.1 L 319.5 366.1 L 372.3 366.1" id="37,36" style=""></path><path d="M 266.7 335.7 L 266.7 352.1 L 319.5 352.1" id="38,37" style=""></path><path d="M 213.9 293.0 L 213.9 335.7 L 266.7 335.7" id="44,38" style=""></path><path d="M 372.3 267.9 L 372.3 253.9 L 425.1 253.9" id="40,39" style=""></path><path d="M 319.5 284.3 L 319.5 267.9 L 372.3 267.9" id="41,40" style=""></path><path d="M 266.7 250.4 L 266.7 284.3 L 319.5 284.3" id="43,41" style=""></path><path d="M 266.7 250.4 L 266.7 216.5 L 319.5 216.5" id="43,42" style=""></path><path d="M 213.9 293.0 L 213.9 250.4 L 266.7 250.4" id="44,43" style=""></path><path d="M 161.1 357.6 L 161.1 293.0 L 213.9 293.0" id="45,44" style=""></path><path d="M 108.3 422.4 L 108.3 357.6 L 161.1 357.6" id="46,45" style=""></path><path d="M 55.5 265.6 L 55.5 422.4 L 108.3 422.4" id="54,46" style=""></path><path d="M 213.9 160.4 L 213.9 179.1 L 266.7 179.1" id="49,47" style=""></path><path d="M 213.9 160.4 L 213.9 141.7 L 266.7 141.7" id="49,48" style=""></path><path d="M 161.1 137.0 L 161.1 160.4 L 213.9 160.4" id="50,49" style=""></path><path d="M 108.3 108.9 L 108.3 137.0 L 161.1 137.0" id="53,50" style=""></path><path d="M 161.1 80.9 L 161.1 66.8 L 213.9 66.8" id="52,51" style=""></path><path d="M 108.3 108.9 L 108.3 80.9 L 161.1 80.9" id="53,52" style=""></path><path d="M 55.5 265.6 L 55.5 108.9 L 108.3 108.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(27.0%,58.1%,76.7%)" transform="translate(477.938,562.518)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(29.4%,59.6%,77.5%)" transform="translate(477.938,543.813)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(99.0%,86.9%,79.8%)" transform="translate(477.938,525.108)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(25.0%,55.9%,75.6%)" transform="translate(477.938,506.403)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(79.3%,88.4%,93.3%)" transform="translate(477.938,487.698)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(96.1%,67.1%,54.1%)" transform="translate(477.938,468.993)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(41.9%,67.6%,81.8%)" transform="translate(477.938,450.288)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(98.9%,84.2%,75.9%)" transform="translate(477.938,431.583)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(477.938,412.878)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(98.7%,82.7%,73.9%)" transform="translate(477.938,394.173)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(84.6%,91.0%,94.6%)" transform="translate(477.938,375.468)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(91.1%,94.1%,95.8%)" transform="translate(477.938,356.763)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(82.1%,89.9%,94.2%)" transform="translate(477.938,338.058)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(71.9%,84.7%,91.3%)" transform="translate(477.938,319.353)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(92.0%,94.5%,96.0%)" transform="translate(477.938,300.647)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(98.7%,83.0%,74.4%)" transform="translate(477.938,281.942)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(86.7%,92.0%,95.0%)" transform="translate(477.938,263.237)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(85.1%,91.3%,94.7%)" transform="translate(477.938,244.532)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(86.6%,43.9%,35.0%)" transform="translate(477.938,225.827)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(93.8%,95.4%,96.3%)" transform="translate(477.938,207.122)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(477.938,188.417)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(98.2%,90.7%,86.3%)" transform="translate(477.938,169.712)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(477.938,151.007)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(76.2%,86.9%,92.5%)" transform="translate(477.938,132.302)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(98.2%,80.1%,70.6%)" transform="translate(477.938,113.597)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(98.8%,83.2%,74.6%)" transform="translate(477.938,94.8921)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(97.0%,96.4%,96.0%)" transform="translate(477.938,76.1871)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(16.7%,44.9%,70.0%)" transform="translate(477.938,57.482)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(47.1%,70.8%,83.6%)" transform="translate(372.326,553.165)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(94.8%,95.9%,96.5%)" transform="translate(319.52,539.137)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(96.9%,96.7%,96.6%)" transform="translate(266.714,522.77)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(85.8%,91.6%,94.8%)" transform="translate(213.909,505.234)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(97.2%,95.2%,94.1%)" transform="translate(161.103,487.113)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(98.4%,89.8%,84.7%)" transform="translate(266.714,440.935)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(92.2%,56.6%,44.8%)" transform="translate(266.714,403.525)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(96.4%,68.9%,56.4%)" transform="translate(213.909,422.23)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(65.6%,81.5%,89.5%)" transform="translate(372.326,366.115)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(98.1%,91.3%,87.3%)" transform="translate(319.52,352.086)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(97.2%,95.2%,94.0%)" transform="translate(266.714,335.719)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(81.8%,89.7%,94.1%)" transform="translate(425.132,253.885)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(97.2%,95.4%,94.4%)" transform="translate(372.326,267.914)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(97.3%,94.8%,93.2%)" transform="translate(319.52,284.281)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(91.5%,94.3%,95.9%)" transform="translate(319.52,216.475)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(98.3%,90.3%,85.7%)" transform="translate(266.714,250.378)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(97.5%,75.7%,65.1%)" transform="translate(213.909,293.049)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(95.6%,64.5%,50.8%)" transform="translate(161.103,357.639)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(97.6%,76.3%,65.8%)" transform="translate(108.297,422.376)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(97.2%,95.1%,93.8%)" transform="translate(266.714,179.065)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(86.8%,92.1%,95.0%)" transform="translate(266.714,141.655)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(84.6%,91.0%,94.6%)" transform="translate(213.909,160.36)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(88.9%,93.1%,95.4%)" transform="translate(161.103,136.978)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(38.3%,65.3%,80.6%)" transform="translate(213.909,66.8345)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(64.8%,81.1%,89.2%)" transform="translate(161.103,80.8633)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(84.2%,90.9%,94.5%)" transform="translate(108.297,108.921)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(97.9%,92.0%,88.5%)" transform="translate(55.4911,265.649)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(477.938,562.518)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(477.938,543.813)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(477.938,525.108)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(477.938,506.403)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(477.938,487.698)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(477.938,468.993)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(477.938,450.288)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(477.938,431.583)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(477.938,412.878)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(477.938,394.173)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(477.938,375.468)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(477.938,356.763)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(477.938,338.058)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(477.938,319.353)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(477.938,300.647)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(477.938,281.942)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(477.938,263.237)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(477.938,244.532)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(477.938,225.827)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(477.938,207.122)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(477.938,188.417)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(477.938,169.712)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(477.938,151.007)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(477.938,132.302)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(477.938,113.597)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(477.938,94.8921)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(477.938,76.1871)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(477.938,57.482)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-173.88" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BM realization: simulated node states and tip values</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8be82bc2a9cd4803a03be9a525eb4a93";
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
        })(modules["toyplot.coordinates.Axis"],"t25b9591121a240ebb94a47996d974784",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.2218998373591674, "min": -3.038995294797931}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 600.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc279f449cf5549bd97d448e2a37c70be",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.380464951121526, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 130.0, "min": 0.0}, "scale": "linear"}]);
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

The OU model adds attraction toward a trait optimum $\theta$. Its diffusion component still has variance rate $sigma^2$, while `alpha` controls how quickly the expected state approaches the optimum. The expected deviation after time $t$ is its initial deviation multiplied by $e^{-alpha t}$. A useful interpretation is the half-life $log(2)/alpha$: the time required to halve an expected deviation.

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


<div class="toyplot" id="t93d103796bff494baffd3a0e5d707edc" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="470.0px" viewBox="0 0 820.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf357b1f4f9ce45b69d1c497278e464ec"><g class="toyplot-coordinates-Cartesian" id="tb3dfc1f44a0249c4a3e39d5e0b220238"><clipPath id="t048e7dbd0cd149da8d4286bb6fd6afab"><rect x="91.99983034322153" y="50.0" width="620.0" height="365.0"></rect></clipPath><g clip-path="url(#t048e7dbd0cd149da8d4286bb6fd6afab)"></g><g class="toyplot-coordinates-Axis" id="t90c00e7576ad4da3a37163e78ec94ed9" transform="translate(91.99983034322153,415.0)rotate(-90.0)"><line x1="89.7387159744549" y1="0" x2="364.00290315583936" y2="0" style=""></line><g><line x1="89.7387159744549" y1="0" x2="89.7387159744549" y2="5.0" style=""></line><line x1="181.16011170158305" y1="0" x2="181.16011170158305" y2="5.0" style=""></line><line x1="272.5815074287112" y1="0" x2="272.5815074287112" y2="5.0" style=""></line><line x1="364.00290315583936" y1="0" x2="364.00290315583936" y2="5.0" style=""></line></g><g><g transform="translate(89.7387159744549,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(181.16011170158305,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(272.5815074287112,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(364.00290315583936,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb78fc125e1c24225bbdda127547dcd39"><clipPath id="t341a7b4d4d444ba6ab58ca735d173585"><rect x="70.0" y="40.0" width="640.0" height="385.0"></rect></clipPath><g clip-path="url(#t341a7b4d4d444ba6ab58ca735d173585)"><g class="toytree-Annotation-TipTiles" id="t9e4ebfd81ff842838860272e68531799" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 102.3271 370.26128 L 123.67256 370.26128 L 123.67256 390.26128 L 102.3271 390.26128 Z" style="fill:rgb(27.0%,58.1%,76.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 123.67256 370.26128 L 145.01802 370.26128 L 145.01802 390.26128 L 123.67256 390.26128 Z" style="fill:rgb(29.4%,59.6%,77.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 145.01802 370.26128 L 166.36348 370.26128 L 166.36348 390.26128 L 145.01802 390.26128 Z" style="fill:rgb(99.0%,86.9%,79.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 166.36348 370.26128 L 187.70894 370.26128 L 187.70894 390.26128 L 166.36348 390.26128 Z" style="fill:rgb(25.0%,55.9%,75.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 187.70894 370.26128 L 209.0544 370.26128 L 209.0544 390.26128 L 187.70894 390.26128 Z" style="fill:rgb(79.3%,88.4%,93.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.0544 370.26128 L 230.39986 370.26128 L 230.39986 390.26128 L 209.0544 390.26128 Z" style="fill:rgb(96.1%,67.1%,54.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 230.39986 370.26128 L 251.74532 370.26128 L 251.74532 390.26128 L 230.39986 390.26128 Z" style="fill:rgb(41.9%,67.6%,81.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 251.74532 370.26128 L 273.09079 370.26128 L 273.09079 390.26128 L 251.74532 390.26128 Z" style="fill:rgb(98.9%,84.2%,75.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 273.09079 370.26128 L 294.43625 370.26128 L 294.43625 390.26128 L 273.09079 390.26128 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.43625 370.26128 L 315.78171 370.26128 L 315.78171 390.26128 L 294.43625 390.26128 Z" style="fill:rgb(98.7%,82.7%,73.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 315.78171 370.26128 L 337.12717 370.26128 L 337.12717 390.26128 L 315.78171 390.26128 Z" style="fill:rgb(84.6%,91.0%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 337.12717 370.26128 L 358.47263 370.26128 L 358.47263 390.26128 L 337.12717 390.26128 Z" style="fill:rgb(91.1%,94.1%,95.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 358.47263 370.26128 L 379.81809 370.26128 L 379.81809 390.26128 L 358.47263 390.26128 Z" style="fill:rgb(82.1%,89.9%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 379.81809 370.26128 L 401.16355 370.26128 L 401.16355 390.26128 L 379.81809 390.26128 Z" style="fill:rgb(71.9%,84.7%,91.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 401.16355 370.26128 L 422.50901 370.26128 L 422.50901 390.26128 L 401.16355 390.26128 Z" style="fill:rgb(92.0%,94.5%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 422.50901 370.26128 L 443.85447 370.26128 L 443.85447 390.26128 L 422.50901 390.26128 Z" style="fill:rgb(98.7%,83.0%,74.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 443.85447 370.26128 L 465.19993 370.26128 L 465.19993 390.26128 L 443.85447 390.26128 Z" style="fill:rgb(86.7%,92.0%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 465.19993 370.26128 L 486.54539 370.26128 L 486.54539 390.26128 L 465.19993 390.26128 Z" style="fill:rgb(85.1%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 486.54539 370.26128 L 507.89085 370.26128 L 507.89085 390.26128 L 486.54539 390.26128 Z" style="fill:rgb(86.6%,43.9%,35.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 507.89085 370.26128 L 529.23631 370.26128 L 529.23631 390.26128 L 507.89085 390.26128 Z" style="fill:rgb(93.8%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 529.23631 370.26128 L 550.58177 370.26128 L 550.58177 390.26128 L 529.23631 390.26128 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 550.58177 370.26128 L 571.92724 370.26128 L 571.92724 390.26128 L 550.58177 390.26128 Z" style="fill:rgb(98.2%,90.7%,86.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 571.92724 370.26128 L 593.2727 370.26128 L 593.2727 390.26128 L 571.92724 390.26128 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 593.2727 370.26128 L 614.61816 370.26128 L 614.61816 390.26128 L 593.2727 390.26128 Z" style="fill:rgb(76.2%,86.9%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 614.61816 370.26128 L 635.96362 370.26128 L 635.96362 390.26128 L 614.61816 390.26128 Z" style="fill:rgb(98.2%,80.1%,70.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 635.96362 370.26128 L 657.30908 370.26128 L 657.30908 390.26128 L 635.96362 390.26128 Z" style="fill:rgb(98.8%,83.2%,74.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 657.30908 370.26128 L 678.65454 370.26128 L 678.65454 390.26128 L 657.30908 390.26128 Z" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 678.65454 370.26128 L 700 370.26128 L 700 390.26128 L 678.65454 390.26128 Z" style="fill:rgb(16.7%,44.9%,70.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t490e1b28b32041cc8f729f658e758e1c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 102.3271 395.26128 L 123.67256 395.26128 L 123.67256 415.26128 L 102.3271 415.26128 Z" style="fill:rgb(98.9%,83.7%,75.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 123.67256 395.26128 L 145.01802 395.26128 L 145.01802 415.26128 L 123.67256 415.26128 Z" style="fill:rgb(97.1%,95.7%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 145.01802 395.26128 L 166.36348 395.26128 L 166.36348 415.26128 L 145.01802 415.26128 Z" style="fill:rgb(94.7%,62.5%,49.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 166.36348 395.26128 L 187.70894 395.26128 L 187.70894 415.26128 L 166.36348 415.26128 Z" style="fill:rgb(98.9%,83.8%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 187.70894 395.26128 L 209.0544 395.26128 L 209.0544 415.26128 L 187.70894 415.26128 Z" style="fill:rgb(89.2%,93.2%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 209.0544 395.26128 L 230.39986 395.26128 L 230.39986 415.26128 L 209.0544 415.26128 Z" style="fill:rgb(65.6%,81.5%,89.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 230.39986 395.26128 L 251.74532 395.26128 L 251.74532 415.26128 L 230.39986 415.26128 Z" style="fill:rgb(98.0%,78.8%,69.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 251.74532 395.26128 L 273.09079 395.26128 L 273.09079 415.26128 L 251.74532 415.26128 Z" style="fill:rgb(89.2%,93.2%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 273.09079 395.26128 L 294.43625 395.26128 L 294.43625 415.26128 L 273.09079 415.26128 Z" style="fill:rgb(97.2%,95.4%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.43625 395.26128 L 315.78171 395.26128 L 315.78171 415.26128 L 294.43625 415.26128 Z" style="fill:rgb(93.0%,95.0%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 315.78171 395.26128 L 337.12717 395.26128 L 337.12717 415.26128 L 315.78171 415.26128 Z" style="fill:rgb(29.4%,59.6%,77.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 337.12717 395.26128 L 358.47263 395.26128 L 358.47263 415.26128 L 337.12717 415.26128 Z" style="fill:rgb(98.5%,81.8%,72.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 358.47263 395.26128 L 379.81809 395.26128 L 379.81809 415.26128 L 358.47263 415.26128 Z" style="fill:rgb(92.8%,58.0%,45.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 379.81809 395.26128 L 401.16355 395.26128 L 401.16355 415.26128 L 379.81809 415.26128 Z" style="fill:rgb(98.9%,87.1%,80.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 401.16355 395.26128 L 422.50901 395.26128 L 422.50901 415.26128 L 401.16355 415.26128 Z" style="fill:rgb(29.9%,59.9%,77.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 422.50901 395.26128 L 443.85447 395.26128 L 443.85447 415.26128 L 422.50901 415.26128 Z" style="fill:rgb(84.3%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 443.85447 395.26128 L 465.19993 395.26128 L 465.19993 415.26128 L 443.85447 415.26128 Z" style="fill:rgb(68.0%,82.7%,90.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 465.19993 395.26128 L 486.54539 395.26128 L 486.54539 415.26128 L 465.19993 415.26128 Z" style="fill:rgb(90.0%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 486.54539 395.26128 L 507.89085 395.26128 L 507.89085 415.26128 L 486.54539 415.26128 Z" style="fill:rgb(91.4%,54.8%,43.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 507.89085 395.26128 L 529.23631 395.26128 L 529.23631 415.26128 L 507.89085 415.26128 Z" style="fill:rgb(98.4%,81.0%,71.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 529.23631 395.26128 L 550.58177 395.26128 L 550.58177 415.26128 L 529.23631 415.26128 Z" style="fill:rgb(39.9%,66.3%,81.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 550.58177 395.26128 L 571.92724 395.26128 L 571.92724 415.26128 L 550.58177 415.26128 Z" style="fill:rgb(98.2%,90.7%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 571.92724 395.26128 L 593.2727 395.26128 L 593.2727 415.26128 L 571.92724 415.26128 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 593.2727 395.26128 L 614.61816 395.26128 L 614.61816 415.26128 L 593.2727 415.26128 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 614.61816 395.26128 L 635.96362 395.26128 L 635.96362 415.26128 L 614.61816 415.26128 Z" style="fill:rgb(65.6%,81.5%,89.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 635.96362 395.26128 L 657.30908 395.26128 L 657.30908 415.26128 L 635.96362 415.26128 Z" style="fill:rgb(98.4%,89.7%,84.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 657.30908 395.26128 L 678.65454 395.26128 L 678.65454 415.26128 L 657.30908 415.26128 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 678.65454 395.26128 L 700 395.26128 L 700 415.26128 L 678.65454 415.26128 Z" style="fill:rgb(80.0%,88.8%,93.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t4d9a54c0bee24c67ab940544e2fc27f4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 123.7 256.7 L 113.0 256.7 L 113.0 325.3" id="28,0" style=""></path><path d="M 123.7 256.7 L 134.3 256.7 L 134.3 325.3" id="28,1" style=""></path><path d="M 139.7 222.4 L 155.7 222.4 L 155.7 325.3" id="29,2" style=""></path><path d="M 158.4 188.1 L 177.0 188.1 L 177.0 325.3" id="30,3" style=""></path><path d="M 178.4 153.8 L 198.4 153.8 L 198.4 325.3" id="31,4" style=""></path><path d="M 199.0 119.6 L 219.7 119.6 L 219.7 325.3" id="32,5" style=""></path><path d="M 251.7 188.1 L 241.1 188.1 L 241.1 325.3" id="33,6" style=""></path><path d="M 251.7 188.1 L 262.4 188.1 L 262.4 325.3" id="33,7" style=""></path><path d="M 294.4 188.1 L 283.8 188.1 L 283.8 325.3" id="34,8" style=""></path><path d="M 294.4 188.1 L 305.1 188.1 L 305.1 325.3" id="34,9" style=""></path><path d="M 337.1 256.7 L 326.5 256.7 L 326.5 325.3" id="36,10" style=""></path><path d="M 337.1 256.7 L 347.8 256.7 L 347.8 325.3" id="36,11" style=""></path><path d="M 353.1 222.4 L 369.1 222.4 L 369.1 325.3" id="37,12" style=""></path><path d="M 371.8 188.1 L 390.5 188.1 L 390.5 325.3" id="38,13" style=""></path><path d="M 430.5 222.4 L 411.8 222.4 L 411.8 325.3" id="41,14" style=""></path><path d="M 449.2 256.7 L 433.2 256.7 L 433.2 325.3" id="40,15" style=""></path><path d="M 465.2 291.0 L 454.5 291.0 L 454.5 325.3" id="39,16" style=""></path><path d="M 465.2 291.0 L 475.9 291.0 L 475.9 325.3" id="39,17" style=""></path><path d="M 507.9 222.4 L 497.2 222.4 L 497.2 325.3" id="42,18" style=""></path><path d="M 507.9 222.4 L 518.6 222.4 L 518.6 325.3" id="42,19" style=""></path><path d="M 550.6 188.1 L 539.9 188.1 L 539.9 325.3" id="47,20" style=""></path><path d="M 550.6 188.1 L 561.3 188.1 L 561.3 325.3" id="47,21" style=""></path><path d="M 593.3 188.1 L 582.6 188.1 L 582.6 325.3" id="48,22" style=""></path><path d="M 593.3 188.1 L 603.9 188.1 L 603.9 325.3" id="48,23" style=""></path><path d="M 598.6 119.6 L 625.3 119.6 L 625.3 325.3" id="50,24" style=""></path><path d="M 662.6 119.6 L 646.6 119.6 L 646.6 325.3" id="52,25" style=""></path><path d="M 678.7 153.8 L 668.0 153.8 L 668.0 325.3" id="51,26" style=""></path><path d="M 678.7 153.8 L 689.3 153.8 L 689.3 325.3" id="51,27" style=""></path><path d="M 139.7 222.4 L 123.7 222.4 L 123.7 256.7" id="29,28" style=""></path><path d="M 158.4 188.1 L 139.7 188.1 L 139.7 222.4" id="30,29" style=""></path><path d="M 178.4 153.8 L 158.4 153.8 L 158.4 188.1" id="31,30" style=""></path><path d="M 199.0 119.6 L 178.4 119.6 L 178.4 153.8" id="32,31" style=""></path><path d="M 272.9 85.3 L 199.0 85.3 L 199.0 119.6" id="46,32" style=""></path><path d="M 273.1 153.8 L 251.7 153.8 L 251.7 188.1" id="35,33" style=""></path><path d="M 273.1 153.8 L 294.4 153.8 L 294.4 188.1" id="35,34" style=""></path><path d="M 346.8 119.6 L 273.1 119.6 L 273.1 153.8" id="45,35" style=""></path><path d="M 353.1 222.4 L 337.1 222.4 L 337.1 256.7" id="37,36" style=""></path><path d="M 371.8 188.1 L 353.1 188.1 L 353.1 222.4" id="38,37" style=""></path><path d="M 420.5 153.8 L 371.8 153.8 L 371.8 188.1" id="44,38" style=""></path><path d="M 449.2 256.7 L 465.2 256.7 L 465.2 291.0" id="40,39" style=""></path><path d="M 430.5 222.4 L 449.2 222.4 L 449.2 256.7" id="41,40" style=""></path><path d="M 469.2 188.1 L 430.5 188.1 L 430.5 222.4" id="43,41" style=""></path><path d="M 469.2 188.1 L 507.9 188.1 L 507.9 222.4" id="43,42" style=""></path><path d="M 420.5 153.8 L 469.2 153.8 L 469.2 188.1" id="44,43" style=""></path><path d="M 346.8 119.6 L 420.5 119.6 L 420.5 153.8" id="45,44" style=""></path><path d="M 272.9 85.3 L 346.8 85.3 L 346.8 119.6" id="46,45" style=""></path><path d="M 451.8 51.0 L 272.9 51.0 L 272.9 85.3" id="54,46" style=""></path><path d="M 571.9 153.8 L 550.6 153.8 L 550.6 188.1" id="49,47" style=""></path><path d="M 571.9 153.8 L 593.3 153.8 L 593.3 188.1" id="49,48" style=""></path><path d="M 598.6 119.6 L 571.9 119.6 L 571.9 153.8" id="50,49" style=""></path><path d="M 630.6 85.3 L 598.6 85.3 L 598.6 119.6" id="53,50" style=""></path><path d="M 662.6 119.6 L 678.7 119.6 L 678.7 153.8" id="52,51" style=""></path><path d="M 630.6 85.3 L 662.6 85.3 L 662.6 119.6" id="53,52" style=""></path><path d="M 451.8 51.0 L 630.6 51.0 L 630.6 85.3" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(113,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(134.345,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(155.691,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(177.036,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(198.382,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(219.727,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(241.073,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(262.418,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(283.764,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(305.109,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(326.454,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(347.8,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(369.145,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(390.491,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(411.836,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(433.182,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(454.527,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475.873,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(497.218,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(518.564,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(539.909,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(561.255,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(582.6,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(603.945,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(625.291,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(646.636,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(667.982,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(689.327,325.261)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="te082dd2e538b4e02a063ee72899506fc"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(112.99983034322153,325.26128402554514)"><text x="-33.0" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g></g></g><g class="toyplot-mark-Text" id="ta20055de2e2e4b19a8d6b76b90803e4b"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(112.99983034322153,325.26128402554514)"><text x="-33.0" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">OU</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-135.373" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BM and OU tip values on one color scale</text></g></g><g class="toyplot-coordinates-Numberline" id="tbafd1c4acbb548d089d02ac9fe7d8460"><clipPath id="tbec089b3c38e4bcdb1b13ff8cc040493"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#tbec089b3c38e4bcdb1b13ff8cc040493)" transform="translate(785.0,80.0)rotate(90.0)"><g class="toyplot-color-Map" id="t6434fd136a7f480e82e2128867e32dd3"><defs><linearGradient id="tcf47c4c6a42c405cacd80f99704793c2" x1="5.1161566159034475" x2="179.34883170405087" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015903"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031717"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.047619047619047616"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206353"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507935"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809523"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111116"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412703"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015875"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317457"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619047"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920637"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222224"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523817"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.25396825396825395"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.26984126984126977"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428564"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.3492063492063492"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253968"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444436"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047616"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285716"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.634920634920635"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666665"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396828"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126984"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047621"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777779"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507936"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238096"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968256"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698414"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428573"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619049"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809527"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="5.1161566159034475" y="-5.0" width="174.23267508814743" height="10" style="fill:url(#tcf47c4c6a42c405cacd80f99704793c2);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t9c99b9c63ab04db1a9153eea2b190352" transform="translate(785.0,80.0)rotate(90.0)translate(0,10.0)"><line x1="5.1161566159034475" y1="0" x2="179.34883170405087" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(66.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(133.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(200.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(100.0,22)"><text x="-30.012" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf357b1f4f9ce45b69d1c497278e464ec";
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
        })(modules["toyplot.coordinates.Axis"],"t90c00e7576ad4da3a37163e78ec94ed9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.010906602729374, "min": -0.9815942456435947}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 365.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t9c99b9c63ab04db1a9153eea2b190352",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 2.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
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


<div class="toyplot" id="t2178964a34544040835ded42f586c29f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="330.0px" viewBox="0 0 650.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0927b4ff47dd45189c5aa1f4809c15d6"><g class="toyplot-coordinates-Cartesian" id="t84ba648bc4f841af9885dfc92abf4c6a"><clipPath id="t1a707b856fd74ff0aa470da940c7d0fe"><rect x="40.0" y="40.0" width="570.0" height="250.0"></rect></clipPath><g clip-path="url(#t1a707b856fd74ff0aa470da940c7d0fe)"><g class="toyplot-mark-Plot" style="fill:none" id="t501bb4c1b1594cd785e6b63b69674e7a"><g class="toyplot-Series"><path d="M 52.96762589928058 52.923728813559336 L 58.463229416466824 58.977908120017965 L 63.95883293365308 64.81589013441992 L 69.45443645083932 70.44539535309123 L 74.95003996802558 75.87386857018353 L 80.44564348521183 81.10848872311473 L 85.94124700239809 86.15617838642504 L 91.43685051958434 91.0236129266031 L 96.9324540367706 95.71722932998975 L 102.42805755395682 100.24323471543335 L 107.92366107114309 104.60761454295492 L 113.41926458832934 108.81614052927782 L 118.91486810551558 112.87437828069116 L 124.41047162270183 116.78769465334034 L 129.9060751398881 120.56126485067799 L 135.40167865707434 124.20007926746251 L 140.8972821742606 127.70895008935443 L 146.39288569144685 131.09251765683823 L 151.88848920863308 134.35525660188586 L 157.38409272581936 137.5014817654776 L 162.87969624300558 140.53535390380574 L 168.37529976019184 143.46088519070696 L 173.87090327737812 146.28194452360114 L 179.36650679456437 149.0022626399521 L 184.8621103117506 151.62543705101834 L 190.35771382893685 154.15493679941642 L 195.85331734612308 156.59410704679055 L 201.34892086330933 158.94617349765429 L 206.84452438049559 161.21424666525468 L 212.34012789768184 163.40132598510127 L 217.83573141486812 165.5103037815986 L 223.33133493205435 167.54396909302898 L 228.8269384492406 169.50501135994332 L 234.32254196642685 171.39602398183817 L 239.8181454836131 173.21950774682216 L 245.31374900079933 174.97787413880758 L 250.8093525179856 176.6734485266009 L 256.30495603517187 178.3084732391095 L 261.8005595523581 179.88511053073134 L 267.2961630695444 181.4054454408495 L 272.7917665867306 182.87148855121265 L 278.2873701039169 184.28517864484888 L 283.7829736211031 185.64838527002797 L 289.2785771382894 186.9629112126638 L 294.7741806554757 188.23049488042636 L 300.2697841726619 189.4528126017157 L 305.7653876898481 190.63148084253888 L 311.26099120703435 191.76805834422134 L 316.7565947242207 192.86404818477948 L 322.2521982414069 193.92089976668095 L 327.74780175859314 194.94001073362094 L 333.24340527577937 195.9227288188498 L 338.73900879296565 196.87035362749617 L 344.23461231015193 197.78413835524228 L 349.73021582733816 198.665291445625 L 355.2258193445244 199.5149781881536 L 360.7214228617106 200.3343222593584 L 366.2170263788969 201.12440720880775 L 371.7126298960831 201.88627789205864 L 377.2082334132694 202.62094185243618 L 382.7038369304556 203.32937065346925 L 388.19944044764196 204.01250116374382 L 393.6950439648282 204.6712367958745 L 399.1906474820144 205.30644870123086 L 404.68625099920064 205.9189769220003 L 410.1818545163869 206.5096315021101 L 415.6774580335732 207.07919355847773 L 421.1730615507594 207.62841631400676 L 426.66866506794565 208.15802609369373 L 432.16426858513194 208.66872328516368 L 437.65987210231816 209.16118326490465 L 443.15547561950444 209.6360572914261 L 448.65107913669067 210.09397336652174 L 454.14668265387695 210.53553706577685 L 459.64228617106323 210.9613323394177 L 465.1378896882495 211.371922284562 L 470.63349320543574 211.7678498898924 L 476.12909672262197 212.14963875373692 L 481.62470023980825 212.51779377650695 L 487.1203037569945 212.87280182840766 L 492.6159072741807 213.215132393304 L 498.1115107913669 213.54523818959473 L 503.6071143085532 213.8635557689137 L 509.1027178257395 214.17050609345225 L 514.5983213429257 214.46649509266464 L 520.093924860112 214.75191420009332 L 525.5895283772982 215.02714087102424 L 531.0851318944844 215.29253908165606 L 536.5807354116708 215.54845981044423 L 542.076338928857 215.79524150225572 L 547.5719424460432 216.03321051594878 L 553.0675459632295 216.2626815559695 L 558.5631494804156 216.48395808853576 L 564.058752997602 216.6973327429588 L 569.5543565147883 216.90308769863412 L 575.0499600319745 217.10149505821218 L 580.5455635491608 217.29281720744328 L 586.0411670663469 217.4773071621719 L 591.5367705835332 217.6552089029404 L 597.0323741007194 217.8267576976432" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="ta9481719ce3443cda22e22ea10179a7d"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 252.52765161416605)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 164.56302483815423)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 174.99465269212536)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 230.77035166235245)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 228.30896641322235)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 215.86228597052923)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 223.2868800807628)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 268.7666690572297)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 226.99579557614175)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 253.82369873311617)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 154.53569254742982)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 194.17520861279948)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 161.937299639654)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 205.79079736066842)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 248.0359505381155)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 236.72130167902174)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 235.8016673692338)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 205.74194662535828)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 215.44565172226464)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 191.49040643005998)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 181.6144827189209)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 260.5771043832403)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 249.1613629595797)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 200.11903322150488)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 197.0633933505222)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 242.7297509838182)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 162.34584369002513)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(597.0323741007194, 215.31640251746614)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(461.01618705035975, 196.76846559496875)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 221.50289420987676)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 214.4811249238768)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 210.06967388889515)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 166.89615091001065)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 205.57489644285698)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 187.11610983474216)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 223.6732315369325)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(461.01618705035975, 125.05189017605838)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 123.01172680761947)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 162.7105387008009)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(529.0242805755396, 213.62146981622067)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(461.01618705035975, 277.0762711864407)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 238.88233834119484)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(393.00809352517985, 173.3205757768713)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 173.52432506641694)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 171.45424835694533)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 179.2175060126818)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(120.97571942446044, 144.78655673377904)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 195.9635760998527)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.0, 195.87988822427903)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 145.51891394691367)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 99.7075646464914)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(256.99190647482015, 197.5389544516051)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.98381294964025, 104.65150833170372)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(120.97571942446044, 104.27676180148478)"><circle r="3.0"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:0.7;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.96762589928058, 52.923728813559336)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t8fd2c81231c1495ebf36253c1ace049e" transform="translate(50.0,280.0)translate(0,10.0)"><line x1="2.9676258992805757" y1="0" x2="547.0323741007195" y2="0" style=""></line><g><g transform="translate(2.9676258992805757,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(184.32254196642688,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(365.6774580335732,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(547.0323741007195,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(275.0,22)"><text x="-81.678" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Elapsed time from root (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="te17068ab45a542df9fe2246f9a0c0e87" transform="translate(50.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.923728813559322" y1="0" x2="227.07627118644066" y2="0" style=""></line><g><g transform="translate(1.0291162871950847,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(57.5409050120065,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(114.05269373681789,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(170.5644824616293,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(227.07627118644066,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g><g transform="translate(115.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-170.387" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU: expected trajectory and simulated node values</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t2178964a34544040835ded42f586c29f";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t0927b4ff47dd45189c5aa1f4809c15d6";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t501bb4c1b1594cd785e6b63b69674e7a","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [5.0, 4.892868736894173, 4.789563176299897, 4.689946700769727, 4.593887571522789, 4.501258754225542, 4.411937750993978, 4.325806438395108, 4.242750911233464, 4.16266133191607, 4.085431785196636, 4.010960138106918, 3.939147904889964, 3.869900116756671, 3.8031251962933794, 3.7387348363544284, 3.676643883279511, 3.61677022428138, 3.559034678854995, 3.5033608940644876, 3.449675243569476, 3.397906730257195, 3.3479868923516647, 3.299849712875754, 3.253431532346379, 3.208670964587399, 3.16550881554887, 3.123888005025295, 3.083753491169346, 3.0450521977012386, 3.007732943717487, 2.9717463760062177, 2.9370449037795328, 2.9035826357366066, 2.871315319374288, 2.840200282464947, 2.810196376624166, 2.781263922893662, 2.7533646592674583, 2.7264616900919205, 2.70051943727274, 2.6755035932243363, 2.6513810754994536, 2.6281199830389577, 2.605689553983966, 2.5840601249945303, 2.56320309202106, 2.543090872476619, 2.523696868760064, 2.5049954330817865, 2.4869618335455446, 2.469572221441523, 2.452803599707377, 2.436633792515538, 2.421041415946579, 2.406005849709838, 2.391507209873915, 2.3775263225709713, 2.364044698640063, 2.351044509175966, 2.3385085619511705, 2.3264202786798487, 2.3147636730937395, 2.303523329800952, 2.292684383899731, 2.2822325013202214, 2.2721538598682374, 2.2624351309459674, 2.2530634619254393, 2.244026459151437, 2.235312171551392, 2.2269090748305667, 2.2188060562316423, 2.2109923998385423, 2.2034577724050646, 2.1961922096895807, 2.1891861032777244, 2.182430187875654, 2.17591552905707, 2.1696335114477985, 2.1635758273323056, 2.157734465667075, 2.15210170148633, 2.1466700856860714, 2.1414324351729417, 2.1363818233648715, 2.1315115710309533, 2.1268152374584277, 2.1222866119350985, 2.1179197055359187, 2.1137087432028756, 2.109648156107709, 2.105732574287361, 2.1019568195424156, 2.0983158985891386, 2.094804996456059, 2.091419470116365, 2.088154842347688, 2.085006795811154, 2.0819711673418775]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta9481719ce3443cda22e22ea10179a7d","data","point",["x", "y0"],[[3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 2.25, 1.875, 1.5, 1.125, 0.75, 1.5, 1.5, 1.125, 2.25, 1.875, 1.5, 2.625, 2.25, 1.875, 1.875, 1.5, 1.125, 0.75, 0.375, 1.5, 1.5, 1.125, 0.75, 1.125, 0.75, 0.375, 0.0], [1.4679241746780705, 3.0244954452206203, 2.839903378868434, 1.8529287983639795, 1.8964840512531773, 2.1167333253170937, 1.985351992717833, 1.1805678936348198, 1.9197211645478074, 1.4449900728172829, 3.2019333306068587, 2.500495330503953, 3.0709587630123543, 2.294952575443907, 1.5474067247336574, 1.7476242211960555, 1.76389753921588, 2.295817009863918, 2.124105844532393, 2.5480040405151216, 2.7227626870557695, 1.3254857038614465, 1.5274920760053274, 2.3953168404432446, 2.4493876801730283, 1.6413021698086, 3.0637294032700786, 2.1263929638700567, 2.4546065515308197, 2.0169203771406536, 2.14117355412277, 2.2192360457643554, 2.983209792713357, 2.2987730334878527, 2.625409068634454, 1.9785153403150746, 3.72366168210083, 3.759763235678857, 3.057275970826953, 2.1563855147960074, 1.033525969874891, 1.709383763568773, 2.8695268778414733, 2.8659214479985455, 2.9025523307963277, 2.7651782035405037, 3.374448411683569, 2.468849411530094, 2.470330303879497, 3.3614890410874465, 4.172140240317827, 2.440972425377278, 4.084655066042292, 4.091286364372696, 5.0]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8fd2c81231c1495ebf36253c1ace049e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.016363636363636, "min": -0.016363636363636365}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te17068ab45a542df9fe2246f9a0c0e87",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.051736617784241, "min": 0.9817893520906505}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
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


<div class="toyplot" id="t45da79e1ced344808cdc774e702c756c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="440.0px" viewBox="0 0 780.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t33b4bda7e9f44e1bbfe2f93bdd288fd8"><g class="toyplot-coordinates-Cartesian" id="t28cd58e5e3cd479c8707fad853febe98"><clipPath id="tae212fa765104179b03d5f102c6fead9"><rect x="41.14285714285714" y="50.0" width="680.0" height="340.0"></rect></clipPath><g clip-path="url(#tae212fa765104179b03d5f102c6fead9)"></g><g class="toyplot-coordinates-Axis" id="tdbf98ea69a764db894ff3895e882f3eb" transform="translate(41.14285714285714,390.0)rotate(-90.0)"><line x1="66.890969618148" y1="0" x2="334.5089502552267" y2="0" style=""></line><g><line x1="66.890969618148" y1="0" x2="66.890969618148" y2="5.0" style=""></line><line x1="156.0969631638409" y1="0" x2="156.0969631638409" y2="5.0" style=""></line><line x1="245.3029567095338" y1="0" x2="245.3029567095338" y2="5.0" style=""></line><line x1="334.5089502552267" y1="0" x2="334.5089502552267" y2="5.0" style=""></line></g><g><g transform="translate(66.890969618148,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(156.0969631638409,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(245.3029567095338,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(334.5089502552267,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t10ceaea1619b468bb391665ccec37cf0"><clipPath id="t13cc98b73f824ab9a892df1417aeef69"><rect x="35.0" y="35.0" width="710.0" height="370.0"></rect></clipPath><g clip-path="url(#t13cc98b73f824ab9a892df1417aeef69)"><g class="toytree-Annotation-TipTiles" id="t7a2b716e3db8465483e98d6e94299f6f" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 368.10903 L 74.285714 368.10903 L 74.285714 390.10903 L 50 390.10903 Z" style="fill:rgb(14.8%,42.5%,68.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 74.285714 368.10903 L 98.571429 368.10903 L 98.571429 390.10903 L 74.285714 390.10903 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 98.571429 368.10903 L 122.85714 368.10903 L 122.85714 390.10903 L 98.571429 390.10903 Z" style="fill:rgb(31.7%,61.1%,78.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 122.85714 368.10903 L 147.14286 368.10903 L 147.14286 390.10903 L 122.85714 390.10903 Z" style="fill:rgb(58.6%,77.9%,87.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 147.14286 368.10903 L 171.42857 368.10903 L 171.42857 390.10903 L 147.14286 390.10903 Z" style="fill:rgb(83.0%,90.3%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 171.42857 368.10903 L 195.71429 368.10903 L 195.71429 390.10903 L 171.42857 390.10903 Z" style="fill:rgb(88.2%,92.8%,95.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 195.71429 368.10903 L 220 368.10903 L 220 390.10903 L 195.71429 390.10903 Z" style="fill:rgb(98.3%,90.0%,85.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 220 368.10903 L 244.28571 368.10903 L 244.28571 390.10903 L 220 390.10903 Z" style="fill:rgb(94.4%,61.8%,48.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 244.28571 368.10903 L 268.57143 368.10903 L 268.57143 390.10903 L 244.28571 390.10903 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 268.57143 368.10903 L 292.85714 368.10903 L 292.85714 390.10903 L 268.57143 390.10903 Z" style="fill:rgb(98.5%,89.1%,83.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 292.85714 368.10903 L 317.14286 368.10903 L 317.14286 390.10903 L 292.85714 390.10903 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 317.14286 368.10903 L 341.42857 368.10903 L 341.42857 390.10903 L 317.14286 390.10903 Z" style="fill:rgb(48.1%,2.5%,13.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 341.42857 368.10903 L 365.71429 368.10903 L 365.71429 390.10903 L 341.42857 390.10903 Z" style="fill:rgb(85.3%,40.9%,32.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 365.71429 368.10903 L 390 368.10903 L 390 390.10903 L 365.71429 390.10903 Z" style="fill:rgb(97.7%,92.9%,90.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 390 368.10903 L 414.28571 368.10903 L 414.28571 390.10903 L 390 390.10903 Z" style="fill:rgb(98.1%,79.0%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 414.28571 368.10903 L 438.57143 368.10903 L 438.57143 390.10903 L 414.28571 390.10903 Z" style="fill:rgb(68.4%,9.0%,16.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 438.57143 368.10903 L 462.85714 368.10903 L 462.85714 390.10903 L 438.57143 390.10903 Z" style="fill:rgb(86.4%,43.3%,34.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 462.85714 368.10903 L 487.14286 368.10903 L 487.14286 390.10903 L 462.85714 390.10903 Z" style="fill:rgb(73.7%,17.3%,20.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 487.14286 368.10903 L 511.42857 368.10903 L 511.42857 390.10903 L 487.14286 390.10903 Z" style="fill:rgb(96.0%,66.5%,53.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 511.42857 368.10903 L 535.71429 368.10903 L 535.71429 390.10903 L 511.42857 390.10903 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 535.71429 368.10903 L 560 368.10903 L 560 390.10903 L 535.71429 390.10903 Z" style="fill:rgb(59.7%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 560 368.10903 L 584.28571 368.10903 L 584.28571 390.10903 L 560 390.10903 Z" style="fill:rgb(30.9%,60.6%,78.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 584.28571 368.10903 L 608.57143 368.10903 L 608.57143 390.10903 L 584.28571 390.10903 Z" style="fill:rgb(93.0%,58.4%,46.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 608.57143 368.10903 L 632.85714 368.10903 L 632.85714 390.10903 L 608.57143 390.10903 Z" style="fill:rgb(97.1%,73.0%,61.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.85714 368.10903 L 657.14286 368.10903 L 657.14286 390.10903 L 632.85714 390.10903 Z" style="fill:rgb(63.3%,80.3%,88.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 657.14286 368.10903 L 681.42857 368.10903 L 681.42857 390.10903 L 657.14286 390.10903 Z" style="fill:rgb(98.0%,91.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 681.42857 368.10903 L 705.71429 368.10903 L 705.71429 390.10903 L 681.42857 390.10903 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 705.71429 368.10903 L 730 368.10903 L 730 390.10903 L 705.71429 390.10903 Z" style="fill:rgb(97.0%,96.4%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t21e14e09546846a6b5824e26e6c36341"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 74.3 256.2 L 62.1 256.2 L 62.1 323.1" id="28,0" style=""></path><path d="M 74.3 256.2 L 86.4 256.2 L 86.4 323.1" id="28,1" style=""></path><path d="M 92.5 222.8 L 110.7 222.8 L 110.7 323.1" id="29,2" style=""></path><path d="M 113.8 189.3 L 135.0 189.3 L 135.0 323.1" id="30,3" style=""></path><path d="M 136.5 155.8 L 159.3 155.8 L 159.3 323.1" id="31,4" style=""></path><path d="M 160.0 122.4 L 183.6 122.4 L 183.6 323.1" id="32,5" style=""></path><path d="M 220.0 189.3 L 207.9 189.3 L 207.9 323.1" id="33,6" style=""></path><path d="M 220.0 189.3 L 232.1 189.3 L 232.1 323.1" id="33,7" style=""></path><path d="M 268.6 189.3 L 256.4 189.3 L 256.4 323.1" id="34,8" style=""></path><path d="M 268.6 189.3 L 280.7 189.3 L 280.7 323.1" id="34,9" style=""></path><path d="M 317.1 256.2 L 305.0 256.2 L 305.0 323.1" id="36,10" style=""></path><path d="M 317.1 256.2 L 329.3 256.2 L 329.3 323.1" id="36,11" style=""></path><path d="M 335.4 222.8 L 353.6 222.8 L 353.6 323.1" id="37,12" style=""></path><path d="M 356.6 189.3 L 377.9 189.3 L 377.9 323.1" id="38,13" style=""></path><path d="M 423.4 222.8 L 402.1 222.8 L 402.1 323.1" id="41,14" style=""></path><path d="M 444.6 256.2 L 426.4 256.2 L 426.4 323.1" id="40,15" style=""></path><path d="M 462.9 289.7 L 450.7 289.7 L 450.7 323.1" id="39,16" style=""></path><path d="M 462.9 289.7 L 475.0 289.7 L 475.0 323.1" id="39,17" style=""></path><path d="M 511.4 222.8 L 499.3 222.8 L 499.3 323.1" id="42,18" style=""></path><path d="M 511.4 222.8 L 523.6 222.8 L 523.6 323.1" id="42,19" style=""></path><path d="M 560.0 189.3 L 547.9 189.3 L 547.9 323.1" id="47,20" style=""></path><path d="M 560.0 189.3 L 572.1 189.3 L 572.1 323.1" id="47,21" style=""></path><path d="M 608.6 189.3 L 596.4 189.3 L 596.4 323.1" id="48,22" style=""></path><path d="M 608.6 189.3 L 620.7 189.3 L 620.7 323.1" id="48,23" style=""></path><path d="M 614.6 122.4 L 645.0 122.4 L 645.0 323.1" id="50,24" style=""></path><path d="M 687.5 122.4 L 669.3 122.4 L 669.3 323.1" id="52,25" style=""></path><path d="M 705.7 155.8 L 693.6 155.8 L 693.6 323.1" id="51,26" style=""></path><path d="M 705.7 155.8 L 717.9 155.8 L 717.9 323.1" id="51,27" style=""></path><path d="M 92.5 222.8 L 74.3 222.8 L 74.3 256.2" id="29,28" style=""></path><path d="M 113.8 189.3 L 92.5 189.3 L 92.5 222.8" id="30,29" style=""></path><path d="M 136.5 155.8 L 113.8 155.8 L 113.8 189.3" id="31,30" style=""></path><path d="M 160.0 122.4 L 136.5 122.4 L 136.5 155.8" id="32,31" style=""></path><path d="M 244.1 88.9 L 160.0 88.9 L 160.0 122.4" id="46,32" style=""></path><path d="M 244.3 155.8 L 220.0 155.8 L 220.0 189.3" id="35,33" style=""></path><path d="M 244.3 155.8 L 268.6 155.8 L 268.6 189.3" id="35,34" style=""></path><path d="M 328.1 122.4 L 244.3 122.4 L 244.3 155.8" id="45,35" style=""></path><path d="M 335.4 222.8 L 317.1 222.8 L 317.1 256.2" id="37,36" style=""></path><path d="M 356.6 189.3 L 335.4 189.3 L 335.4 222.8" id="38,37" style=""></path><path d="M 412.0 155.8 L 356.6 155.8 L 356.6 189.3" id="44,38" style=""></path><path d="M 444.6 256.2 L 462.9 256.2 L 462.9 289.7" id="40,39" style=""></path><path d="M 423.4 222.8 L 444.6 222.8 L 444.6 256.2" id="41,40" style=""></path><path d="M 467.4 189.3 L 423.4 189.3 L 423.4 222.8" id="43,41" style=""></path><path d="M 467.4 189.3 L 511.4 189.3 L 511.4 222.8" id="43,42" style=""></path><path d="M 412.0 155.8 L 467.4 155.8 L 467.4 189.3" id="44,43" style=""></path><path d="M 328.1 122.4 L 412.0 122.4 L 412.0 155.8" id="45,44" style=""></path><path d="M 244.1 88.9 L 328.1 88.9 L 328.1 122.4" id="46,45" style=""></path><path d="M 447.6 55.5 L 244.1 55.5 L 244.1 88.9" id="54,46" style=""></path><path d="M 584.3 155.8 L 560.0 155.8 L 560.0 189.3" id="49,47" style=""></path><path d="M 584.3 155.8 L 608.6 155.8 L 608.6 189.3" id="49,48" style=""></path><path d="M 614.6 122.4 L 584.3 122.4 L 584.3 155.8" id="50,49" style=""></path><path d="M 651.1 88.9 L 614.6 88.9 L 614.6 122.4" id="53,50" style=""></path><path d="M 687.5 122.4 L 705.7 122.4 L 705.7 155.8" id="52,51" style=""></path><path d="M 651.1 88.9 L 687.5 88.9 L 687.5 122.4" id="53,52" style=""></path><path d="M 447.6 55.5 L 651.1 55.5 L 651.1 88.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(14.8%,42.5%,68.7%)" transform="translate(62.1429,323.109)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(86.4286,323.109)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(31.7%,61.1%,78.3%)" transform="translate(110.714,323.109)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(58.6%,77.9%,87.4%)" transform="translate(135,323.109)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(83.0%,90.3%,94.3%)" transform="translate(159.286,323.109)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(88.2%,92.8%,95.3%)" transform="translate(183.571,323.109)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(98.3%,90.0%,85.1%)" transform="translate(207.857,323.109)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(94.4%,61.8%,48.7%)" transform="translate(232.143,323.109)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(91.5%,94.3%,95.9%)" transform="translate(256.429,323.109)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(98.5%,89.1%,83.5%)" transform="translate(280.714,323.109)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(305,323.109)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(48.1%,2.5%,13.4%)" transform="translate(329.286,323.109)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(85.3%,40.9%,32.7%)" transform="translate(353.571,323.109)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(97.7%,92.9%,90.1%)" transform="translate(377.857,323.109)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(98.1%,79.0%,69.3%)" transform="translate(402.143,323.109)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(68.4%,9.0%,16.6%)" transform="translate(426.429,323.109)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(86.4%,43.3%,34.6%)" transform="translate(450.714,323.109)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(73.7%,17.3%,20.6%)" transform="translate(475,323.109)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(96.0%,66.5%,53.3%)" transform="translate(499.286,323.109)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(523.571,323.109)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(59.7%,78.5%,87.8%)" transform="translate(547.857,323.109)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(30.9%,60.6%,78.1%)" transform="translate(572.143,323.109)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(93.0%,58.4%,46.2%)" transform="translate(596.429,323.109)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(97.1%,73.0%,61.6%)" transform="translate(620.714,323.109)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(63.3%,80.3%,88.8%)" transform="translate(645,323.109)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(98.0%,91.6%,87.8%)" transform="translate(669.286,323.109)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(97.8%,77.3%,67.1%)" transform="translate(693.571,323.109)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(97.0%,96.4%,96.2%)" transform="translate(717.857,323.109)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(9.1%,32.7%,57.3%)" transform="translate(74.2857,256.205)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(25.1%,56.1%,75.7%)" transform="translate(92.5,222.752)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(47.1%,70.8%,83.6%)" transform="translate(113.75,189.3)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(63.0%,80.2%,88.7%)" transform="translate(136.518,155.848)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(52.6%,74.3%,85.5%)" transform="translate(160.045,122.396)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(98.7%,88.5%,82.5%)" transform="translate(220,189.3)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(97.1%,95.5%,94.6%)" transform="translate(268.571,189.3)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(97.6%,93.3%,90.8%)" transform="translate(244.286,155.848)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(50.3%,3.2%,13.7%)" transform="translate(317.143,256.205)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(80.8%,31.3%,27.2%)" transform="translate(335.357,222.752)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(94.7%,62.5%,49.3%)" transform="translate(356.607,189.3)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(87.5%,46.0%,36.6%)" transform="translate(462.857,289.657)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(92.8%,58.1%,45.9%)" transform="translate(444.643,256.205)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(93.8%,60.4%,47.7%)" transform="translate(423.393,222.752)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(94.9%,62.9%,49.6%)" transform="translate(511.429,222.752)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(96.7%,71.0%,59.0%)" transform="translate(467.411,189.3)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(96.7%,70.9%,58.9%)" transform="translate(412.009,155.848)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(97.9%,92.1%,88.7%)" transform="translate(328.147,122.396)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(97.5%,94.1%,92.1%)" transform="translate(244.096,88.9433)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(79.7%,88.7%,93.5%)" transform="translate(560,189.3)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(90.3%,52.2%,41.4%)" transform="translate(608.571,189.3)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(95.7%,96.3%,96.7%)" transform="translate(584.286,155.848)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(97.5%,93.8%,91.6%)" transform="translate(614.643,122.396)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(97.9%,91.9%,88.3%)" transform="translate(705.714,155.848)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(96.9%,71.8%,60.0%)" transform="translate(687.5,122.396)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(98.2%,90.4%,85.8%)" transform="translate(651.071,88.9433)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(55.2%,76.0%,86.4%)" transform="translate(447.584,55.491)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(62.1429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(86.4286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(110.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(135,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(159.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(183.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(207.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(232.143,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(256.429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(280.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(305,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(329.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(353.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(377.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(402.143,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(426.429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(450.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(499.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(523.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(547.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(572.143,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(596.429,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(620.714,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(645,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(669.286,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(693.571,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(717.857,323.109)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-84.021" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">An early-burst realization</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t33b4bda7e9f44e1bbfe2f93bdd288fd8";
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
        })(modules["toyplot.coordinates.Axis"],"tdbf98ea69a764db894ff3895e882f3eb",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.061554717643055, "min": -0.7498483785608561}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
canvas = toyplot.Canvas(width=650, height=320)
axes = canvas.cartesian(xlabel="Elapsed time from root (Myr)",
                        ylabel="Diffusion variance per Myr", label="The specified EB rate declines through time")
axes.plot(time_grid, np.exp(-0.8 * time_grid), color="darkcyan");
```


<div class="toyplot" id="t842347d5c3bb4d7f8ddfc234ddd74b25" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="320.0px" viewBox="0 0 650.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te4954802c3fd483b913fd1ddfe88cf04"><g class="toyplot-coordinates-Cartesian" id="t2f65e1310c8b4c8896320aea39736dde"><clipPath id="t9083dd45702b47be89659982d5f66efa"><rect x="40.0" y="40.0" width="570.0" height="240.0"></rect></clipPath><g clip-path="url(#t9083dd45702b47be89659982d5f66efa)"><g class="toyplot-mark-Plot" style="fill:none" id="t7452417a9250408cb321d50788b9b135"><g class="toyplot-Series"><path d="M 50.0 50.0 L 55.55555555555556 55.26920611361506 L 61.111111111111114 60.412209804194845 L 66.66666666666667 65.43203373800759 L 72.22222222222223 70.33162818563255 L 77.77777777777777 75.11387275590451 L 83.33333333333334 79.78157808832881 L 88.88888888888889 84.33748750496147 L 94.44444444444446 88.78427862272505 L 100.0 93.12456492710822 L 105.55555555555554 97.36089730817369 L 111.11111111111111 101.49576555977728 L 116.66666666666667 105.53159984287933 L 122.22222222222223 109.47077211380835 L 127.77777777777777 113.31559751831665 L 133.33333333333331 117.06833575224668 L 138.8888888888889 120.73119238960842 L 144.44444444444446 124.30632017884798 L 150.0 127.79582030806932 L 155.55555555555554 131.20174363995267 L 161.11111111111111 134.5260919170957 L 166.66666666666669 137.77081893848555 L 172.22222222222223 140.937831707793 L 177.77777777777777 144.02899155416443 L 183.33333333333334 147.0461152261692 L 188.8888888888889 149.99097595954643 L 194.44444444444443 152.86530451937796 L 200.00000000000003 155.67079021730038 L 205.55555555555554 158.40908190435388 L 211.11111111111111 161.08178894005164 L 216.66666666666666 163.69048213823845 L 222.22222222222223 166.23669469029596 L 227.7777777777778 168.721923066236 L 233.33333333333334 171.14762789421124 L 238.88888888888889 173.51523481896203 L 244.44444444444446 175.8261353397013 L 249.99999999999997 178.0816876279322 L 255.55555555555557 180.28321732567804 L 261.11111111111114 182.43201832459354 L 266.6666666666667 184.52935352641617 L 272.22222222222223 186.57645558520363 L 277.77777777777777 188.57452763179404 L 283.33333333333337 190.52474398091468 L 288.88888888888886 192.42825082135505 L 294.44444444444446 194.28616688960926 L 300.0 196.0995841273843 L 305.55555555555554 197.8695683233601 L 311.11111111111114 199.59715973957938 L 316.6666666666667 201.28337372283428 L 322.22222222222223 202.9292013014099 L 327.7777777777778 204.53560976753562 L 333.3333333333333 206.10354324588553 L 338.88888888888886 207.6339232484634 L 344.4444444444444 209.12764921619694 L 350.00000000000006 210.5855990475612 L 355.5555555555556 212.0086296145401 L 361.1111111111111 213.39757726623094 L 366.6666666666667 214.75325832038638 L 372.22222222222223 216.07646954318426 L 377.77777777777777 217.3679886175059 L 383.3333333333333 218.62857459999904 L 388.8888888888889 219.85896836719363 L 394.44444444444446 221.05989305093252 L 400.0 222.2320544633734 L 405.5555555555556 223.3761415118117 L 411.1111111111111 224.49282660356755 L 416.6666666666667 225.58276604117583 L 422.22222222222223 226.64660040811086 L 427.77777777777777 227.68495494527255 L 433.33333333333326 228.6984399184556 L 438.8888888888889 229.68765097701703 L 444.4444444444444 230.6531695039538 L 449.99999999999994 231.5955629575953 L 455.5555555555556 232.51538520511252 L 461.11111111111114 233.41317684803855 L 466.66666666666674 234.2894655399934 L 472.22222222222223 235.14476629679857 L 477.77777777777777 235.97958179916395 L 483.33333333333337 236.7944026881257 L 488.8888888888889 237.58970785340736 L 494.4444444444444 238.36596471487502 L 500.0 239.1236294972509 L 505.5555555555556 239.86314749824786 L 511.1111111111111 240.58495335028124 L 516.6666666666667 241.28947127591292 L 522.2222222222222 241.9771153371769 L 527.7777777777777 242.64828967893362 L 533.3333333333333 243.3033887663954 L 538.8888888888889 243.9427976169632 L 544.4444444444446 244.56689202651046 L 550.0 245.17603879024747 L 555.5555555555555 245.77059591829553 L 561.1111111111112 246.3509128460981 L 566.6666666666666 246.91733063979245 L 572.2222222222223 247.47018219666228 L 577.7777777777777 248.00979244078948 L 583.3333333333334 248.53647851401973 L 588.8888888888889 249.0505499623544 L 594.4444444444445 249.55230891787824 L 600.0 250.04205027632923" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t2aeca6a28f1f4545915b8d2e4e3de898" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="550.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(183.33333333333331,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(366.66666666666663,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(550.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(275.0,22)"><text x="-81.678" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Elapsed time from root (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="ta511de1937db466f89fecd45d390618d" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="19.957949723670744" y1="0" x2="220.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(110.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(220.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(110.0,-22)"><text x="-75.354" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Diffusion variance per Myr</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-145.87300000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">The specified EB rate declines through time</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t842347d5c3bb4d7f8ddfc234ddd74b25";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "te4954802c3fd483b913fd1ddfe88cf04";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7452417a9250408cb321d50788b9b135","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [1.0, 0.9760490631199316, 0.9526717736172962, 0.9298543920999655, 0.9075835082471247, 0.8858460329277068, 0.8646291905075963, 0.8439205113410843, 0.8237078244421588, 0.8039792503313262, 0.7847231940537559, 0.7659283383646487, 0.7475836370778213, 0.7296783085735984, 0.712201829462197, 0.6951439283988787, 0.6784945800472344, 0.6622439991870546, 0.6463826349633213, 0.6309011652729425, 0.6157904912859287, 0.601041732097793, 0.5866462195100317, 0.5725954929356162, 0.5588812944265036, 0.5454955638202434, 0.5324304340028275, 0.5196782262849983, 0.5072314458893005, 0.4950827775452199, 0.4832250811898254, 0.47165138777138194, 0.4603548951534729, 0.44932896411722156, 0.4385671144592635, 0.4280630211831759, 0.4178105107821263, 0.40780355761055437, 0.3980362803427566, 0.3885029385162901, 0.3791979291581653, 0.37011578349184543, 0.36125116372311517, 0.35259885990293155, 0.3441537868654123, 0.33591098123916235, 0.3278655985301813, 0.32001291027463913, 0.3123483012598442, 0.30486726681177306, 0.2975654101475653, 0.29043843979142936, 0.2834821670524392, 0.2766925035627412, 0.2700654588747219, 0.2635971381157267, 0.2572837396989503, 0.2511215530891528, 0.24510695662188972, 0.23923641537497317, 0.23350647909091332, 0.22791378014911987, 0.22245503158667052, 0.21712702516648455, 0.21192662949176502, 0.20685078816560212, 0.20189651799465538, 0.1970609072358598, 0.19234111388512473, 0.18773436400702, 0.1832379501044681, 0.1788492295274829, 0.17456562292002129, 0.17038461270403396, 0.16630374159982475, 0.16232061118184815, 0.15843288046909754, 0.15463826454925478, 0.15093453323579226, 0.14731950975723923, 0.14379106947784095, 0.14034713864885964, 0.1369856931897826, 0.1337047574987217, 0.13050240329130494, 0.1273767484673777, 0.12432595600484717, 0.12134823288002095, 0.11844182901380365, 0.11560503624313422, 0.11283618731705687, 0.11013365491683844, 0.10749585069955404, 0.10492122436457975, 0.10240826274244423, 0.09995548890550246, 0.09756146129991038, 0.09522477289838902, 0.09294405037328084, 0.09071795328941247]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2aeca6a28f1f4545915b8d2e4e3de898",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta511de1937db466f89fecd45d390618d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


To analyze this trait, use [continuous BM/OU/EB fitting](pcm-fit-continuous.md). Set fitting bounds that include the simulated parameter. A fit restricted to negative `r` cannot recover an accelerating simulation with positive `r`. Branch units matter too: expressing the same history in years requires the diffusion rate and `r` to be converted from their per-Myr values.

### A smaller extension: different rates on different edges

Time-dependent EB rates and **regime-specific** rates are different assumptions. A regime model can assign a faster BM rate to one clade even if all branches occur at similar times. Supply a dictionary of parameters and a `regime` feature or Series. Regimes are keyed by the **child node**: the label stored on a node applies to the branch entering that node. Every non-root edge needs a regime whose parameters are supplied.

Below, one root-descendant clade has rate 2.0 and the other edges have rate 0.2. Edge colors identify the specified regime; tip tiles show the resulting trait. This simulator also accepts regime dictionaries for OU/EB, with their corresponding parameter tuples and, for OU, optional regime optima. Use [supplied-regime continuous fitting](pcm-fit-continuous-regime.md) to compare separate BM diffusion rates or OU optima under a supplied branch history. That fitter currently supports common OU diffusion and attraction with separate or shared optima; regime-specific EB fitting remains outside its scope. A global BM fit would be a deliberate simplification.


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


<div class="toyplot" id="tffc6670013b9485695c12dc6c753320c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="440.0px" viewBox="0 0 780.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6a87d3744ef446fcb0c96625c4ec1bfa"><g class="toyplot-coordinates-Cartesian" id="taa4e43073c884d19886d031d508d0ffe"><clipPath id="t1807042855914bde89ac919aaa569731"><rect x="41.14285714285714" y="50.0" width="680.0" height="340.0"></rect></clipPath><g clip-path="url(#t1807042855914bde89ac919aaa569731)"></g><g class="toyplot-coordinates-Axis" id="t78d440d2a34c41fb8b4f118d3a056591" transform="translate(41.14285714285714,390.0)rotate(-90.0)"><line x1="66.57051282051277" y1="0" x2="339.0064102564103" y2="0" style=""></line><g><line x1="66.57051282051277" y1="0" x2="66.57051282051277" y2="5.0" style=""></line><line x1="157.3824786324786" y1="0" x2="157.3824786324786" y2="5.0" style=""></line><line x1="248.19444444444443" y1="0" x2="248.19444444444443" y2="5.0" style=""></line><line x1="339.0064102564103" y1="0" x2="339.0064102564103" y2="5.0" style=""></line></g><g><g transform="translate(66.57051282051277,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(157.3824786324786,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(248.19444444444443,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(339.0064102564103,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2ab0f4d53a264c609e63cd483100b7b1"><clipPath id="t0cfe0f6b481b4c0dac8d4944a4e1e261"><rect x="35.0" y="35.0" width="710.0" height="370.0"></rect></clipPath><g clip-path="url(#t0cfe0f6b481b4c0dac8d4944a4e1e261)"><g class="toytree-Annotation-TipTiles" id="t19af2b2e45234fb7a122d89158dfa2b0" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 50 368.42949 L 74.285714 368.42949 L 74.285714 390.42949 L 50 390.42949 Z" style="fill:rgb(46.3%,70.3%,83.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 74.285714 368.42949 L 98.571429 368.42949 L 98.571429 390.42949 L 74.285714 390.42949 Z" style="fill:rgb(23.0%,53.4%,74.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 98.571429 368.42949 L 122.85714 368.42949 L 122.85714 390.42949 L 98.571429 390.42949 Z" style="fill:rgb(84.7%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 122.85714 368.42949 L 147.14286 368.42949 L 147.14286 390.42949 L 122.85714 390.42949 Z" style="fill:rgb(50.9%,73.3%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 147.14286 368.42949 L 171.42857 368.42949 L 171.42857 390.42949 L 147.14286 390.42949 Z" style="fill:rgb(94.8%,62.6%,49.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 171.42857 368.42949 L 195.71429 368.42949 L 195.71429 390.42949 L 171.42857 390.42949 Z" style="fill:rgb(90.3%,52.2%,41.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 195.71429 368.42949 L 220 368.42949 L 220 390.42949 L 195.71429 390.42949 Z" style="fill:rgb(90.3%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 220 368.42949 L 244.28571 368.42949 L 244.28571 390.42949 L 220 390.42949 Z" style="fill:rgb(70.4%,84.0%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 244.28571 368.42949 L 268.57143 368.42949 L 268.57143 390.42949 L 244.28571 390.42949 Z" style="fill:rgb(70.4%,83.9%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 268.57143 368.42949 L 292.85714 368.42949 L 292.85714 390.42949 L 268.57143 390.42949 Z" style="fill:rgb(97.3%,74.3%,63.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 292.85714 368.42949 L 317.14286 368.42949 L 317.14286 390.42949 L 292.85714 390.42949 Z" style="fill:rgb(69.1%,83.3%,90.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 317.14286 368.42949 L 341.42857 368.42949 L 341.42857 390.42949 L 317.14286 390.42949 Z" style="fill:rgb(95.0%,96.0%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 341.42857 368.42949 L 365.71429 368.42949 L 365.71429 390.42949 L 341.42857 390.42949 Z" style="fill:rgb(85.8%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 365.71429 368.42949 L 390 368.42949 L 390 390.42949 L 365.71429 390.42949 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 390 368.42949 L 414.28571 368.42949 L 414.28571 390.42949 L 390 390.42949 Z" style="fill:rgb(69.5%,83.5%,90.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 414.28571 368.42949 L 438.57143 368.42949 L 438.57143 390.42949 L 414.28571 390.42949 Z" style="fill:rgb(58.1%,5.7%,15.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 438.57143 368.42949 L 462.85714 368.42949 L 462.85714 390.42949 L 438.57143 390.42949 Z" style="fill:rgb(82.4%,34.5%,28.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 462.85714 368.42949 L 487.14286 368.42949 L 487.14286 390.42949 L 462.85714 390.42949 Z" style="fill:rgb(77.3%,24.5%,24.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 487.14286 368.42949 L 511.42857 368.42949 L 511.42857 390.42949 L 487.14286 390.42949 Z" style="fill:rgb(76.9%,23.5%,23.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 511.42857 368.42949 L 535.71429 368.42949 L 535.71429 390.42949 L 511.42857 390.42949 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 535.71429 368.42949 L 560 368.42949 L 560 390.42949 L 535.71429 390.42949 Z" style="fill:rgb(97.7%,93.2%,90.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 560 368.42949 L 584.28571 368.42949 L 584.28571 390.42949 L 560 390.42949 Z" style="fill:rgb(93.2%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 584.28571 368.42949 L 608.57143 368.42949 L 608.57143 390.42949 L 584.28571 390.42949 Z" style="fill:rgb(91.9%,94.5%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 608.57143 368.42949 L 632.85714 368.42949 L 632.85714 390.42949 L 608.57143 390.42949 Z" style="fill:rgb(92.9%,95.0%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 632.85714 368.42949 L 657.14286 368.42949 L 657.14286 390.42949 L 632.85714 390.42949 Z" style="fill:rgb(97.4%,94.1%,92.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 657.14286 368.42949 L 681.42857 368.42949 L 681.42857 390.42949 L 657.14286 390.42949 Z" style="fill:rgb(98.7%,88.3%,82.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 681.42857 368.42949 L 705.71429 368.42949 L 705.71429 390.42949 L 681.42857 390.42949 Z" style="fill:rgb(97.1%,95.7%,94.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 705.71429 368.42949 L 730 368.42949 L 730 390.42949 L 705.71429 390.42949 Z" style="fill:rgb(89.3%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t5d70b790245948d7a2d16069589fe51e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 74.3 255.3 L 62.1 255.3 L 62.1 323.4" id="28,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 74.3 255.3 L 86.4 255.3 L 86.4 323.4" id="28,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 92.5 221.3 L 110.7 221.3 L 110.7 323.4" id="29,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 113.8 187.2 L 135.0 187.2 L 135.0 323.4" id="30,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 136.5 153.2 L 159.3 153.2 L 159.3 323.4" id="31,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.0 119.1 L 183.6 119.1 L 183.6 323.4" id="32,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 220.0 187.2 L 207.9 187.2 L 207.9 323.4" id="33,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 220.0 187.2 L 232.1 187.2 L 232.1 323.4" id="33,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 268.6 187.2 L 256.4 187.2 L 256.4 323.4" id="34,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 268.6 187.2 L 280.7 187.2 L 280.7 323.4" id="34,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 317.1 255.3 L 305.0 255.3 L 305.0 323.4" id="36,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 317.1 255.3 L 329.3 255.3 L 329.3 323.4" id="36,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 335.4 221.3 L 353.6 221.3 L 353.6 323.4" id="37,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 356.6 187.2 L 377.9 187.2 L 377.9 323.4" id="38,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 423.4 221.3 L 402.1 221.3 L 402.1 323.4" id="41,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 444.6 255.3 L 426.4 255.3 L 426.4 323.4" id="40,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 462.9 289.4 L 450.7 289.4 L 450.7 323.4" id="39,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 462.9 289.4 L 475.0 289.4 L 475.0 323.4" id="39,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 511.4 221.3 L 499.3 221.3 L 499.3 323.4" id="42,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 511.4 221.3 L 523.6 221.3 L 523.6 323.4" id="42,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 560.0 187.2 L 547.9 187.2 L 547.9 323.4" id="47,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 560.0 187.2 L 572.1 187.2 L 572.1 323.4" id="47,21" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 608.6 187.2 L 596.4 187.2 L 596.4 323.4" id="48,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 608.6 187.2 L 620.7 187.2 L 620.7 323.4" id="48,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 614.6 119.1 L 645.0 119.1 L 645.0 323.4" id="50,24" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 687.5 119.1 L 669.3 119.1 L 669.3 323.4" id="52,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 705.7 153.2 L 693.6 153.2 L 693.6 323.4" id="51,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 705.7 153.2 L 717.9 153.2 L 717.9 323.4" id="51,27" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 92.5 221.3 L 74.3 221.3 L 74.3 255.3" id="29,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 113.8 187.2 L 92.5 187.2 L 92.5 221.3" id="30,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 136.5 153.2 L 113.8 153.2 L 113.8 187.2" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 160.0 119.1 L 136.5 119.1 L 136.5 153.2" id="32,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.1 85.0 L 160.0 85.0 L 160.0 119.1" id="46,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.3 153.2 L 220.0 153.2 L 220.0 187.2" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.3 153.2 L 268.6 153.2 L 268.6 187.2" id="35,34" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 328.1 119.1 L 244.3 119.1 L 244.3 153.2" id="45,35" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 335.4 221.3 L 317.1 221.3 L 317.1 255.3" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 356.6 187.2 L 335.4 187.2 L 335.4 221.3" id="38,37" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 412.0 153.2 L 356.6 153.2 L 356.6 187.2" id="44,38" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 444.6 255.3 L 462.9 255.3 L 462.9 289.4" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 423.4 221.3 L 444.6 221.3 L 444.6 255.3" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 467.4 187.2 L 423.4 187.2 L 423.4 221.3" id="43,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 467.4 187.2 L 511.4 187.2 L 511.4 221.3" id="43,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 412.0 153.2 L 467.4 153.2 L 467.4 187.2" id="44,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 328.1 119.1 L 412.0 119.1 L 412.0 153.2" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 244.1 85.0 L 328.1 85.0 L 328.1 119.1" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 447.6 51.0 L 244.1 51.0 L 244.1 85.0" id="54,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 584.3 153.2 L 560.0 153.2 L 560.0 187.2" id="49,47" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 584.3 153.2 L 608.6 153.2 L 608.6 187.2" id="49,48" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 614.6 119.1 L 584.3 119.1 L 584.3 153.2" id="50,49" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 651.1 85.0 L 614.6 85.0 L 614.6 119.1" id="53,50" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 687.5 119.1 L 705.7 119.1 L 705.7 153.2" id="52,51" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 651.1 85.0 L 687.5 85.0 L 687.5 119.1" id="53,52" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 447.6 51.0 L 651.1 51.0 L 651.1 85.0" id="54,53" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(62.1429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(86.4286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(110.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(135,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(159.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(183.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(207.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(232.143,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(256.429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(280.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(305,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(329.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(353.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(377.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(402.143,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(426.429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(450.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(475,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(499.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(523.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(547.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(572.143,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(596.429,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(620.714,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(645,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(669.286,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(693.571,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(717.857,323.429)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-153.671" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fast clade in salmon; slow edges in dark cyan</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6a87d3744ef446fcb0c96625c4ec1bfa";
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
        })(modules["toyplot.coordinates.Axis"],"t78d440d2a34c41fb8b4f118d3a056591",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0109411764705882, "min": -0.7330588235294111}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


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


<div class="toyplot" id="t4fa1bb4710bf4e10842f76a318e41992" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="320.0px" viewBox="0 0 650.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf8e585f8e1c54e47b80ed2cab813bb3e"><g class="toyplot-coordinates-Cartesian" id="tcd58f88ee60d4dd5818d1052878730f9"><clipPath id="tc16a6de606ce46c28f4a8ad5472324d2"><rect x="40.0" y="40.0" width="570.0" height="240.0"></rect></clipPath><g clip-path="url(#tc16a6de606ce46c28f4a8ad5472324d2)"><g class="toyplot-mark-Plot" style="fill:none" id="tb5f2b932908449c388b49a6bc671b86e"><g class="toyplot-Series"><path d="M 95.56752278376139 122.2787273751477 L 596.8102734051366 122.2787273751477" style="stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t2dff533595b745189845f9e8bb66d9c5"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(95.56752278376139, 156.27676165654682)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(141.13504556752278, 223.71095756880226)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(186.70256835128416, 124.58249290295593)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(232.27009113504556, 163.38560493555877)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(277.83761391880694, 149.168359535782)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(323.4051367025683, 205.22064983015537)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(368.97265948632975, 138.9749493169913)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.5401822700911, 206.3154359733789)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(460.1077050538525, 147.82959111390616)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(505.67522783761393, 61.59844302780054)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(551.2427506213752, 259.35775193724743)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(596.8102734051366, 266.73644094226984)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t440b30b41d6e4260876b2a1b50e25463" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="45.56752278376139" y1="0" x2="546.8102734051366" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(182.27009113504556,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(364.5401822700911,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g><g transform="translate(546.8102734051366,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">12</text></g></g><g transform="translate(275.0,22)"><text x="-67.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Independent realization</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t5cea1dc55c0f428aa07f74238cc1d96a" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.26355905773019" y1="0" x2="208.40155697219944" y2="0" style=""></line><g><g transform="translate(3.163817874556893,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(75.4425452497046,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(147.7212726248523,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(220.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.2</text></g></g><g transform="translate(110.0,-22)"><text x="-105.02999999999999" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated diffusion variance per Myr</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-162.204" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Twelve BM fits; generating rate shown in salmon</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t4fa1bb4710bf4e10842f76a318e41992";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tf8e585f8e1c54e47b80ed2cab813bb3e";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb5f2b932908449c388b49a6bc671b86e","data","plot data",["x", "y0"],[[1.0, 12.0], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2dff533595b745189845f9e8bb66d9c5","data","point",["x", "y0"],[[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0], [0.8824064994083965, 0.6491629215218758, 0.9920316612803273, 0.8578182023493082, 0.906993270575071, 0.7131177959715765, 0.9422505675314905, 0.7093311142500609, 0.9116238460932564, 1.2098829301199465, 0.5258666362143473, 0.5003449880303495]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t440b30b41d6e4260876b2a1b50e25463",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 12.07, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t5cea1dc55c0f428aa07f74238cc1d96a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.25, "min": 0.4890568844061969}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Validation, limitations, and comparison with R

The [simulation validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation) checks scalar BM/OU/EB transition means, variances, and tip covariances against independent analytic calculations. It also covers zero branches, zero diffusion, regime assignments, invalid inputs, and reproducible random streams. The recorded confirmation study used 100 independent 128-tip datasets for its specified model paths; this is broader evidence than the twelve-realization illustration above, but remains tied to the recorded revision and simulation design.

The [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) examines additional tree shapes and branch scales and reports boundary fits, weak identification, and interval coverage. Regime-specific simulation and an OU optimum different from the root do not match the current single-regime, root-equals-optimum OU fitting model. The [supplied-regime fitter](pcm-fit-continuous-regime.md) supports a known root distinct from OU optima and its documented BM/OU sharing structures. A simulation-to-fit experiment must respect those distinctions.

No direct R benchmark of this random generator is claimed. Selected downstream PIC, signal, and continuous-likelihood calculations agree with stored ape, phytools, and geiger references under matched conventions, as detailed on the [continuous fitting](pcm-fit-continuous.md), [PIC](pcm-pic.md), and [signal](phylogenetic_signal.md) pages. This does not establish superior recovery to R or agreement between unmatched optimization procedures.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative models and independent contrasts.
- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models in comparative adaptation studies.
- Harmon, L. J., et al. (2010). [Early bursts of body size and shape evolution are rare in comparative data](https://doi.org/10.1111/j.1558-5646.2010.01025.x). *Evolution*, 64, 2385–2396. Early-burst hypotheses and empirical model comparisons.
