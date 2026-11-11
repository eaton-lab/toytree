<div class="nb-md-page-hook" aria-hidden="true"></div>

# Calibrations and fit results

A calibration supplies an age or age interval for a known ancestor. It gives evolutionary-distance branches a time scale and can constrain otherwise uncertain internal ages. This page explains how to specify those constraints and how to decide whether a returned fit is numerically usable.

The fitted tree contains time lengths, while its rates express input-distance units per time unit. Numerical diagnostics assess the fitting procedure; they cannot determine whether a supplied calibration is correct.


```python
import toytree
import pandas as pd
```


```python
# Keep model warnings visible.
toytree.set_log_level("WARNING")
```

## Example data

The left-hand tree shows when the simulated lineages diverged. Multiplying each branch's duration by a varying evolutionary rate produces the distance tree on the right—the kind of tree we might infer from sequence data, even though the underlying divergence times followed the tree on the left. Our goal is to use a rate model and calibration information to estimate those otherwise unknown times. Simulating both trees lets us compare the estimates with the generating history.

The generating root age is 4 time units. We simulate independent lognormal branch rates with a mean of 2 distance units per time unit and `sigma=0.25`, using `seed=17` for reproducibility. This is the shared dataset introduced in [Make trees ultrametric](make-ultrametric.md#example-data).


```python
# Create a known time tree with named internal nodes.
truth = toytree.tree(
    "(((a:1,b:1)AB:1,(c:1,d:1)CD:1)LEFT:2,"
    "((e:1,f:1)EF:2,(g:2,h:2)GH:1)RIGHT:1)ROOT;"
)

# Convert known times to evolutionary distances with varying rates.
observed = toytree.rtree.simulate_branch_rates(
    truth, model="uncorrelated_lognormal",
    mean_rate=2, sigma=0.25, seed=17,
)

# Compare elapsed times with the distances produced by varying rates.
toytree.mtree([truth, observed]).draw(
    shape=(1, 2), layout="r", ts="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Generating times", "Variable-rate distances"],
    scale_bar=True,
);
```


<div class="toyplot" id="t1a0acc695fa34b06a3b2a3a9553606c3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3dc30ba720114cafb338d39866407497"><g class="toyplot-coordinates-Cartesian" id="tcbdeaad2d6ed458584fcbd855a4aafa9"><clipPath id="td5071c84e1e649dd820285ed5355be5a"><rect x="30.0" y="65.05950790373237" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#td5071c84e1e649dd820285ed5355be5a)"></g><g class="toyplot-coordinates-Axis" id="ta32d0f59c9474cbabf268504d124aa00" transform="translate(30.0,295.05950790373237)"><line x1="17.199765409524712" y1="0" x2="232.5211069689722" y2="0" style=""></line><g><line x1="17.199765409524712" y1="0" x2="17.199765409524712" y2="-5.0" style=""></line><line x1="71.03010079938659" y1="0" x2="71.03010079938659" y2="-5.0" style=""></line><line x1="124.86043618924845" y1="0" x2="124.86043618924845" y2="-5.0" style=""></line><line x1="178.6907715791103" y1="0" x2="178.6907715791103" y2="-5.0" style=""></line><line x1="232.5211069689722" y1="0" x2="232.5211069689722" y2="-5.0" style=""></line></g><g><g transform="translate(17.199765409524712,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(71.03010079938659,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(124.86043618924845,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(178.6907715791103,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.5211069689722,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7ea99180ca2342248b7b46045735752b"><clipPath id="t7844365047a1441d806e70676609ccf4"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t7844365047a1441d806e70676609ccf4)"><g class="toytree-mark-Toytree" id="t4f415c4e1083448791b123aadc67d5a0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 208.7 255.5 L 208.7 270.6 L 262.5 270.6" id="8,0" style=""></path><path d="M 208.7 255.5 L 208.7 240.4 L 262.5 240.4" id="8,1" style=""></path><path d="M 208.7 195.2 L 208.7 210.2 L 262.5 210.2" id="9,2" style=""></path><path d="M 208.7 195.2 L 208.7 180.1 L 262.5 180.1" id="9,3" style=""></path><path d="M 208.7 134.8 L 208.7 149.9 L 262.5 149.9" id="11,4" style=""></path><path d="M 208.7 134.8 L 208.7 119.8 L 262.5 119.8" id="11,5" style=""></path><path d="M 154.9 74.5 L 154.9 89.6 L 262.5 89.6" id="12,6" style=""></path><path d="M 154.9 74.5 L 154.9 59.4 L 262.5 59.4" id="12,7" style=""></path><path d="M 154.9 225.3 L 154.9 255.5 L 208.7 255.5" id="10,8" style=""></path><path d="M 154.9 225.3 L 154.9 195.2 L 208.7 195.2" id="10,9" style=""></path><path d="M 47.2 165.0 L 47.2 225.3 L 154.9 225.3" id="14,10" style=""></path><path d="M 101.0 104.7 L 101.0 134.8 L 208.7 134.8" id="13,11" style=""></path><path d="M 101.0 104.7 L 101.0 74.5 L 154.9 74.5" id="13,12" style=""></path><path d="M 47.2 165.0 L 47.2 104.7 L 101.0 104.7" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-8" transform="translate(208.691,255.48)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-9" transform="translate(208.691,195.16)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-10" transform="translate(154.86,225.32)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-11" transform="translate(208.691,134.84)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-12" transform="translate(154.86,74.5204)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-13" transform="translate(101.03,104.68)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-14" transform="translate(47.1998,165)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(208.691,255.48)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(208.691,195.16)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(154.86,225.32)"><text x="-11.0025" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">LEFT</text></g><g class="toytree-NodeLabel" transform="translate(208.691,134.84)"><text x="-5.751" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">EF</text></g><g class="toytree-NodeLabel" transform="translate(154.86,74.5204)"><text x="-6.75" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">GH</text></g><g class="toytree-NodeLabel" transform="translate(101.03,104.68)"><text x="-13.9995" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">RIGHT</text></g><g class="toytree-NodeLabel" transform="translate(47.1998,165)"><text x="-13.0005" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ROOT</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.521,270.56)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.521,240.4)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.521,210.24)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.521,180.08)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.521,149.92)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.521,119.76)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.521,89.6004)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.521,59.4405)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-57.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating times</text></g></g><g class="toyplot-coordinates-Cartesian" id="t456246458b10484c80c603f5268b3f01"><clipPath id="tc4c0077b0dce44de9d065e4da9ee0742"><rect x="320.0" y="65.05950790373237" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tc4c0077b0dce44de9d065e4da9ee0742)"></g><g class="toyplot-coordinates-Axis" id="t2903da5be7754f308b08a4b9e9b0f92a" transform="translate(320.0,295.05950790373237)"><line x1="17.20420834770611" y1="0" x2="232.7957916522939" y2="0" style=""></line><g><line x1="37.18056925321669" y1="0" x2="37.18056925321669" y2="-5.0" style=""></line><line x1="102.38564338624242" y1="0" x2="102.38564338624242" y2="-5.0" style=""></line><line x1="167.59071751926817" y1="0" x2="167.59071751926817" y2="-5.0" style=""></line><line x1="232.7957916522939" y1="0" x2="232.7957916522939" y2="-5.0" style=""></line></g><g><g transform="translate(37.18056925321669,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g><g transform="translate(102.38564338624242,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(167.59071751926817,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(232.7957916522939,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf0abc02ee0fa4c9faf64fbbcf1f0c435"><clipPath id="ta631d3ee5b0a427dbb79d6ef0cd872fb"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#ta631d3ee5b0a427dbb79d6ef0cd872fb)"><g class="toytree-mark-Toytree" id="td6d70e2e385d45bab379f0d88462cda4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 424.8 255.5 L 424.8 270.6 L 480.2 270.6" id="8,0" style=""></path><path d="M 424.8 255.5 L 424.8 240.4 L 470.6 240.4" id="8,1" style=""></path><path d="M 426.5 195.2 L 426.5 210.2 L 463.3 210.2" id="9,2" style=""></path><path d="M 426.5 195.2 L 426.5 180.1 L 457.2 180.1" id="9,3" style=""></path><path d="M 510.5 134.8 L 510.5 149.9 L 536.7 149.9" id="11,4" style=""></path><path d="M 510.5 134.8 L 510.5 119.8 L 552.8 119.8" id="11,5" style=""></path><path d="M 429.7 74.5 L 429.7 89.6 L 498.5 89.6" id="12,6" style=""></path><path d="M 429.7 74.5 L 429.7 59.4 L 497.4 59.4" id="12,7" style=""></path><path d="M 384.9 225.3 L 384.9 255.5 L 424.8 255.5" id="10,8" style=""></path><path d="M 384.9 225.3 L 384.9 195.2 L 426.5 195.2" id="10,9" style=""></path><path d="M 337.2 165.0 L 337.2 225.3 L 384.9 225.3" id="14,10" style=""></path><path d="M 404.3 104.7 L 404.3 134.8 L 510.5 134.8" id="13,11" style=""></path><path d="M 404.3 104.7 L 404.3 74.5 L 429.7 74.5" id="13,12" style=""></path><path d="M 337.2 165.0 L 337.2 104.7 L 404.3 104.7" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-8" transform="translate(424.755,255.48)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-9" transform="translate(426.487,195.16)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-10" transform="translate(384.897,225.32)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-11" transform="translate(510.466,134.84)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-12" transform="translate(429.657,74.5204)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-13" transform="translate(404.274,104.68)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-14" transform="translate(337.204,165)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(424.755,255.48)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(426.487,195.16)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(384.897,225.32)"><text x="-11.0025" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">LEFT</text></g><g class="toytree-NodeLabel" transform="translate(510.466,134.84)"><text x="-5.751" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">EF</text></g><g class="toytree-NodeLabel" transform="translate(429.657,74.5204)"><text x="-6.75" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">GH</text></g><g class="toytree-NodeLabel" transform="translate(404.274,104.68)"><text x="-13.9995" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">RIGHT</text></g><g class="toytree-NodeLabel" transform="translate(337.204,165)"><text x="-13.0005" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ROOT</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(480.241,270.56)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(470.607,240.4)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(463.299,210.24)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(457.233,180.08)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(536.703,149.92)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.796,119.76)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(498.466,89.6004)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(497.415,59.4405)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-76.643" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Variable-rate distances</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t3dc30ba720114cafb338d39866407497";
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
        })(modules["toyplot.coordinates.Axis"],"ta32d0f59c9474cbabf268504d124aa00",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3247034019839997, "min": -4.31951808}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2903da5be7754f308b08a4b9e9b0f92a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.7915430774271135, "min": -10.710629260724286}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The topology is unchanged, but varying rates alter branch proportions and the alignment of tip endpoints. The left ruler measures elapsed time; the right ruler measures evolutionary distance, so the panels have independent scales. Although all simulated tips are sampled at the same time, they accumulate different amounts of evolutionary change. A rate model and limited calibrations can help recover the underlying times, but do not guarantee exact recovery.

## Calibrations

Supply a dictionary mapping internal nodes to ages. A number fixes a node's age; a pair `(minimum, maximum)` allows it to vary within that interval. A key can be a node name, index, or Node object, but must select exactly one internal node. If an ancestor has no name, find it with `observed.get_mrca_node("a", "b")` and use that Node as the key. See [node queries](core-query.md) for selection details.

Here, `ROOT` is fixed to 4, and the ancestor `AB` must lie between 0.8 and 1.2. Bounds must be compatible with ancestry: a descendant cannot be older than its ancestor.


```python
# Fix the root and bound the age of the ancestor shared by a and b.
calibrations = {"ROOT": 4, "AB": (0.8, 1.2)}
fit = observed.mod.edges_make_ultrametric(
    method="uncorrelated_lognormal", lam=2,
    calibrations=calibrations, full=True, seed=12,
)

# Check the candidate before reading its calibrated ages.
if not fit["fit_usable"]:
    raise RuntimeError(fit["failure_reasons"])
print("Root age:", fit["tree"].treenode.height)
print("AB age:", fit["tree"].get_nodes("AB")[0].height)
```

    Root age: 4.0
    AB age: 1.199999999992


The root is exactly 4, and `AB` reaches the upper bound of about 1.2. Its root-only estimate was about 1.31 in the [overview example](make-ultrametric.md#edges_make_ultrametric), so the added bound actively limits this fit. Reaching that bound does not provide independent evidence that 1.2 is the true age.

These are hard constraints, not prior distributions or confidence intervals. All tips are treated as contemporaneous at age zero; tip-age calibrations and heterochronous sampling are not supported.

### See the effect of a calibration

Hold the input, rate model, and penalty fixed, and compare the root-only fit with the fit that also constrains `AB`. The node labels identify where the extra calibration acts. Both trees are already ultrametric; the question is how the added age information changes internal times.


```python
# Fit the same model with only the root calibration.
root_only = observed.mod.edges_make_ultrametric(
    method="uncorrelated_lognormal", lam=2,
    calibrations={"ROOT": 4}, full=True, seed=12,
)

# Confirm that the comparison fit is usable.
if not root_only["fit_usable"]:
    raise RuntimeError(root_only["failure_reasons"])

# Keep node names visible to locate the calibrated ancestor.
toytree.mtree([root_only["tree"], fit["tree"]]).draw(
    shape=(1, 2), layout="r", ts="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Root fixed at 4", "Also bound AB"],
    scale_bar=True,
);
```


<div class="toyplot" id="te3c54058082740239cb7996aeb09e655" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t01c7b0f23fa94ff88297794644d472f6"><g class="toyplot-coordinates-Cartesian" id="t2ab20b7d61d34e088316fa0126569faa"><clipPath id="t7f3ce54eaa4e42caacfa46c302b4cd6d"><rect x="30.0" y="65.05950790373237" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t7f3ce54eaa4e42caacfa46c302b4cd6d)"></g><g class="toyplot-coordinates-Axis" id="tb2fc26824f144a2ab6d86c27f528b6bf" transform="translate(30.0,295.05950790373237)"><line x1="17.199765409524712" y1="0" x2="232.5211069689722" y2="0" style=""></line><g><line x1="17.199765409524712" y1="0" x2="17.199765409524712" y2="-5.0" style=""></line><line x1="71.03010079938659" y1="0" x2="71.03010079938659" y2="-5.0" style=""></line><line x1="124.86043618924845" y1="0" x2="124.86043618924845" y2="-5.0" style=""></line><line x1="178.6907715791103" y1="0" x2="178.6907715791103" y2="-5.0" style=""></line><line x1="232.5211069689722" y1="0" x2="232.5211069689722" y2="-5.0" style=""></line></g><g><g transform="translate(17.199765409524712,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(71.03010079938659,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(124.86043618924845,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(178.6907715791103,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.5211069689722,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td6c471cb33f84b9e8d7fef88d09b6e16"><clipPath id="t6f82c690b7404b0a996c9c91bc4c4543"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t6f82c690b7404b0a996c9c91bc4c4543)"><g class="toytree-mark-Toytree" id="t147ca3e0976d42f590a02c206a806cbf"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 192.1 255.5 L 192.1 270.6 L 262.5 270.6" id="8,0" style=""></path><path d="M 192.1 255.5 L 192.1 240.4 L 262.5 240.4" id="8,1" style=""></path><path d="M 210.6 195.2 L 210.6 210.2 L 262.5 210.2" id="9,2" style=""></path><path d="M 210.6 195.2 L 210.6 180.1 L 262.5 180.1" id="9,3" style=""></path><path d="M 221.8 134.8 L 221.8 149.9 L 262.5 149.9" id="11,4" style=""></path><path d="M 221.8 134.8 L 221.8 119.8 L 262.5 119.8" id="11,5" style=""></path><path d="M 160.5 74.5 L 160.5 89.6 L 262.5 89.6" id="12,6" style=""></path><path d="M 160.5 74.5 L 160.5 59.4 L 262.5 59.4" id="12,7" style=""></path><path d="M 136.2 225.3 L 136.2 255.5 L 192.1 255.5" id="10,8" style=""></path><path d="M 136.2 225.3 L 136.2 195.2 L 210.6 195.2" id="10,9" style=""></path><path d="M 47.2 165.0 L 47.2 225.3 L 136.2 225.3" id="14,10" style=""></path><path d="M 121.1 104.7 L 121.1 134.8 L 221.8 134.8" id="13,11" style=""></path><path d="M 121.1 104.7 L 121.1 74.5 L 160.5 74.5" id="13,12" style=""></path><path d="M 47.2 165.0 L 47.2 104.7 L 121.1 104.7" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-8" transform="translate(192.072,255.48)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-9" transform="translate(210.614,195.16)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-10" transform="translate(136.242,225.32)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-11" transform="translate(221.788,134.84)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-12" transform="translate(160.489,74.5204)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-13" transform="translate(121.119,104.68)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-14" transform="translate(47.1998,165)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(192.072,255.48)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(210.614,195.16)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(136.242,225.32)"><text x="-11.0025" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">LEFT</text></g><g class="toytree-NodeLabel" transform="translate(221.788,134.84)"><text x="-5.751" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">EF</text></g><g class="toytree-NodeLabel" transform="translate(160.489,74.5204)"><text x="-6.75" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">GH</text></g><g class="toytree-NodeLabel" transform="translate(121.119,104.68)"><text x="-13.9995" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">RIGHT</text></g><g class="toytree-NodeLabel" transform="translate(47.1998,165)"><text x="-13.0005" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ROOT</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.521,270.56)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.521,240.4)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.521,210.24)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.521,180.08)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.521,149.92)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.521,119.76)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.521,89.6004)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.521,59.4405)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-48.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root fixed at 4</text></g></g><g class="toyplot-coordinates-Cartesian" id="tf2351e7aecf0454c849a05c9ce59ee13"><clipPath id="t78d04111b5d64abda384d990c7ccdc40"><rect x="320.0" y="65.05950790373237" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t78d04111b5d64abda384d990c7ccdc40)"></g><g class="toyplot-coordinates-Axis" id="t7b6eb6fa644b4289a580138c82ca1bbc" transform="translate(320.0,295.05950790373237)"><line x1="17.199765409524705" y1="0" x2="232.52110696897208" y2="0" style=""></line><g><line x1="17.199765409524705" y1="0" x2="17.199765409524705" y2="-5.0" style=""></line><line x1="71.03010079938656" y1="0" x2="71.03010079938656" y2="-5.0" style=""></line><line x1="124.8604361892484" y1="0" x2="124.8604361892484" y2="-5.0" style=""></line><line x1="178.69077157911022" y1="0" x2="178.69077157911022" y2="-5.0" style=""></line><line x1="232.52110696897208" y1="0" x2="232.52110696897208" y2="-5.0" style=""></line></g><g><g transform="translate(17.199765409524705,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(71.03010079938656,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(124.8604361892484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(178.69077157911022,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.52110696897208,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tce8e13e0fe044a62803bb3cdcebda217"><clipPath id="te00c7ec11d5c4f7a8e62dacbc0fc206c"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#te00c7ec11d5c4f7a8e62dacbc0fc206c)"><g class="toytree-mark-Toytree" id="tfd6f3a35cd7a417286e282e6fb3bc81d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 487.9 255.5 L 487.9 270.6 L 552.5 270.6" id="8,0" style=""></path><path d="M 487.9 255.5 L 487.9 240.4 L 552.5 240.4" id="8,1" style=""></path><path d="M 501.8 195.2 L 501.8 210.2 L 552.5 210.2" id="9,2" style=""></path><path d="M 501.8 195.2 L 501.8 180.1 L 552.5 180.1" id="9,3" style=""></path><path d="M 512.1 134.8 L 512.1 149.9 L 552.5 149.9" id="11,4" style=""></path><path d="M 512.1 134.8 L 512.1 119.8 L 552.5 119.8" id="11,5" style=""></path><path d="M 451.0 74.5 L 451.0 89.6 L 552.5 89.6" id="12,6" style=""></path><path d="M 451.0 74.5 L 451.0 59.4 L 552.5 59.4" id="12,7" style=""></path><path d="M 430.1 225.3 L 430.1 255.5 L 487.9 255.5" id="10,8" style=""></path><path d="M 430.1 225.3 L 430.1 195.2 L 501.8 195.2" id="10,9" style=""></path><path d="M 337.2 165.0 L 337.2 225.3 L 430.1 225.3" id="14,10" style=""></path><path d="M 411.7 104.7 L 411.7 134.8 L 512.1 134.8" id="13,11" style=""></path><path d="M 411.7 104.7 L 411.7 74.5 L 451.0 74.5" id="13,12" style=""></path><path d="M 337.2 165.0 L 337.2 104.7 L 411.7 104.7" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-8" transform="translate(487.925,255.48)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-9" transform="translate(501.772,195.16)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-10" transform="translate(430.138,225.32)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-11" transform="translate(512.137,134.84)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-12" transform="translate(451.048,74.5204)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-13" transform="translate(411.73,104.68)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-14" transform="translate(337.2,165)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(487.925,255.48)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(501.772,195.16)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(430.138,225.32)"><text x="-11.0025" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">LEFT</text></g><g class="toytree-NodeLabel" transform="translate(512.137,134.84)"><text x="-5.751" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">EF</text></g><g class="toytree-NodeLabel" transform="translate(451.048,74.5204)"><text x="-6.75" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">GH</text></g><g class="toytree-NodeLabel" transform="translate(411.73,104.68)"><text x="-13.9995" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">RIGHT</text></g><g class="toytree-NodeLabel" transform="translate(337.2,165)"><text x="-13.0005" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ROOT</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.521,270.56)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.521,240.4)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.521,210.24)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.521,180.08)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.521,149.92)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.521,119.76)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.521,89.6004)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.521,59.4405)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-50.554" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Also bound AB</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t01c7b0f23fa94ff88297794644d472f6";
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
        })(modules["toyplot.coordinates.Axis"],"tb2fc26824f144a2ab6d86c27f528b6bf",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3247034019839997, "min": -4.31951808}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7b6eb6fa644b4289a580138c82ca1bbc",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3247034019840008, "min": -4.31951808}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Compare the calibrated ancestor and two neighboring ancestral nodes.
calibration_effect = pd.DataFrame({
    "Root only": [root_only["tree"].get_nodes(name)[0].height
                  for name in ["AB", "CD", "LEFT"]],
    "Root + AB bound": [fit["tree"].get_nodes(name)[0].height
                        for name in ["AB", "CD", "LEFT"]],
}, index=["AB", "CD", "LEFT"])
calibration_effect.round(3)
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
      <th>Root only</th>
      <th>Root + AB bound</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AB</th>
      <td>1.309</td>
      <td>1.200</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>0.964</td>
      <td>0.943</td>
    </tr>
    <tr>
      <th>LEFT</th>
      <td>2.346</td>
      <td>2.273</td>
    </tr>
  </tbody>
</table>
</div>



The added calibration pulls `AB` to the upper end of its allowed interval. The table also shows how other fitted ages respond: their bounds were not changed, but their rates and times are fitted jointly with those of `AB`. This is why adding a calibration is different from manually setting one height after fitting.

An age constraint is input information, so agreement at that node is not an independent test of the fit. If you have age evidence for other ancestors, reserve some of it for comparison rather than using every age as a calibration.

## Fit results

With `full=True`, `fit["tree"]` is the candidate time tree and the other entries describe its parameters and numerical status. Check `fit_usable` first, then use the detailed diagnostics to understand the result.


```python
# Inspect a small set of diagnostics.
pd.Series({key: fit[key] for key in [
    "fit_usable", "converged", "stability_assessed",
    "solution_stable", "converged_starts", "failure_reasons",
]})
```




    fit_usable            True
    converged             True
    stability_assessed    True
    solution_stable       True
    converged_starts         4
    failure_reasons         []
    dtype: object



Here, the fit is usable, four starts converged, and the stability check found compatible solutions. Multiple starts run the optimizer from different initial values; agreement is reassuring about numerical optimization, but it is not a confidence interval for the ages.

| Diagnostic | How to read it |
|---|---|
| `fit_usable` | Whether the candidate passes the required numerical checks |
| `converged` | Whether the selected solution meets convergence checks |
| `stability_assessed` | Whether comparisons among starts could be made |
| `solution_stable` | Whether those comparisons support a consistent solution |
| `converged_starts` | How many starts reached convergence |
| `failure_reasons` | Why a candidate was judged unusable, if applicable |

An unassessed stability result is not the same as an unstable result. A mixture can also be usable even if two fitted categories coincide; the [discrete-rate tutorial](mod-discrete.md#read-the-mixture) shows that case.

With the default `full=False`, the return value is the fitted ToyTree, and an unusable fit raises an error. `full=True` retains the candidate and diagnostics for inspection even on failure. In-place calls update the input only for usable fits; other calls leave it unchanged.

## Relative time

Without an externally meaningful age, the data do not establish an absolute time unit. ToyTree fixes the uncalibrated root to 1, allowing you to describe ages as fractions of the tree's height.


```python
# Fit relative times without an age calibration.
relative = observed.mod.edges_make_ultrametric(
    method="clock", full=True, seed=12,
)

# Stop before interpreting ages if the numerical fit is unusable.
if not relative["fit_usable"]:
    raise RuntimeError(relative["failure_reasons"])
print("Relative root age:", relative["tree"].treenode.height)
```

    Relative root age: 1.0


The root height of 1 is the reference scale chosen for this fit, not an estimated age of one year. With calibration ages in millions of years, returned branches instead measure millions of years and rates measure input-distance units per million years. For a root-only calibration, changing its units rescales times and rates in opposite directions; it does not add new dating information.

## Sensitivity

Alternative calibrations or rate assumptions can produce different dates even when every fit is usable. Comparing scientifically plausible alternatives is an optional sensitivity analysis, rather than a required follow-up to every fit. The [uncorrelated](mod-uncorrelated.md#penalty-sensitivity) and [correlated](mod-correlated.md#smoothing-strength) examples illustrate changes in supplied penalty strengths.

## CLI workflows and input safeguards

The [CLI time-tree workflow](cli-analysis.md#align-tips-or-fit-a-time-tree) shows
rooting before dating, internal-node calibration selectors, report files,
drawing, and final Newick export. `make-ultrametric --stats` writes a concise
summary to stderr, while `--report fit.json` saves settings and diagnostics.
A completed unusable fit still saves its requested report but never publishes
a tree. These replace the old CLI `--full` and fitting `--json` modes; Python
`full=True` retains its existing candidate-and-diagnostics contract.

Fitting requires at least two contemporaneous tips and retains the current root
position. The input root stem is preserved but excluded from estimation; it is
not an inferred duration. Optimization counts must be integers: iteration and
function limits, starts, and workers are positive; refinement rounds and seeds
are nonnegative. Python `full` and `inplace` require Boolean values. Strict-clock
`max_refine` remains accepted for Python API compatibility but is unused by the
profiled solver; the CLI rejects it. Invalid calibrations and controls fail before
fitting. Unusable in-place fits leave the input tree unchanged.


## Validation

Our test suite checks calibration selection, compatible age bounds, time units, and the distinction between usable and failed fits. It also checks that a failed in-place fit does not overwrite the original tree. These tests verify how constraints and diagnostics are handled, not the reliability of an external age assignment. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README.md) for the study design and limitations. These checks do not automatically account for errors in topology, calibrations, or estimated input branch lengths.

## References

[Sanderson (2002)](https://doi.org/10.1093/oxfordjournals.molbev.a003974) develops penalized-likelihood dating. [Paradis (2013)](https://doi.org/10.1016/j.ympev.2013.02.008) describes the chronos models. ToyTree's specific objectives and the comparisons actually performed are documented in the [validation report](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood).

For another presentation of calibrated time trees, see Revell's [phytools chronos tutorial](https://blog.phytools.org/2024/07/obtaining-time-calibrated-ultrametric.html). The examples here use ToyTree's own simulated data and fitting objectives.
