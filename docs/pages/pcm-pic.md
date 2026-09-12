<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic independent contrasts

Closely related species often resemble one another, so treating every tip value as an independent evolutionary observation can be misleading. **Phylogenetic independent contrasts (PIC)** transform tip traits into standardized differences across the tree. Under Brownian motion with correctly specified branch variances, these differences provide independent information about evolutionary change. This is the classic construction of [Felsenstein (1985)](#references).

PIC is useful for inspecting a BM trait, estimating its diffusion scale, or relating evolutionary changes in two continuous traits. The tree and its branch lengths are part of the model: a contrast across long branches is allowed more raw change than one across short branches. This notebook begins with a simulated trait and then works through a small sister-pair calculation so the returned columns have a concrete meaning.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=5, suppress=True)
```


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=50)
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, tips_only=True, name='X', seed=51)
tree.set_node_data('X', y, inplace=True)
trait_map = toyplot.color.brewer.map('BlueRed', domain_min=y.min(), domain_max=y.max())
# Reserve space to the right for the trait color scale.
canvas = toyplot.Canvas(width=820, height=420)
axes = canvas.cartesian(bounds=(50, 700, 50, 365))
_, axes, mark = tree.draw(axes=axes, width=820, height=420, layout='d', tip_labels_style={'font-size': 10},
    node_colors=('X', trait_map), node_sizes=11, node_mask=(True, False, False),
    scale_bar=True, label='Observed continuous trait before calculating contrasts')
canvas.color_scale(trait_map, x1=785, y1=80, x2=785, y2=280, label='X');
```


<div class="toyplot" id="tad2171daf86f45318afe94b94aff6d7e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="420.0px" viewBox="0 0 820.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5bf9e5dd4ed94241bedd5b6806ac2668"><g class="toyplot-coordinates-Cartesian" id="tb1bc0ddd9e904539a74f17af7bd654a2"><clipPath id="t571353f6a637454cada46eaf5bea7665"><rect x="34.99682257362272" y="50.0" width="650.0" height="315.0"></rect></clipPath><g clip-path="url(#t571353f6a637454cada46eaf5bea7665)"></g><g class="toyplot-coordinates-Axis" id="ta548940efeef411e9c93521a6065a877" transform="translate(34.99682257362272,365.0)rotate(-90.0)"><line x1="29.100758954634397" y1="0" x2="308.0830114539069" y2="0" style=""></line><g><line x1="29.100758954634397" y1="0" x2="29.100758954634397" y2="5.0" style=""></line><line x1="98.84632207945253" y1="0" x2="98.84632207945253" y2="5.0" style=""></line><line x1="168.59188520427068" y1="0" x2="168.59188520427068" y2="5.0" style=""></line><line x1="238.3374483290888" y1="0" x2="238.3374483290888" y2="5.0" style=""></line><line x1="308.0830114539069" y1="0" x2="308.0830114539069" y2="5.0" style=""></line></g><g><g transform="translate(29.100758954634397,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(98.84632207945253,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(168.59188520427068,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(238.3374483290888,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(308.0830114539069,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t925c889bda8e4fbfb2364c4c27761e16"><clipPath id="tefe9046567b44a7f99a9d5147ceed857"><rect x="40.0" y="40.0" width="670.0" height="335.0"></rect></clipPath><g clip-path="url(#tefe9046567b44a7f99a9d5147ceed857)"><g class="toytree-mark-Toytree" id="teab3201e0cff42dc95773fba479c2e27"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 96.7 96.8 L 57.0 96.8 L 57.0 335.9" id="27,0" style=""></path><path d="M 105.4 176.5 L 84.6 176.5 L 84.6 335.9" id="25,1" style=""></path><path d="M 126.1 216.3 L 112.3 216.3 L 112.3 335.9" id="24,2" style=""></path><path d="M 126.1 216.3 L 140.0 216.3 L 140.0 335.9" id="24,3" style=""></path><path d="M 136.5 136.6 L 167.6 136.6 L 167.6 335.9" id="26,4" style=""></path><path d="M 209.1 176.5 L 195.3 176.5 L 195.3 335.9" id="28,5" style=""></path><path d="M 209.1 176.5 L 222.9 176.5 L 222.9 335.9" id="28,6" style=""></path><path d="M 264.4 296.0 L 250.6 296.0 L 250.6 335.9" id="29,7" style=""></path><path d="M 264.4 296.0 L 278.2 296.0 L 278.2 335.9" id="29,8" style=""></path><path d="M 319.7 296.0 L 305.9 296.0 L 305.9 335.9" id="30,9" style=""></path><path d="M 319.7 296.0 L 333.5 296.0 L 333.5 335.9" id="30,10" style=""></path><path d="M 326.6 216.3 L 361.2 216.3 L 361.2 335.9" id="32,11" style=""></path><path d="M 409.6 216.3 L 388.8 216.3 L 388.8 335.9" id="34,12" style=""></path><path d="M 430.3 256.2 L 416.5 256.2 L 416.5 335.9" id="33,13" style=""></path><path d="M 430.3 256.2 L 444.1 256.2 L 444.1 335.9" id="33,14" style=""></path><path d="M 485.6 216.3 L 471.8 216.3 L 471.8 335.9" id="37,15" style=""></path><path d="M 485.6 216.3 L 499.4 216.3 L 499.4 335.9" id="37,16" style=""></path><path d="M 540.9 296.0 L 527.1 296.0 L 527.1 335.9" id="38,17" style=""></path><path d="M 540.9 296.0 L 554.7 296.0 L 554.7 335.9" id="38,18" style=""></path><path d="M 596.2 296.0 L 582.4 296.0 L 582.4 335.9" id="39,19" style=""></path><path d="M 596.2 296.0 L 610.0 296.0 L 610.0 335.9" id="39,20" style=""></path><path d="M 603.1 216.3 L 637.7 216.3 L 637.7 335.9" id="41,21" style=""></path><path d="M 679.2 176.5 L 665.4 176.5 L 665.4 335.9" id="43,22" style=""></path><path d="M 679.2 176.5 L 693.0 176.5 L 693.0 335.9" id="43,23" style=""></path><path d="M 105.4 176.5 L 126.1 176.5 L 126.1 216.3" id="25,24" style=""></path><path d="M 136.5 136.6 L 105.4 136.6 L 105.4 176.5" id="26,25" style=""></path><path d="M 96.7 96.8 L 136.5 96.8 L 136.5 136.6" id="27,26" style=""></path><path d="M 273.5 56.9 L 96.7 56.9 L 96.7 96.8" id="46,27" style=""></path><path d="M 288.6 136.6 L 209.1 136.6 L 209.1 176.5" id="36,28" style=""></path><path d="M 292.0 256.2 L 264.4 256.2 L 264.4 296.0" id="31,29" style=""></path><path d="M 292.0 256.2 L 319.7 256.2 L 319.7 296.0" id="31,30" style=""></path><path d="M 326.6 216.3 L 292.0 216.3 L 292.0 256.2" id="32,31" style=""></path><path d="M 368.1 176.5 L 326.6 176.5 L 326.6 216.3" id="35,32" style=""></path><path d="M 409.6 216.3 L 430.3 216.3 L 430.3 256.2" id="34,33" style=""></path><path d="M 368.1 176.5 L 409.6 176.5 L 409.6 216.3" id="35,34" style=""></path><path d="M 288.6 136.6 L 368.1 136.6 L 368.1 176.5" id="36,35" style=""></path><path d="M 450.2 96.8 L 288.6 96.8 L 288.6 136.6" id="45,36" style=""></path><path d="M 544.4 176.5 L 485.6 176.5 L 485.6 216.3" id="42,37" style=""></path><path d="M 568.6 256.2 L 540.9 256.2 L 540.9 296.0" id="40,38" style=""></path><path d="M 568.6 256.2 L 596.2 256.2 L 596.2 296.0" id="40,39" style=""></path><path d="M 603.1 216.3 L 568.6 216.3 L 568.6 256.2" id="41,40" style=""></path><path d="M 544.4 176.5 L 603.1 176.5 L 603.1 216.3" id="42,41" style=""></path><path d="M 611.8 136.6 L 544.4 136.6 L 544.4 176.5" id="44,42" style=""></path><path d="M 611.8 136.6 L 679.2 136.6 L 679.2 176.5" id="44,43" style=""></path><path d="M 450.2 96.8 L 611.8 96.8 L 611.8 136.6" id="45,44" style=""></path><path d="M 273.5 56.9 L 450.2 56.9 L 450.2 96.8" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(45.9%,1.8%,13.0%)" transform="translate(56.9968,335.899)"><circle r="5.5"></circle></g><g id="Node-1" style="fill:rgb(36.4%,64.0%,79.9%)" transform="translate(84.6493,335.899)"><circle r="5.5"></circle></g><g id="Node-2" style="fill:rgb(88.7%,93.0%,95.4%)" transform="translate(112.302,335.899)"><circle r="5.5"></circle></g><g id="Node-3" style="fill:rgb(4.1%,23.0%,43.9%)" transform="translate(139.954,335.899)"><circle r="5.5"></circle></g><g id="Node-4" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(167.607,335.899)"><circle r="5.5"></circle></g><g id="Node-5" style="fill:rgb(88.1%,92.7%,95.2%)" transform="translate(195.259,335.899)"><circle r="5.5"></circle></g><g id="Node-6" style="fill:rgb(93.9%,95.5%,96.3%)" transform="translate(222.912,335.899)"><circle r="5.5"></circle></g><g id="Node-7" style="fill:rgb(89.7%,93.5%,95.5%)" transform="translate(250.564,335.899)"><circle r="5.5"></circle></g><g id="Node-8" style="fill:rgb(91.9%,55.9%,44.2%)" transform="translate(278.216,335.899)"><circle r="5.5"></circle></g><g id="Node-9" style="fill:rgb(45.6%,69.9%,83.1%)" transform="translate(305.869,335.899)"><circle r="5.5"></circle></g><g id="Node-10" style="fill:rgb(24.7%,55.6%,75.4%)" transform="translate(333.521,335.899)"><circle r="5.5"></circle></g><g id="Node-11" style="fill:rgb(37.8%,64.9%,80.4%)" transform="translate(361.174,335.899)"><circle r="5.5"></circle></g><g id="Node-12" style="fill:rgb(66.0%,81.7%,89.6%)" transform="translate(388.826,335.899)"><circle r="5.5"></circle></g><g id="Node-13" style="fill:rgb(78.8%,88.2%,93.2%)" transform="translate(416.479,335.899)"><circle r="5.5"></circle></g><g id="Node-14" style="fill:rgb(22.1%,52.1%,73.6%)" transform="translate(444.131,335.899)"><circle r="5.5"></circle></g><g id="Node-15" style="fill:rgb(45.3%,69.7%,83.0%)" transform="translate(471.784,335.899)"><circle r="5.5"></circle></g><g id="Node-16" style="fill:rgb(75.1%,20.0%,21.9%)" transform="translate(499.436,335.899)"><circle r="5.5"></circle></g><g id="Node-17" style="fill:rgb(98.2%,79.7%,70.1%)" transform="translate(527.088,335.899)"><circle r="5.5"></circle></g><g id="Node-18" style="fill:rgb(90.9%,94.0%,95.8%)" transform="translate(554.741,335.899)"><circle r="5.5"></circle></g><g id="Node-19" style="fill:rgb(49.6%,72.4%,84.4%)" transform="translate(582.393,335.899)"><circle r="5.5"></circle></g><g id="Node-20" style="fill:rgb(83.3%,90.4%,94.4%)" transform="translate(610.046,335.899)"><circle r="5.5"></circle></g><g id="Node-21" style="fill:rgb(34.5%,62.8%,79.3%)" transform="translate(637.698,335.899)"><circle r="5.5"></circle></g><g id="Node-22" style="fill:rgb(30.7%,60.4%,78.0%)" transform="translate(665.351,335.899)"><circle r="5.5"></circle></g><g id="Node-23" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(693.003,335.899)"><circle r="5.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(56.9968,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(84.6493,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(112.302,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(139.954,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(167.607,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(195.259,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(222.912,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(250.564,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(278.216,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(305.869,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(333.521,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(361.174,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(388.826,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(416.479,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(444.131,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(471.784,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(499.436,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(527.088,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(554.741,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(582.393,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(610.046,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(637.698,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(665.351,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(693.003,335.899)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g></g><g transform="translate(375.0,42.0)"><text x="-182.434" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed continuous trait before calculating contrasts</text></g></g><g class="toyplot-coordinates-Numberline" id="tef8132d6058143cc83468753728b9dd9"><clipPath id="tb9895a46d18e480b8494e79275638a82"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#tb9895a46d18e480b8494e79275638a82)" transform="translate(785.0,80.0)rotate(90.0)"><g class="toyplot-color-Map" id="te6a19f3e251b4d2aa6db2eb0b707e688"><defs><linearGradient id="t7f132ec9ae0444318e0932937d7e4062" x1="7.149785136691489" x2="194.46961812122098" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301587"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.03174603174603173"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904766"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206353"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507939"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809526"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111113"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412698"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015878"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317457"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619047"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920634"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.2222222222222222"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523817"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.25396825396825395"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873016"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.3333333333333333"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.3492063492063492"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936517"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238104"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984127"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444444"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904763"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349215"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365081"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746033"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.634920634920635"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396827"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126984"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857144"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587303"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047621"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507938"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968256"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698414"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428571"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.8888888888888888"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619049"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809526"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539684"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269843"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="7.149785136691489" y="-5.0" width="187.31983298452948" height="10" style="fill:url(#t7f132ec9ae0444318e0932937d7e4062);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="taec03857c6f647adb94e8cc804f9c5f8" transform="translate(785.0,80.0)rotate(90.0)translate(0,10.0)"><line x1="7.149785136691489" y1="0" x2="194.46961812122098" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(50.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(100.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(150.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(200.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(100.0,22)"><text x="-4.002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t5bf9e5dd4ed94241bedd5b6806ac2668";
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
        })(modules["toyplot.coordinates.Axis"],"ta548940efeef411e9c93521a6065a877",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0495873015873016, "min": -0.20862086167800428}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 315.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"taec03857c6f647adb94e8cc804f9c5f8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -2.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Main demonstration: calculate and read the contrasts

We simulated a diffusion rate of 0.7 trait² per unit branch time. Sister tips can differ, but their expected squared difference is proportional to the combined lengths of their terminal branches. Deeper contrasts also include uncertainty contributed by descendants. PIC accounts for both sources while traversing toward the root.

A fully resolved tree with n tips supplies n−1 contrasts. `contrast_raw` is the unscaled difference; `contrast_var` is the branch-variance contribution before multiplication by the diffusion rate; `contrast` divides the former by the square root of the latter. `node` identifies where the comparison was made, while `contrast_id` distinguishes multiple comparisons at a polytomy.


```python
contrasts = tree.pcm.get_phylogenetic_independent_contrasts(y.iloc[::-1])
contrasts.head()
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
      <th>node</th>
      <th>contrast_id</th>
      <th>anc</th>
      <th>anc_var</th>
      <th>contrast_raw</th>
      <th>contrast_var</th>
      <th>contrast</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>24</td>
      <td>0</td>
      <td>-0.986392</td>
      <td>0.714286</td>
      <td>1.592402</td>
      <td>1.714286</td>
      <td>1.216217</td>
    </tr>
    <tr>
      <th>1</th>
      <td>25</td>
      <td>0</td>
      <td>-0.986006</td>
      <td>0.725275</td>
      <td>0.001004</td>
      <td>1.857143</td>
      <td>0.000737</td>
    </tr>
    <tr>
      <th>2</th>
      <td>26</td>
      <td>0</td>
      <td>-0.017759</td>
      <td>0.766764</td>
      <td>-2.875398</td>
      <td>2.153846</td>
      <td>-1.959254</td>
    </tr>
    <tr>
      <th>3</th>
      <td>27</td>
      <td>0</td>
      <td>0.549772</td>
      <td>0.815511</td>
      <td>1.836384</td>
      <td>2.481050</td>
      <td>1.165859</td>
    </tr>
    <tr>
      <th>4</th>
      <td>28</td>
      <td>0</td>
      <td>-0.130537</td>
      <td>0.857143</td>
      <td>-0.146946</td>
      <td>2.285714</td>
      <td>-0.097195</td>
    </tr>
  </tbody>
</table>
</div>



Complete finite tip observations are required. Series align by exact names/indices; duplicate identities and ambiguous tip names are rejected. Raw contrasts have trait units, variance contributions have time units, and standardized contrasts have trait/sqrt(time) units.


```python
pd.Series({'contrasts': len(contrasts), 'expected_count': tree.ntips - 1, 'mean_squared_standardized_contrast': np.mean(contrasts['contrast']**2), 'generating_sigma2': 0.7})
```




    contrasts                             23.000000
    expected_count                        23.000000
    mean_squared_standardized_contrast     0.875169
    generating_sigma2                      0.700000
    dtype: float64




```python
canvas = toyplot.Canvas(width=650, height=340)
axes = canvas.cartesian(xlabel='Square root of contrast variance', ylabel='Absolute standardized contrast',
                        label='A diagnostic for branch-variance standardization')
axes.scatterplot(np.sqrt(contrasts.contrast_var), np.abs(contrasts.contrast), size=7, color='#3288bd');
```


<div class="toyplot" id="tf635040c145b4b6faca91638e4de238d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="340.0px" viewBox="0 0 650.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t236b6c85a58248ddbeddc93ffb6e6794"><g class="toyplot-coordinates-Cartesian" id="t12907ac5788243a5b4f2a9f0c8e20a1f"><clipPath id="tc9465d34345140a4aa2a5fa8a949d0b4"><rect x="40.0" y="40.0" width="570.0" height="260.0"></rect></clipPath><g clip-path="url(#tc9465d34345140a4aa2a5fa8a949d0b4)"><g class="toyplot-mark-Point" id="te8a986a3ad89490593cc36b288c718dd"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(420.4700599346936, 142.76333368563357)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(455.8824700029295, 286.6196249055675)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(525.3180231472569, 54.82247557305104)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(596.5469649636095, 148.723483940884)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(554.6340679349823, 275.20340805795524)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.92717353082773, 122.07197526902087)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.92717353082773, 243.35759528284876)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(166.45848011857143, 111.09241245092265)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(324.86142693869306, 221.3974032235464)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(261.3267599667418, 196.13816636728905)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(344.907392359946, 265.3550006173108)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(287.84988214002686, 268.8466082933238)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(350.88538505898373, 236.22100977180733)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(420.4700599346936, 83.14529767948513)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.92717353082773, 187.1775358448069)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(53.92717353082773, 208.18673698953822)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(166.45848011857143, 189.76593636010034)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(324.86142693869306, 204.15880924471858)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(313.0141740344539, 209.98729462312411)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(554.6340679349823, 223.8585862173148)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(356.13755772207804, 159.76129294102162)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.34862951580817, 259.18502415820916)"><circle r="3.5"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(342.80495714328373, 176.0292657937222)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t470bf99162dc4e70972e55cd649d89d3" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="3.92717353082773" y1="0" x2="546.5469649636095" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(165.59324029110897,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(331.18648058221794,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.2</text></g><g transform="translate(496.7797208733269,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g></g><g transform="translate(275.0,22)"><text x="-92.358" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Square root of contrast variance</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t9aad779df2c34cd9aee4625e105c4c79" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.380375094432532" y1="0" x2="235.17752442694896" y2="0" style=""></line><g><g transform="translate(3.2931799461625637,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(62.469884959621915,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(121.64658997308126,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(180.82329498654062,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(240.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g></g><g transform="translate(120.0,-22)"><text x="-89.682" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Absolute standardized contrast</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-162.98100000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">A diagnostic for branch-variance standardization</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tf635040c145b4b6faca91638e4de238d";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t236b6c85a58248ddbeddc93ffb6e6794";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te8a986a3ad89490593cc36b288c718dd","data","point",["x", "y0"],[[1.3093073414159542, 1.3627702877384937, 1.4675987714106855, 1.5751347760373446, 1.5118578920369088, 0.7559289460184544, 0.7559289460184544, 0.9258200997725514, 1.164964745021435, 1.0690449676496976, 1.1952286093343936, 1.1090875474776212, 1.2042537251672145, 1.3093073414159542, 0.7559289460184544, 0.7559289460184544, 0.9258200997725514, 1.164964745021435, 1.1470786693528088, 1.5118578920369088, 1.2121830534626528, 1.1309766465590403, 1.1920545135606677], [1.2162174823307996, 0.0007367354117649497, 1.9592535984222663, 1.1658585593906423, 0.09719544196712064, 1.391044370815944, 0.3662693348770361, 1.4838136692721606, 0.5518169422869765, 0.7652390722493686, 0.1804073024315087, 0.1509057639864489, 0.42656827775851525, 1.719946407357875, 0.8409498652078828, 0.6634374374717245, 0.8190797685650842, 0.6974704893618513, 0.6482240386083002, 0.5310217409217718, 1.0725971231749292, 0.23253910376869247, 0.935144616745241]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t470bf99162dc4e70972e55cd649d89d3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.5803479040465558, "min": 0.75}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t9aad779df2c34cd9aee4625e105c4c79",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": -0.027824968840471528}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The standardized magnitudes should not systematically increase with their expected variance under a suitable BM model. A trend can suggest inappropriate branch lengths, heterogeneous rates, or another model mismatch. With 23 contrasts this plot is an exploratory diagnostic, not a calibrated test of those alternatives.

### Smaller demonstration: calculate a sister contrast by hand

For two tips with values 2 and 5 and terminal lengths 1 and 2, the raw difference is −3 and its variance contribution is 3. The standardized contrast is therefore −3/√3. The precision-weighted ancestral contribution is `(2/1 + 5/2)/(1/1 + 1/2) = 3`: the shorter branch receives more weight. Reversing the children changes the sign of the contrast, not its squared magnitude.


```python
pair = toytree.tree('(a:1,b:2);')
pair_values = pd.Series({'a': 2.0, 'b': 5.0})
pair_contrast = pair.pcm.get_phylogenetic_independent_contrasts(pair_values)
pd.DataFrame({'by_hand': [-3, 3, -3 / np.sqrt(3), 3],
              'ToyTree': pair_contrast.loc[0, ['contrast_raw', 'contrast_var', 'contrast', 'anc']].to_numpy()},
             index=['raw difference', 'variance contribution', 'standardized difference', 'ancestral contribution'])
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
      <th>by_hand</th>
      <th>ToyTree</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>raw difference</th>
      <td>-3.000000</td>
      <td>-3.000000</td>
    </tr>
    <tr>
      <th>variance contribution</th>
      <td>3.000000</td>
      <td>3.000000</td>
    </tr>
    <tr>
      <th>standardized difference</th>
      <td>-1.732051</td>
      <td>-1.732051</td>
    </tr>
    <tr>
      <th>ancestral contribution</th>
      <td>3.000000</td>
      <td>3.000000</td>
    </tr>
  </tbody>
</table>
</div>



The mean squared contrast estimates the diffusion scale over repeated simulations; it need not equal the generating value in one small dataset. Signs depend on child order. The stored ape comparison uses squared contrasts to avoid node-order and sign conventions.

### Smaller demonstration: a polytomy

A node with four children contributes three contrasts. ToyTree uses sequential precision-weighted combinations, recording all three under the same node index. Different child orders give different contrast bases. The individual values should therefore not be compared row by row with another package without matching its ordering and resolution convention. This does not justify resolving a biologically uncertain polytomy arbitrarily just to obtain preferred contrasts.


```python
poly = toytree.tree('(a:1,b:2,c:3,d:4);')
poly.pcm.get_phylogenetic_independent_contrasts(pd.Series([0.1, 0.3, 1.2, -0.5]))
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
      <th>node</th>
      <th>contrast_id</th>
      <th>anc</th>
      <th>anc_var</th>
      <th>contrast_raw</th>
      <th>contrast_var</th>
      <th>contrast</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>4</td>
      <td>0</td>
      <td>0.252</td>
      <td>0.48</td>
      <td>-0.200000</td>
      <td>3.000000</td>
      <td>-0.115470</td>
    </tr>
    <tr>
      <th>1</th>
      <td>4</td>
      <td>1</td>
      <td>0.252</td>
      <td>0.48</td>
      <td>-1.033333</td>
      <td>3.666667</td>
      <td>-0.539641</td>
    </tr>
    <tr>
      <th>2</th>
      <td>4</td>
      <td>2</td>
      <td>0.252</td>
      <td>0.48</td>
      <td>0.854545</td>
      <td>4.545455</td>
      <td>0.400817</td>
    </tr>
  </tbody>
</table>
</div>



Zero branches are valid, with an explicit finite positive `epsilon` approximation when variance paths collapse. Negative lengths are rejected. The `anc_var` column is a pruning contribution, not a posterior confidence interval. See [ancestral reconstruction](pcm-ancestral-state-reconstruction.md) for conditional Gaussian uncertainty.

### Using contrasts in regression

For two continuous traits, calculate contrasts on the same tree and align the rows by `(node, contrast_id)`. A regression of one trait’s contrasts on the other conventionally passes **through the origin**, because contrasts describe differences rather than an absolute trait mean. Both traits’ contrast signs must follow the same ordering. If you need an intercept in the original trait scale, formula handling, or measurement error, [PGLS](pgls.md) is usually the more direct interface.

Missing tip values are not silently discarded: PIC requires a complete trait on its working tree. Pruning to a justified analysis sample is a separate decision. The explicit `epsilon` option can approximate collapsed variance paths, but results dependent on that floor need biological and numerical scrutiny.

## Validation and comparison with R

**Exact checks.** The contrast calculation is checked against Brownian variance identities, ancestral pruning contributions, labeled observation alignment, and sequential combinations at polytomies. Tests also cover complete-data requirements, invalid branches, and the explicit zero-path approximation.

**R comparison.** Stored ape 5.8.1 outputs agree with ToyTree’s sorted squared standardized contrasts on two four-tip trees, one balanced ultrametric and one asymmetric non-ultrametric. Squaring removes arbitrary child-order signs and sorting avoids differences in internal-node numbering. The original branch units and named observations are matched. This establishes numerical agreement for those reference cases; it is not a benchmark of every multifurcation convention, every zero-branch configuration, or runtime.

**Statistical limits.** Under a suitable BM model, squared standardized contrasts carry information about the diffusion scale. One simulated trait is only an illustration of that property. Agreement with ape does not show robustness to misspecified branch lengths or non-Brownian evolution, and no evidence here establishes better statistical performance than ape.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Paradis, E. [ape: `pic` documentation](https://rdrr.io/cran/ape/man/pic.html). The R implementation used for the stored contrast reference values.
