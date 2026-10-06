<div class="nb-md-page-hook" aria-hidden="true"></div>

# Reconstruct ancestral categories and liabilities

Was high expression already present in the ancestor of a clade, or are several ancestral categories still plausible? `infer_ancestral_states_discrete_threshold` uses a fitted threshold model to estimate **category probabilities** and **continuous liabilities** at ancestral nodes [Revell (2014)](#references). It works with Brownian, single-optimum OU, and supplied-regime OU fits.

This page begins with a fitted model. For observations, category order, model assumptions, priors, fitting, and sampling checks, use the [threshold fitting tutorial](pcm-fit-discrete-threshold.md). Here we focus on asking ancestral questions, drawing the reconstruction, and interpreting its uncertainty.

The main example reconstructs an ordered expression trait, then examines particular ancestors and their liability intervals. A smaller example shows why knowing a tip's category does not determine its liability.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## Example: reconstruct expression in ancestors

We use an existing `fit`, the same analysis `tree` used for fitting, and the category observations `observed`. The example has three states—low, middle, and high expression. Simulated ancestral liabilities are retained only to help interpret the reconstruction; they were withheld from fitting.

The optional setup below makes this notebook executable on its own. In an analysis of your own data, continue with the objects from the fitting tutorial.

<details markdown="1">
<summary>Set up the fitted example used on this page</summary>

The simulation and fit here reproduce the example objects. See the [fitting tutorial](pcm-fit-discrete-threshold.md) for their explanation.



```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=28, crown_age=1.5, seed=921,
)
# Save the original time scale, then use a tree of height one for analysis.
original_height = tree.treenode.height
tree = tree.mod.edges_scale_to_root_height(1.0)

state_labels = ["low", "middle", "high"]
state_colors = ["darkcyan", "goldenrod", "salmon"]
color_by_state = dict(zip(state_labels, state_colors))
truth = tree.pcm.simulate_discrete_threshold_trait(
    thresholds=[0.0, 0.9], root_state=0.35, sigma2=1.0,
    state_labels=state_labels, name="expression", seed=922,
)
observed = truth.loc[:tree.ntips - 1, "expression"].copy()
tree.set_node_data("expression", observed, inplace=True)
tree.set_node_data("simulated_liability", truth.expression_liability, inplace=True)


# Draw only the category evidence supplied to inference.
canvas, axes, mark = tree.draw(
    width=650, height=380, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="Observed ordered categories",
)
category_mark = tree.annotate.add_node_markers(
    axes, size=9, mask=(True, False, False),
    color=[color_by_state[value] for value in observed] + ["gray"] * (tree.nnodes - tree.ntips),
)
category_legend = tree.annotate.add_legend(
    axes, color_by_state, side="height", label="Expression",
)
```


<div class="toyplot" id="t60114e51f5a843a0b8833101ab75bb26" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="380.0px" viewBox="0 0 650.0 380.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbf446687c0864a709002407bee80bf30"><g class="toyplot-coordinates-Cartesian" id="tf98edc1cbe3942e4956345269fbe45a6"><clipPath id="tf5bb82db6a8c4a0da7a6d32c1d37ed99"><rect x="34.97681602649861" y="50.0" width="550.0" height="280.0"></rect></clipPath><g clip-path="url(#tf5bb82db6a8c4a0da7a6d32c1d37ed99)"></g><g class="toyplot-coordinates-Axis" id="t00abab1605654dd3ae75757fa518ed6a" transform="translate(34.97681602649861,330.0)rotate(-90.0)"><line x1="29.416237594094934" y1="0" x2="279.0011464314399" y2="0" style=""></line><g><line x1="29.416237594094934" y1="0" x2="29.416237594094934" y2="5.0" style=""></line><line x1="154.20869201276741" y1="0" x2="154.20869201276741" y2="5.0" style=""></line><line x1="279.0011464314399" y1="0" x2="279.0011464314399" y2="5.0" style=""></line></g><g><g transform="translate(29.416237594094934,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(154.20869201276741,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(279.0011464314399,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7215a4596bf64a2bb5268180c4923cf8"><clipPath id="tb2885870644c4ee495a027736be7492a"><rect x="35.0" y="35.0" width="580.0" height="310.0"></rect></clipPath><g clip-path="url(#tb2885870644c4ee495a027736be7492a)"><g class="toytree-mark-Toytree" id="t00d5ed6be7e34650b2fbab441391c1e4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 64.5 260.4 L 56.0 260.4 L 56.0 300.6" id="28,0" style=""></path><path d="M 64.5 260.4 L 73.0 260.4 L 73.0 300.6" id="28,1" style=""></path><path d="M 114.4 151.2 L 90.0 151.2 L 90.0 300.6" id="32,2" style=""></path><path d="M 119.7 206.9 L 106.9 206.9 L 106.9 300.6" id="30,3" style=""></path><path d="M 132.4 238.4 L 123.9 238.4 L 123.9 300.6" id="29,4" style=""></path><path d="M 132.4 238.4 L 140.9 238.4 L 140.9 300.6" id="29,5" style=""></path><path d="M 138.8 164.3 L 157.9 164.3 L 157.9 300.6" id="31,6" style=""></path><path d="M 183.4 184.0 L 174.9 184.0 L 174.9 300.6" id="33,7" style=""></path><path d="M 183.4 184.0 L 191.9 184.0 L 191.9 300.6" id="33,8" style=""></path><path d="M 217.4 295.2 L 208.9 295.2 L 208.9 300.6" id="35,9" style=""></path><path d="M 217.4 295.2 L 225.9 295.2 L 225.9 300.6" id="35,10" style=""></path><path d="M 251.3 261.6 L 242.8 261.6 L 242.8 300.6" id="36,11" style=""></path><path d="M 251.3 261.6 L 259.8 261.6 L 259.8 300.6" id="36,12" style=""></path><path d="M 285.3 296.9 L 276.8 296.9 L 276.8 300.6" id="39,13" style=""></path><path d="M 285.3 296.9 L 293.8 296.9 L 293.8 300.6" id="39,14" style=""></path><path d="M 319.3 257.3 L 310.8 257.3 L 310.8 300.6" id="40,15" style=""></path><path d="M 319.3 257.3 L 327.8 257.3 L 327.8 300.6" id="40,16" style=""></path><path d="M 353.3 286.9 L 344.8 286.9 L 344.8 300.6" id="41,17" style=""></path><path d="M 353.3 286.9 L 361.8 286.9 L 361.8 300.6" id="41,18" style=""></path><path d="M 366.0 273.5 L 378.7 273.5 L 378.7 300.6" id="42,19" style=""></path><path d="M 404.2 246.2 L 395.7 246.2 L 395.7 300.6" id="44,20" style=""></path><path d="M 404.2 246.2 L 412.7 246.2 L 412.7 300.6" id="44,21" style=""></path><path d="M 458.4 176.9 L 429.7 176.9 L 429.7 300.6" id="50,22" style=""></path><path d="M 455.2 219.8 L 446.7 219.8 L 446.7 300.6" id="46,23" style=""></path><path d="M 455.2 219.8 L 463.7 219.8 L 463.7 300.6" id="46,24" style=""></path><path d="M 467.9 218.0 L 480.7 218.0 L 480.7 300.6" id="47,25" style=""></path><path d="M 506.1 208.6 L 497.7 208.6 L 497.7 300.6" id="48,26" style=""></path><path d="M 506.1 208.6 L 514.6 208.6 L 514.6 300.6" id="48,27" style=""></path><path d="M 167.8 51.0 L 64.5 51.0 L 64.5 260.4" id="54,28" style=""></path><path d="M 119.7 206.9 L 132.4 206.9 L 132.4 238.4" id="30,29" style=""></path><path d="M 138.8 164.3 L 119.7 164.3 L 119.7 206.9" id="31,30" style=""></path><path d="M 114.4 151.2 L 138.8 151.2 L 138.8 164.3" id="32,31" style=""></path><path d="M 148.9 127.7 L 114.4 127.7 L 114.4 151.2" id="34,32" style=""></path><path d="M 148.9 127.7 L 183.4 127.7 L 183.4 184.0" id="34,33" style=""></path><path d="M 191.6 126.2 L 148.9 126.2 L 148.9 127.7" id="38,34" style=""></path><path d="M 234.3 172.5 L 217.4 172.5 L 217.4 295.2" id="37,35" style=""></path><path d="M 234.3 172.5 L 251.3 172.5 L 251.3 261.6" id="37,36" style=""></path><path d="M 191.6 126.2 L 234.3 126.2 L 234.3 172.5" id="38,37" style=""></path><path d="M 271.1 93.3 L 191.6 93.3 L 191.6 126.2" id="53,38" style=""></path><path d="M 350.6 98.3 L 285.3 98.3 L 285.3 296.9" id="52,39" style=""></path><path d="M 342.6 251.4 L 319.3 251.4 L 319.3 257.3" id="43,40" style=""></path><path d="M 366.0 273.5 L 353.3 273.5 L 353.3 286.9" id="42,41" style=""></path><path d="M 342.6 251.4 L 366.0 251.4 L 366.0 273.5" id="43,42" style=""></path><path d="M 373.4 166.1 L 342.6 166.1 L 342.6 251.4" id="45,43" style=""></path><path d="M 373.4 166.1 L 404.2 166.1 L 404.2 246.2" id="45,44" style=""></path><path d="M 415.9 133.0 L 373.4 133.0 L 373.4 166.1" id="51,45" style=""></path><path d="M 467.9 218.0 L 455.2 218.0 L 455.2 219.8" id="47,46" style=""></path><path d="M 487.0 185.4 L 467.9 185.4 L 467.9 218.0" id="49,47" style=""></path><path d="M 487.0 185.4 L 506.1 185.4 L 506.1 208.6" id="49,48" style=""></path><path d="M 458.4 176.9 L 487.0 176.9 L 487.0 185.4" id="50,49" style=""></path><path d="M 415.9 133.0 L 458.4 133.0 L 458.4 176.9" id="51,50" style=""></path><path d="M 350.6 98.3 L 415.9 98.3 L 415.9 133.0" id="52,51" style=""></path><path d="M 271.1 93.3 L 350.6 93.3 L 350.6 98.3" id="53,52" style=""></path><path d="M 167.8 51.0 L 271.1 51.0 L 271.1 93.3" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9768,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(72.9643,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(89.9518,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(106.939,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(123.927,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(140.914,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(157.902,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(174.889,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(191.877,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(208.864,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(225.852,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(242.839,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(259.827,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(276.814,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(293.802,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(310.789,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(327.777,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(344.764,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(361.752,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(378.739,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(395.727,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(412.714,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(429.702,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(446.689,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(463.677,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(480.664,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(497.652,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(514.639,300.584)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-Annotation-Markers" id="tc271f11b37a746bcb0400e9fe3318b51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(55.9768,300.584)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(72.9643,300.584)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(89.9518,300.584)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(106.939,300.584)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(123.927,300.584)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(140.914,300.584)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(157.902,300.584)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(174.889,300.584)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(191.877,300.584)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(208.864,300.584)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(225.852,300.584)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(242.839,300.584)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(259.827,300.584)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(276.814,300.584)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(293.802,300.584)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(310.789,300.584)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(327.777,300.584)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(344.764,300.584)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(361.752,300.584)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(378.739,300.584)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(395.727,300.584)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(412.714,300.584)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(429.702,300.584)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(446.689,300.584)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0" transform="translate(463.677,300.584)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0" transform="translate(480.664,300.584)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(497.652,300.584)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0" transform="translate(514.639,300.584)"><circle r="4.5"></circle></g></g><g id="taf52494a086b47c58e0eefad074e0def" class="toytree-Annotation-Legend" transform="translate(541.5651135095468,157.39130798723258)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.419999999999998,-15.2)"><text x="-32.346" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Expression</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-97.258" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed ordered categories</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tbf446687c0864a709002407bee80bf30";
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
        })(modules["toyplot.coordinates.Axis"],"t00abab1605654dd3ae75757fa518ed6a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0040020591517858, "min": -0.11786064202008928}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
fit = tree.pcm.fit_discrete_threshold_mcmc(
    # The simulated Series carries the full low/middle/high order.
    observed.iloc[::-1], nstates=3,
    nchains=4, nsteps=12000, burnin=3000, thin=1, seed=923,
)
```

</details>

### Reuse the posterior

Pass `model_fit=fit` to reuse the fitted posterior. This call does not run more chains. `inplace=True` also stores the reconstruction as node features for drawing and later queries.

Each ancestral category probability averages over the uncertainty in the fitted liabilities and cuts. The default calculation uses conditional probabilities within each draw, which can reduce sampling noise [Robert and Roberts (2021)](#references). It does not simply threshold the mean liability.

Fixing the root liability does not always fix its category: uncertain cutpoints can move around it. Under OU, a root tied to an estimated optimum inherits that optimum’s uncertainty. Reconstruction accounts for these sources of uncertainty.



```python
ancestral = tree.pcm.infer_ancestral_states_discrete_threshold(
    observed, nstates=3, model_fit=fit, inplace=True,
)
node_data = ancestral["data"]
```


```python
canvas, axes, mark = tree.draw(
    width=680, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label='Posterior ancestral category probabilities',
)
# Each pie represents one node's probability distribution.
posterior_mark = tree.annotate.add_node_pie_markers(
    axes, np.array(node_data.expression_anc_posterior.tolist()),
    colors=[toytree.color.ToyColor(value) for value in state_colors],
    size=[8 if node.is_leaf() else 15 for node in tree],
    mask=False, istroke_width=0.3,
)
posterior_legend = tree.annotate.add_legend(
    axes, dict(zip(state_labels, state_colors)), side="height", label="State",
)
```


<div class="toyplot" id="tfa6be40549c7473a9280386d49fbecf0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="390.0px" viewBox="0 0 680.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc354bb90ac624f89aa5a02caa8d3b47a"><g class="toyplot-coordinates-Cartesian" id="t8b1fc8d3f56141019dfa8d418de3317c"><clipPath id="t3c012d3b74ce4a61ac272331d793ea39"><rect x="34.98601308624064" y="50.0" width="580.0" height="290.0"></rect></clipPath><g clip-path="url(#t3c012d3b74ce4a61ac272331d793ea39)"></g><g class="toyplot-coordinates-Axis" id="tcf9f270476f94e4c9bb5a33f5d9ff565" transform="translate(34.98601308624064,340.0)rotate(-90.0)"><line x1="29.41086393240639" y1="0" x2="286.25498337023686" y2="0" style=""></line><g><line x1="29.41086393240639" y1="0" x2="29.41086393240639" y2="5.0" style=""></line><line x1="157.8329236513216" y1="0" x2="157.8329236513216" y2="5.0" style=""></line><line x1="286.25498337023686" y1="0" x2="286.25498337023686" y2="5.0" style=""></line></g><g><g transform="translate(29.41086393240639,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(157.8329236513216,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(286.25498337023686,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t881af035ce0c4b26952c2e0af32e0169"><clipPath id="t55d9159f5e114cb791c7099b26fee1fc"><rect x="35.0" y="35.0" width="610.0" height="320.0"></rect></clipPath><g clip-path="url(#t55d9159f5e114cb791c7099b26fee1fc)"><g class="toytree-mark-Toytree" id="ta4216194ea3246058a0049efaffc88de"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 65.2 269.3 L 56.0 269.3 L 56.0 310.6" id="28,0" style=""></path><path d="M 65.2 269.3 L 74.5 269.3 L 74.5 310.6" id="28,1" style=""></path><path d="M 119.6 156.8 L 93.0 156.8 L 93.0 310.6" id="32,2" style=""></path><path d="M 125.3 214.2 L 111.5 214.2 L 111.5 310.6" id="30,3" style=""></path><path d="M 139.2 246.6 L 130.0 246.6 L 130.0 310.6" id="29,4" style=""></path><path d="M 139.2 246.6 L 148.5 246.6 L 148.5 310.6" id="29,5" style=""></path><path d="M 146.1 170.4 L 167.0 170.4 L 167.0 310.6" id="31,6" style=""></path><path d="M 194.7 190.6 L 185.4 190.6 L 185.4 310.6" id="33,7" style=""></path><path d="M 194.7 190.6 L 203.9 190.6 L 203.9 310.6" id="33,8" style=""></path><path d="M 231.7 305.0 L 222.4 305.0 L 222.4 310.6" id="35,9" style=""></path><path d="M 231.7 305.0 L 240.9 305.0 L 240.9 310.6" id="35,10" style=""></path><path d="M 268.7 270.5 L 259.4 270.5 L 259.4 310.6" id="36,11" style=""></path><path d="M 268.7 270.5 L 277.9 270.5 L 277.9 310.6" id="36,12" style=""></path><path d="M 305.7 306.8 L 296.4 306.8 L 296.4 310.6" id="39,13" style=""></path><path d="M 305.7 306.8 L 314.9 306.8 L 314.9 310.6" id="39,14" style=""></path><path d="M 342.6 266.1 L 333.4 266.1 L 333.4 310.6" id="40,15" style=""></path><path d="M 342.6 266.1 L 351.9 266.1 L 351.9 310.6" id="40,16" style=""></path><path d="M 379.6 296.5 L 370.4 296.5 L 370.4 310.6" id="41,17" style=""></path><path d="M 379.6 296.5 L 388.9 296.5 L 388.9 310.6" id="41,18" style=""></path><path d="M 393.5 282.7 L 407.4 282.7 L 407.4 310.6" id="42,19" style=""></path><path d="M 435.1 254.6 L 425.9 254.6 L 425.9 310.6" id="44,20" style=""></path><path d="M 435.1 254.6 L 444.4 254.6 L 444.4 310.6" id="44,21" style=""></path><path d="M 494.1 183.4 L 462.9 183.4 L 462.9 310.6" id="50,22" style=""></path><path d="M 490.6 227.4 L 481.4 227.4 L 481.4 310.6" id="46,23" style=""></path><path d="M 490.6 227.4 L 499.9 227.4 L 499.9 310.6" id="46,24" style=""></path><path d="M 504.5 225.6 L 518.3 225.6 L 518.3 310.6" id="47,25" style=""></path><path d="M 546.1 215.9 L 536.8 215.9 L 536.8 310.6" id="48,26" style=""></path><path d="M 546.1 215.9 L 555.3 215.9 L 555.3 310.6" id="48,27" style=""></path><path d="M 177.7 53.7 L 65.2 53.7 L 65.2 269.3" id="54,28" style=""></path><path d="M 125.3 214.2 L 139.2 214.2 L 139.2 246.6" id="30,29" style=""></path><path d="M 146.1 170.4 L 125.3 170.4 L 125.3 214.2" id="31,30" style=""></path><path d="M 119.6 156.8 L 146.1 156.8 L 146.1 170.4" id="32,31" style=""></path><path d="M 157.1 132.7 L 119.6 132.7 L 119.6 156.8" id="34,32" style=""></path><path d="M 157.1 132.7 L 194.7 132.7 L 194.7 190.6" id="34,33" style=""></path><path d="M 203.7 131.1 L 157.1 131.1 L 157.1 132.7" id="38,34" style=""></path><path d="M 250.2 178.8 L 231.7 178.8 L 231.7 305.0" id="37,35" style=""></path><path d="M 250.2 178.8 L 268.7 178.8 L 268.7 270.5" id="37,36" style=""></path><path d="M 203.7 131.1 L 250.2 131.1 L 250.2 178.8" id="38,37" style=""></path><path d="M 290.2 97.3 L 203.7 97.3 L 203.7 131.1" id="53,38" style=""></path><path d="M 376.7 102.4 L 305.7 102.4 L 305.7 306.8" id="52,39" style=""></path><path d="M 368.1 260.0 L 342.6 260.0 L 342.6 266.1" id="43,40" style=""></path><path d="M 393.5 282.7 L 379.6 282.7 L 379.6 296.5" id="42,41" style=""></path><path d="M 368.1 260.0 L 393.5 260.0 L 393.5 282.7" id="43,42" style=""></path><path d="M 401.6 172.2 L 368.1 172.2 L 368.1 260.0" id="45,43" style=""></path><path d="M 401.6 172.2 L 435.1 172.2 L 435.1 254.6" id="45,44" style=""></path><path d="M 447.8 138.1 L 401.6 138.1 L 401.6 172.2" id="51,45" style=""></path><path d="M 504.5 225.6 L 490.6 225.6 L 490.6 227.4" id="47,46" style=""></path><path d="M 525.3 192.0 L 504.5 192.0 L 504.5 225.6" id="49,47" style=""></path><path d="M 525.3 192.0 L 546.1 192.0 L 546.1 215.9" id="49,48" style=""></path><path d="M 494.1 183.4 L 525.3 183.4 L 525.3 192.0" id="50,49" style=""></path><path d="M 447.8 138.1 L 494.1 138.1 L 494.1 183.4" id="51,50" style=""></path><path d="M 376.7 102.4 L 447.8 102.4 L 447.8 138.1" id="52,51" style=""></path><path d="M 290.2 97.3 L 376.7 97.3 L 376.7 102.4" id="53,52" style=""></path><path d="M 177.7 53.7 L 290.2 53.7 L 290.2 97.3" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.986,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(74.4804,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(92.9748,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(111.469,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(129.964,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(148.458,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(166.952,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(185.447,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(203.941,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(222.435,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(240.93,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(259.424,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(277.919,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(296.413,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(314.907,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(333.402,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(351.896,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(370.391,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(388.885,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(407.379,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(425.874,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(444.368,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(462.863,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(481.357,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(499.851,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(518.346,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(536.84,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(555.334,310.589)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g></g></g><g class="toytree-mark-PieCharts" id="tb3c64e823c844a52a776cfaa43321bf4"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(55.9860,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(74.4804,310.5891) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(92.9748,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(111.4692,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(129.9636,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(148.4579,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(166.9523,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(185.4467,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(203.9411,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(222.4355,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(240.9299,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(259.4243,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(277.9187,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(296.4130,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(314.9074,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(333.4018,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(351.8962,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(370.3906,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(388.8850,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(407.3794,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(425.8738,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(444.3681,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(462.8625,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(481.3569,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(499.8513,310.5891) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(518.3457,310.5891) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(536.8401,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(555.3345,310.5891) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(65.2332,269.2806) rotate(-45)"><title>0.00132012, 0.640017, 0.358663</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.499742 0.06220875 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499742 0.06220875 A 7.5 7.5 0 1 1 -4.731978 -5.818795499999999 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.731978 -5.818795499999999 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(139.2108,246.6066) rotate(-45)"><title>0.591594, 0.408058, 0.000348109</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.291887999999999 -4.0819297500000005 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -6.291887999999999 -4.0819297500000005 A 7.5 7.5 0 0 1 7.499982 -0.016404 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499982 -0.016404 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(125.3400,214.1524) rotate(-45)"><title>0.633538, 0.366129, 0.00033232</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -5.011290750000001 -5.58005025 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -5.011290750000001 -5.58005025 A 7.5 7.5 0 0 1 7.499983500000001 -0.01566 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499983500000001 -0.01566 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(146.1461,170.3632) rotate(-45)"><title>0.48709, 0.512319, 0.000590764</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.47533925 0.6077009999999999 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -7.47533925 0.6077009999999999 A 7.5 7.5 0 1 1 7.49994825 -0.027839250000000003 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49994825 -0.027839250000000003 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(119.5605,156.8450) rotate(-45)"><title>0.372189, 0.627006, 0.000805603</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -5.208794999999999 5.3961517500000005 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -5.208794999999999 5.3961517500000005 A 7.5 7.5 0 1 1 7.499904 -0.037962749999999996 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499904 -0.037962749999999996 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(194.6939,190.5963) rotate(-45)"><title>0.164686, 0.815784, 0.0195295</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 3.830529 6.44802675 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.830529 6.44802675 A 7.5 7.5 0 1 1 7.44360675 -0.9179985 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.44360675 -0.9179985 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(157.1272,132.6608) rotate(-45)"><title>0.239635, 0.759514, 0.000851098</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.4880805 7.4841014999999995 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 0.4880805 7.4841014999999995 A 7.5 7.5 0 1 1 7.49989275 -0.040107000000000004 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49989275 -0.040107000000000004 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(231.6827,305.0066) rotate(-45)"><title>0.0172428, 0.973222, 0.00953471</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.4560275 0.8109615 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4560275 0.8109615 A 7.5 7.5 0 1 1 7.4865450000000004 -0.44904375 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4865450000000004 -0.44904375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(268.6715,270.4591) rotate(-45)"><title>0.0610958, 0.913649, 0.0252552</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.9541485000000005 2.80888125 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.9541485000000005 2.80888125 A 7.5 7.5 0 1 1 7.4057715 -1.18513575 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4057715 -1.18513575 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(250.1771,178.7967) rotate(-45)"><title>0.158891, 0.826176, 0.0149327</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 4.062721499999999 6.304308000000001 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.062721499999999 6.304308000000001 A 7.5 7.5 0 1 1 7.46701275 -0.702654 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.46701275 -0.702654 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(203.6521,131.0974) rotate(-45)"><title>0.237407, 0.761763, 0.000830301</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.5928209999999999 7.476534 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 0.5928209999999999 7.476534 A 7.5 7.5 0 1 1 7.499898 -0.03912675 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499898 -0.03912675 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(305.6602,306.7931) rotate(-45)"><title>0.983103, 0.0168967, 4.03523e-17</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 7.4577735 -0.7947427499999999 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4577735 -0.7947427499999999 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 -0.0 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(342.6490,266.0880) rotate(-45)"><title>0.969558, 0.030442, 8.0427e-09</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 7.36322325 -1.425813 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.36322325 -1.425813 A 7.5 7.5 0 0 1 7.5 -7.5e-07 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 -7.5e-07 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(379.6378,296.4660) rotate(-45)"><title>0.989504, 0.0104961, 4.77203e-10</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 7.4836965 -0.49425825 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4836965 -0.49425825 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 -0.0 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(393.5086,282.6870) rotate(-45)"><title>0.984102, 0.0158979, 5.50856e-10</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 7.462614 -0.747924 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.462614 -0.747924 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 -0.0 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(368.0788,260.0051) rotate(-45)"><title>0.966033, 0.0339675, 2.46777e-09</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 7.329835500000001 -1.5885547500000001 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.329835500000001 -1.5885547500000001 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 -0.0 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(435.1209,254.5807) rotate(-45)"><title>0.140442, 0.845987, 0.013571</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 4.7646127499999995 5.79210375 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 4.7646127499999995 5.79210375 A 7.5 7.5 0 1 1 7.472751 -0.6387419999999999 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.472751 -0.6387419999999999 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(401.5999,172.2247) rotate(-45)"><title>0.465911, 0.532988, 0.0011008</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.328619000000001 1.59415875 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -7.328619000000001 1.59415875 A 7.5 7.5 0 1 1 7.4998207500000005 -0.051873749999999996 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4998207500000005 -0.051873749999999996 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(490.6041,227.4485) rotate(-45)"><title>0.0790096, 0.913665, 0.00732492</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.594657 3.572184 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.594657 3.572184 A 7.5 7.5 0 1 1 7.49205825 -0.345057 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49205825 -0.345057 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(504.4749,225.5613) rotate(-45)"><title>0.0716509, 0.920249, 0.00810027</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.752715 3.26356275 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 6.752715 3.26356275 A 7.5 7.5 0 1 1 7.49028825 -0.38155125 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49028825 -0.38155125 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(546.0873,215.9234) rotate(-45)"><title>0.130704, 0.859832, 0.0094638</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.109867749999999 5.48992275 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 5.109867749999999 5.48992275 A 7.5 7.5 0 1 1 7.4867445 -0.4457085 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4867445 -0.4457085 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(525.2811,192.0468) rotate(-45)"><title>0.162613, 0.83496, 0.00242615</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 3.9141787500000005 6.3975937499999995 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9141787500000005 6.3975937499999995 A 7.5 7.5 0 1 1 7.4991285 -0.11432550000000001 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4991285 -0.11432550000000001 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(494.0718,183.3522) rotate(-45)"><title>0.224875, 0.773478, 0.00164734</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 1.1790862500000001 7.4067375 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 1.1790862500000001 7.4067375 A 7.5 7.5 0 1 1 7.499598 -0.07762725 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499598 -0.07762725 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(447.8358,138.1115) rotate(-45)"><title>0.344955, 0.653898, 0.00114707</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -4.21385475 6.2043075 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -4.21385475 6.2043075 A 7.5 7.5 0 1 1 7.499805 -0.054054000000000005 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.499805 -0.054054000000000005 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(376.7480,102.4453) rotate(-45)"><title>0.326796, 0.671849, 0.00135518</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.4801312500000003 6.64369575 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -3.4801312500000003 6.64369575 A 7.5 7.5 0 1 1 7.49972775 -0.06386025000000001 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49972775 -0.06386025000000001 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(290.2001,97.3180) rotate(-45)"><title>0.300978, 0.697392, 0.00163071</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.36139825 7.118553 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L -2.36139825 7.118553 A 7.5 7.5 0 1 1 7.49960625 -0.07684425 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49960625 -0.07684425 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(177.7166,53.7450) rotate(-45)"><title>0.237954, 0.736966, 0.0250799</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.567093 7.47852975 L 0 0" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0"></path><path d="M 0 0 L 0.567093 7.47852975 A 7.5 7.5 0 1 1 7.407071999999999 -1.17697875 L 0 0" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0"></path><path d="M 0 0 L 7.407071999999999 -1.17697875 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g><g id="tc2572e48bda143d8acc616bbf213f7e2" class="toytree-Annotation-Legend" transform="translate(576.8344634376251,163.7670763486784)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">low</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">middle</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">high</text></g><g transform="translate(26.419999999999998,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g></g><g transform="translate(340.0,42.0)"><text x="-138.10299999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Posterior ancestral category probabilities</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc354bb90ac624f89aa5a02caa8d3b47a";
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
        })(modules["toyplot.coordinates.Axis"],"tcf9f270476f94e4c9bb5a33f5d9ff565",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0145808930255444, "min": -0.11450861322727436}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Read the category probabilities

Each pie shows the posterior probabilities for one node. A nearly solid pie supports one category strongly; a divided pie means several categories remain plausible under the fitted model. The observed tips are solid because their supplied categories are treated as known.

The `expression_anc` column chooses the most probable category. Retain the full `expression_anc_posterior` when reporting support: a best category with probability 0.45 has a different interpretation from one with probability 0.98. The tuple order is stored in `fit.state_labels` and in the reconstructed feature's metadata.

These are **marginal probabilities for individual nodes**. Choosing the largest slice at every node does not produce a sampled evolutionary history. In particular, different best categories at adjacent nodes do not identify the number or timing of changes along their connecting branch.

## Ask about a particular ancestor

For a biological question, select the common ancestor of the relevant species rather than a node number remembered from a different tree. Here we compare the root with the most recent common ancestor of `r21` and `r20`. In an empirical study, replace those names with the taxa defining your focal clade.

The table answers “which categories are plausible at this ancestor?” Read all three probabilities before deciding whether high expression was already well supported at that point in the phylogeny.


```python
# Identify ancestors by their relationship to named species.
root = tree.treenode.idx
clade = tree.get_mrca_node("r21", "r20").idx
focal_nodes = [root, clade]

# Label the probability columns using the fitted model's category order.
probabilities = pd.DataFrame(
    node_data.loc[focal_nodes, "expression_anc_posterior"].tolist(),
    index=["root", "MRCA of r21 and r20"],
    columns=fit.state_labels,
)
probabilities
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
      <th>low</th>
      <th>middle</th>
      <th>high</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>root</th>
      <td>0.237954</td>
      <td>0.736966</td>
      <td>0.025080</td>
    </tr>
    <tr>
      <th>MRCA of r21 and r20</th>
      <td>0.487090</td>
      <td>0.512319</td>
      <td>0.000591</td>
    </tr>
  </tbody>
</table>
</div>



Here the root favors middle expression, while the focal ancestor has almost equal support for low and middle expression. Reporting that ambiguity preserves the central result for this clade; the probability of high expression is small at both ancestors.

## Interpret the underlying liability

Two ancestors can have the same most probable category while differing in their inferred position within that category's interval. Liability summaries describe this additional uncertainty about the continuous propensity. They use the fitted model's liability units; see [the model definition](pcm-fit-discrete-threshold.md#the-model) for the scale.

The plot shows posterior means and equal-tail 95% credible intervals for several ancestors. Salmon triangles show the simulated values that were withheld from the fit. In real data, those triangles would be unavailable.


```python
selected_nodes = np.linspace(tree.ntips, tree.nnodes - 1, 7, dtype=int)
canvas = toyplot.Canvas(width=820, height=420)
axes = canvas.cartesian(bounds=(145, 755, 45, 300), xlabel="Liability in identified units")
axes.y.ticks.locator = toyplot.locator.Explicit(
    np.arange(len(selected_nodes)),
    labels=[f"Node {i}" + (" (root)" if i == tree.nnodes - 1 else "") for i in selected_nodes],
)
axes.y.ticks.labels.angle = -90
for position, node in enumerate(selected_nodes):
    row = node_data.loc[node]
    axes.plot([row.expression_liability_lower, row.expression_liability_upper],
              [position, position], color="darkcyan", style={"stroke-width": 3})
    axes.scatterplot(row.expression_liability_mean, position, color="darkcyan", size=7)
    axes.scatterplot(truth.loc[node, "expression_liability"], position,
                     color="salmon", marker="^", size=9)
axes.plot([0, 0], [-0.5, len(selected_nodes) - 0.5], color="gray",
          style={"stroke-dasharray": "4,3"})
canvas.text(410, 25, "Posterior liability means and equal-tail 95% credible intervals")
canvas.text(410, 385, "Salmon triangles are simulated truth, withheld from fitting; dashed line is the fixed first cut.");
```


<div class="toyplot" id="ta77b99d47a13427aaeb75205066fb93f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="420.0px" viewBox="0 0 820.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta8aaa8bbfba5449c97f17114895e0886"><g class="toyplot-coordinates-Cartesian" id="t679cc0c62d334873948f2a4c2b62d1bd"><clipPath id="te1c5d5391c4d47c5b078f0bd75c2b4fe"><rect x="135.0" y="35.0" width="630.0" height="275.0"></rect></clipPath><g clip-path="url(#te1c5d5391c4d47c5b078f0bd75c2b4fe)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t5ca39b36cd044eeca17a88eed890192a"><g class="toyplot-Series"><path d="M 501.19709534741435 281.7857142857143 L 755.0 281.7857142857143" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t7aedd035a7aa443f9162ce84fcae7dcb"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(622.8965585068436, 281.7857142857143)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t122a90a55f234ff0ad3e5a28393a8cce"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(587.8635691613227, 281.7857142857143)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t5de9c412dbc040d9b70240b30687b67f"><g class="toyplot-Series"><path d="M 359.3619823232413 245.35714285714286 L 565.3056057583641 245.35714285714286" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t5d30aa7e78814872a9161a4540da2df3"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(460.47882654914946, 245.35714285714286)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t07c8aca7c90c4336849b966e19edb48c"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(494.65149655759217, 245.35714285714286)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="tce51106dfe0b43e8bcf5e20dced90bcc"><g class="toyplot-Series"><path d="M 421.0986296628507 208.92857142857142 L 648.0068425782057 208.92857142857142" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t6c73d9abc5b84386878d7c5f41000a9e"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(528.2814373224043, 208.92857142857142)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t540cdc51f09a478e8a405ee2ad0e8b5c"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(569.5558817557659, 208.92857142857142)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t0a8e7a4fa74f4f8db5eddece3f0ebdc9"><g class="toyplot-Series"><path d="M 174.16034633108006 172.5 L 431.88932644912495 172.5" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="tb4176220d43b40338755b30ea8804947"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(326.8244280027239, 172.5)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="tdad0cfec63ea482f96288236f57b39d7"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(182.2289090909113, 172.5)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="tdf2e3df5dea848969230678835573aa2"><g class="toyplot-Series"><path d="M 334.5412415505332 136.07142857142856 L 560.3816002827992 136.07142857142856" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="t138d5d2f1e1447c6b091cf6f9e79e433"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(447.89886237641616, 136.07142857142856)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t8f042ae8d9034f1ca277e5d563202803"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(433.417673290344, 136.07142857142856)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t6b0c3da0fad542578a1b50b2c377fad5"><g class="toyplot-Series"><path d="M 394.92139737134454 99.64285714285714 L 591.6324423913037 99.64285714285714" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="tb32f6697471d40faac7077b1c9315215"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(492.91347285458045, 99.64285714285714)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t5331a6647ad54848bc48599e5c02777d"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(473.7916964526022, 99.64285714285714)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-width:3" id="t3873b13de2a54aad98cd8b2d6cb82bce"><g class="toyplot-Series"><path d="M 354.01201186680737 63.21428571428571 L 637.114669607604 63.21428571428571" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:3"></path></g></g><g class="toyplot-mark-Point" id="tbe3cfdce02c640f7a1589f0eb3ab0f23"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(494.777483417143, 63.21428571428571)"><circle r="3.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t6a524fbe3050446cb59f2075cf0f3654"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(495.6237627726712, 63.21428571428571)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="t4606043610fe4d4a99f97d86103e685e"><g class="toyplot-Series"><path d="M 443.40320235972024 300.0 L 443.40320235972024 45.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t7643c39e6cf44bc9b5b0e429d90ddbcd" transform="translate(145.0,300.0)translate(0,10.0)"><line x1="29.16034633108006" y1="0" x2="610.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(149.20160117986012,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(298.40320235972024,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(447.6048035395803,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(596.8064047194405,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(305.0,22)"><text x="-74.016" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Liability in identified units</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t8deb91bbd9724e86a47bb389d220a24b" transform="translate(145.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="255.0" y2="0" style=""></line><g><g transform="translate(18.21428571428571,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 28</text></g><g transform="translate(54.64285714285714,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 32</text></g><g transform="translate(91.07142857142857,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 36</text></g><g transform="translate(127.5,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 41</text></g><g transform="translate(163.92857142857144,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 45</text></g><g transform="translate(200.35714285714286,-6)rotate(90)"><text x="-37.800000000000004" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 49</text></g><g transform="translate(236.7857142857143,-6)rotate(90)"><text x="-64.47" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Node 54 (root)</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="tbc72df8fb86b421b9f9f67febb8ec19f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,25.0)"><text x="-161.388" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Posterior liability means and equal-tail 95% credible intervals</text></g></g></g><g class="toyplot-mark-Text" id="t28e2ddaba3f441359a05f4c0c600fda8"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,385.0)"><text x="-238.09799999999998" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Salmon triangles are simulated truth, withheld from fitting; dashed line is the fixed first cut.</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "ta77b99d47a13427aaeb75205066fb93f";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "ta8aaa8bbfba5449c97f17114895e0886";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5ca39b36cd044eeca17a88eed890192a","data","plot data",["x", "y0"],[[0.38735437509162246, 2.088427973803411], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7aedd035a7aa443f9162ce84fcae7dcb","data","point",["x", "y0"],[[1.2030256694815702], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t122a90a55f234ff0ad3e5a28393a8cce","data","point",["x", "y0"],[[0.9682226307173332], [0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5de9c412dbc040d9b70240b30687b67f","data","plot data",["x", "y0"],[[-0.5632729097536195, 0.8170314690637437], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5d30aa7e78814872a9161a4540da2df3","data","point",["x", "y0"],[[0.1144466550921586], [1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t07c8aca7c90c4336849b966e19edb48c","data","point",["x", "y0"],[[0.34348354034145345], [1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tce51106dfe0b43e8bcf5e20dced90bcc","data","plot data",["x", "y0"],[[-0.14949285075018506, 1.3713233544446959], [2.0, 2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6c73d9abc5b84386878d7c5f41000a9e","data","point",["x", "y0"],[[0.5688828691614694], [2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t540cdc51f09a478e8a405ee2ad0e8b5c","data","point",["x", "y0"],[[0.8455182678902402], [2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0a8e7a4fa74f4f8db5eddece3f0ebdc9","data","plot data",["x", "y0"],[[-1.8045574169413388, -0.07716992190127689], [3.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb4176220d43b40338755b30ea8804947","data","point",["x", "y0"],[[-0.7813506921850152], [3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdad0cfec63ea482f96288236f57b39d7","data","point",["x", "y0"],[[-1.7504791584238266], [3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdf2e3df5dea848969230678835573aa2","data","plot data",["x", "y0"],[[-0.7296299768120832, 0.7840291055728252], [4.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t138d5d2f1e1447c6b091cf6f9e79e433","data","point",["x", "y0"],[[0.030131446185195438], [4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8f042ae8d9034f1ca277e5d563202803","data","point",["x", "y0"],[[-0.06692642029584395], [4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6b0c3da0fad542578a1b50b2c377fad5","data","plot data",["x", "y0"],[[-0.324941586450749, 0.9934829040667971], [5.0, 5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb32f6697471d40faac7077b1c9315215","data","point",["x", "y0"],[[0.33183471292091826], [5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t5331a6647ad54848bc48599e5c02777d","data","point",["x", "y0"],[[0.20367404808376788], [5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3873b13de2a54aad98cd8b2d6cb82bce","data","plot data",["x", "y0"],[[-0.5991302357751058, 1.2983202976110682], [6.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbe3cfdce02c640f7a1589f0eb3ab0f23","data","point",["x", "y0"],[[0.3443279472282068], [6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6a524fbe3050446cb59f2075cf0f3654","data","point",["x", "y0"],[[0.35], [6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4606043610fe4d4a99f97d86103e685e","data","plot data",["x", "y0"],[[0.0, 0.0], [-0.5, 6.5]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7643c39e6cf44bc9b5b0e429d90ddbcd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.088427973803411, "min": -2.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 610.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8deb91bbd9724e86a47bb389d220a24b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 6.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 255.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Each interval contains 95% of that node's marginal posterior liability distribution. It incorporates uncertainty in estimated cuts and the root. A fixed tree, fixed model values, and any supplied regime history remain assumptions of the reconstruction.

A liability interval and a category probability answer different questions. The upper cut can itself be uncertain, so classifying a mean liability using a mean cut does not reproduce the category probabilities. Reconstruction pairs liabilities with cuts from the same posterior draw, preserving their dependence.

### A known category leaves the liability uncertain

A tip can have category probability one while retaining a broad liability interval. The observation tells us which interval contains its liability, not the exact location within that interval. The same interpretation applies to an observed ancestral category.


```python
tip = 0
pd.Series({
    "observed category": observed.loc[tip],
    "category probabilities": node_data.loc[tip, "expression_anc_posterior"],
    "liability mean": node_data.loc[tip, "expression_liability_mean"],
    "liability lower": node_data.loc[tip, "expression_liability_lower"],
    "liability upper": node_data.loc[tip, "expression_liability_upper"],
})
```




    observed category                  middle
    category probabilities    (0.0, 1.0, 0.0)
    liability mean                   0.937347
    liability lower                  0.163835
    liability upper                  1.739792
    dtype: object



## How precisely is a category probability estimated?

Separate uncertainty about the ancestor from numerical precision. An estimated category probability of 0.5 means the category is uncertain, even if that probability has been calculated very precisely. `expression_anc_mcse` reports the Monte Carlo standard error of each estimated probability, in the same category order.


```python
# Compare the root's category probabilities with their numerical errors.
pd.DataFrame(
    {
        "posterior probability": node_data.loc[root, "expression_anc_posterior"],
        "Monte Carlo SE": node_data.loc[root, "expression_anc_mcse"],
    },
    index=pd.Index(fit.state_labels, name="category"),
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
      <th>posterior probability</th>
      <th>Monte Carlo SE</th>
    </tr>
    <tr>
      <th>category</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>low</th>
      <td>0.237954</td>
      <td>0.005058</td>
    </tr>
    <tr>
      <th>middle</th>
      <td>0.736966</td>
      <td>0.004745</td>
    </tr>
    <tr>
      <th>high</th>
      <td>0.025080</td>
      <td>0.000901</td>
    </tr>
  </tbody>
</table>
</div>



An undefined numerical error does not establish an exact probability of zero or one. Use the [shared probability-precision controls](pcm-fit-discrete-threshold-optimization.md#continue-until-checks-pass-or-a-sampling-budget-is-reached) when deciding whether a run is precise enough for the ancestral question. The full per-category results are available in `ancestral["probability_diagnostics"]`.

## Apply the reconstruction to your evolutionary question

Report support for the ancestors relevant to your hypothesis, together with the model used. A claim that a trait was present in a clade's common ancestor should show the probability of that category, rather than only a colored node or the selected best state. If your question concerns several ancestors jointly, their marginal probabilities cannot be multiplied as if the nodes were independent.

For sensitivity to the evolutionary assumptions, compare reconstructions from the appropriate fitted models. [Single-optimum OU](pcm-fit-discrete-threshold-ou.md#reconstruct-ancestors-from-the-same-fit) and [supplied-regime OU](pcm-fit-discrete-threshold-regime.md#reuse-the-fit-for-ancestral-reconstruction) examples show the same workflow: pass the OU result as `model_fit`. Its saved attraction, optimum, liability, and cutpoint draws are reused together. Under supplied regimes, the answer is conditional on the proposed regime history.

If plausible models support different ancestral categories, that dependence is part of the biological result. Likewise, these intervals describe uncertainty on the supplied phylogeny; they do not integrate uncertainty in tree topology or branch lengths. This method reconstructs node states and liabilities. It does not reconstruct continuous branch histories or date a trait's first origin.

## Validation

Ancestral category probabilities are checked against **independent small-tree posterior integrals** and stored **R `mvtnorm` Gaussian-rectangle references** under matched model assumptions. These checks include missing observations, observed internal nodes, exact zero branches, uncertain roots, and several estimated cuts. They verify the posterior probabilities themselves, separately from the fitting and execution checks summarized in the [fitting tutorial](pcm-fit-discrete-threshold.md#validation-and-practical-scope).

Repeated fits also test reported numerical precision. A **56-fit experiment** compared 352 root-category estimates with independent posterior integrals under BM, OU, and supplied regimes, including estimated cuts. All passed the reference-agreement checks. Conditional averaging reduced root-probability RMSE by **35–75%** across the seven tested cases; this improvement concerns numerical precision, not reduced biological uncertainty about the ancestor. The [root-probability validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold-root.md#completed-root-calibration) gives the targets, repeated-fit error checks, and complete outcomes.

Independent archive audits reproduced **15,104 ancestral probability vectors** from saved draws and verified their observation constraints. The [BM validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold.md) and [probability calibration record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold-ou-alpha.md#completed-probability-calibration) retain the study designs, numerical targets, and complete results.

<details markdown="1">
<summary>API and numerical reference details</summary>

The `infer_ancestral_states_discrete_threshold` and `PCMDiscreteThresholdMCMCFitResult` docstrings describe every argument, returned field, array shape, estimator option, and limitation. Read them with Python's `help`, or consult the [source reference](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/toytree/pcm/src/traits/fit_discrete_threshold_mcmc.py). The linked validation records contain the numerical derivations and full experimental evidence.

</details>

## References

- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Bayesian ancestral estimation with a latent liability.
- Robert, C. P. and Roberts, G. O. (2021). [Rao–Blackwellization in the MCMC era](https://arxiv.org/abs/2101.01011). Conditional expectation estimators and their relationship to Monte Carlo variance reduction.
