<div class="nb-md-page-hook" aria-hidden="true"></div>

# Reconstruct discrete ancestral states

What habitats might an ancestor have occupied? Was a structure more likely present or absent? `infer_ancestral_states_discrete_ctmc` answers these questions with a **probability for every state at each node**, conditional on an ER, SYM, or ARD evolutionary model.

We simulate a three-state character, hide its ancestral states, and reconstruct them from the observed tips. The main example teaches how to read probability pies. Smaller examples compare models and add a known internal observation. Begin with [CTMC fitting](pcm-fit-discrete.md) for rate estimation, or the [reconstruction overview](pcm-ancestral-state-reconstruction.md) to choose a different model. Likelihood-based reconstruction builds on [Felsenstein (1981) and Schluter et al. (1997)](#references).

## Example

For a tree with a categorical feature, a complete call is:

```python
result = tree.pcm.infer_ancestral_states_discrete_ctmc(
    "state", nstates=3, model="ER", state_names=["A", "B", "C"],
)
```

This method fits the model as part of reconstruction. The result contains `model_fit` and a node-indexed `data` table; the walkthrough below also makes the root assumption explicit.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## Simulate a character and first look at the truth

We use three states, A, B, and C, and an equal-rates CTMC on a 24-tip tree. The branch units are arbitrary time units. An off-diagonal rate of 0.45 means that a lineage in A has instantaneous rate 0.45 of changing to B and another 0.45 of changing to C. The total rate of leaving A is therefore 0.9. See [discrete fitting](pcm-fit-discrete.md) for the distinction between rates, transition probabilities, and stationary frequencies.

Unlike the usual tip-only simulation, `tips_only=False` retains simulated states at internal nodes. This makes the first plot a useful teaching reference. Those states will not be passed to the initial fitter.


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=80)
state_names = ["A", "B", "C"]
state_colors = {"A": "#66c2a5", "B": "#fc8d62", "C": "#8da0cb"}

# Save all-node truth separately; only tips will become observations.
truth = tree.pcm.simulate_discrete_trait(
    nstates=3, model="ER", rate_scalar=0.45, state_names=state_names,
    tips_only=False, name="state", seed=82,
)
tree.set_node_data("truth", truth, inplace=True)

canvas, axes, mark = tree.draw(
    width=650, height=370, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="Simulated truth at every node",
)
truth_mark = tree.annotate.add_node_markers(
    axes, size=9, color=[state_colors[value] for value in truth], mask=False,
)
truth_legend = tree.annotate.add_legend(axes, state_colors, label="State")
```


<div class="toyplot" id="td1fa150e3d664ace95680f80b07a64dc" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="370.0px" viewBox="0 0 650.0 370.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t838bd75f687048bfa53a87559e128cae"><g class="toyplot-coordinates-Cartesian" id="tf7cb7be63cc0471eae481c063fbb5c87"><clipPath id="td84406193f1846e088df424192c278ca"><rect x="34.94342925811199" y="50.0" width="550.0" height="270.0"></rect></clipPath><g clip-path="url(#td84406193f1846e088df424192c278ca)"></g><g class="toyplot-coordinates-Axis" id="t737f817e99c844e79f4f8bb7d076cfc6" transform="translate(34.94342925811199,320.0)rotate(-90.0)"><line x1="29.007975837054413" y1="0" x2="264.09005585662726" y2="0" style=""></line><g><line x1="29.007975837054413" y1="0" x2="29.007975837054413" y2="5.0" style=""></line><line x1="87.77849584194762" y1="0" x2="87.77849584194762" y2="5.0" style=""></line><line x1="146.54901584684083" y1="0" x2="146.54901584684083" y2="5.0" style=""></line><line x1="205.31953585173403" y1="0" x2="205.31953585173403" y2="5.0" style=""></line><line x1="264.09005585662726" y1="0" x2="264.09005585662726" y2="5.0" style=""></line></g><g><g transform="translate(29.007975837054413,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(87.77849584194762,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(146.54901584684083,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(205.31953585173403,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(264.09005585662726,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t957bcb0349464ec9b8ef410e95bdc32e"><clipPath id="tacb6c8e7e4c44a718652633cbdf57746"><rect x="35.0" y="35.0" width="580.0" height="300.0"></rect></clipPath><g clip-path="url(#tacb6c8e7e4c44a718652633cbdf57746)"><g class="toytree-mark-Toytree" id="t9bb2b3f5a42641a280cf709e3766c8e4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 66.7 123.1 L 55.9 123.1 L 55.9 291.0" id="24,0" style=""></path><path d="M 66.7 123.1 L 77.4 123.1 L 77.4 291.0" id="24,1" style=""></path><path d="M 115.0 156.7 L 98.9 156.7 L 98.9 291.0" id="26,2" style=""></path><path d="M 131.1 190.2 L 120.4 190.2 L 120.4 291.0" id="25,3" style=""></path><path d="M 131.1 190.2 L 141.9 190.2 L 141.9 291.0" id="25,4" style=""></path><path d="M 174.1 156.7 L 163.4 156.7 L 163.4 291.0" id="27,5" style=""></path><path d="M 174.1 156.7 L 184.9 156.7 L 184.9 291.0" id="27,6" style=""></path><path d="M 217.1 123.1 L 206.3 123.1 L 206.3 291.0" id="30,7" style=""></path><path d="M 217.1 123.1 L 227.8 123.1 L 227.8 291.0" id="30,8" style=""></path><path d="M 260.1 223.8 L 249.3 223.8 L 249.3 291.0" id="31,9" style=""></path><path d="M 260.1 223.8 L 270.8 223.8 L 270.8 291.0" id="31,10" style=""></path><path d="M 303.0 223.8 L 292.3 223.8 L 292.3 291.0" id="32,11" style=""></path><path d="M 303.0 223.8 L 313.8 223.8 L 313.8 291.0" id="32,12" style=""></path><path d="M 308.4 156.7 L 335.3 156.7 L 335.3 291.0" id="34,13" style=""></path><path d="M 372.9 223.8 L 356.8 223.8 L 356.8 291.0" id="36,14" style=""></path><path d="M 389.0 257.4 L 378.2 257.4 L 378.2 291.0" id="35,15" style=""></path><path d="M 389.0 257.4 L 399.7 257.4 L 399.7 291.0" id="35,16" style=""></path><path d="M 432.0 257.4 L 421.2 257.4 L 421.2 291.0" id="37,17" style=""></path><path d="M 432.0 257.4 L 442.7 257.4 L 442.7 291.0" id="37,18" style=""></path><path d="M 448.1 223.8 L 464.2 223.8 L 464.2 291.0" id="38,19" style=""></path><path d="M 509.8 190.2 L 485.7 190.2 L 485.7 291.0" id="42,20" style=""></path><path d="M 517.9 257.4 L 507.2 257.4 L 507.2 291.0" id="40,21" style=""></path><path d="M 517.9 257.4 L 528.6 257.4 L 528.6 291.0" id="40,22" style=""></path><path d="M 534.0 223.8 L 550.1 223.8 L 550.1 291.0" id="41,23" style=""></path><path d="M 105.6 89.5 L 66.7 89.5 L 66.7 123.1" id="29,24" style=""></path><path d="M 115.0 156.7 L 131.1 156.7 L 131.1 190.2" id="26,25" style=""></path><path d="M 144.6 123.1 L 115.0 123.1 L 115.0 156.7" id="28,26" style=""></path><path d="M 144.6 123.1 L 174.1 123.1 L 174.1 156.7" id="28,27" style=""></path><path d="M 105.6 89.5 L 144.6 89.5 L 144.6 123.1" id="29,28" style=""></path><path d="M 203.2 55.9 L 105.6 55.9 L 105.6 89.5" id="46,29" style=""></path><path d="M 300.7 89.5 L 217.1 89.5 L 217.1 123.1" id="45,30" style=""></path><path d="M 281.6 190.2 L 260.1 190.2 L 260.1 223.8" id="33,31" style=""></path><path d="M 281.6 190.2 L 303.0 190.2 L 303.0 223.8" id="33,32" style=""></path><path d="M 308.4 156.7 L 281.6 156.7 L 281.6 190.2" id="34,33" style=""></path><path d="M 384.3 123.1 L 308.4 123.1 L 308.4 156.7" id="44,34" style=""></path><path d="M 372.9 223.8 L 389.0 223.8 L 389.0 257.4" id="36,35" style=""></path><path d="M 410.5 190.2 L 372.9 190.2 L 372.9 223.8" id="39,36" style=""></path><path d="M 448.1 223.8 L 432.0 223.8 L 432.0 257.4" id="38,37" style=""></path><path d="M 410.5 190.2 L 448.1 190.2 L 448.1 223.8" id="39,38" style=""></path><path d="M 460.2 156.7 L 410.5 156.7 L 410.5 190.2" id="43,39" style=""></path><path d="M 534.0 223.8 L 517.9 223.8 L 517.9 257.4" id="41,40" style=""></path><path d="M 509.8 190.2 L 534.0 190.2 L 534.0 223.8" id="42,41" style=""></path><path d="M 460.2 156.7 L 509.8 156.7 L 509.8 190.2" id="43,42" style=""></path><path d="M 384.3 123.1 L 460.2 123.1 L 460.2 156.7" id="44,43" style=""></path><path d="M 300.7 89.5 L 384.3 89.5 L 384.3 123.1" id="45,44" style=""></path><path d="M 203.2 55.9 L 300.7 55.9 L 300.7 89.5" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9434,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(77.43,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(98.9166,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(120.403,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(141.89,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(163.376,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(184.863,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(206.349,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(227.836,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(249.323,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(270.809,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(292.296,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(313.782,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(335.269,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(356.755,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(378.242,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(399.729,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(421.215,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(442.702,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(464.188,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(485.675,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(507.161,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(528.648,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(550.135,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-Annotation-Markers" id="t5685a54651ee47e5b19fe78a1fdb1aa4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(55.9434,290.992)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(77.43,290.992)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(98.9166,290.992)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(120.403,290.992)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(141.89,290.992)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(163.376,290.992)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(184.863,290.992)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(206.349,290.992)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(227.836,290.992)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(249.323,290.992)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(270.809,290.992)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(292.296,290.992)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(313.782,290.992)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(335.269,290.992)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(356.755,290.992)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(378.242,290.992)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(399.729,290.992)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(421.215,290.992)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(442.702,290.992)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(464.188,290.992)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(485.675,290.992)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(507.161,290.992)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(528.648,290.992)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(550.135,290.992)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(66.6867,123.076)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(131.146,190.243)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(115.032,156.659)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(174.12,156.659)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(144.576,123.076)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(105.631,89.4931)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(217.093,123.076)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(260.066,223.826)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(303.039,223.826)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(281.552,190.243)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(308.411,156.659)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(388.985,257.409)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(372.87,223.826)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(431.958,257.409)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(448.073,223.826)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(410.472,190.243)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(517.905,257.409)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(534.02,223.826)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(509.847,190.243)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(460.16,156.659)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(384.285,123.076)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(300.689,89.4931)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(203.16,55.9099)"><circle r="4.5"></circle></g></g><g id="t803ab6631f654c63a28e778b6a301863" class="toytree-Annotation-Legend" transform="translate(572.7226285244406,155.0509841531592)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(13.082,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-98.41300000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Simulated truth at every node</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t838bd75f687048bfa53a87559e128cae";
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
        })(modules["toyplot.coordinates.Axis"],"t737f817e99c844e79f4f8bb7d076cfc6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.050279835390947, "min": -0.24679019204389566}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 270.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Next we retain only the tip values. This is the information available to the reconstruction, and the gray internal nodes mark what is unknown. Keeping this plot separate from the truth makes it easier to avoid unconsciously interpreting simulated ancestors as evidence.


```python
observed = truth.iloc[:tree.ntips].copy()
tree.set_node_data("state", observed, inplace=True)

canvas, axes, mark = tree.draw(
    width=650, height=370, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="Observed tips; unknown ancestors in gray",
)
observed_mark = tree.annotate.add_node_markers(
    axes, size=9, mask=False,
    color=[state_colors[observed.loc[node.idx]] if node.is_leaf()
           else "#dddddd" for node in tree],
)
observed_legend = tree.annotate.add_legend(axes, state_colors, label="State")
```


<div class="toyplot" id="t86d2e52787d64658810d09e6dbd106be" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="370.0px" viewBox="0 0 650.0 370.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf37a225a59574f6b96958a8b526082fb"><g class="toyplot-coordinates-Cartesian" id="td27b3f41e9614feeb4522cd0faa7a903"><clipPath id="tcf69bca48d1349f9bee9511da5aa4244"><rect x="34.94342925811199" y="50.0" width="550.0" height="270.0"></rect></clipPath><g clip-path="url(#tcf69bca48d1349f9bee9511da5aa4244)"></g><g class="toyplot-coordinates-Axis" id="tcddf221f52804108977f37500a68cf09" transform="translate(34.94342925811199,320.0)rotate(-90.0)"><line x1="29.007975837054413" y1="0" x2="264.09005585662726" y2="0" style=""></line><g><line x1="29.007975837054413" y1="0" x2="29.007975837054413" y2="5.0" style=""></line><line x1="87.77849584194762" y1="0" x2="87.77849584194762" y2="5.0" style=""></line><line x1="146.54901584684083" y1="0" x2="146.54901584684083" y2="5.0" style=""></line><line x1="205.31953585173403" y1="0" x2="205.31953585173403" y2="5.0" style=""></line><line x1="264.09005585662726" y1="0" x2="264.09005585662726" y2="5.0" style=""></line></g><g><g transform="translate(29.007975837054413,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(87.77849584194762,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(146.54901584684083,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(205.31953585173403,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(264.09005585662726,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7a2aa4e2e2214b6c8724e9f7f4ac148a"><clipPath id="tb6cecb0f4a324f498c07310e6ab2d163"><rect x="35.0" y="35.0" width="580.0" height="300.0"></rect></clipPath><g clip-path="url(#tb6cecb0f4a324f498c07310e6ab2d163)"><g class="toytree-mark-Toytree" id="t743ff6b287b34ae0a023300f0e5c82fa"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 66.7 123.1 L 55.9 123.1 L 55.9 291.0" id="24,0" style=""></path><path d="M 66.7 123.1 L 77.4 123.1 L 77.4 291.0" id="24,1" style=""></path><path d="M 115.0 156.7 L 98.9 156.7 L 98.9 291.0" id="26,2" style=""></path><path d="M 131.1 190.2 L 120.4 190.2 L 120.4 291.0" id="25,3" style=""></path><path d="M 131.1 190.2 L 141.9 190.2 L 141.9 291.0" id="25,4" style=""></path><path d="M 174.1 156.7 L 163.4 156.7 L 163.4 291.0" id="27,5" style=""></path><path d="M 174.1 156.7 L 184.9 156.7 L 184.9 291.0" id="27,6" style=""></path><path d="M 217.1 123.1 L 206.3 123.1 L 206.3 291.0" id="30,7" style=""></path><path d="M 217.1 123.1 L 227.8 123.1 L 227.8 291.0" id="30,8" style=""></path><path d="M 260.1 223.8 L 249.3 223.8 L 249.3 291.0" id="31,9" style=""></path><path d="M 260.1 223.8 L 270.8 223.8 L 270.8 291.0" id="31,10" style=""></path><path d="M 303.0 223.8 L 292.3 223.8 L 292.3 291.0" id="32,11" style=""></path><path d="M 303.0 223.8 L 313.8 223.8 L 313.8 291.0" id="32,12" style=""></path><path d="M 308.4 156.7 L 335.3 156.7 L 335.3 291.0" id="34,13" style=""></path><path d="M 372.9 223.8 L 356.8 223.8 L 356.8 291.0" id="36,14" style=""></path><path d="M 389.0 257.4 L 378.2 257.4 L 378.2 291.0" id="35,15" style=""></path><path d="M 389.0 257.4 L 399.7 257.4 L 399.7 291.0" id="35,16" style=""></path><path d="M 432.0 257.4 L 421.2 257.4 L 421.2 291.0" id="37,17" style=""></path><path d="M 432.0 257.4 L 442.7 257.4 L 442.7 291.0" id="37,18" style=""></path><path d="M 448.1 223.8 L 464.2 223.8 L 464.2 291.0" id="38,19" style=""></path><path d="M 509.8 190.2 L 485.7 190.2 L 485.7 291.0" id="42,20" style=""></path><path d="M 517.9 257.4 L 507.2 257.4 L 507.2 291.0" id="40,21" style=""></path><path d="M 517.9 257.4 L 528.6 257.4 L 528.6 291.0" id="40,22" style=""></path><path d="M 534.0 223.8 L 550.1 223.8 L 550.1 291.0" id="41,23" style=""></path><path d="M 105.6 89.5 L 66.7 89.5 L 66.7 123.1" id="29,24" style=""></path><path d="M 115.0 156.7 L 131.1 156.7 L 131.1 190.2" id="26,25" style=""></path><path d="M 144.6 123.1 L 115.0 123.1 L 115.0 156.7" id="28,26" style=""></path><path d="M 144.6 123.1 L 174.1 123.1 L 174.1 156.7" id="28,27" style=""></path><path d="M 105.6 89.5 L 144.6 89.5 L 144.6 123.1" id="29,28" style=""></path><path d="M 203.2 55.9 L 105.6 55.9 L 105.6 89.5" id="46,29" style=""></path><path d="M 300.7 89.5 L 217.1 89.5 L 217.1 123.1" id="45,30" style=""></path><path d="M 281.6 190.2 L 260.1 190.2 L 260.1 223.8" id="33,31" style=""></path><path d="M 281.6 190.2 L 303.0 190.2 L 303.0 223.8" id="33,32" style=""></path><path d="M 308.4 156.7 L 281.6 156.7 L 281.6 190.2" id="34,33" style=""></path><path d="M 384.3 123.1 L 308.4 123.1 L 308.4 156.7" id="44,34" style=""></path><path d="M 372.9 223.8 L 389.0 223.8 L 389.0 257.4" id="36,35" style=""></path><path d="M 410.5 190.2 L 372.9 190.2 L 372.9 223.8" id="39,36" style=""></path><path d="M 448.1 223.8 L 432.0 223.8 L 432.0 257.4" id="38,37" style=""></path><path d="M 410.5 190.2 L 448.1 190.2 L 448.1 223.8" id="39,38" style=""></path><path d="M 460.2 156.7 L 410.5 156.7 L 410.5 190.2" id="43,39" style=""></path><path d="M 534.0 223.8 L 517.9 223.8 L 517.9 257.4" id="41,40" style=""></path><path d="M 509.8 190.2 L 534.0 190.2 L 534.0 223.8" id="42,41" style=""></path><path d="M 460.2 156.7 L 509.8 156.7 L 509.8 190.2" id="43,42" style=""></path><path d="M 384.3 123.1 L 460.2 123.1 L 460.2 156.7" id="44,43" style=""></path><path d="M 300.7 89.5 L 384.3 89.5 L 384.3 123.1" id="45,44" style=""></path><path d="M 203.2 55.9 L 300.7 55.9 L 300.7 89.5" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9434,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(77.43,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(98.9166,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(120.403,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(141.89,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(163.376,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(184.863,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(206.349,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(227.836,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(249.323,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(270.809,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(292.296,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(313.782,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(335.269,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(356.755,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(378.242,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(399.729,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(421.215,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(442.702,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(464.188,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(485.675,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(507.161,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(528.648,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(550.135,290.992)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-Annotation-Markers" id="t171a416e7b30496fa5cfee0880cae426" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(55.9434,290.992)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(77.43,290.992)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(98.9166,290.992)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(120.403,290.992)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(141.89,290.992)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(163.376,290.992)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(184.863,290.992)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(206.349,290.992)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(227.836,290.992)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(249.323,290.992)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(270.809,290.992)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(292.296,290.992)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(313.782,290.992)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(335.269,290.992)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(356.755,290.992)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(378.242,290.992)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(399.729,290.992)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(421.215,290.992)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(442.702,290.992)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(464.188,290.992)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(485.675,290.992)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(507.161,290.992)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(528.648,290.992)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(550.135,290.992)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(66.6867,123.076)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(131.146,190.243)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(115.032,156.659)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(174.12,156.659)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(144.576,123.076)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(105.631,89.4931)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(217.093,123.076)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(260.066,223.826)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(303.039,223.826)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(281.552,190.243)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(308.411,156.659)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(388.985,257.409)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(372.87,223.826)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(431.958,257.409)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(448.073,223.826)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(410.472,190.243)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(517.905,257.409)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(534.02,223.826)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(509.847,190.243)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(460.16,156.659)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(384.285,123.076)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(300.689,89.4931)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0" transform="translate(203.16,55.9099)"><circle r="4.5"></circle></g></g><g id="ta043a6de3cd84519978af53226f203dc" class="toytree-Annotation-Legend" transform="translate(572.7226285244406,155.0509841531592)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(13.082,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-141.596" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed tips; unknown ancestors in gray</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf37a225a59574f6b96958a8b526082fb";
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
        })(modules["toyplot.coordinates.Axis"],"tcddf221f52804108977f37500a68cf09",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.050279835390947, "min": -0.24679019204389566}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 270.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit the model and display ancestral probabilities

`infer_ancestral_states_discrete_ctmc` fits the requested model and returns both `model_fit` and a node-data table. With `inplace=True`, it also stores the reconstructed features on the tree for plotting. `state_names` fixes the order of states in Q and in each posterior tuple. A feature name reads observations from the tree; a labeled Series aligns by explicit node name or index, not by its current row order. Duplicate or ambiguous identities are errors.

We fit ER first because it matches the generating model. In empirical work, that agreement would be an assumption to investigate. Missing observations are marginalized; entered internal states are fixed constraints. Branch lengths must be finite and nonnegative, and rates are per branch-time unit. A zero branch allows no change.

Here we explicitly give A, B, and C equal root probabilities. We will keep this **same uniform root prior** when comparing ER, SYM, and ARD, so the comparison changes rate constraints while retaining the root assumption. If `root_prior=None`, the fitter instead uses the unique stationary distribution implied by each candidate Q; that is a different assumption, particularly for ARD. A one-hot prior can fix a known root state. Inspect the prior and fitted rates before interpreting an ancestral pie.


```python
root_prior = np.full(3, 1 / 3)
selected_nodes = [24, 45, 46]  # Parent of tips 0 and 1, an older clade, and the root.

discrete = tree.pcm.infer_ancestral_states_discrete_ctmc('state', nstates=3,
    state_names=state_names, model='ER', root_prior=root_prior, inplace=True)
pd.Series({'converged': discrete['model_fit'].converged,
           'boundary': discrete['model_fit'].boundary,
           'state_order': discrete['model_fit'].state_labels,
           'root_prior': discrete['model_fit'].root_prior})
```




    converged                                                   True
    boundary                                                   False
    state_order                                            (A, B, C)
    root_prior     [0.3333333333333333, 0.3333333333333333, 0.333...
    dtype: object




```python
canvas, axes, mark = tree.draw(
    width=680, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label='ER ancestral state probabilities',
)
# Each pie represents one node's probability distribution.
posterior_mark = tree.annotate.add_node_pie_markers(
    axes, np.array(discrete["data"].state_anc_posterior.tolist()),
    colors=[toytree.color.ToyColor(value) for value in list(state_colors.values())],
    size=[8 if node.is_leaf() else 15 for node in tree],
    mask=False, istroke_width=0.3,
)
posterior_legend = tree.annotate.add_legend(
    axes, dict(zip(state_names, list(state_colors.values()))), side="height", label="State",
)
tree.annotate.add_node_labels(
    axes, labels=[str(node.idx) if node.idx in selected_nodes else "" for node in tree],
    mask=False, yshift=-16,
);
```


<div class="toyplot" id="t3ddc5061e71544d5b0e9cb8ba09fe602" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="390.0px" viewBox="0 0 680.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td95454b21da14b72bea7534f334938e0"><g class="toyplot-coordinates-Cartesian" id="t95a5adab117148f5a1e78d4a03803a21"><clipPath id="td43eb95659be479cb71799be00e116d1"><rect x="34.94883787186532" y="50.0" width="580.0" height="290.0"></rect></clipPath><g clip-path="url(#td43eb95659be479cb71799be00e116d1)"></g><g class="toyplot-coordinates-Axis" id="t9a50103b7f804dc792b289e525af39cf" transform="translate(34.94883787186532,340.0)rotate(-90.0)"><line x1="29.038246139492284" y1="0" x2="282.90066647863006" y2="0" style=""></line><g><line x1="29.038246139492284" y1="0" x2="29.038246139492284" y2="5.0" style=""></line><line x1="92.50385122427673" y1="0" x2="92.50385122427673" y2="5.0" style=""></line><line x1="155.96945630906117" y1="0" x2="155.96945630906117" y2="5.0" style=""></line><line x1="219.43506139384564" y1="0" x2="219.43506139384564" y2="5.0" style=""></line><line x1="282.90066647863006" y1="0" x2="282.90066647863006" y2="5.0" style=""></line></g><g><g transform="translate(29.038246139492284,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(92.50385122427673,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(155.96945630906117,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(219.43506139384564,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(282.90066647863006,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tdfd611001b864e96be6a99243068380e"><clipPath id="t553baa3d5eb64ef394a238071148427f"><rect x="35.0" y="35.0" width="610.0" height="320.0"></rect></clipPath><g clip-path="url(#t553baa3d5eb64ef394a238071148427f)"><g class="toytree-mark-Toytree" id="t2a84860d20b545ea87c28c128d77c768"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 67.3 129.6 L 55.9 129.6 L 55.9 311.0" id="24,0" style=""></path><path d="M 67.3 129.6 L 78.7 129.6 L 78.7 311.0" id="24,1" style=""></path><path d="M 118.6 165.9 L 101.5 165.9 L 101.5 311.0" id="26,2" style=""></path><path d="M 135.7 202.2 L 124.3 202.2 L 124.3 311.0" id="25,3" style=""></path><path d="M 135.7 202.2 L 147.1 202.2 L 147.1 311.0" id="25,4" style=""></path><path d="M 181.3 165.9 L 169.9 165.9 L 169.9 311.0" id="27,5" style=""></path><path d="M 181.3 165.9 L 192.7 165.9 L 192.7 311.0" id="27,6" style=""></path><path d="M 226.9 129.6 L 215.5 129.6 L 215.5 311.0" id="30,7" style=""></path><path d="M 226.9 129.6 L 238.3 129.6 L 238.3 311.0" id="30,8" style=""></path><path d="M 272.4 238.4 L 261.0 238.4 L 261.0 311.0" id="31,9" style=""></path><path d="M 272.4 238.4 L 283.8 238.4 L 283.8 311.0" id="31,10" style=""></path><path d="M 318.0 238.4 L 306.6 238.4 L 306.6 311.0" id="32,11" style=""></path><path d="M 318.0 238.4 L 329.4 238.4 L 329.4 311.0" id="32,12" style=""></path><path d="M 323.7 165.9 L 352.2 165.9 L 352.2 311.0" id="34,13" style=""></path><path d="M 392.1 238.4 L 375.0 238.4 L 375.0 311.0" id="36,14" style=""></path><path d="M 409.2 274.7 L 397.8 274.7 L 397.8 311.0" id="35,15" style=""></path><path d="M 409.2 274.7 L 420.6 274.7 L 420.6 311.0" id="35,16" style=""></path><path d="M 454.8 274.7 L 443.4 274.7 L 443.4 311.0" id="37,17" style=""></path><path d="M 454.8 274.7 L 466.1 274.7 L 466.1 311.0" id="37,18" style=""></path><path d="M 471.8 238.4 L 488.9 238.4 L 488.9 311.0" id="38,19" style=""></path><path d="M 537.4 202.2 L 511.7 202.2 L 511.7 311.0" id="42,20" style=""></path><path d="M 545.9 274.7 L 534.5 274.7 L 534.5 311.0" id="40,21" style=""></path><path d="M 545.9 274.7 L 557.3 274.7 L 557.3 311.0" id="40,22" style=""></path><path d="M 563.0 238.4 L 580.1 238.4 L 580.1 311.0" id="41,23" style=""></path><path d="M 108.6 93.4 L 67.3 93.4 L 67.3 129.6" id="29,24" style=""></path><path d="M 118.6 165.9 L 135.7 165.9 L 135.7 202.2" id="26,25" style=""></path><path d="M 150.0 129.6 L 118.6 129.6 L 118.6 165.9" id="28,26" style=""></path><path d="M 150.0 129.6 L 181.3 129.6 L 181.3 165.9" id="28,27" style=""></path><path d="M 108.6 93.4 L 150.0 93.4 L 150.0 129.6" id="29,28" style=""></path><path d="M 212.1 57.1 L 108.6 57.1 L 108.6 93.4" id="46,29" style=""></path><path d="M 315.5 93.4 L 226.9 93.4 L 226.9 129.6" id="45,30" style=""></path><path d="M 295.2 202.2 L 272.4 202.2 L 272.4 238.4" id="33,31" style=""></path><path d="M 295.2 202.2 L 318.0 202.2 L 318.0 238.4" id="33,32" style=""></path><path d="M 323.7 165.9 L 295.2 165.9 L 295.2 202.2" id="34,33" style=""></path><path d="M 404.2 129.6 L 323.7 129.6 L 323.7 165.9" id="44,34" style=""></path><path d="M 392.1 238.4 L 409.2 238.4 L 409.2 274.7" id="36,35" style=""></path><path d="M 432.0 202.2 L 392.1 202.2 L 392.1 238.4" id="39,36" style=""></path><path d="M 471.8 238.4 L 454.8 238.4 L 454.8 274.7" id="38,37" style=""></path><path d="M 432.0 202.2 L 471.8 202.2 L 471.8 238.4" id="39,38" style=""></path><path d="M 484.7 165.9 L 432.0 165.9 L 432.0 202.2" id="43,39" style=""></path><path d="M 563.0 238.4 L 545.9 238.4 L 545.9 274.7" id="41,40" style=""></path><path d="M 537.4 202.2 L 563.0 202.2 L 563.0 238.4" id="42,41" style=""></path><path d="M 484.7 165.9 L 537.4 165.9 L 537.4 202.2" id="43,42" style=""></path><path d="M 404.2 129.6 L 484.7 129.6 L 484.7 165.9" id="44,43" style=""></path><path d="M 315.5 93.4 L 404.2 93.4 L 404.2 129.6" id="45,44" style=""></path><path d="M 212.1 57.1 L 315.5 57.1 L 315.5 93.4" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9488,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(78.7376,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(101.526,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(124.315,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(147.104,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(169.892,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(192.681,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(215.47,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(238.259,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(261.047,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(283.836,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(306.625,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(329.413,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(352.202,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(374.991,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(397.78,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(420.568,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(443.357,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(466.146,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(488.934,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(511.723,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(534.512,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(557.301,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(580.089,310.962)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-mark-PieCharts" id="tfb86db1bb7644cfdb31df0865770be87"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(55.9488,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(78.7376,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(101.5263,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(124.3150,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(147.1037,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(169.8924,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(192.6811,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(215.4698,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(238.2585,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(261.0473,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(283.8360,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(306.6247,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(329.4134,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(352.2021,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(374.9908,310.9618) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(397.7795,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(420.5683,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(443.3570,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(466.1457,310.9618) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(488.9344,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(511.7231,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(534.5118,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(557.3005,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(580.0893,310.9618) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(67.3432,129.6315) rotate(-45)"><title>0.275718, 0.475988, 0.248295</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -1.20665925 7.40229525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.20665925 7.40229525 A 7.5 7.5 0 0 1 0.08036325 -7.4995695 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.08036325 -7.4995695 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(135.7093,202.1636) rotate(-45)"><title>0.433071, 0.23007, 0.336858</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -6.84655875 3.061803 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.84655875 3.061803 A 7.5 7.5 0 0 1 -3.8929275 -6.410547 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.8929275 -6.410547 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(118.6178,165.8975) rotate(-45)"><title>0.422206, 0.301067, 0.276727</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -6.6217515 3.52170525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.6217515 3.52170525 A 7.5 7.5 0 0 1 -1.25358225 -7.394493000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.25358225 -7.394493000000001 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(181.2868,165.8975) rotate(-45)"><title>0.264325, 0.513812, 0.221863</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -0.67413075 7.4696415 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.67413075 7.4696415 A 7.5 7.5 0 1 1 1.31904 -7.3830975 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.31904 -7.3830975 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(149.9523,129.6315) rotate(-45)"><title>0.32871, 0.422398, 0.248893</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.559743 6.601380750000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.559743 6.601380750000001 A 7.5 7.5 0 0 1 0.05217825 -7.4998185 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.05217825 -7.4998185 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(108.6477,93.3654) rotate(-45)"><title>0.305396, 0.437306, 0.257299</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.5580654999999997 7.05026925 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.5580654999999997 7.05026925 A 7.5 7.5 0 0 1 -0.34383074999999996 -7.4921145 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.34383074999999996 -7.4921145 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(226.8642,129.6315) rotate(-45)"><title>0.34488, 0.375588, 0.279531</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -4.210953 6.206277 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.210953 6.206277 A 7.5 7.5 0 0 1 -1.3836600000000001 -7.3712610000000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.3836600000000001 -7.3712610000000005 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(272.4416,238.4296) rotate(-45)"><title>0.564154, 0.328221, 0.107625</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.8989005 -2.9419665 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.8989005 -2.9419665 A 7.5 7.5 0 0 1 5.8495282500000005 -4.69393425 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.8495282500000005 -4.69393425 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(318.0190,238.4296) rotate(-45)"><title>0.798553, 0.121716, 0.0797311</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 2.25269175 -7.1536965 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.25269175 -7.1536965 A 7.5 7.5 0 0 1 6.57839475 -3.6020445 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.57839475 -3.6020445 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(295.2303,202.1636) rotate(-45)"><title>0.609144, 0.260447, 0.130408</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -5.80446525 -4.749546 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -5.80446525 -4.749546 A 7.5 7.5 0 0 1 5.1200655 -5.48041275 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.1200655 -5.48041275 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(323.7162,165.8975) rotate(-45)"><title>0.418667, 0.350259, 0.231073</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -6.5418135 3.668061 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.5418135 3.668061 A 7.5 7.5 0 0 1 0.88979025 -7.44703125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.88979025 -7.44703125 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(409.1739,274.6957) rotate(-45)"><title>0.106471, 0.432759, 0.46077</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.883438 4.651361250000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.883438 4.651361250000001 A 7.5 7.5 0 0 1 -7.2733125 -1.8300075 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.2733125 -1.8300075 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(392.0824,238.4296) rotate(-45)"><title>0.266854, 0.346381, 0.386764</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -0.792753 7.457985 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.792753 7.457985 A 7.5 7.5 0 0 1 -5.68047375 -4.897164 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.68047375 -4.897164 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(454.7513,274.6957) rotate(-45)"><title>0.0273358, 0.911547, 0.0611172</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.3896465 1.281846 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.3896465 1.281846 A 7.5 7.5 0 1 1 6.953772000000001 -2.80981425 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.953772000000001 -2.80981425 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(471.8429,238.4296) rotate(-45)"><title>0.109558, 0.493009, 0.397433</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.792091 4.76462775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.792091 4.76462775 A 7.5 7.5 0 0 1 -5.99573325 -4.50568275 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.99573325 -4.50568275 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(431.9626,202.1636) rotate(-45)"><title>0.184455, 0.374338, 0.441207</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 3.0021585 6.87292125 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0021585 6.87292125 A 7.5 7.5 0 0 1 -6.994054500000001 -2.70798825 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -6.994054500000001 -2.70798825 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(545.9062,274.6957) rotate(-45)"><title>0.0119335, 0.0127108, 0.975356</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.47892725 0.56182425 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.47892725 0.56182425 A 7.5 7.5 0 0 1 7.410266249999999 1.156698 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 7.410266249999999 1.156698 A 7.5 7.5 0 1 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(562.9977,238.4296) rotate(-45)"><title>0.0450729, 0.0516973, 0.90323</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.2012427500000005 2.0957339999999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.2012427500000005 2.0957339999999998 A 7.5 7.5 0 0 1 6.15583275 4.28435775 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.15583275 4.28435775 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(537.3604,202.1636) rotate(-45)"><title>0.107761, 0.136446, 0.755793</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.84552925 4.6989135 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.84552925 4.6989135 A 7.5 7.5 0 0 1 0.27293775 7.495032 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.27293775 7.495032 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(484.6615,165.8975) rotate(-45)"><title>0.196073, 0.282798, 0.521129</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 2.49288825 7.07357775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.49288825 7.07357775 A 7.5 7.5 0 0 1 -7.43400525 0.9927547499999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.43400525 0.9927547499999999 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(404.1889,129.6315) rotate(-45)"><title>0.313294, 0.338771, 0.347935</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.90464125 6.9146985 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.90464125 6.9146985 A 7.5 7.5 0 0 1 -4.32931125 -6.124301249999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.32931125 -6.124301249999999 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(315.5265,93.3654) rotate(-45)"><title>0.324717, 0.372725, 0.302557</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.39305775 6.6885840000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.39305775 6.6885840000000005 A 7.5 7.5 0 0 1 -2.4319365 -7.0947645 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.4319365 -7.0947645 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(212.0871,57.0993) rotate(-45)"><title>0.316945, 0.397565, 0.285489</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.0625155 6.84624 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.0625155 6.84624 A 7.5 7.5 0 0 1 -1.65857025 -7.31431125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.65857025 -7.31431125 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g><g id="t33f44fdd7f1248e286a6475bf5fd86e8" class="toytree-Annotation-Legend" transform="translate(602.6772502550499,165.63054369093882)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(13.082,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g><g class="toyplot-mark-Text" id="tbd4b3275950f4553bfed183bf3a324cb"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(67.34319466280411,129.6314536182664)"><text x="-6.672000000000001" y="-12.934000000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">24</text></g><g class="toyplot-Datum" transform="translate(315.52652851543974,93.36539356981815)"><text x="-6.672000000000001" y="-12.934000000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">45</text></g><g class="toyplot-Datum" transform="translate(212.08713327269845,57.09933352136994)"><text x="-6.672000000000001" y="-12.934000000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">46</text></g></g></g></g><g transform="translate(340.0,42.0)"><text x="-104.258" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">ER ancestral state probabilities</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "td95454b21da14b72bea7534f334938e0";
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
        })(modules["toyplot.coordinates.Axis"],"t9a50103b7f804dc792b289e525af39cf",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0559305588585017, "min": -0.22877152199762174}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


A solid pie at an observed tip simply reproduces its known state. An internal pie split among colors expresses uncertainty: its largest wedge is the most probable state **under this fitted model**, not a verified ancestral observation. A sharply concentrated pie can still be wrong if the model, tree, or tip data are wrong.

The root pie need not equal the root prior. The prior enters before the tip evidence; the root posterior incorporates that evidence. With an explicitly fixed root state, the posterior would instead be constrained to that state.


```python
discrete['data'].tail()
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
      <th>state_anc</th>
      <th>state_anc_posterior</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>42</th>
      <td>C</td>
      <td>(0.10776102154769263, 0.13644578702559476, 0.7...</td>
    </tr>
    <tr>
      <th>43</th>
      <td>C</td>
      <td>(0.19607331230405298, 0.28279776388058636, 0.5...</td>
    </tr>
    <tr>
      <th>44</th>
      <td>C</td>
      <td>(0.3132936160587206, 0.3387709439954424, 0.347...</td>
    </tr>
    <tr>
      <th>45</th>
      <td>B</td>
      <td>(0.32471739586328974, 0.37272527640670305, 0.3...</td>
    </tr>
    <tr>
      <th>46</th>
      <td>B</td>
      <td>(0.31694530310583774, 0.3975653634435764, 0.28...</td>
    </tr>
  </tbody>
</table>
</div>



### Compare ER, SYM, and ARD on the same observations

ER estimates one shared off-diagonal rate. SYM allows each pair of states to have its own rate, while requiring the two directions within a pair to match. ARD allows a separate rate in each direction. For three states these models estimate **one, three, and six rates**, respectively. The diagonal of Q is minus the sum of the other entries in its row, so it is not an additional parameter. More freedom can improve the likelihood while increasing the risk of weakly identified rates.

We keep the original tip feature `state` as input to every fit. The reconstructed `state_anc` feature is an output, not new evidence. All three fits use the same observations, state order, branch units, and uniform root prior. The AIC table summarizes relative support among these candidates; it does not measure whether an ancestral state is historically correct. Check convergence and boundary flags as well as model weight. See [discrete fitting](pcm-fit-discrete.md) for a fuller interpretation of transition rates and model selection.


```python
discrete_models = {'ER': discrete}
for model in ['SYM', 'ARD']:
    discrete_models[model] = tree.pcm.infer_ancestral_states_discrete_ctmc(
        'state', nstates=3, state_names=state_names, model=model,
        root_prior=root_prior)

discrete_comparison = toytree.pcm.aic_table(
    [result['model_fit'] for result in discrete_models.values()],
    nobs=tree.ntips, rank_by='AIC')
discrete_comparison[['model', 'loglik', 'k', 'dAIC', 'weight_AIC', 'converged']]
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
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ER</td>
      <td>-25.591719</td>
      <td>1</td>
      <td>0.000000</td>
      <td>0.816817</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>-25.163786</td>
      <td>3</td>
      <td>3.144133</td>
      <td>0.169584</td>
      <td>True</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-24.687131</td>
      <td>6</td>
      <td>8.190823</td>
      <td>0.013599</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame([
    {'model': model, 'boundary': result['model_fit'].boundary,
     'optimizer_message': result['model_fit'].optimizer_message}
    for model, result in discrete_models.items()
]).set_index('model')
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
      <th>boundary</th>
      <th>optimizer_message</th>
    </tr>
    <tr>
      <th>model</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>ER</th>
      <td>False</td>
      <td>CONVERGENCE: NORM_OF_PROJECTED_GRADIENT_&lt;=_PGTOL</td>
    </tr>
    <tr>
      <th>SYM</th>
      <td>False</td>
      <td>CONVERGENCE: NORM_OF_PROJECTED_GRADIENT_&lt;=_PGTOL</td>
    </tr>
    <tr>
      <th>ARD</th>
      <td>False</td>
      <td>CONVERGENCE: REL_REDUCTION_OF_F_&lt;=_FACTR*EPSMCH</td>
    </tr>
  </tbody>
</table>
</div>



The labeled nodes on the ER tree provide three places to compare the reconstructions: node 24 is the immediate ancestor of tips 0 and 1, node 45 is an older clade ancestor, and node 46 is the root. Despite having two directly observed descendants, node 24 has long descendant branches and substantial uncertainty; being one node away from an observation does not necessarily make its state easy to infer. Each bar below sums to one. Its colored segments are the conditional probabilities of A (green), B (orange), and C (blue), using the same palette as the tree.

Compare models **within a panel**, then compare the depths of the nodes. A change in the largest segment means that choosing a different evolutionary model changes the most probable ancestral state. Smaller changes still matter when a biological interpretation depends on a probability threshold. A flexible model can give a sharper or a more diffuse reconstruction; neither shape by itself establishes better accuracy.


```python
canvas = toyplot.Canvas(width=820, height=310)
for panel, node_idx in enumerate(selected_nodes):
    left = 55 + panel * 270
    axes = canvas.cartesian(bounds=(left, left + 205, 45, 240),
        ymin=0, ymax=1, ylabel='State probability' if panel == 0 else None,
        label=f'Node {node_idx}' + (' (root)' if node_idx == 46 else ''))
    probabilities = np.array([
        result['data'].loc[node_idx, 'state_anc_posterior']
        for result in discrete_models.values()])
    axes.bars(np.arange(3), probabilities,
        color=[toytree.color.ToyColor(color) for color in state_colors.values()])
    axes.x.ticks.locator = toyplot.locator.Explicit([0, 1, 2], ['ER', 'SYM', 'ARD'])
    axes.y.ticks.locator = toyplot.locator.Explicit([0, 0.5, 1]);
```


<div class="toyplot" id="t88597c1b2f194fcdbf005789171d2f06" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="310.0px" viewBox="0 0 820.0 310.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb4ff61849342430594b8a2662f4468df"><g class="toyplot-coordinates-Cartesian" id="t80d3ed5e829e4221b3159ee3bd0d984a"><clipPath id="ta3d61b5ad2184db1a49add31d9f5f575"><rect x="45.0" y="35.0" width="225.0" height="215.0"></rect></clipPath><g clip-path="url(#ta3d61b5ad2184db1a49add31d9f5f575)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="tb3a1c42bbcee459d96998cb7d52ffaf0"><g class="toyplot-Series"><rect class="toyplot-Datum" x="55.0" y="186.23501381383244" width="68.33333333333333" height="53.76498618616756" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="123.33333333333333" y="155.70017891777525" width="68.33333333333333" height="84.29982108222475" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="191.66666666666666" y="174.50404674271417" width="68.33333333333334" height="65.49595325728583" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g><g class="toyplot-Series"><rect class="toyplot-Datum" x="55.0" y="93.41744874064341" width="68.33333333333333" height="92.81756507318903" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="123.33333333333333" y="82.7236294079503" width="68.33333333333333" height="72.97654950982495" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="191.66666666666666" y="87.78258067927379" width="68.33333333333334" height="86.72146606344037" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g><g class="toyplot-Series"><rect class="toyplot-Datum" x="55.0" y="44.99999999999996" width="68.33333333333333" height="48.41744874064345" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="123.33333333333333" y="44.99999999999979" width="68.33333333333333" height="37.72362940795051" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="191.66666666666666" y="44.99999999999987" width="68.33333333333334" height="42.78258067927392" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g></g><g class="toyplot-coordinates-Axis" id="tc546529ddb544dd39d8e14d485bd8dfe" transform="translate(55.0,240.0)translate(0,10.0)"><line x1="0" y1="0" x2="205.0" y2="0" style=""></line><g><g transform="translate(34.166666666666664,6)"><text x="-6.945" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">ER</text></g><g transform="translate(102.5,6)"><text x="-10.835" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">SYM</text></g><g transform="translate(170.83333333333334,6)"><text x="-10.555000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">ARD</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t308a1f7c7fdf444699a9fe06920cd252" transform="translate(55.0,240.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="195.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(97.5,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(97.5,-22)"><text x="-47.01" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State probability</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(157.5,37.0)"><text x="-27.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Node 24</text></g></g><g class="toyplot-coordinates-Cartesian" id="t8623b25abd1c4e2d9e832d9388537cba"><clipPath id="t4355c47d18ec46d3a99b07761a7dc0dd"><rect x="315.0" y="35.0" width="225.0" height="215.0"></rect></clipPath><g clip-path="url(#t4355c47d18ec46d3a99b07761a7dc0dd)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="t1854ca0f3856458da90563a6c73f9f4f"><g class="toyplot-Series"><rect class="toyplot-Datum" x="325.0" y="176.6801078066585" width="68.33333333333337" height="63.3198921933415" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="393.33333333333337" y="158.4265065537242" width="68.33333333333326" height="81.57349344627579" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="461.66666666666663" y="180.6083495218609" width="68.33333333333337" height="59.3916504781391" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g><g class="toyplot-Series"><rect class="toyplot-Datum" x="325.0" y="103.9986789073514" width="68.33333333333337" height="72.6814288993071" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="393.33333333333337" y="82.11390587481046" width="68.33333333333326" height="76.31260067891375" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="461.66666666666663" y="100.10250509357479" width="68.33333333333337" height="80.50584442828611" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g><g class="toyplot-Series"><rect class="toyplot-Datum" x="325.0" y="44.9999999999997" width="68.33333333333337" height="58.9986789073517" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="393.33333333333337" y="45.000000000000085" width="68.33333333333326" height="37.11390587481037" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="461.66666666666663" y="44.99999999999965" width="68.33333333333337" height="55.10250509357514" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g></g><g class="toyplot-coordinates-Axis" id="t815cfdee836e4fb190ef1a2a114dcc92" transform="translate(325.0,240.0)translate(0,10.0)"><line x1="0" y1="0" x2="205.0" y2="0" style=""></line><g><g transform="translate(34.166666666666664,6)"><text x="-6.945" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">ER</text></g><g transform="translate(102.5,6)"><text x="-10.835" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">SYM</text></g><g transform="translate(170.83333333333334,6)"><text x="-10.555000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">ARD</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tc7e31c28af784e2c8b8e387261ab965f" transform="translate(325.0,240.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="195.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(97.5,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(427.5,37.0)"><text x="-27.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Node 45</text></g></g><g class="toyplot-coordinates-Cartesian" id="t603521b338a74767b67cf65bc99de11d"><clipPath id="t1ab6cf0d595e4ff7a7340914e9c2c917"><rect x="585.0" y="35.0" width="225.0" height="215.0"></rect></clipPath><g clip-path="url(#t1ab6cf0d595e4ff7a7340914e9c2c917)"><g class="toyplot-mark-BarMagnitudes" style="stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0" id="td70163bd5c4b4e7d8d24b75469fbd2b3"><g class="toyplot-Series"><rect class="toyplot-Datum" x="595.0" y="178.19566589436164" width="68.33333333333326" height="61.80433410563836" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="663.3333333333333" y="154.47539857386923" width="68.33333333333337" height="85.52460142613077" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="731.6666666666666" y="173.405614878045" width="68.33333333333337" height="66.59438512195501" style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g><g class="toyplot-Series"><rect class="toyplot-Datum" x="595.0" y="100.67042002286425" width="68.33333333333326" height="77.52524587149739" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="663.3333333333333" y="81.99123827090575" width="68.33333333333337" height="72.48416030296347" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="731.6666666666666" y="103.31641782218892" width="68.33333333333337" height="70.08919705585606" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g><g class="toyplot-Series"><rect class="toyplot-Datum" x="595.0" y="44.999999999999915" width="68.33333333333326" height="55.670420022864334" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="663.3333333333333" y="45.0000000000002" width="68.33333333333337" height="36.991238270905555" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect><rect class="toyplot-Datum" x="731.6666666666666" y="45.0000000000003" width="68.33333333333337" height="58.316417822188626" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;opacity:1.0;stroke:rgb(100%,100%,100%);stroke-opacity:1.0;stroke-width:1.0"></rect></g></g></g><g class="toyplot-coordinates-Axis" id="tebe49d1a3ea0467486551db0f08b4203" transform="translate(595.0,240.0)translate(0,10.0)"><line x1="0" y1="0" x2="205.0" y2="0" style=""></line><g><g transform="translate(34.166666666666664,6)"><text x="-6.945" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">ER</text></g><g transform="translate(102.5,6)"><text x="-10.835" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">SYM</text></g><g transform="translate(170.83333333333334,6)"><text x="-10.555000000000001" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">ARD</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t34cb1491c0be48b4b6827a0b2ec75688" transform="translate(595.0,240.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="195.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(97.5,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(697.5,37.0)"><text x="-47.446000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Node 46 (root)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t88597c1b2f194fcdbf005789171d2f06";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tb4ff61849342430594b8a2662f4468df";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb3a1c42bbcee459d96998cb7d52ffaf0","data","bar data",["left", "right", "baseline", "magnitude0", "magnitude1", "magnitude2"],[[-0.5, 0.5, 1.5], [0.5, 1.5, 2.5], [0.0, 0.0, 0.0], [0.2757178778777822, 0.43230677478063984, 0.33587668337069654], [0.47598751319584137, 0.3742387154349996, 0.44472546699200205], [0.24829460892637661, 0.1934545097843617, 0.2193978496373022]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc546529ddb544dd39d8e14d485bd8dfe",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 205.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t308a1f7c7fdf444699a9fe06920cd252",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 195.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1854ca0f3856458da90563a6c73f9f4f","data","bar data",["left", "right", "baseline", "magnitude0", "magnitude1", "magnitude2"],[[-0.5, 0.5, 1.5], [0.5, 1.5, 2.5], [0.0, 0.0, 0.0], [0.32471739586328974, 0.4183256074167989, 0.30457256655455955], [0.37272527640670305, 0.3913466701482758, 0.41285048424762094], [0.30255732773000876, 0.19032772243492493, 0.2825769491978212]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t815cfdee836e4fb190ef1a2a114dcc92",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 205.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc7e31c28af784e2c8b8e387261ab965f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 195.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td70163bd5c4b4e7d8d24b75469fbd2b3","data","bar data",["left", "right", "baseline", "magnitude0", "magnitude1", "magnitude2"],[[-0.5, 0.5, 1.5], [0.5, 1.5, 2.5], [0.0, 0.0, 0.0], [0.31694530310583774, 0.43858769962118344, 0.3415096672920771], [0.3975653634435764, 0.3717136425792999, 0.35943177977362073], [0.28548933345058647, 0.18969865779951567, 0.29905855293430056]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tebe49d1a3ea0467486551db0f08b4203",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 205.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t34cb1491c0be48b4b6827a0b2ec75688",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 195.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


In this realization, the simpler ER model receives the greatest AIC support even though additional rates improve the maximized likelihood. The bars make a separate point: a model-selection table cannot replace inspecting the reconstructed probabilities. The root is inferred using both its prior and the information propagated from the tips, and its probability distribution can differ across models even though the supplied prior is identical.

### Add an observed internal state

A fossil observation can change support in neighboring lineages and deeper ancestors. Here we reveal one simulated internal state, so the constraint is known to be correct in this demonstration. In empirical data, an uncertain fossil assignment should not be encoded as a certain state without justification.

The input below contains all node indices, with unknown entries left missing. We also mark one tip as missing to demonstrate marginalization. This changes the observed dataset, so an AIC difference from the previous fit is not a model comparison on identical evidence.


```python
fossil_idx = tree.treenode.children[0].idx
with_fossil = tree.get_node_data('state').astype(object)
with_fossil.iloc[0] = np.nan
with_fossil.loc[fossil_idx] = truth.loc[fossil_idx]
fossil = tree.pcm.infer_ancestral_states_discrete_ctmc(with_fossil, nstates=3,
    state_names=state_names, model='ER', root_prior=root_prior)
posterior_column = next(i for i in fossil['data'].columns if i.endswith('_anc_posterior'))
posterior = np.array(fossil['data'][posterior_column].tolist())

canvas, axes, mark = tree.draw(
    width=680, height=390, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label='One missing tip and a known internal state',
)
# Each pie represents one node's probability distribution.
posterior_mark = tree.annotate.add_node_pie_markers(
    axes, posterior,
    colors=[toytree.color.ToyColor(value) for value in list(state_colors.values())],
    size=[8 if node.is_leaf() else 15 for node in tree],
    mask=False, istroke_width=0.3,
)
posterior_legend = tree.annotate.add_legend(
    axes, dict(zip(state_names, list(state_colors.values()))), side="height", label="State",
)
tree.annotate.add_node_labels(
    axes, labels=[str(node.idx) if node.idx == fossil_idx else "" for node in tree],
    mask=False, yshift=-16,
);
```

    warning: infer_ancestral_states_discrete_ctmc() received 1 non-missing internal node state(s); these are treated as fixed constraints and will not be inferred.



<div class="toyplot" id="t5c02ec18700945edbe5e6b1d2f56f56c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="390.0px" viewBox="0 0 680.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te49a7a1b4a2b40e0bf74416ad8d3f815"><g class="toyplot-coordinates-Cartesian" id="tbda94c879df94446b6d708a14cfe4ac3"><clipPath id="t01dc7192b81d4425a38ad78d627bbc4b"><rect x="34.94883787186532" y="50.0" width="580.0" height="290.0"></rect></clipPath><g clip-path="url(#t01dc7192b81d4425a38ad78d627bbc4b)"></g><g class="toyplot-coordinates-Axis" id="t221a25b58b1d49c59a16d1dff4238dd7" transform="translate(34.94883787186532,340.0)rotate(-90.0)"><line x1="29.107693917045836" y1="0" x2="286.29358736200606" y2="0" style=""></line><g><line x1="29.107693917045836" y1="0" x2="29.107693917045836" y2="5.0" style=""></line><line x1="93.40416727828588" y1="0" x2="93.40416727828588" y2="5.0" style=""></line><line x1="157.70064063952591" y1="0" x2="157.70064063952591" y2="5.0" style=""></line><line x1="221.997114000766" y1="0" x2="221.997114000766" y2="5.0" style=""></line><line x1="286.29358736200606" y1="0" x2="286.29358736200606" y2="5.0" style=""></line></g><g><g transform="translate(29.107693917045836,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(93.40416727828588,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(157.70064063952591,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(221.997114000766,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(286.29358736200606,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1c6242652f01421f8d0c05b2e5858584"><clipPath id="tefc727799bdd46bfa0105bf6a9c83ad6"><rect x="35.0" y="35.0" width="610.0" height="320.0"></rect></clipPath><g clip-path="url(#tefc727799bdd46bfa0105bf6a9c83ad6)"><g class="toytree-mark-Toytree" id="tfaa7e0c4a2af498ea37d4a63183d5bfa"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 67.3 127.2 L 55.9 127.2 L 55.9 310.9" id="24,0" style=""></path><path d="M 67.3 127.2 L 78.7 127.2 L 78.7 310.9" id="24,1" style=""></path><path d="M 118.6 163.9 L 101.5 163.9 L 101.5 310.9" id="26,2" style=""></path><path d="M 135.7 200.7 L 124.3 200.7 L 124.3 310.9" id="25,3" style=""></path><path d="M 135.7 200.7 L 147.1 200.7 L 147.1 310.9" id="25,4" style=""></path><path d="M 181.3 163.9 L 169.9 163.9 L 169.9 310.9" id="27,5" style=""></path><path d="M 181.3 163.9 L 192.7 163.9 L 192.7 310.9" id="27,6" style=""></path><path d="M 226.9 127.2 L 215.5 127.2 L 215.5 310.9" id="30,7" style=""></path><path d="M 226.9 127.2 L 238.3 127.2 L 238.3 310.9" id="30,8" style=""></path><path d="M 272.4 237.4 L 261.0 237.4 L 261.0 310.9" id="31,9" style=""></path><path d="M 272.4 237.4 L 283.8 237.4 L 283.8 310.9" id="31,10" style=""></path><path d="M 318.0 237.4 L 306.6 237.4 L 306.6 310.9" id="32,11" style=""></path><path d="M 318.0 237.4 L 329.4 237.4 L 329.4 310.9" id="32,12" style=""></path><path d="M 323.7 163.9 L 352.2 163.9 L 352.2 310.9" id="34,13" style=""></path><path d="M 392.1 237.4 L 375.0 237.4 L 375.0 310.9" id="36,14" style=""></path><path d="M 409.2 274.2 L 397.8 274.2 L 397.8 310.9" id="35,15" style=""></path><path d="M 409.2 274.2 L 420.6 274.2 L 420.6 310.9" id="35,16" style=""></path><path d="M 454.8 274.2 L 443.4 274.2 L 443.4 310.9" id="37,17" style=""></path><path d="M 454.8 274.2 L 466.1 274.2 L 466.1 310.9" id="37,18" style=""></path><path d="M 471.8 237.4 L 488.9 237.4 L 488.9 310.9" id="38,19" style=""></path><path d="M 537.4 200.7 L 511.7 200.7 L 511.7 310.9" id="42,20" style=""></path><path d="M 545.9 274.2 L 534.5 274.2 L 534.5 310.9" id="40,21" style=""></path><path d="M 545.9 274.2 L 557.3 274.2 L 557.3 310.9" id="40,22" style=""></path><path d="M 563.0 237.4 L 580.1 237.4 L 580.1 310.9" id="41,23" style=""></path><path d="M 108.6 90.4 L 67.3 90.4 L 67.3 127.2" id="29,24" style=""></path><path d="M 118.6 163.9 L 135.7 163.9 L 135.7 200.7" id="26,25" style=""></path><path d="M 150.0 127.2 L 118.6 127.2 L 118.6 163.9" id="28,26" style=""></path><path d="M 150.0 127.2 L 181.3 127.2 L 181.3 163.9" id="28,27" style=""></path><path d="M 108.6 90.4 L 150.0 90.4 L 150.0 127.2" id="29,28" style=""></path><path d="M 212.1 53.7 L 108.6 53.7 L 108.6 90.4" id="46,29" style=""></path><path d="M 315.5 90.4 L 226.9 90.4 L 226.9 127.2" id="45,30" style=""></path><path d="M 295.2 200.7 L 272.4 200.7 L 272.4 237.4" id="33,31" style=""></path><path d="M 295.2 200.7 L 318.0 200.7 L 318.0 237.4" id="33,32" style=""></path><path d="M 323.7 163.9 L 295.2 163.9 L 295.2 200.7" id="34,33" style=""></path><path d="M 404.2 127.2 L 323.7 127.2 L 323.7 163.9" id="44,34" style=""></path><path d="M 392.1 237.4 L 409.2 237.4 L 409.2 274.2" id="36,35" style=""></path><path d="M 432.0 200.7 L 392.1 200.7 L 392.1 237.4" id="39,36" style=""></path><path d="M 471.8 237.4 L 454.8 237.4 L 454.8 274.2" id="38,37" style=""></path><path d="M 432.0 200.7 L 471.8 200.7 L 471.8 237.4" id="39,38" style=""></path><path d="M 484.7 163.9 L 432.0 163.9 L 432.0 200.7" id="43,39" style=""></path><path d="M 563.0 237.4 L 545.9 237.4 L 545.9 274.2" id="41,40" style=""></path><path d="M 537.4 200.7 L 563.0 200.7 L 563.0 237.4" id="42,41" style=""></path><path d="M 484.7 163.9 L 537.4 163.9 L 537.4 200.7" id="43,42" style=""></path><path d="M 404.2 127.2 L 484.7 127.2 L 484.7 163.9" id="44,43" style=""></path><path d="M 315.5 90.4 L 404.2 90.4 L 404.2 127.2" id="45,44" style=""></path><path d="M 212.1 53.7 L 315.5 53.7 L 315.5 90.4" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9488,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(78.7376,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(101.526,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(124.315,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(147.104,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(169.892,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(192.681,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(215.47,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(238.259,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(261.047,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(283.836,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(306.625,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(329.413,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(352.202,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(374.991,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(397.78,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(420.568,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(443.357,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(466.146,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(488.934,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(511.723,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(534.512,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(557.301,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(580.089,310.892)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toytree-mark-PieCharts" id="tfc8aacebe42d4a6e9f4a6a1872e565b7"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(55.9488,310.8923) rotate(-45)"><title>0.302319, 0.395362, 0.302319</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 -1.2913624 3.7858136 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2913624 3.7858136 A 4.0 4.0 0 0 1 -1.2913624 -3.7858136 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2913624 -3.7858136 A 4.0 4.0 0 0 1 4.0 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(78.7376,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(101.5263,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(124.3150,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(147.1037,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(169.8924,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(192.6811,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(215.4698,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(238.2585,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(261.0473,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(283.8360,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(306.6247,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(329.4134,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(352.2021,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(374.9908,310.8923) rotate(-45)"><title>1, 0, 0</title><circle r="4.0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(397.7795,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(420.5683,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(443.3570,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(466.1457,310.8923) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(488.9344,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(511.7231,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(534.5118,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(557.3005,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(580.0893,310.8923) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0 0.0 A 4.0 4.0 0 0 1 4.0 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="4.0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="4.0" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(67.3432,127.1881) rotate(-45)"><title>0.0851935, 0.829613, 0.0851935</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.450918 3.8256569999999996 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.450918 3.8256569999999996 A 7.5 7.5 0 1 1 6.450918 -3.8256569999999996 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.450918 -3.8256569999999996 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(135.7093,200.6698) rotate(-45)"><title>0.379093, 0.332531, 0.288376</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -5.4379237499999995 5.1651705 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4379237499999995 5.1651705 A 7.5 7.5 0 0 1 -1.7909385 -7.283031 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.7909385 -7.283031 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(118.6178,163.9289) rotate(-45)"><title>0.312902, 0.503167, 0.183931</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.887614 6.9218265 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.887614 6.9218265 A 7.5 7.5 0 1 1 3.0247634999999997 -6.8630024999999995 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0247634999999997 -6.8630024999999995 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(181.2868,163.9289) rotate(-45)"><title>0.115981, 0.78686, 0.0971589</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.59515225 4.994424 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.59515225 4.994424 A 7.5 7.5 0 1 1 6.1453507499999995 -4.29937875 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.1453507499999995 -4.29937875 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(149.9523,127.1881) rotate(-45)"><title>0.112266, 0.810126, 0.077608</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.7101865 4.8624855 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.7101865 4.8624855 A 7.5 7.5 0 1 1 6.6258592499999995 -3.5139705 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.6258592499999995 -3.5139705 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(108.6477,90.4473) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(226.8642,127.1881) rotate(-45)"><title>0.253642, 0.550083, 0.196275</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -0.17160224999999998 7.4980365 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.17160224999999998 7.4980365 A 7.5 7.5 0 1 1 2.48390625 -7.0767375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.48390625 -7.0767375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(272.4416,237.4106) rotate(-45)"><title>0.561052, 0.355493, 0.0834546</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.954920250000001 -2.80697175 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.954920250000001 -2.80697175 A 7.5 7.5 0 0 1 6.4923315 -3.754947 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.4923315 -3.754947 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(318.0190,237.4106) rotate(-45)"><title>0.815693, 0.12449, 0.0598175</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 3.00855075 -6.87012525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.00855075 -6.87012525 A 7.5 7.5 0 0 1 6.97648425 -2.75293725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.97648425 -2.75293725 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(295.2303,200.6698) rotate(-45)"><title>0.59423, 0.307324, 0.0984458</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.22342875 -4.1855625 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.22342875 -4.1855625 A 7.5 7.5 0 0 1 6.1103879999999995 -4.34892675 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.1103879999999995 -4.34892675 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(323.7162,163.9289) rotate(-45)"><title>0.361952, 0.45804, 0.180008</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -4.8511995 5.71977825 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.8511995 5.71977825 A 7.5 7.5 0 0 1 3.19302375 -6.786353999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.19302375 -6.786353999999999 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(409.1739,274.1515) rotate(-45)"><title>0.0926844, 0.455654, 0.451662</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.26378025 4.12493175 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.26378025 4.12493175 A 7.5 7.5 0 0 1 -7.1567377500000005 -2.24301225 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.1567377500000005 -2.24301225 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(392.0824,237.4106) rotate(-45)"><title>0.235822, 0.384821, 0.379357</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.6672195000000001 7.4702625000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.6672195000000001 7.4702625000000005 A 7.5 7.5 0 0 1 -5.44646325 -5.1561645 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.44646325 -5.1561645 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(454.7513,274.1515) rotate(-45)"><title>0.0196127, 0.928608, 0.0517794</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.4431252500000005 0.921891 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4431252500000005 0.921891 A 7.5 7.5 0 1 1 7.1065672499999994 -2.3972279999999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 7.1065672499999994 -2.3972279999999997 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(471.8429,237.4106) rotate(-45)"><title>0.0863165, 0.52717, 0.386514</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.4237635 3.8710800000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.4237635 3.8710800000000005 A 7.5 7.5 0 1 1 -5.6727472500000005 -4.9061122500000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.6727472500000005 -4.9061122500000005 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(431.9626,200.6698) rotate(-45)"><title>0.146093, 0.431211, 0.422696</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 4.5560025 5.95758675 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5560025 5.95758675 A 7.5 7.5 0 0 1 -6.63255525 -3.50131575 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -6.63255525 -3.50131575 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(545.9062,274.1515) rotate(-45)"><title>0.00762998, 0.00919954, 0.98317</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.49138325 0.35941649999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49138325 0.35941649999999997 A 7.5 7.5 0 0 1 7.458108 0.791595 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 7.458108 0.791595 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(562.9977,237.4106) rotate(-45)"><title>0.030998, 0.0456461, 0.923356</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.35819675 1.4515305 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.35819675 1.4515305 A 7.5 7.5 0 0 1 6.647019 3.4737787499999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.647019 3.4737787499999997 A 7.5 7.5 0 1 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(537.3604,200.6698) rotate(-45)"><title>0.0793142, 0.147976, 0.77271</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.5878095 3.5847967499999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.5878095 3.5847967499999998 A 7.5 7.5 0 0 1 1.06653675 7.423779 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.06653675 7.423779 A 7.5 7.5 0 1 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(484.6615,163.9289) rotate(-45)"><title>0.146397, 0.367343, 0.48626</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 4.5445905 5.96629725 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5445905 5.96629725 A 7.5 7.5 0 0 1 -7.472067 -0.64669725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.472067 -0.64669725 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(404.1889,127.1881) rotate(-45)"><title>0.229273, 0.500954, 0.269773</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.9739882500000001 7.43648775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9739882500000001 7.43648775 A 7.5 7.5 0 1 1 -0.929397 -7.44219225 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.929397 -7.44219225 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(315.5265,90.4473) rotate(-45)"><title>0.191342, 0.625384, 0.183274</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 2.70202425 6.99636075 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.70202425 6.99636075 A 7.5 7.5 0 1 1 3.0530880000000002 -6.850449 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.0530880000000002 -6.850449 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.3" transform="translate(212.0871,53.7064) rotate(-45)"><title>0.11456, 0.774087, 0.111353</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.639514 4.94427825 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.639514 4.94427825 A 7.5 7.5 0 1 1 5.7379965 -4.829637 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.7379965 -4.829637 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g><g id="t8bb95d6e702c419ebcfafe30bea13c46" class="toytree-Annotation-Legend" transform="translate(602.6772502550499,163.89935936047408)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(13.082,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g><g class="toyplot-mark-Text" id="tb4e6c3d076c64a32ac1d2c3a30b08c34"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(108.64773802995725,90.44725455870255)"><text x="-6.672000000000001" y="-12.934000000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">29</text></g></g></g></g><g transform="translate(340.0,42.0)"><text x="-142.37300000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">One missing tip and a known internal state</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te49a7a1b4a2b40e0bf74416ad8d3f815";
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
        })(modules["toyplot.coordinates.Axis"],"t221a25b58b1d49c59a16d1dff4238dd7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0288228299643283, "min": -0.22635529131985702}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


A fixed internal observation propagates evidence both toward the root and toward descendants. The missing tip can now have a nontrivial posterior instead of a solid observed-state pie. Inspect the probability table when differences are visually subtle.

For irreversible evolution, the [discrete fitting notebook](pcm-fit-discrete.md) demonstrates a model in which a state present at the root cannot be regained after loss. For complete branch histories, use [stochastic mapping](pcm-stochastic-mapping.md): node marginals alone do not specify the timing or number of changes along branches. Impossible observations have no posterior and produce an explicit diagnostic.

## Validation

Discrete ancestral probabilities are tested against **exhaustive enumeration of complete state assignments** on small trees. These independent calculations check both likelihoods and node marginals, including missing tips and known internal observations. Additional tests exercise multifurcations, large polytomies whose likelihoods fall below ordinary floating-point range, state ordering, and exact zero probabilities. Impossible evidence is diagnosed explicitly instead of becoming a finite likelihood through clipping.

These checks verify the probability calculation at specified or fitted rates. Ancestral probabilities still condition on those rates and the root prior; they are not a measure of uncertainty in rate estimation. The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents these independent checks and their reproducible evidence.

## References

- Felsenstein, J. (1981). [Evolutionary trees from DNA sequences: a maximum likelihood approach](https://pubmed.ncbi.nlm.nih.gov/7288891/). *Journal of Molecular Evolution*, 17, 368–376. The pruning framework for calculating likelihoods on a tree.

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Schluter, D., Price, T., Mooers, A. Ø., & Ludwig, D. (1997). [Likelihood of ancestor states in adaptive radiation](https://pubmed.ncbi.nlm.nih.gov/28565128/). *Evolution*, 51, 1699–1711. Likelihood-based ancestral inference and uncertainty.
