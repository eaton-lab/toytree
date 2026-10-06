<div class="nb-md-page-hook" aria-hidden="true"></div>

# Parsimony indices for discrete traits

How well does a discrete trait follow a tree topology? Species with the same trait may form a few coherent groups, or their states may be scattered across the tree. `consistency_and_retention_indices` summarizes this pattern using the minimum number of changes needed to explain the observations. It is a **trait analysis on a supplied tree**, so the method now lives in `toytree.pcm` and is also available from `tree.pcm`.

The **consistency index (CI)** compares the minimum possible number of changes for the observed number of states with the minimum-change score on this tree. Lower CI means more extra changes, so it is commonly used to describe homoplasy [Kluge and Farris (1969)](#references). The **retention index (RI)** measures retained fit between the character's lower and upper step bounds, and the **rescaled consistency index (RCI)** is `CI * RI` [Farris (1989)](#references).

Use these summaries when you want a description of a discrete character's fit to a topology, or a test against random assignment of the same state counts. Branch lengths are not used. If the question concerns transition **rates**, unequal directions of change, waiting times, or ancestral probabilities, use [discrete CTMC fitting](pcm-fit-discrete.md) instead. A minimum-change score does not count every event that actually occurred: repeated changes and reversals can leave no distinguishable trace in the tip observations.

We retain the original example of a seeded 20-tip tree and a three-state trait. First we will draw those observations, then calculate and interpret the indices. Smaller examples show contrasting arrangements on four tips, multifurcations, and characters for which an index is undefined.


```python
import numpy as np
import pandas as pd
import toytree
```

## Main demonstration: a three-state trait

First simulate a small tree and one discrete trait with three states. The simulator uses a continuous-time Markov chain; its complete history is not an input to the parsimony calculation. We keep only the tip states. See [discrete trait simulation](pcm-simulate-discrete.md) for the distinction between ER, SYM, and ARD rate models and their options.

The color tiles make it easier to see repeated states among neighboring tips before reducing that pattern to a statistic. State labels A, B, and C have no ordering: a change from A to C costs the same as one from A to B.


```python
tree = toytree.rtree.unittree(20, seed=42)
trait = tree.pcm.simulate_discrete_trait(
    nstates=3,
    tips_only=True,
    state_labels="ABC",
    seed=7,
)
trait.name = "state"
state_colors = {"A": "#66c2a5", "B": "#fc8d62", "C": "#8da0cb"}

canvas, axes, mark = tree.draw(
    width=760, height=540,
    tip_labels_style={"font-size": 12},
    label="Observed trait: A green, B orange, C purple",
)
tree.annotate.add_tip_tiles(
    axes, offset=45, depth=22,
    color=[state_colors[value] for value in trait],
)
tree.annotate.add_tip_text(axes, labels=trait.tolist(), offset_depth=78);
```


<div class="toyplot" id="t42663af2559d480bb5f14666db59f0ba" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="540.0px" viewBox="0 0 760.0 540.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t92aa836629874091bf091f6157a5ce14"><g class="toyplot-coordinates-Cartesian" id="t9e45ebb6d9944792b459e69e8f5ec72f"><clipPath id="tcecc607d772846c1aac8f3de752768ab"><rect x="35.0" y="35.0" width="690.0" height="470.0"></rect></clipPath><g clip-path="url(#tcecc607d772846c1aac8f3de752768ab)"><g class="toytree-Annotation-TipTiles" id="t2977dea82cba44beaba573c6dcbf6f26" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 668.51216 468 L 690.51216 468 L 690.51216 490 L 668.51216 490 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 668.51216 446 L 690.51216 446 L 690.51216 468 L 668.51216 468 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 668.51216 424 L 690.51216 424 L 690.51216 446 L 668.51216 446 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 668.51216 402 L 690.51216 402 L 690.51216 424 L 668.51216 424 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 668.51216 380 L 690.51216 380 L 690.51216 402 L 668.51216 402 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 668.51216 358 L 690.51216 358 L 690.51216 380 L 668.51216 380 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 668.51216 336 L 690.51216 336 L 690.51216 358 L 668.51216 358 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 668.51216 314 L 690.51216 314 L 690.51216 336 L 668.51216 336 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 668.51216 292 L 690.51216 292 L 690.51216 314 L 668.51216 314 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 668.51216 270 L 690.51216 270 L 690.51216 292 L 668.51216 292 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 668.51216 248 L 690.51216 248 L 690.51216 270 L 668.51216 270 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 668.51216 226 L 690.51216 226 L 690.51216 248 L 668.51216 248 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 668.51216 204 L 690.51216 204 L 690.51216 226 L 668.51216 226 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 668.51216 182 L 690.51216 182 L 690.51216 204 L 668.51216 204 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 668.51216 160 L 690.51216 160 L 690.51216 182 L 668.51216 182 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 668.51216 138 L 690.51216 138 L 690.51216 160 L 668.51216 160 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 668.51216 116 L 690.51216 116 L 690.51216 138 L 668.51216 138 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 668.51216 94 L 690.51216 94 L 690.51216 116 L 668.51216 116 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 668.51216 72 L 690.51216 72 L 690.51216 94 L 668.51216 94 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 668.51216 50 L 690.51216 50 L 690.51216 72 L 668.51216 72 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t85e5eb3245b9450091f63f7aac5bff80"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 337.3 468.0 L 337.3 479.0 L 623.5 479.0" id="20,0" style=""></path><path d="M 337.3 468.0 L 337.3 457.0 L 623.5 457.0" id="20,1" style=""></path><path d="M 337.3 424.0 L 337.3 435.0 L 623.5 435.0" id="21,2" style=""></path><path d="M 337.3 424.0 L 337.3 413.0 L 623.5 413.0" id="21,3" style=""></path><path d="M 194.1 418.5 L 194.1 391.0 L 623.5 391.0" id="23,4" style=""></path><path d="M 265.7 342.2 L 265.7 369.0 L 623.5 369.0" id="28,5" style=""></path><path d="M 337.3 315.4 L 337.3 347.0 L 623.5 347.0" id="27,6" style=""></path><path d="M 480.4 308.5 L 480.4 325.0 L 623.5 325.0" id="25,7" style=""></path><path d="M 551.9 292.0 L 551.9 303.0 L 623.5 303.0" id="24,8" style=""></path><path d="M 551.9 292.0 L 551.9 281.0 L 623.5 281.0" id="24,9" style=""></path><path d="M 408.8 283.8 L 408.8 259.0 L 623.5 259.0" id="26,10" style=""></path><path d="M 265.7 212.2 L 265.7 237.0 L 623.5 237.0" id="31,11" style=""></path><path d="M 408.8 204.0 L 408.8 215.0 L 623.5 215.0" id="29,12" style=""></path><path d="M 408.8 204.0 L 408.8 193.0 L 623.5 193.0" id="29,13" style=""></path><path d="M 337.3 187.5 L 337.3 171.0 L 623.5 171.0" id="30,14" style=""></path><path d="M 122.6 121.5 L 122.6 149.0 L 623.5 149.0" id="37,15" style=""></path><path d="M 265.7 116.0 L 265.7 127.0 L 623.5 127.0" id="34,16" style=""></path><path d="M 265.7 116.0 L 265.7 105.0 L 623.5 105.0" id="34,17" style=""></path><path d="M 265.7 72.0 L 265.7 83.0 L 623.5 83.0" id="35,18" style=""></path><path d="M 265.7 72.0 L 265.7 61.0 L 623.5 61.0" id="35,19" style=""></path><path d="M 265.7 446.0 L 265.7 468.0 L 337.3 468.0" id="22,20" style=""></path><path d="M 265.7 446.0 L 265.7 424.0 L 337.3 424.0" id="22,21" style=""></path><path d="M 194.1 418.5 L 194.1 446.0 L 265.7 446.0" id="23,22" style=""></path><path d="M 122.6 347.9 L 122.6 418.5 L 194.1 418.5" id="33,23" style=""></path><path d="M 480.4 308.5 L 480.4 292.0 L 551.9 292.0" id="25,24" style=""></path><path d="M 408.8 283.8 L 408.8 308.5 L 480.4 308.5" id="26,25" style=""></path><path d="M 337.3 315.4 L 337.3 283.8 L 408.8 283.8" id="27,26" style=""></path><path d="M 265.7 342.2 L 265.7 315.4 L 337.3 315.4" id="28,27" style=""></path><path d="M 194.1 277.2 L 194.1 342.2 L 265.7 342.2" id="32,28" style=""></path><path d="M 337.3 187.5 L 337.3 204.0 L 408.8 204.0" id="30,29" style=""></path><path d="M 265.7 212.2 L 265.7 187.5 L 337.3 187.5" id="31,30" style=""></path><path d="M 194.1 277.2 L 194.1 212.2 L 265.7 212.2" id="32,31" style=""></path><path d="M 122.6 347.9 L 122.6 277.2 L 194.1 277.2" id="33,32" style=""></path><path d="M 51.0 234.7 L 51.0 347.9 L 122.6 347.9" id="38,33" style=""></path><path d="M 194.1 94.0 L 194.1 116.0 L 265.7 116.0" id="36,34" style=""></path><path d="M 194.1 94.0 L 194.1 72.0 L 265.7 72.0" id="36,35" style=""></path><path d="M 122.6 121.5 L 122.6 94.0 L 194.1 94.0" id="37,36" style=""></path><path d="M 51.0 234.7 L 51.0 121.5 L 122.6 121.5" id="38,37" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(623.512,479)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(623.512,457)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(623.512,435)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(623.512,413)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(623.512,391)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(623.512,369)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(623.512,347)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(623.512,325)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(623.512,303)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(623.512,281)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(623.512,259)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(623.512,237)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(623.512,215)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(623.512,193)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(623.512,171)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(623.512,149)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(623.512,127)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(623.512,105)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(623.512,83)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(623.512,61)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g></g></g><g class="toytree-Annotation-TipLabels" id="t011c116261e3472ebc4d042fc0642b53"><g class="toytree-Annotation-TipLabel" transform="translate(623.512,479)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,457)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,435)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,413)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,391)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,369)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,347)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,325)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,303)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,281)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,259)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,237)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,215)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,193)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,171)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,149)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,127)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,105)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,83)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(623.512,61)"><text x="78.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C</text></g></g></g><g transform="translate(380.0,42.0)"><text x="-144.31199999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed trait: A green, B orange, C purple</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
trait.value_counts().sort_index()
```




    state
    A    11
    B     5
    C     4
    Name: count, dtype: int64



### Calculate the observed indices and a permutation reference

Now compute the parsimony summary table for the observed trait. `npermutations=500` retains the original demonstration's modest computational cost. The default is 10,000; larger counts improve the resolution of the simulated p-values. `rng=7` makes the shuffles reproducible without changing the tree or trait.

The returned DataFrame has one row for each statistic, its observed value, the mean over shuffled assignments, and both one-sided p-values. The historical row name `fitch_parsimony_score` is retained. Internally, exact equal-cost Sankoff scoring handles all supported tree shapes and gives the same minimum score as Fitch's algorithm on binary trees [Fitch (1971); Sankoff (1975)](#references).


```python
signal_stats = tree.pcm.consistency_and_retention_indices(
    trait,
    npermutations=500,
    rng=7,
)
signal_stats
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
      <th>observed</th>
      <th>null_mean</th>
      <th>p_value_greater</th>
      <th>p_value_less</th>
      <th>signal_tail</th>
    </tr>
    <tr>
      <th>statistic</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fitch_parsimony_score</th>
      <td>8.000000</td>
      <td>8.200000</td>
      <td>0.806387</td>
      <td>0.570858</td>
      <td>less</td>
    </tr>
    <tr>
      <th>CI</th>
      <td>0.250000</td>
      <td>0.246879</td>
      <td>0.570858</td>
      <td>0.806387</td>
      <td>greater</td>
    </tr>
    <tr>
      <th>RI</th>
      <td>0.142857</td>
      <td>0.114286</td>
      <td>0.570858</td>
      <td>0.806387</td>
      <td>greater</td>
    </tr>
    <tr>
      <th>RCI</th>
      <td>0.035714</td>
      <td>0.031702</td>
      <td>0.570858</td>
      <td>0.806387</td>
      <td>greater</td>
    </tr>
  </tbody>
</table>
</div>



### Work through the quantities in the table

For one unordered character, let $n$ be the number of tips and $K$ the number of observed states. Three step counts define the indices:

- $m=K-1$ is the smallest possible score for these states over tree topologies. Connecting three states requires at least two changes.
- $s$ is the minimum score on **this** topology, after allowing internal states to take the values that minimize changes. The method returns the score; it does not annotate a particular ancestral reconstruction.
- $g=n-max_j n_j$ is the upper step bound determined by the most frequent state. Assigning that state to every internal node shows why no more than this many changes are needed.

The formulas are

$$CI = \frac{m}{s},\qquad RI = \frac{g-s}{g-m},\qquad RCI=CI\times RI.$$

The values below expose those ingredients rather than treating CI or RI as an unexplained output. In this example $m=2$, $s=8$, and $g=9$, giving $CI=2/8$ and $RI=1/7$. CI describes the proportion of minimum-required steps relative to the score; RI locates the score between its two bounds. A large RI is consistent with states retained in coherent groups, but it is not a probability that a particular group evolved only once.


```python
pd.Series({
    "observed states (K)": signal_stats.attrs["nstates"],
    "minimum steps (m)": signal_stats.attrs["min_steps"],
    "score on this tree (s)": signal_stats.loc["fitch_parsimony_score", "observed"],
    "maximum steps (g)": signal_stats.attrs["max_steps"],
    "CI = m / s": signal_stats.loc["CI", "observed"],
    "RI = (g - s) / (g - m)": signal_stats.loc["RI", "observed"],
    "RCI = CI * RI": signal_stats.loc["RCI", "observed"],
}, name="value")
```




    observed states (K)       3.000000
    minimum steps (m)         2.000000
    score on this tree (s)    8.000000
    maximum steps (g)         9.000000
    CI = m / s                0.250000
    RI = (g - s) / (g - m)    0.142857
    RCI = CI * RI             0.035714
    Name: value, dtype: float64



### Interpret the permutation test

The null distribution shuffles the observed states across the same tips, preserving how many A, B, and C observations there are. It asks whether their **arrangement** on this tree is unusual under exchangeable tip labels. It does not simulate an ER model, estimate a transition rate, or condition on a fitted evolutionary process.

`p_value_greater` uses the fraction of shuffled statistics at least as large as the observed statistic. `p_value_less` uses those at least as small. Both include ties and use `(exceedances + 1) / (npermutations + 1)`, so a finite simulation never reports a zero p-value. With 500 permutations the smallest possible p-value is 1/501. Select the direction appropriate to your question before examining the output; taking the smaller tail afterward is not the stated one-sided test.

The `signal_tail` column identifies the conventional direction of stronger phylogenetic structure: fewer required changes for the score, and larger values for defined CI, RI, and RCI. Here the score is close to the shuffled mean, and the signal-tail p-value is about 0.57. This realization does not provide evidence of an unusually clustered arrangement under the stated null. Simulating evolution on a phylogeny does not guarantee that every small realization will show strong signal by this statistic. The corresponding index p-values match because, at fixed state counts, the indices are monotone transformations of the same score. Their agreement is **not three independent confirmations** of signal. A null mean for CI averages the individual shuffled CIs; it is not CI calculated from the mean shuffled score.

### Compare with one visible shuffle

A single shuffle is useful for illustration, although the p-value comes from many shuffles. The drawing below shows both assignments on the same tree. The first tile column is the simulated trait and the second is a frequency-preserving random assignment. The short text at each tip reads “observed / shuffled.” Because the tree is fixed, any change in the score comes from where the states occur.


```python
shuffle_rng = np.random.default_rng(21)
shuffled_trait = pd.Series(
    shuffle_rng.permutation(trait.to_numpy()),
    index=trait.index,
    name="shuffled state",
)
canvas, axes, mark = tree.draw(
    width=800, height=540,
    tip_labels_style={"font-size": 12},
    label="Observed / shuffled states on the same topology",
)
tree.annotate.add_tip_tiles(
    axes, offset=45, depth=22,
    color=[state_colors[value] for value in trait],
)
tree.annotate.add_tip_tiles(
    axes, offset=72, depth=22,
    color=[state_colors[value] for value in shuffled_trait],
)
tree.annotate.add_tip_text(
    axes, offset_depth=104,
    labels=[f"{a} / {b}" for a, b in zip(trait, shuffled_trait)],
);
```


<div class="toyplot" id="tc86ba14f1c7444f4a677606e825ab474" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="800.0px" height="540.0px" viewBox="0 0 800.0 540.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9910b5e76975418c9356e0f80b1b27e9"><g class="toyplot-coordinates-Cartesian" id="t061412e2edc44dfdbb44279b57aa5d18"><clipPath id="tf10844c0987c41ce98e60a657b27c0ef"><rect x="35.0" y="35.0" width="730.0" height="470.0"></rect></clipPath><g clip-path="url(#tf10844c0987c41ce98e60a657b27c0ef)"><g class="toytree-Annotation-TipTiles" id="t01d7343877324b10bbe765b31c7e18c6" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 664.45687 468 L 686.45687 468 L 686.45687 490 L 664.45687 490 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 664.45687 446 L 686.45687 446 L 686.45687 468 L 664.45687 468 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 664.45687 424 L 686.45687 424 L 686.45687 446 L 664.45687 446 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 664.45687 402 L 686.45687 402 L 686.45687 424 L 664.45687 424 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 664.45687 380 L 686.45687 380 L 686.45687 402 L 664.45687 402 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 664.45687 358 L 686.45687 358 L 686.45687 380 L 664.45687 380 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 664.45687 336 L 686.45687 336 L 686.45687 358 L 664.45687 358 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 664.45687 314 L 686.45687 314 L 686.45687 336 L 664.45687 336 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 664.45687 292 L 686.45687 292 L 686.45687 314 L 664.45687 314 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 664.45687 270 L 686.45687 270 L 686.45687 292 L 664.45687 292 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 664.45687 248 L 686.45687 248 L 686.45687 270 L 664.45687 270 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 664.45687 226 L 686.45687 226 L 686.45687 248 L 664.45687 248 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 664.45687 204 L 686.45687 204 L 686.45687 226 L 664.45687 226 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 664.45687 182 L 686.45687 182 L 686.45687 204 L 664.45687 204 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 664.45687 160 L 686.45687 160 L 686.45687 182 L 664.45687 182 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 664.45687 138 L 686.45687 138 L 686.45687 160 L 664.45687 160 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 664.45687 116 L 686.45687 116 L 686.45687 138 L 664.45687 138 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 664.45687 94 L 686.45687 94 L 686.45687 116 L 664.45687 116 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 664.45687 72 L 686.45687 72 L 686.45687 94 L 664.45687 94 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 664.45687 50 L 686.45687 50 L 686.45687 72 L 664.45687 72 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="ta0e2fb982e2a4df5b2d37c60767d3c30" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 691.45687 468 L 713.45687 468 L 713.45687 490 L 691.45687 490 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 691.45687 446 L 713.45687 446 L 713.45687 468 L 691.45687 468 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 691.45687 424 L 713.45687 424 L 713.45687 446 L 691.45687 446 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 691.45687 402 L 713.45687 402 L 713.45687 424 L 691.45687 424 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 691.45687 380 L 713.45687 380 L 713.45687 402 L 691.45687 402 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 691.45687 358 L 713.45687 358 L 713.45687 380 L 691.45687 380 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 691.45687 336 L 713.45687 336 L 713.45687 358 L 691.45687 358 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 691.45687 314 L 713.45687 314 L 713.45687 336 L 691.45687 336 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 691.45687 292 L 713.45687 292 L 713.45687 314 L 691.45687 314 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 691.45687 270 L 713.45687 270 L 713.45687 292 L 691.45687 292 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 691.45687 248 L 713.45687 248 L 713.45687 270 L 691.45687 270 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 691.45687 226 L 713.45687 226 L 713.45687 248 L 691.45687 248 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 691.45687 204 L 713.45687 204 L 713.45687 226 L 691.45687 226 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 691.45687 182 L 713.45687 182 L 713.45687 204 L 691.45687 204 Z" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 691.45687 160 L 713.45687 160 L 713.45687 182 L 691.45687 182 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 691.45687 138 L 713.45687 138 L 713.45687 160 L 691.45687 160 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 691.45687 116 L 713.45687 116 L 713.45687 138 L 691.45687 138 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 691.45687 94 L 713.45687 94 L 713.45687 116 L 691.45687 116 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 691.45687 72 L 713.45687 72 L 713.45687 94 L 691.45687 94 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 691.45687 50 L 713.45687 50 L 713.45687 72 L 691.45687 72 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t26d8bb267165402894b01bf48b8ad3df"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 335.2 468.0 L 335.2 479.0 L 619.5 479.0" id="20,0" style=""></path><path d="M 335.2 468.0 L 335.2 457.0 L 619.5 457.0" id="20,1" style=""></path><path d="M 335.2 424.0 L 335.2 435.0 L 619.5 435.0" id="21,2" style=""></path><path d="M 335.2 424.0 L 335.2 413.0 L 619.5 413.0" id="21,3" style=""></path><path d="M 193.1 418.5 L 193.1 391.0 L 619.5 391.0" id="23,4" style=""></path><path d="M 264.2 342.2 L 264.2 369.0 L 619.5 369.0" id="28,5" style=""></path><path d="M 335.2 315.4 L 335.2 347.0 L 619.5 347.0" id="27,6" style=""></path><path d="M 477.3 308.5 L 477.3 325.0 L 619.5 325.0" id="25,7" style=""></path><path d="M 548.4 292.0 L 548.4 303.0 L 619.5 303.0" id="24,8" style=""></path><path d="M 548.4 292.0 L 548.4 281.0 L 619.5 281.0" id="24,9" style=""></path><path d="M 406.3 283.8 L 406.3 259.0 L 619.5 259.0" id="26,10" style=""></path><path d="M 264.2 212.2 L 264.2 237.0 L 619.5 237.0" id="31,11" style=""></path><path d="M 406.3 204.0 L 406.3 215.0 L 619.5 215.0" id="29,12" style=""></path><path d="M 406.3 204.0 L 406.3 193.0 L 619.5 193.0" id="29,13" style=""></path><path d="M 335.2 187.5 L 335.2 171.0 L 619.5 171.0" id="30,14" style=""></path><path d="M 122.1 121.5 L 122.1 149.0 L 619.5 149.0" id="37,15" style=""></path><path d="M 264.2 116.0 L 264.2 127.0 L 619.5 127.0" id="34,16" style=""></path><path d="M 264.2 116.0 L 264.2 105.0 L 619.5 105.0" id="34,17" style=""></path><path d="M 264.2 72.0 L 264.2 83.0 L 619.5 83.0" id="35,18" style=""></path><path d="M 264.2 72.0 L 264.2 61.0 L 619.5 61.0" id="35,19" style=""></path><path d="M 264.2 446.0 L 264.2 468.0 L 335.2 468.0" id="22,20" style=""></path><path d="M 264.2 446.0 L 264.2 424.0 L 335.2 424.0" id="22,21" style=""></path><path d="M 193.1 418.5 L 193.1 446.0 L 264.2 446.0" id="23,22" style=""></path><path d="M 122.1 347.9 L 122.1 418.5 L 193.1 418.5" id="33,23" style=""></path><path d="M 477.3 308.5 L 477.3 292.0 L 548.4 292.0" id="25,24" style=""></path><path d="M 406.3 283.8 L 406.3 308.5 L 477.3 308.5" id="26,25" style=""></path><path d="M 335.2 315.4 L 335.2 283.8 L 406.3 283.8" id="27,26" style=""></path><path d="M 264.2 342.2 L 264.2 315.4 L 335.2 315.4" id="28,27" style=""></path><path d="M 193.1 277.2 L 193.1 342.2 L 264.2 342.2" id="32,28" style=""></path><path d="M 335.2 187.5 L 335.2 204.0 L 406.3 204.0" id="30,29" style=""></path><path d="M 264.2 212.2 L 264.2 187.5 L 335.2 187.5" id="31,30" style=""></path><path d="M 193.1 277.2 L 193.1 212.2 L 264.2 212.2" id="32,31" style=""></path><path d="M 122.1 347.9 L 122.1 277.2 L 193.1 277.2" id="33,32" style=""></path><path d="M 51.0 234.7 L 51.0 347.9 L 122.1 347.9" id="38,33" style=""></path><path d="M 193.1 94.0 L 193.1 116.0 L 264.2 116.0" id="36,34" style=""></path><path d="M 193.1 94.0 L 193.1 72.0 L 264.2 72.0" id="36,35" style=""></path><path d="M 122.1 121.5 L 122.1 94.0 L 193.1 94.0" id="37,36" style=""></path><path d="M 51.0 234.7 L 51.0 121.5 L 122.1 121.5" id="38,37" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(619.457,479)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(619.457,457)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(619.457,435)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(619.457,413)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(619.457,391)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(619.457,369)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(619.457,347)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(619.457,325)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(619.457,303)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(619.457,281)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(619.457,259)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(619.457,237)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(619.457,215)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(619.457,193)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(619.457,171)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(619.457,149)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(619.457,127)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(619.457,105)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(619.457,83)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(619.457,61)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g></g></g><g class="toytree-Annotation-TipLabels" id="t83a1690bcd89495b892a326bb6593681"><g class="toytree-Annotation-TipLabel" transform="translate(619.457,479)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C / B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,457)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,435)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,413)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,391)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,369)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,347)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,325)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,303)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,281)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,259)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,237)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,215)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,193)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / C</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,171)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,149)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,127)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C / B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,105)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,83)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(619.457,61)"><text x="104.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">C / A</text></g></g></g><g transform="translate(400.0,42.0)"><text x="-161.819" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed / shuffled states on the same topology</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
shuffled_stats = tree.pcm.consistency_and_retention_indices(
    shuffled_trait, npermutations=500, rng=7,
)
pd.concat(
    {"observed assignment": signal_stats["observed"],
     "one shuffled assignment": shuffled_stats["observed"]},
    axis=1,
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
      <th>observed assignment</th>
      <th>one shuffled assignment</th>
    </tr>
    <tr>
      <th>statistic</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fitch_parsimony_score</th>
      <td>8.000000</td>
      <td>9.000000</td>
    </tr>
    <tr>
      <th>CI</th>
      <td>0.250000</td>
      <td>0.222222</td>
    </tr>
    <tr>
      <th>RI</th>
      <td>0.142857</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>RCI</th>
      <td>0.035714</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller example: clustered and interleaved states

On four tips it is possible to follow the score by eye. With A on tips a and b and B on c and d, one change can separate the two groups. Interleave the same counts as ABAB, and at least two changes are needed. Nothing about the state frequencies changed: only their placement did.

Here `npermutations=0` requests descriptive indices only. This is useful when checking a small example or reporting homoplasy without a randomization test. Null means and p-values are then missing rather than implying that a test was performed.


```python
small_tree = toytree.tree("((a,b),(c,d));")
clustered = pd.Series(dict(zip("abcd", "AABB")))
interleaved = pd.Series(dict(zip("abcd", "ABAB")))
canvas, axes, mark = small_tree.draw(
    width=720, height=270, use_edge_lengths=False,
    label="Clustered / interleaved: the same state counts",
)
small_tree.annotate.add_tip_tiles(
    axes, offset=35, depth=24,
    color=[state_colors[clustered[name]] for name in small_tree.get_tip_labels()],
)
small_tree.annotate.add_tip_tiles(
    axes, offset=66, depth=24,
    color=[state_colors[interleaved[name]] for name in small_tree.get_tip_labels()],
)
small_tree.annotate.add_tip_text(
    axes, offset_depth=105,
    labels=[f"{clustered[name]} / {interleaved[name]}" for name in small_tree.get_tip_labels()],
);
```


<div class="toyplot" id="t23bdbc5aa0c54d62a52877e75a762a40" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="270.0px" viewBox="0 0 720.0 270.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td2181c96351f44e1a33f3eec3b53318c"><g class="toyplot-coordinates-Cartesian" id="t112f80d63acc4b5c8378c4826145a5b4"><clipPath id="t192be7d43708405c8ce859a5243f6508"><rect x="35.0" y="35.0" width="650.0" height="200.0"></rect></clipPath><g clip-path="url(#t192be7d43708405c8ce859a5243f6508)"><g class="toytree-Annotation-TipTiles" id="tb440ebfe670441c2a4795812d3af0203" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 574.19606 177.5 L 598.19606 177.5 L 598.19606 220 L 574.19606 220 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 574.19606 135 L 598.19606 135 L 598.19606 177.5 L 574.19606 177.5 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 574.19606 92.5 L 598.19606 92.5 L 598.19606 135 L 574.19606 135 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 574.19606 50 L 598.19606 50 L 598.19606 92.5 L 574.19606 92.5 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t95257b535074439aa2c82ec84dd89a48" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 605.19606 177.5 L 629.19606 177.5 L 629.19606 220 L 605.19606 220 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 605.19606 135 L 629.19606 135 L 629.19606 177.5 L 605.19606 177.5 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 605.19606 92.5 L 629.19606 92.5 L 629.19606 135 L 605.19606 135 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 605.19606 50 L 629.19606 50 L 629.19606 92.5 L 605.19606 92.5 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="tde406612debb4391adfc221d71e49ef8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 295.1 177.5 L 295.1 198.8 L 539.2 198.8" id="4,0" style=""></path><path d="M 295.1 177.5 L 295.1 156.2 L 539.2 156.2" id="4,1" style=""></path><path d="M 295.1 92.5 L 295.1 113.8 L 539.2 113.8" id="5,2" style=""></path><path d="M 295.1 92.5 L 295.1 71.2 L 539.2 71.2" id="5,3" style=""></path><path d="M 51.0 135.0 L 51.0 177.5 L 295.1 177.5" id="6,4" style=""></path><path d="M 51.0 135.0 L 51.0 92.5 L 295.1 92.5" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(539.196,198.75)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(539.196,156.25)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(539.196,113.75)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(539.196,71.25)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toytree-Annotation-TipLabels" id="t968788c5704e43c99d04866d6d845fb7"><g class="toytree-Annotation-TipLabel" transform="translate(539.196,198.75)"><text x="105.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(539.196,156.25)"><text x="105.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A / B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(539.196,113.75)"><text x="105.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(539.196,71.25)"><text x="105.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B / B</text></g></g></g><g transform="translate(360.0,42.0)"><text x="-152.88" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Clustered / interleaved: the same state counts</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
small_results = {
    "clustered AABB": small_tree.pcm.consistency_and_retention_indices(
        clustered, npermutations=0,
    ),
    "interleaved ABAB": small_tree.pcm.consistency_and_retention_indices(
        interleaved, npermutations=0,
    ),
}
pd.DataFrame({name: result["observed"] for name, result in small_results.items()})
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
      <th>clustered AABB</th>
      <th>interleaved ABAB</th>
    </tr>
    <tr>
      <th>statistic</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fitch_parsimony_score</th>
      <td>1.0</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>CI</th>
      <td>1.0</td>
      <td>0.5</td>
    </tr>
    <tr>
      <th>RI</th>
      <td>1.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>RCI</th>
      <td>1.0</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller example: a multifurcation is a hard polytomy

A star tree asserts a different topology from either of the resolved four-tip trees. With two A tips and two B tips attached directly to the root, either root state requires two changes. This method scores that **hard polytomy directly**. It does not choose a favorable binary resolution, so it returns score 2, CI 0.5, and RI 0.

There is also an important distinction between the descriptive indices and the permutation evidence: every AABB shuffle on this star has exactly the same score. Both p-value tails therefore equal one. A low RI does not by itself mean that this tree contains an unusually dispersed arrangement relative to its own permutation null.


```python
star = toytree.tree("(a,b,c,d);")
canvas, axes, mark = star.draw(
    width=650, height=270, use_edge_lengths=False,
    label="Hard polytomy: two changes for every AABB assignment",
)
star.annotate.add_tip_tiles(
    axes, offset=35, depth=24,
    color=[state_colors[clustered[name]] for name in star.get_tip_labels()],
)
star.annotate.add_tip_text(axes, labels=clustered.tolist(), offset_depth=76);
```


<div class="toyplot" id="tad19e8a266524213ae23a00fc14fb540" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="270.0px" viewBox="0 0 650.0 270.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t582043741c6242289875a702818d0d4f"><g class="toyplot-coordinates-Cartesian" id="tae2e6fafbd724b78afc55535d6842c65"><clipPath id="t1edd6e4da5bc4202b2a78465644114a2"><rect x="35.0" y="35.0" width="580.0" height="200.0"></rect></clipPath><g clip-path="url(#t1edd6e4da5bc4202b2a78465644114a2)"><g class="toytree-Annotation-TipTiles" id="t45f719fe842b42c19656b43bfd9feeef" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 551.25834 177.5 L 575.25834 177.5 L 575.25834 220 L 551.25834 220 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 551.25834 135 L 575.25834 135 L 575.25834 177.5 L 551.25834 177.5 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 551.25834 92.5 L 575.25834 92.5 L 575.25834 135 L 551.25834 135 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 551.25834 50 L 575.25834 50 L 575.25834 92.5 L 551.25834 92.5 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t31c19bcd0ccf4d48a563ca793b84c594"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 135.0 L 51.0 198.8 L 516.3 198.8" id="4,0" style=""></path><path d="M 51.0 135.0 L 51.0 156.2 L 516.3 156.2" id="4,1" style=""></path><path d="M 51.0 135.0 L 51.0 113.8 L 516.3 113.8" id="4,2" style=""></path><path d="M 51.0 135.0 L 51.0 71.2 L 516.3 71.2" id="4,3" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(516.258,198.75)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(516.258,156.25)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(516.258,113.75)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(516.258,71.25)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toytree-Annotation-TipLabels" id="t67ecfbad53664ac697c1d341d9514a50"><g class="toytree-Annotation-TipLabel" transform="translate(516.258,198.75)"><text x="76.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(516.258,156.25)"><text x="76.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">A</text></g><g class="toytree-Annotation-TipLabel" transform="translate(516.258,113.75)"><text x="76.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g><g class="toytree-Annotation-TipLabel" transform="translate(516.258,71.25)"><text x="76.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1.0;vertical-align:baseline;white-space:pre">B</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-190.20399999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Hard polytomy: two changes for every AABB assignment</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
star.pcm.consistency_and_retention_indices(clustered, npermutations=500, rng=7)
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
      <th>observed</th>
      <th>null_mean</th>
      <th>p_value_greater</th>
      <th>p_value_less</th>
      <th>signal_tail</th>
    </tr>
    <tr>
      <th>statistic</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fitch_parsimony_score</th>
      <td>2.0</td>
      <td>2.0</td>
      <td>1.0</td>
      <td>1.0</td>
      <td>less</td>
    </tr>
    <tr>
      <th>CI</th>
      <td>0.5</td>
      <td>0.5</td>
      <td>1.0</td>
      <td>1.0</td>
      <td>greater</td>
    </tr>
    <tr>
      <th>RI</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>1.0</td>
      <td>1.0</td>
      <td>greater</td>
    </tr>
    <tr>
      <th>RCI</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>1.0</td>
      <td>1.0</td>
      <td>greater</td>
    </tr>
  </tbody>
</table>
</div>



## Smaller example: constant and singleton-only characters

A constant trait requires no changes. Its CI formula is 0/0, so CI is undefined. Its RI is also undefined because the lower and upper step bounds coincide. The method returns `NaN` for these ratios and their null summaries and p-values, while keeping the valid score of zero. RCI is undefined whenever a component is undefined.

A character with only one B among three A tips requires one change on any topology. Its CI is 1, but its RI is again 0/0. The perfect CI does not establish a shared derived grouping: this character cannot distinguish the alternative placements through its minimum score. The `parsimony_informative` attribute reports whether the step bounds leave room for a varying score, and `undefined_reasons` explains missing indices.


```python
constant = small_tree.pcm.consistency_and_retention_indices(
    dict(zip("abcd", "AAAA")), npermutations=0,
)
singleton = small_tree.pcm.consistency_and_retention_indices(
    dict(zip("abcd", "AAAB")), npermutations=0,
)
pd.DataFrame({"constant AAAA": constant["observed"],
              "singleton AAAB": singleton["observed"]})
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
      <th>constant AAAA</th>
      <th>singleton AAAB</th>
    </tr>
    <tr>
      <th>statistic</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fitch_parsimony_score</th>
      <td>0.0</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>CI</th>
      <td>NaN</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>RI</th>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>RCI</th>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>




```python
singleton.attrs
```




    {'npermutations': 0,
     'null_model': 'tip_state_permutation_preserving_state_counts',
     'min_steps': 1,
     'max_steps': 1,
     'nstates': 2,
     'parsimony_informative': False,
     'polytomy_mode': 'hard',
     'undefined_reasons': {'RI': 'Step bounds coincide: (g-s)/(g-m) is 0/0.',
      'RCI': 'At least one component index is undefined.'}}



## Input options and limits

Supply a feature name, a mapping, or a labeled pandas Series with one state for every tip. Mapping and Series keys may be exact unique tip names, integer tip indices, or Node objects belonging to the supplied tree. Labels align by identity, so reversing a Series does not reverse its meaning. Aliases that resolve to the same tip, duplicate labels, ambiguous names, internal or foreign Nodes, missing states, and nonfinite numeric states are rejected. Arrays and DataFrames are not accepted by this single-trait method.

States must be hashable, discrete labels. A tuple can serve as one atomic label; it is not expanded into multiple characters. Labels such as `?`, `-`, and IUPAC letters are ordinary states here, not missing-data or ambiguity codes. All changes have equal cost, so numeric states do not imply an ordering or a distance between values. Score calculation leaves both the supplied data and every node feature untouched.

Only topology matters. Rerooting the same unweighted tree and changing branch units do not alter observed scores, and zero-length edges remain edges on which a change can occur. Interpreting uncertainty in an unresolved phylogeny requires an analysis beyond treating its multifurcation as a hard polytomy.

`rng` follows the simulation methods' contract: an integer or SeedSequence creates a reproducible stream, a supplied NumPy Generator advances in place, and `None` selects a fresh stream. Internal batching improves runtime without changing the sequence of requested permutations. For a fixed tree, reordering labeled input produces identical seeded results. Reordering the tree's tips can change which finite random assignments a seed visits, even though the underlying permutation distribution is unchanged.

The old `toytree.infer.consistency_and_retention_indices` call forwards to PCM with a deprecation warning. The method name, positional arguments, DataFrame rows and columns, and existing permutation metadata remain available. Undefined indices now stay missing, multifurcations are scored exactly, and node features are no longer overwritten during scoring.

CI, RI, and RCI remain dependent on the observed character and sampling. Multiplying CI by RI does not generally make unrelated taxon sets, state frequencies, or trees directly comparable. For continuous traits and branch-length-based signal questions, see [phylogenetic signal](phylogenetic_signal.md); for an explicit discrete evolutionary model, see [CTMC fitting](pcm-fit-discrete.md).

## Validation and comparison with R

The implementation is checked against an independent oracle that enumerates possible internal states and counts changed edges directly. Tests cover binary, asymmetric, and multifurcating topologies, all binary and three-state tip assignments on the small reference trees, both permutation tails and ties, undefined ratios, input preservation, branch/rooting invariance, and batch-size/RNG invariance. Specific regressions reproduce the former three-state-star undercount and the AABB-star score error before their correction.

Stored fixtures from **phangorn 2.12.1** and **ape 5.8.1** cover 30 combinations of five tree shapes and six character patterns. ToyTree agrees with R's equal-cost `parsimony(method="sankoff")`, `CI`, and `RI`, including constant and singleton cases; RCI is compared with the product of R's CI and RI. Both sides treat multifurcations as hard polytomies and use literal, unambiguous states. These checks establish matched numerical agreement for the tested scope. They do not establish faster execution than R, superiority as a biological model, or parity for R's weighted costs, ambiguity handling, or tree-search tools.

The [parsimony validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference#parsimony-trait-indices) links the generator, stored fixtures, exact checks, and local performance measurements. Permutation tests assume exchangeable labels under their stated null; correctness of the scoring algorithm does not make that null appropriate for every sampling design.

## References

- Kluge, A. G., and Farris, J. S. (1969). [Quantitative phyletics and the evolution of anurans](https://doi.org/10.1093/sysbio/18.1.1). *Systematic Zoology*, 18, 1–32. Origin of the consistency index.
- Fitch, W. M. (1971). [Toward defining the course of evolution: minimum change for a specific tree topology](https://doi.org/10.1093/sysbio/20.4.406). *Systematic Zoology*, 20, 406–416. Minimum-change scoring for unordered states.
- Sankoff, D. (1975). [Minimal mutation trees of sequences](https://doi.org/10.1137/0128004). *SIAM Journal on Applied Mathematics*, 28, 35–42. Dynamic programming for minimum-cost assignments on a fixed tree.
- Farris, J. S. (1989). [The retention index and the rescaled consistency index](https://doi.org/10.1111/j.1096-0031.1989.tb00573.x). *Cladistics*, 5, 417–419.
- Schliep, K., et al. [phangorn documentation: consistency and retention indices](https://klausvigo.github.io/phangorn/reference/CI.html). External implementation used for the matched R fixtures.
