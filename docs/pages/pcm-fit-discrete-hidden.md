<div class="nb-md-page-hook" aria-hidden="true"></div>

# Hidden-rate models for discrete characters

A character may change readily in some lineages and rarely in others, even when the observed categories are the same. A homogeneous CTMC assigns the same transition rates throughout the tree. A **hidden-rate CTMC** instead allows an unobserved regime to alter those rates. For example, the transition between absence and presence might be slow in one regime and fast in another, while the regime itself can change along a lineage.

This is a phylogenetic hidden Markov model: the unobserved process runs along the branches of a tree. It is not an HMM over positions in a sequence. The methods developed by [Beaulieu et al. (2013) and Boyko & Beaulieu (2021)](#references) motivate this way of representing rate heterogeneity. A hidden regime is a statistical component; interpreting it as an environment, developmental mechanism, or selective cause requires additional evidence.

This page uses three methods together:

| Method | Purpose |
| --- | --- |
| `simulate_discrete_hidden_trait` | Generate both an observed character and its hidden regime at nodes. Keeping this truth helps us evaluate the example. |
| `fit_discrete_hidden_ctmc` | Estimate transition rates from the observed character alone, integrating over hidden states. |
| `infer_ancestral_states_discrete_hidden_ctmc` | Reconstruct joint and marginal node probabilities, either fitting first or reusing a saved fit. |

We first draw the simulated history and the information actually supplied to the fitter. Then we compare the hidden model with an ordinary ER model and reconstruct both components. Smaller examples explain marginalization, missing tips, fixed rates, and the one-regime reduction. For the underlying homogeneous models, see [discrete CTMC fitting](pcm-fit-discrete.md).

For a step-by-step introduction to generating these data, see [simulate hidden-state characters](pcm-simulate-discrete-hidden.md). That page explains the generating parameters and visualizes simulation truth before analysis.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a character whose rate can change

Our binary character has states absent and present. Within regime H1 the rate in each direction is 0.12 per time unit; within H2 it is 1.3. Because this character has two states, each is also the total rate of leaving a state **through an observed-character change**. The hidden regime switches at 0.2 in either direction. A lineage can therefore change its regime without changing its observed character.

`params` supplies two direct-rate arrays: one observed-state matrix for each regime, and a matrix for hidden switching. Diagonal entries are ignored and reconstructed as negative outgoing sums in the full generator Q. These are rates, not transition probabilities; the probability of reaching a state over an edge of duration t is an entry of `exp(Q * t)`.

Both the simulation and the fit below use a uniform prior over the four compound root states. `tips_only=False` retains the simulated internal states. The first drawing shows that truth, which would be unavailable for an empirical character.


```python
tree = toytree.rtree.unittree(48, treeheight=3, seed=301)
state_labels = ['absent', 'present']
hidden_names = ['H1', 'H2']
state_colors = ['#66c2a5', '#fc8d62']
hidden_colors = ['#8da0cb', '#e78ac3']
params = {
    'observed_rates': np.array([
        [[0, 0.12], [0.12, 0]],
        [[0, 1.3], [1.3, 0]],
    ]),
    'hidden_rates': np.array([[0, 0.2], [0.2, 0]]),
}
root_prior = np.full(4, 0.25)
truth = tree.pcm.simulate_discrete_hidden_trait(
    2, model='ER', params=params, nhidden=2, hidden_model='SYM',
    state_labels=state_labels, hidden_names=hidden_names,
    root_prior=root_prior, name='habit', seed=302)

canvas = toyplot.Canvas(width=900, height=390)
for panel, feature, colors, labels, title in [
    (0, 'habit', state_colors, state_labels, 'Simulated character: absent / present'),
    (1, 'habit_hidden', hidden_colors, hidden_names, 'Simulated regime: H1 / H2'),
]:
    axes = canvas.cartesian(bounds=(35 + 455 * panel, 435 + 455 * panel, 45, 335))
    node_colors = [colors[labels.index(value)] for value in truth[feature]]
    tree.draw(axes=axes, layout='d', tip_labels=False, node_sizes=7,
        node_mask=False, node_colors=node_colors, scale_bar=True, label=title);
```


<div class="toyplot" id="tf60f7fefa4024718a071245987a8bc77" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="900.0px" height="390.0px" viewBox="0 0 900.0 390.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2933919efc384e21b0aa3f4637b74493"><g class="toyplot-coordinates-Cartesian" id="t2f9f60e82bae46578c49050e7edd0176"><clipPath id="t068eaff8248d4eb1950cef9b75fce827"><rect x="19.878048780487802" y="45.0" width="400.0" height="290.0"></rect></clipPath><g clip-path="url(#t068eaff8248d4eb1950cef9b75fce827)"></g><g class="toyplot-coordinates-Axis" id="t68469e20d0d84bee81436e453c414628" transform="translate(19.878048780487802,335.0)rotate(-90.0)"><line x1="4.833333333333333" y1="0" x2="285.1666666666667" y2="0" style=""></line><g><line x1="4.833333333333333" y1="0" x2="4.833333333333333" y2="5.0" style=""></line><line x1="98.27777777777779" y1="0" x2="98.27777777777779" y2="5.0" style=""></line><line x1="191.72222222222226" y1="0" x2="191.72222222222226" y2="5.0" style=""></line><line x1="285.1666666666667" y1="0" x2="285.1666666666667" y2="5.0" style=""></line></g><g><g transform="translate(4.833333333333333,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(98.27777777777779,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(191.72222222222226,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(285.1666666666667,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf87d77b692b146a0a6725c9498842986"><clipPath id="tb0b1d0cadb3a4cee9aab4fecca4b4cce"><rect x="25.0" y="35.0" width="420.0" height="310.0"></rect></clipPath><g clip-path="url(#tb0b1d0cadb3a4cee9aab4fecca4b4cce)"><g class="toytree-mark-Toytree" id="t9c49e50efcd24995a4c496ccd966f47e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 44.0 236.7 L 39.9 236.7 L 39.9 330.2" id="48,0" style=""></path><path d="M 44.0 236.7 L 48.2 236.7 L 48.2 330.2" id="48,1" style=""></path><path d="M 65.8 236.7 L 56.5 236.7 L 56.5 330.2" id="51,2" style=""></path><path d="M 68.9 299.0 L 64.8 299.0 L 64.8 330.2" id="49,3" style=""></path><path d="M 68.9 299.0 L 73.1 299.0 L 73.1 330.2" id="49,4" style=""></path><path d="M 75.2 267.9 L 81.4 267.9 L 81.4 330.2" id="50,5" style=""></path><path d="M 72.3 174.4 L 89.7 174.4 L 89.7 330.2" id="53,6" style=""></path><path d="M 104.2 236.7 L 98.0 236.7 L 98.0 330.2" id="55,7" style=""></path><path d="M 110.5 267.9 L 106.3 267.9 L 106.3 330.2" id="54,8" style=""></path><path d="M 110.5 267.9 L 114.6 267.9 L 114.6 330.2" id="54,9" style=""></path><path d="M 113.6 205.6 L 122.9 205.6 L 122.9 330.2" id="56,10" style=""></path><path d="M 135.4 236.7 L 131.2 236.7 L 131.2 330.2" id="57,11" style=""></path><path d="M 135.4 236.7 L 139.5 236.7 L 139.5 330.2" id="57,12" style=""></path><path d="M 154.0 236.7 L 147.8 236.7 L 147.8 330.2" id="59,13" style=""></path><path d="M 160.3 267.9 L 156.1 267.9 L 156.1 330.2" id="58,14" style=""></path><path d="M 160.3 267.9 L 164.4 267.9 L 164.4 330.2" id="58,15" style=""></path><path d="M 176.9 205.6 L 172.7 205.6 L 172.7 330.2" id="63,16" style=""></path><path d="M 176.9 205.6 L 181.0 205.6 L 181.0 330.2" id="63,17" style=""></path><path d="M 183.1 174.4 L 189.3 174.4 L 189.3 330.2" id="64,18" style=""></path><path d="M 201.8 174.4 L 197.6 174.4 L 197.6 330.2" id="65,19" style=""></path><path d="M 201.8 174.4 L 205.9 174.4 L 205.9 330.2" id="65,20" style=""></path><path d="M 218.4 143.3 L 214.2 143.3 L 214.2 330.2" id="68,21" style=""></path><path d="M 218.4 143.3 L 222.5 143.3 L 222.5 330.2" id="68,22" style=""></path><path d="M 235.0 267.9 L 230.8 267.9 L 230.8 330.2" id="69,23" style=""></path><path d="M 235.0 267.9 L 239.2 267.9 L 239.2 330.2" id="69,24" style=""></path><path d="M 251.6 267.9 L 247.5 267.9 L 247.5 330.2" id="70,25" style=""></path><path d="M 251.6 267.9 L 255.8 267.9 L 255.8 330.2" id="70,26" style=""></path><path d="M 268.2 267.9 L 264.1 267.9 L 264.1 330.2" id="72,27" style=""></path><path d="M 268.2 267.9 L 272.4 267.9 L 272.4 330.2" id="72,28" style=""></path><path d="M 274.4 236.7 L 280.7 236.7 L 280.7 330.2" id="73,29" style=""></path><path d="M 298.3 236.7 L 289.0 236.7 L 289.0 330.2" id="77,30" style=""></path><path d="M 301.4 299.0 L 297.3 299.0 L 297.3 330.2" id="75,31" style=""></path><path d="M 301.4 299.0 L 305.6 299.0 L 305.6 330.2" id="75,32" style=""></path><path d="M 307.7 267.9 L 313.9 267.9 L 313.9 330.2" id="76,33" style=""></path><path d="M 326.3 236.7 L 322.2 236.7 L 322.2 330.2" id="78,34" style=""></path><path d="M 326.3 236.7 L 330.5 236.7 L 330.5 330.2" id="78,35" style=""></path><path d="M 312.2 143.3 L 338.8 143.3 L 338.8 330.2" id="81,36" style=""></path><path d="M 361.9 81.0 L 347.1 81.0 L 347.1 330.2" id="93,37" style=""></path><path d="M 376.7 112.1 L 355.4 112.1 L 355.4 330.2" id="92,38" style=""></path><path d="M 367.8 236.7 L 363.7 236.7 L 363.7 330.2" id="84,39" style=""></path><path d="M 367.8 236.7 L 372.0 236.7 L 372.0 330.2" id="84,40" style=""></path><path d="M 374.1 205.6 L 380.3 205.6 L 380.3 330.2" id="85,41" style=""></path><path d="M 392.8 205.6 L 388.6 205.6 L 388.6 330.2" id="86,42" style=""></path><path d="M 392.8 205.6 L 396.9 205.6 L 396.9 330.2" id="86,43" style=""></path><path d="M 412.5 174.4 L 405.2 174.4 L 405.2 330.2" id="90,44" style=""></path><path d="M 419.7 205.6 L 413.5 205.6 L 413.5 330.2" id="89,45" style=""></path><path d="M 426.0 236.7 L 421.8 236.7 L 421.8 330.2" id="88,46" style=""></path><path d="M 426.0 236.7 L 430.1 236.7 L 430.1 330.2" id="88,47" style=""></path><path d="M 54.9 205.6 L 44.0 205.6 L 44.0 236.7" id="52,48" style=""></path><path d="M 75.2 267.9 L 68.9 267.9 L 68.9 299.0" id="50,49" style=""></path><path d="M 65.8 236.7 L 75.2 236.7 L 75.2 267.9" id="51,50" style=""></path><path d="M 54.9 205.6 L 65.8 205.6 L 65.8 236.7" id="52,51" style=""></path><path d="M 72.3 174.4 L 54.9 174.4 L 54.9 205.6" id="53,52" style=""></path><path d="M 100.7 143.3 L 72.3 143.3 L 72.3 174.4" id="62,53" style=""></path><path d="M 104.2 236.7 L 110.5 236.7 L 110.5 267.9" id="55,54" style=""></path><path d="M 113.6 205.6 L 104.2 205.6 L 104.2 236.7" id="56,55" style=""></path><path d="M 129.1 174.4 L 113.6 174.4 L 113.6 205.6" id="61,56" style=""></path><path d="M 144.7 205.6 L 135.4 205.6 L 135.4 236.7" id="60,57" style=""></path><path d="M 154.0 236.7 L 160.3 236.7 L 160.3 267.9" id="59,58" style=""></path><path d="M 144.7 205.6 L 154.0 205.6 L 154.0 236.7" id="60,59" style=""></path><path d="M 129.1 174.4 L 144.7 174.4 L 144.7 205.6" id="61,60" style=""></path><path d="M 100.7 143.3 L 129.1 143.3 L 129.1 174.4" id="62,61" style=""></path><path d="M 146.6 112.1 L 100.7 112.1 L 100.7 143.3" id="67,62" style=""></path><path d="M 183.1 174.4 L 176.9 174.4 L 176.9 205.6" id="64,63" style=""></path><path d="M 192.4 143.3 L 183.1 143.3 L 183.1 174.4" id="66,64" style=""></path><path d="M 192.4 143.3 L 201.8 143.3 L 201.8 174.4" id="66,65" style=""></path><path d="M 146.6 112.1 L 192.4 112.1 L 192.4 143.3" id="67,66" style=""></path><path d="M 205.9 81.0 L 146.6 81.0 L 146.6 112.1" id="83,67" style=""></path><path d="M 265.3 112.1 L 218.4 112.1 L 218.4 143.3" id="82,68" style=""></path><path d="M 243.3 236.7 L 235.0 236.7 L 235.0 267.9" id="71,69" style=""></path><path d="M 243.3 236.7 L 251.6 236.7 L 251.6 267.9" id="71,70" style=""></path><path d="M 258.9 205.6 L 243.3 205.6 L 243.3 236.7" id="74,71" style=""></path><path d="M 274.4 236.7 L 268.2 236.7 L 268.2 267.9" id="73,72" style=""></path><path d="M 258.9 205.6 L 274.4 205.6 L 274.4 236.7" id="74,73" style=""></path><path d="M 285.6 174.4 L 258.9 174.4 L 258.9 205.6" id="80,74" style=""></path><path d="M 307.7 267.9 L 301.4 267.9 L 301.4 299.0" id="76,75" style=""></path><path d="M 298.3 236.7 L 307.7 236.7 L 307.7 267.9" id="77,76" style=""></path><path d="M 312.3 205.6 L 298.3 205.6 L 298.3 236.7" id="79,77" style=""></path><path d="M 312.3 205.6 L 326.3 205.6 L 326.3 236.7" id="79,78" style=""></path><path d="M 285.6 174.4 L 312.3 174.4 L 312.3 205.6" id="80,79" style=""></path><path d="M 312.2 143.3 L 285.6 143.3 L 285.6 174.4" id="81,80" style=""></path><path d="M 265.3 112.1 L 312.2 112.1 L 312.2 143.3" id="82,81" style=""></path><path d="M 205.9 81.0 L 265.3 81.0 L 265.3 112.1" id="83,82" style=""></path><path d="M 283.9 49.8 L 205.9 49.8 L 205.9 81.0" id="94,83" style=""></path><path d="M 374.1 205.6 L 367.8 205.6 L 367.8 236.7" id="85,84" style=""></path><path d="M 383.4 174.4 L 374.1 174.4 L 374.1 205.6" id="87,85" style=""></path><path d="M 383.4 174.4 L 392.8 174.4 L 392.8 205.6" id="87,86" style=""></path><path d="M 397.9 143.3 L 383.4 143.3 L 383.4 174.4" id="91,87" style=""></path><path d="M 419.7 205.6 L 426.0 205.6 L 426.0 236.7" id="89,88" style=""></path><path d="M 412.5 174.4 L 419.7 174.4 L 419.7 205.6" id="90,89" style=""></path><path d="M 397.9 143.3 L 412.5 143.3 L 412.5 174.4" id="91,90" style=""></path><path d="M 376.7 112.1 L 397.9 112.1 L 397.9 143.3" id="92,91" style=""></path><path d="M 361.9 81.0 L 376.7 81.0 L 376.7 112.1" id="93,92" style=""></path><path d="M 283.9 49.8 L 361.9 49.8 L 361.9 81.0" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(39.878,330.167)"><circle r="3.5"></circle></g><g id="Node-1" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(48.1811,330.167)"><circle r="3.5"></circle></g><g id="Node-2" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(56.4842,330.167)"><circle r="3.5"></circle></g><g id="Node-3" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(64.7872,330.167)"><circle r="3.5"></circle></g><g id="Node-4" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(73.0903,330.167)"><circle r="3.5"></circle></g><g id="Node-5" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(81.3934,330.167)"><circle r="3.5"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(89.6964,330.167)"><circle r="3.5"></circle></g><g id="Node-7" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(97.9995,330.167)"><circle r="3.5"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(106.303,330.167)"><circle r="3.5"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(114.606,330.167)"><circle r="3.5"></circle></g><g id="Node-10" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(122.909,330.167)"><circle r="3.5"></circle></g><g id="Node-11" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(131.212,330.167)"><circle r="3.5"></circle></g><g id="Node-12" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(139.515,330.167)"><circle r="3.5"></circle></g><g id="Node-13" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(147.818,330.167)"><circle r="3.5"></circle></g><g id="Node-14" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(156.121,330.167)"><circle r="3.5"></circle></g><g id="Node-15" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(164.424,330.167)"><circle r="3.5"></circle></g><g id="Node-16" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(172.727,330.167)"><circle r="3.5"></circle></g><g id="Node-17" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(181.03,330.167)"><circle r="3.5"></circle></g><g id="Node-18" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(189.333,330.167)"><circle r="3.5"></circle></g><g id="Node-19" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(197.636,330.167)"><circle r="3.5"></circle></g><g id="Node-20" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(205.939,330.167)"><circle r="3.5"></circle></g><g id="Node-21" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(214.242,330.167)"><circle r="3.5"></circle></g><g id="Node-22" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(222.545,330.167)"><circle r="3.5"></circle></g><g id="Node-23" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(230.848,330.167)"><circle r="3.5"></circle></g><g id="Node-24" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(239.152,330.167)"><circle r="3.5"></circle></g><g id="Node-25" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(247.455,330.167)"><circle r="3.5"></circle></g><g id="Node-26" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(255.758,330.167)"><circle r="3.5"></circle></g><g id="Node-27" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(264.061,330.167)"><circle r="3.5"></circle></g><g id="Node-28" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(272.364,330.167)"><circle r="3.5"></circle></g><g id="Node-29" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(280.667,330.167)"><circle r="3.5"></circle></g><g id="Node-30" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(288.97,330.167)"><circle r="3.5"></circle></g><g id="Node-31" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(297.273,330.167)"><circle r="3.5"></circle></g><g id="Node-32" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(305.576,330.167)"><circle r="3.5"></circle></g><g id="Node-33" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(313.879,330.167)"><circle r="3.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(322.182,330.167)"><circle r="3.5"></circle></g><g id="Node-35" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(330.485,330.167)"><circle r="3.5"></circle></g><g id="Node-36" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(338.788,330.167)"><circle r="3.5"></circle></g><g id="Node-37" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(347.091,330.167)"><circle r="3.5"></circle></g><g id="Node-38" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(355.394,330.167)"><circle r="3.5"></circle></g><g id="Node-39" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(363.697,330.167)"><circle r="3.5"></circle></g><g id="Node-40" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(372.001,330.167)"><circle r="3.5"></circle></g><g id="Node-41" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(380.304,330.167)"><circle r="3.5"></circle></g><g id="Node-42" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(388.607,330.167)"><circle r="3.5"></circle></g><g id="Node-43" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(396.91,330.167)"><circle r="3.5"></circle></g><g id="Node-44" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(405.213,330.167)"><circle r="3.5"></circle></g><g id="Node-45" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(413.516,330.167)"><circle r="3.5"></circle></g><g id="Node-46" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(421.819,330.167)"><circle r="3.5"></circle></g><g id="Node-47" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(430.122,330.167)"><circle r="3.5"></circle></g><g id="Node-48" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(44.0296,236.722)"><circle r="3.5"></circle></g><g id="Node-49" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(68.9388,299.019)"><circle r="3.5"></circle></g><g id="Node-50" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(75.1661,267.87)"><circle r="3.5"></circle></g><g id="Node-51" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(65.8251,236.722)"><circle r="3.5"></circle></g><g id="Node-52" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(54.9273,205.574)"><circle r="3.5"></circle></g><g id="Node-53" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(72.3119,174.426)"><circle r="3.5"></circle></g><g id="Node-54" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(110.454,267.87)"><circle r="3.5"></circle></g><g id="Node-55" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(104.227,236.722)"><circle r="3.5"></circle></g><g id="Node-56" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(113.568,205.574)"><circle r="3.5"></circle></g><g id="Node-57" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(135.363,236.722)"><circle r="3.5"></circle></g><g id="Node-58" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(160.272,267.87)"><circle r="3.5"></circle></g><g id="Node-59" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(154.045,236.722)"><circle r="3.5"></circle></g><g id="Node-60" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(144.704,205.574)"><circle r="3.5"></circle></g><g id="Node-61" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(129.136,174.426)"><circle r="3.5"></circle></g><g id="Node-62" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(100.724,143.278)"><circle r="3.5"></circle></g><g id="Node-63" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(176.879,205.574)"><circle r="3.5"></circle></g><g id="Node-64" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(183.106,174.426)"><circle r="3.5"></circle></g><g id="Node-65" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(201.788,174.426)"><circle r="3.5"></circle></g><g id="Node-66" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(192.447,143.278)"><circle r="3.5"></circle></g><g id="Node-67" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(146.585,112.13)"><circle r="3.5"></circle></g><g id="Node-68" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(218.394,143.278)"><circle r="3.5"></circle></g><g id="Node-69" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(235,267.87)"><circle r="3.5"></circle></g><g id="Node-70" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(251.606,267.87)"><circle r="3.5"></circle></g><g id="Node-71" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(243.303,236.722)"><circle r="3.5"></circle></g><g id="Node-72" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(268.212,267.87)"><circle r="3.5"></circle></g><g id="Node-73" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(274.44,236.722)"><circle r="3.5"></circle></g><g id="Node-74" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(258.871,205.574)"><circle r="3.5"></circle></g><g id="Node-75" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(301.424,299.019)"><circle r="3.5"></circle></g><g id="Node-76" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(307.652,267.87)"><circle r="3.5"></circle></g><g id="Node-77" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(298.311,236.722)"><circle r="3.5"></circle></g><g id="Node-78" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(326.334,236.722)"><circle r="3.5"></circle></g><g id="Node-79" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(312.322,205.574)"><circle r="3.5"></circle></g><g id="Node-80" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(285.597,174.426)"><circle r="3.5"></circle></g><g id="Node-81" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(312.193,143.278)"><circle r="3.5"></circle></g><g id="Node-82" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(265.293,112.13)"><circle r="3.5"></circle></g><g id="Node-83" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(205.939,80.9815)"><circle r="3.5"></circle></g><g id="Node-84" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(367.849,236.722)"><circle r="3.5"></circle></g><g id="Node-85" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(374.076,205.574)"><circle r="3.5"></circle></g><g id="Node-86" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(392.758,205.574)"><circle r="3.5"></circle></g><g id="Node-87" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(383.417,174.426)"><circle r="3.5"></circle></g><g id="Node-88" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(425.97,236.722)"><circle r="3.5"></circle></g><g id="Node-89" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(419.743,205.574)"><circle r="3.5"></circle></g><g id="Node-90" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(412.478,174.426)"><circle r="3.5"></circle></g><g id="Node-91" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(397.948,143.278)"><circle r="3.5"></circle></g><g id="Node-92" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(376.671,112.13)"><circle r="3.5"></circle></g><g id="Node-93" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(361.881,80.9815)"><circle r="3.5"></circle></g><g id="Node-94" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(283.91,49.8333)"><circle r="3.5"></circle></g></g></g></g><g transform="translate(235.0,37.0)"><text x="-124.87299999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Simulated character: absent / present</text></g></g><g class="toyplot-coordinates-Cartesian" id="t7f583cb4e3a64b81bbcb56d1dc5ccf25"><clipPath id="t704b3b2e710e431fa0db443371fef32b"><rect x="474.8780487804878" y="45.0" width="400.0" height="290.0"></rect></clipPath><g clip-path="url(#t704b3b2e710e431fa0db443371fef32b)"></g><g class="toyplot-coordinates-Axis" id="t2c506574c1684202afc66b37d249f21d" transform="translate(474.8780487804878,335.0)rotate(-90.0)"><line x1="4.833333333333333" y1="0" x2="285.1666666666667" y2="0" style=""></line><g><line x1="4.833333333333333" y1="0" x2="4.833333333333333" y2="5.0" style=""></line><line x1="98.27777777777779" y1="0" x2="98.27777777777779" y2="5.0" style=""></line><line x1="191.72222222222226" y1="0" x2="191.72222222222226" y2="5.0" style=""></line><line x1="285.1666666666667" y1="0" x2="285.1666666666667" y2="5.0" style=""></line></g><g><g transform="translate(4.833333333333333,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(98.27777777777779,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(191.72222222222226,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(285.1666666666667,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t6636c088f1bf48649cdf6d99be075cc6"><clipPath id="t230f73634a6840058d979760a19bd97b"><rect x="480.0" y="35.0" width="420.0" height="310.0"></rect></clipPath><g clip-path="url(#t230f73634a6840058d979760a19bd97b)"><g class="toytree-mark-Toytree" id="t6c1d5c19c746416fab185bd3393e0358"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 499.0 236.7 L 494.9 236.7 L 494.9 330.2" id="48,0" style=""></path><path d="M 499.0 236.7 L 503.2 236.7 L 503.2 330.2" id="48,1" style=""></path><path d="M 520.8 236.7 L 511.5 236.7 L 511.5 330.2" id="51,2" style=""></path><path d="M 523.9 299.0 L 519.8 299.0 L 519.8 330.2" id="49,3" style=""></path><path d="M 523.9 299.0 L 528.1 299.0 L 528.1 330.2" id="49,4" style=""></path><path d="M 530.2 267.9 L 536.4 267.9 L 536.4 330.2" id="50,5" style=""></path><path d="M 527.3 174.4 L 544.7 174.4 L 544.7 330.2" id="53,6" style=""></path><path d="M 559.2 236.7 L 553.0 236.7 L 553.0 330.2" id="55,7" style=""></path><path d="M 565.5 267.9 L 561.3 267.9 L 561.3 330.2" id="54,8" style=""></path><path d="M 565.5 267.9 L 569.6 267.9 L 569.6 330.2" id="54,9" style=""></path><path d="M 568.6 205.6 L 577.9 205.6 L 577.9 330.2" id="56,10" style=""></path><path d="M 590.4 236.7 L 586.2 236.7 L 586.2 330.2" id="57,11" style=""></path><path d="M 590.4 236.7 L 594.5 236.7 L 594.5 330.2" id="57,12" style=""></path><path d="M 609.0 236.7 L 602.8 236.7 L 602.8 330.2" id="59,13" style=""></path><path d="M 615.3 267.9 L 611.1 267.9 L 611.1 330.2" id="58,14" style=""></path><path d="M 615.3 267.9 L 619.4 267.9 L 619.4 330.2" id="58,15" style=""></path><path d="M 631.9 205.6 L 627.7 205.6 L 627.7 330.2" id="63,16" style=""></path><path d="M 631.9 205.6 L 636.0 205.6 L 636.0 330.2" id="63,17" style=""></path><path d="M 638.1 174.4 L 644.3 174.4 L 644.3 330.2" id="64,18" style=""></path><path d="M 656.8 174.4 L 652.6 174.4 L 652.6 330.2" id="65,19" style=""></path><path d="M 656.8 174.4 L 660.9 174.4 L 660.9 330.2" id="65,20" style=""></path><path d="M 673.4 143.3 L 669.2 143.3 L 669.2 330.2" id="68,21" style=""></path><path d="M 673.4 143.3 L 677.5 143.3 L 677.5 330.2" id="68,22" style=""></path><path d="M 690.0 267.9 L 685.8 267.9 L 685.8 330.2" id="69,23" style=""></path><path d="M 690.0 267.9 L 694.2 267.9 L 694.2 330.2" id="69,24" style=""></path><path d="M 706.6 267.9 L 702.5 267.9 L 702.5 330.2" id="70,25" style=""></path><path d="M 706.6 267.9 L 710.8 267.9 L 710.8 330.2" id="70,26" style=""></path><path d="M 723.2 267.9 L 719.1 267.9 L 719.1 330.2" id="72,27" style=""></path><path d="M 723.2 267.9 L 727.4 267.9 L 727.4 330.2" id="72,28" style=""></path><path d="M 729.4 236.7 L 735.7 236.7 L 735.7 330.2" id="73,29" style=""></path><path d="M 753.3 236.7 L 744.0 236.7 L 744.0 330.2" id="77,30" style=""></path><path d="M 756.4 299.0 L 752.3 299.0 L 752.3 330.2" id="75,31" style=""></path><path d="M 756.4 299.0 L 760.6 299.0 L 760.6 330.2" id="75,32" style=""></path><path d="M 762.7 267.9 L 768.9 267.9 L 768.9 330.2" id="76,33" style=""></path><path d="M 781.3 236.7 L 777.2 236.7 L 777.2 330.2" id="78,34" style=""></path><path d="M 781.3 236.7 L 785.5 236.7 L 785.5 330.2" id="78,35" style=""></path><path d="M 767.2 143.3 L 793.8 143.3 L 793.8 330.2" id="81,36" style=""></path><path d="M 816.9 81.0 L 802.1 81.0 L 802.1 330.2" id="93,37" style=""></path><path d="M 831.7 112.1 L 810.4 112.1 L 810.4 330.2" id="92,38" style=""></path><path d="M 822.8 236.7 L 818.7 236.7 L 818.7 330.2" id="84,39" style=""></path><path d="M 822.8 236.7 L 827.0 236.7 L 827.0 330.2" id="84,40" style=""></path><path d="M 829.1 205.6 L 835.3 205.6 L 835.3 330.2" id="85,41" style=""></path><path d="M 847.8 205.6 L 843.6 205.6 L 843.6 330.2" id="86,42" style=""></path><path d="M 847.8 205.6 L 851.9 205.6 L 851.9 330.2" id="86,43" style=""></path><path d="M 867.5 174.4 L 860.2 174.4 L 860.2 330.2" id="90,44" style=""></path><path d="M 874.7 205.6 L 868.5 205.6 L 868.5 330.2" id="89,45" style=""></path><path d="M 881.0 236.7 L 876.8 236.7 L 876.8 330.2" id="88,46" style=""></path><path d="M 881.0 236.7 L 885.1 236.7 L 885.1 330.2" id="88,47" style=""></path><path d="M 509.9 205.6 L 499.0 205.6 L 499.0 236.7" id="52,48" style=""></path><path d="M 530.2 267.9 L 523.9 267.9 L 523.9 299.0" id="50,49" style=""></path><path d="M 520.8 236.7 L 530.2 236.7 L 530.2 267.9" id="51,50" style=""></path><path d="M 509.9 205.6 L 520.8 205.6 L 520.8 236.7" id="52,51" style=""></path><path d="M 527.3 174.4 L 509.9 174.4 L 509.9 205.6" id="53,52" style=""></path><path d="M 555.7 143.3 L 527.3 143.3 L 527.3 174.4" id="62,53" style=""></path><path d="M 559.2 236.7 L 565.5 236.7 L 565.5 267.9" id="55,54" style=""></path><path d="M 568.6 205.6 L 559.2 205.6 L 559.2 236.7" id="56,55" style=""></path><path d="M 584.1 174.4 L 568.6 174.4 L 568.6 205.6" id="61,56" style=""></path><path d="M 599.7 205.6 L 590.4 205.6 L 590.4 236.7" id="60,57" style=""></path><path d="M 609.0 236.7 L 615.3 236.7 L 615.3 267.9" id="59,58" style=""></path><path d="M 599.7 205.6 L 609.0 205.6 L 609.0 236.7" id="60,59" style=""></path><path d="M 584.1 174.4 L 599.7 174.4 L 599.7 205.6" id="61,60" style=""></path><path d="M 555.7 143.3 L 584.1 143.3 L 584.1 174.4" id="62,61" style=""></path><path d="M 601.6 112.1 L 555.7 112.1 L 555.7 143.3" id="67,62" style=""></path><path d="M 638.1 174.4 L 631.9 174.4 L 631.9 205.6" id="64,63" style=""></path><path d="M 647.4 143.3 L 638.1 143.3 L 638.1 174.4" id="66,64" style=""></path><path d="M 647.4 143.3 L 656.8 143.3 L 656.8 174.4" id="66,65" style=""></path><path d="M 601.6 112.1 L 647.4 112.1 L 647.4 143.3" id="67,66" style=""></path><path d="M 660.9 81.0 L 601.6 81.0 L 601.6 112.1" id="83,67" style=""></path><path d="M 720.3 112.1 L 673.4 112.1 L 673.4 143.3" id="82,68" style=""></path><path d="M 698.3 236.7 L 690.0 236.7 L 690.0 267.9" id="71,69" style=""></path><path d="M 698.3 236.7 L 706.6 236.7 L 706.6 267.9" id="71,70" style=""></path><path d="M 713.9 205.6 L 698.3 205.6 L 698.3 236.7" id="74,71" style=""></path><path d="M 729.4 236.7 L 723.2 236.7 L 723.2 267.9" id="73,72" style=""></path><path d="M 713.9 205.6 L 729.4 205.6 L 729.4 236.7" id="74,73" style=""></path><path d="M 740.6 174.4 L 713.9 174.4 L 713.9 205.6" id="80,74" style=""></path><path d="M 762.7 267.9 L 756.4 267.9 L 756.4 299.0" id="76,75" style=""></path><path d="M 753.3 236.7 L 762.7 236.7 L 762.7 267.9" id="77,76" style=""></path><path d="M 767.3 205.6 L 753.3 205.6 L 753.3 236.7" id="79,77" style=""></path><path d="M 767.3 205.6 L 781.3 205.6 L 781.3 236.7" id="79,78" style=""></path><path d="M 740.6 174.4 L 767.3 174.4 L 767.3 205.6" id="80,79" style=""></path><path d="M 767.2 143.3 L 740.6 143.3 L 740.6 174.4" id="81,80" style=""></path><path d="M 720.3 112.1 L 767.2 112.1 L 767.2 143.3" id="82,81" style=""></path><path d="M 660.9 81.0 L 720.3 81.0 L 720.3 112.1" id="83,82" style=""></path><path d="M 738.9 49.8 L 660.9 49.8 L 660.9 81.0" id="94,83" style=""></path><path d="M 829.1 205.6 L 822.8 205.6 L 822.8 236.7" id="85,84" style=""></path><path d="M 838.4 174.4 L 829.1 174.4 L 829.1 205.6" id="87,85" style=""></path><path d="M 838.4 174.4 L 847.8 174.4 L 847.8 205.6" id="87,86" style=""></path><path d="M 852.9 143.3 L 838.4 143.3 L 838.4 174.4" id="91,87" style=""></path><path d="M 874.7 205.6 L 881.0 205.6 L 881.0 236.7" id="89,88" style=""></path><path d="M 867.5 174.4 L 874.7 174.4 L 874.7 205.6" id="90,89" style=""></path><path d="M 852.9 143.3 L 867.5 143.3 L 867.5 174.4" id="91,90" style=""></path><path d="M 831.7 112.1 L 852.9 112.1 L 852.9 143.3" id="92,91" style=""></path><path d="M 816.9 81.0 L 831.7 81.0 L 831.7 112.1" id="93,92" style=""></path><path d="M 738.9 49.8 L 816.9 49.8 L 816.9 81.0" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(494.878,330.167)"><circle r="3.5"></circle></g><g id="Node-1" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(503.181,330.167)"><circle r="3.5"></circle></g><g id="Node-2" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(511.484,330.167)"><circle r="3.5"></circle></g><g id="Node-3" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(519.787,330.167)"><circle r="3.5"></circle></g><g id="Node-4" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(528.09,330.167)"><circle r="3.5"></circle></g><g id="Node-5" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(536.393,330.167)"><circle r="3.5"></circle></g><g id="Node-6" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(544.696,330.167)"><circle r="3.5"></circle></g><g id="Node-7" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(552.999,330.167)"><circle r="3.5"></circle></g><g id="Node-8" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(561.303,330.167)"><circle r="3.5"></circle></g><g id="Node-9" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(569.606,330.167)"><circle r="3.5"></circle></g><g id="Node-10" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(577.909,330.167)"><circle r="3.5"></circle></g><g id="Node-11" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(586.212,330.167)"><circle r="3.5"></circle></g><g id="Node-12" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(594.515,330.167)"><circle r="3.5"></circle></g><g id="Node-13" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(602.818,330.167)"><circle r="3.5"></circle></g><g id="Node-14" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(611.121,330.167)"><circle r="3.5"></circle></g><g id="Node-15" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(619.424,330.167)"><circle r="3.5"></circle></g><g id="Node-16" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(627.727,330.167)"><circle r="3.5"></circle></g><g id="Node-17" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(636.03,330.167)"><circle r="3.5"></circle></g><g id="Node-18" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(644.333,330.167)"><circle r="3.5"></circle></g><g id="Node-19" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(652.636,330.167)"><circle r="3.5"></circle></g><g id="Node-20" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(660.939,330.167)"><circle r="3.5"></circle></g><g id="Node-21" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(669.242,330.167)"><circle r="3.5"></circle></g><g id="Node-22" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(677.545,330.167)"><circle r="3.5"></circle></g><g id="Node-23" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(685.848,330.167)"><circle r="3.5"></circle></g><g id="Node-24" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(694.152,330.167)"><circle r="3.5"></circle></g><g id="Node-25" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(702.455,330.167)"><circle r="3.5"></circle></g><g id="Node-26" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(710.758,330.167)"><circle r="3.5"></circle></g><g id="Node-27" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(719.061,330.167)"><circle r="3.5"></circle></g><g id="Node-28" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(727.364,330.167)"><circle r="3.5"></circle></g><g id="Node-29" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(735.667,330.167)"><circle r="3.5"></circle></g><g id="Node-30" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(743.97,330.167)"><circle r="3.5"></circle></g><g id="Node-31" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(752.273,330.167)"><circle r="3.5"></circle></g><g id="Node-32" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(760.576,330.167)"><circle r="3.5"></circle></g><g id="Node-33" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(768.879,330.167)"><circle r="3.5"></circle></g><g id="Node-34" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(777.182,330.167)"><circle r="3.5"></circle></g><g id="Node-35" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(785.485,330.167)"><circle r="3.5"></circle></g><g id="Node-36" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(793.788,330.167)"><circle r="3.5"></circle></g><g id="Node-37" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(802.091,330.167)"><circle r="3.5"></circle></g><g id="Node-38" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(810.394,330.167)"><circle r="3.5"></circle></g><g id="Node-39" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(818.697,330.167)"><circle r="3.5"></circle></g><g id="Node-40" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(827.001,330.167)"><circle r="3.5"></circle></g><g id="Node-41" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(835.304,330.167)"><circle r="3.5"></circle></g><g id="Node-42" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(843.607,330.167)"><circle r="3.5"></circle></g><g id="Node-43" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(851.91,330.167)"><circle r="3.5"></circle></g><g id="Node-44" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(860.213,330.167)"><circle r="3.5"></circle></g><g id="Node-45" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(868.516,330.167)"><circle r="3.5"></circle></g><g id="Node-46" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(876.819,330.167)"><circle r="3.5"></circle></g><g id="Node-47" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(885.122,330.167)"><circle r="3.5"></circle></g><g id="Node-48" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(499.03,236.722)"><circle r="3.5"></circle></g><g id="Node-49" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(523.939,299.019)"><circle r="3.5"></circle></g><g id="Node-50" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(530.166,267.87)"><circle r="3.5"></circle></g><g id="Node-51" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(520.825,236.722)"><circle r="3.5"></circle></g><g id="Node-52" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(509.927,205.574)"><circle r="3.5"></circle></g><g id="Node-53" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(527.312,174.426)"><circle r="3.5"></circle></g><g id="Node-54" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(565.454,267.87)"><circle r="3.5"></circle></g><g id="Node-55" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(559.227,236.722)"><circle r="3.5"></circle></g><g id="Node-56" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(568.568,205.574)"><circle r="3.5"></circle></g><g id="Node-57" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(590.363,236.722)"><circle r="3.5"></circle></g><g id="Node-58" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(615.272,267.87)"><circle r="3.5"></circle></g><g id="Node-59" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(609.045,236.722)"><circle r="3.5"></circle></g><g id="Node-60" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(599.704,205.574)"><circle r="3.5"></circle></g><g id="Node-61" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(584.136,174.426)"><circle r="3.5"></circle></g><g id="Node-62" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(555.724,143.278)"><circle r="3.5"></circle></g><g id="Node-63" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(631.879,205.574)"><circle r="3.5"></circle></g><g id="Node-64" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(638.106,174.426)"><circle r="3.5"></circle></g><g id="Node-65" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(656.788,174.426)"><circle r="3.5"></circle></g><g id="Node-66" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(647.447,143.278)"><circle r="3.5"></circle></g><g id="Node-67" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(601.585,112.13)"><circle r="3.5"></circle></g><g id="Node-68" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(673.394,143.278)"><circle r="3.5"></circle></g><g id="Node-69" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(690,267.87)"><circle r="3.5"></circle></g><g id="Node-70" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(706.606,267.87)"><circle r="3.5"></circle></g><g id="Node-71" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(698.303,236.722)"><circle r="3.5"></circle></g><g id="Node-72" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(723.212,267.87)"><circle r="3.5"></circle></g><g id="Node-73" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(729.44,236.722)"><circle r="3.5"></circle></g><g id="Node-74" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(713.871,205.574)"><circle r="3.5"></circle></g><g id="Node-75" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(756.424,299.019)"><circle r="3.5"></circle></g><g id="Node-76" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(762.652,267.87)"><circle r="3.5"></circle></g><g id="Node-77" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(753.311,236.722)"><circle r="3.5"></circle></g><g id="Node-78" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(781.334,236.722)"><circle r="3.5"></circle></g><g id="Node-79" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(767.322,205.574)"><circle r="3.5"></circle></g><g id="Node-80" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(740.597,174.426)"><circle r="3.5"></circle></g><g id="Node-81" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(767.193,143.278)"><circle r="3.5"></circle></g><g id="Node-82" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(720.293,112.13)"><circle r="3.5"></circle></g><g id="Node-83" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(660.939,80.9815)"><circle r="3.5"></circle></g><g id="Node-84" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(822.849,236.722)"><circle r="3.5"></circle></g><g id="Node-85" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(829.076,205.574)"><circle r="3.5"></circle></g><g id="Node-86" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(847.758,205.574)"><circle r="3.5"></circle></g><g id="Node-87" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(838.417,174.426)"><circle r="3.5"></circle></g><g id="Node-88" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(880.97,236.722)"><circle r="3.5"></circle></g><g id="Node-89" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(874.743,205.574)"><circle r="3.5"></circle></g><g id="Node-90" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(867.478,174.426)"><circle r="3.5"></circle></g><g id="Node-91" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(852.948,143.278)"><circle r="3.5"></circle></g><g id="Node-92" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(831.671,112.13)"><circle r="3.5"></circle></g><g id="Node-93" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(816.881,80.9815)"><circle r="3.5"></circle></g><g id="Node-94" style="fill:rgb(90.6%,54.1%,76.5%)" transform="translate(738.91,49.8333)"><circle r="3.5"></circle></g></g></g></g><g transform="translate(690.0,37.0)"><text x="-86.359" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Simulated regime: H1 / H2</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t2933919efc384e21b0aa3f4637b74493";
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
        })(modules["toyplot.coordinates.Axis"],"t68469e20d0d84bee81436e453c414628",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0517241379310343, "min": -0.05172413793103448}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2c506574c1684202afc66b37d249f21d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0517241379310343, "min": -0.05172413793103448}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The hidden-regime drawing represents simulated truth, not a second observed character. If both columns were treated as observed evidence, we would be answering a different and much easier question. We now retain only the observed character at the tips. Gray internal nodes mark states that must be reconstructed.


```python
observed = truth['habit'].iloc[:tree.ntips].copy()
tree.set_node_data('observed_habit', observed, inplace=True)
canvas, axes, mark = tree.draw(width=820, height=380, layout='d', tip_labels=False,
    node_sizes=8, node_mask=False,
    node_colors=[state_colors[state_labels.index(observed.loc[node.idx])]
                 if node.is_leaf() else '#dddddd' for node in tree],
    scale_bar=True, label='Input to fitting: observed character at tips only');
```


<div class="toyplot" id="t82a99e6eff7b47e199a6d2fee1100387" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="380.0px" viewBox="0 0 820.0 380.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2ec6c2cdef224ddd94c6d2b1b819c5cd"><g class="toyplot-coordinates-Cartesian" id="tbdb1a147a2f34e0cad712f2bfaa094f1"><clipPath id="t2a8ba5d118e24046a0f5a6e5026cbc7f"><rect x="34.9172366621067" y="50.0" width="720.0" height="280.0"></rect></clipPath><g clip-path="url(#t2a8ba5d118e24046a0f5a6e5026cbc7f)"></g><g class="toyplot-coordinates-Axis" id="tc42c33ff4ea84afeb7ada9e3dfca365e" transform="translate(34.9172366621067,330.0)rotate(-90.0)"><line x1="5.292096219931272" y1="0" x2="274.70790378006876" y2="0" style=""></line><g><line x1="5.292096219931272" y1="0" x2="5.292096219931272" y2="5.0" style=""></line><line x1="95.09736540664377" y1="0" x2="95.09736540664377" y2="5.0" style=""></line><line x1="184.90263459335628" y1="0" x2="184.90263459335628" y2="5.0" style=""></line><line x1="274.70790378006876" y1="0" x2="274.70790378006876" y2="5.0" style=""></line></g><g><g transform="translate(5.292096219931272,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(95.09736540664377,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(184.90263459335628,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(274.70790378006876,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t597549cab54d4e50b851d7182e5445b6"><clipPath id="tc136d9d5346e4ef7a89ec38c25b2a8af"><rect x="35.0" y="35.0" width="750.0" height="310.0"></rect></clipPath><g clip-path="url(#tc136d9d5346e4ef7a89ec38c25b2a8af)"><g class="toytree-mark-Toytree" id="t81ca8df21aef4de596d203f200a0cadd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 63.0 234.9 L 55.4 234.9 L 55.4 324.7" id="48,0" style=""></path><path d="M 63.0 234.9 L 70.5 234.9 L 70.5 324.7" id="48,1" style=""></path><path d="M 102.6 234.9 L 85.6 234.9 L 85.6 324.7" id="51,2" style=""></path><path d="M 108.2 294.8 L 100.7 294.8 L 100.7 324.7" id="49,3" style=""></path><path d="M 108.2 294.8 L 115.8 294.8 L 115.8 324.7" id="49,4" style=""></path><path d="M 119.5 264.8 L 130.9 264.8 L 130.9 324.7" id="50,5" style=""></path><path d="M 114.4 175.0 L 145.9 175.0 L 145.9 324.7" id="53,6" style=""></path><path d="M 172.4 234.9 L 161.0 234.9 L 161.0 324.7" id="55,7" style=""></path><path d="M 183.7 264.8 L 176.1 264.8 L 176.1 324.7" id="54,8" style=""></path><path d="M 183.7 264.8 L 191.2 264.8 L 191.2 324.7" id="54,9" style=""></path><path d="M 189.3 205.0 L 206.3 205.0 L 206.3 324.7" id="56,10" style=""></path><path d="M 228.9 234.9 L 221.4 234.9 L 221.4 324.7" id="57,11" style=""></path><path d="M 228.9 234.9 L 236.5 234.9 L 236.5 324.7" id="57,12" style=""></path><path d="M 262.9 234.9 L 251.6 234.9 L 251.6 324.7" id="59,13" style=""></path><path d="M 274.2 264.8 L 266.7 264.8 L 266.7 324.7" id="58,14" style=""></path><path d="M 274.2 264.8 L 281.7 264.8 L 281.7 324.7" id="58,15" style=""></path><path d="M 304.4 205.0 L 296.8 205.0 L 296.8 324.7" id="63,16" style=""></path><path d="M 304.4 205.0 L 311.9 205.0 L 311.9 324.7" id="63,17" style=""></path><path d="M 315.7 175.0 L 327.0 175.0 L 327.0 324.7" id="64,18" style=""></path><path d="M 349.6 175.0 L 342.1 175.0 L 342.1 324.7" id="65,19" style=""></path><path d="M 349.6 175.0 L 357.2 175.0 L 357.2 324.7" id="65,20" style=""></path><path d="M 379.8 145.1 L 372.3 145.1 L 372.3 324.7" id="68,21" style=""></path><path d="M 379.8 145.1 L 387.4 145.1 L 387.4 324.7" id="68,22" style=""></path><path d="M 410.0 264.8 L 402.5 264.8 L 402.5 324.7" id="69,23" style=""></path><path d="M 410.0 264.8 L 417.5 264.8 L 417.5 324.7" id="69,24" style=""></path><path d="M 440.2 264.8 L 432.6 264.8 L 432.6 324.7" id="70,25" style=""></path><path d="M 440.2 264.8 L 447.7 264.8 L 447.7 324.7" id="70,26" style=""></path><path d="M 470.4 264.8 L 462.8 264.8 L 462.8 324.7" id="72,27" style=""></path><path d="M 470.4 264.8 L 477.9 264.8 L 477.9 324.7" id="72,28" style=""></path><path d="M 481.7 234.9 L 493.0 234.9 L 493.0 324.7" id="73,29" style=""></path><path d="M 525.1 234.9 L 508.1 234.9 L 508.1 324.7" id="77,30" style=""></path><path d="M 530.7 294.8 L 523.2 294.8 L 523.2 324.7" id="75,31" style=""></path><path d="M 530.7 294.8 L 538.3 294.8 L 538.3 324.7" id="75,32" style=""></path><path d="M 542.0 264.8 L 553.3 264.8 L 553.3 324.7" id="76,33" style=""></path><path d="M 576.0 234.9 L 568.4 234.9 L 568.4 324.7" id="78,34" style=""></path><path d="M 576.0 234.9 L 583.5 234.9 L 583.5 324.7" id="78,35" style=""></path><path d="M 550.3 145.1 L 598.6 145.1 L 598.6 324.7" id="81,36" style=""></path><path d="M 640.6 85.2 L 613.7 85.2 L 613.7 324.7" id="93,37" style=""></path><path d="M 667.4 115.2 L 628.8 115.2 L 628.8 324.7" id="92,38" style=""></path><path d="M 651.4 234.9 L 643.9 234.9 L 643.9 324.7" id="84,39" style=""></path><path d="M 651.4 234.9 L 659.0 234.9 L 659.0 324.7" id="84,40" style=""></path><path d="M 662.7 205.0 L 674.1 205.0 L 674.1 324.7" id="85,41" style=""></path><path d="M 696.7 205.0 L 689.1 205.0 L 689.1 324.7" id="86,42" style=""></path><path d="M 696.7 205.0 L 704.2 205.0 L 704.2 324.7" id="86,43" style=""></path><path d="M 732.5 175.0 L 719.3 175.0 L 719.3 324.7" id="90,44" style=""></path><path d="M 745.7 205.0 L 734.4 205.0 L 734.4 324.7" id="89,45" style=""></path><path d="M 757.0 234.9 L 749.5 234.9 L 749.5 324.7" id="88,46" style=""></path><path d="M 757.0 234.9 L 764.6 234.9 L 764.6 324.7" id="88,47" style=""></path><path d="M 82.8 205.0 L 63.0 205.0 L 63.0 234.9" id="52,48" style=""></path><path d="M 119.5 264.8 L 108.2 264.8 L 108.2 294.8" id="50,49" style=""></path><path d="M 102.6 234.9 L 119.5 234.9 L 119.5 264.8" id="51,50" style=""></path><path d="M 82.8 205.0 L 102.6 205.0 L 102.6 234.9" id="52,51" style=""></path><path d="M 114.4 175.0 L 82.8 175.0 L 82.8 205.0" id="53,52" style=""></path><path d="M 166.0 145.1 L 114.4 145.1 L 114.4 175.0" id="62,53" style=""></path><path d="M 172.4 234.9 L 183.7 234.9 L 183.7 264.8" id="55,54" style=""></path><path d="M 189.3 205.0 L 172.4 205.0 L 172.4 234.9" id="56,55" style=""></path><path d="M 217.6 175.0 L 189.3 175.0 L 189.3 205.0" id="61,56" style=""></path><path d="M 245.9 205.0 L 228.9 205.0 L 228.9 234.9" id="60,57" style=""></path><path d="M 262.9 234.9 L 274.2 234.9 L 274.2 264.8" id="59,58" style=""></path><path d="M 245.9 205.0 L 262.9 205.0 L 262.9 234.9" id="60,59" style=""></path><path d="M 217.6 175.0 L 245.9 175.0 L 245.9 205.0" id="61,60" style=""></path><path d="M 166.0 145.1 L 217.6 145.1 L 217.6 175.0" id="62,61" style=""></path><path d="M 249.3 115.2 L 166.0 115.2 L 166.0 145.1" id="67,62" style=""></path><path d="M 315.7 175.0 L 304.4 175.0 L 304.4 205.0" id="64,63" style=""></path><path d="M 332.7 145.1 L 315.7 145.1 L 315.7 175.0" id="66,64" style=""></path><path d="M 332.7 145.1 L 349.6 145.1 L 349.6 175.0" id="66,65" style=""></path><path d="M 249.3 115.2 L 332.7 115.2 L 332.7 145.1" id="67,66" style=""></path><path d="M 357.2 85.2 L 249.3 85.2 L 249.3 115.2" id="83,67" style=""></path><path d="M 465.0 115.2 L 379.8 115.2 L 379.8 145.1" id="82,68" style=""></path><path d="M 425.1 234.9 L 410.0 234.9 L 410.0 264.8" id="71,69" style=""></path><path d="M 425.1 234.9 L 440.2 234.9 L 440.2 264.8" id="71,70" style=""></path><path d="M 453.4 205.0 L 425.1 205.0 L 425.1 234.9" id="74,71" style=""></path><path d="M 481.7 234.9 L 470.4 234.9 L 470.4 264.8" id="73,72" style=""></path><path d="M 453.4 205.0 L 481.7 205.0 L 481.7 234.9" id="74,73" style=""></path><path d="M 501.9 175.0 L 453.4 175.0 L 453.4 205.0" id="80,74" style=""></path><path d="M 542.0 264.8 L 530.7 264.8 L 530.7 294.8" id="76,75" style=""></path><path d="M 525.1 234.9 L 542.0 234.9 L 542.0 264.8" id="77,76" style=""></path><path d="M 550.5 205.0 L 525.1 205.0 L 525.1 234.9" id="79,77" style=""></path><path d="M 550.5 205.0 L 576.0 205.0 L 576.0 234.9" id="79,78" style=""></path><path d="M 501.9 175.0 L 550.5 175.0 L 550.5 205.0" id="80,79" style=""></path><path d="M 550.3 145.1 L 501.9 145.1 L 501.9 175.0" id="81,80" style=""></path><path d="M 465.0 115.2 L 550.3 115.2 L 550.3 145.1" id="82,81" style=""></path><path d="M 357.2 85.2 L 465.0 85.2 L 465.0 115.2" id="83,82" style=""></path><path d="M 498.9 55.3 L 357.2 55.3 L 357.2 85.2" id="94,83" style=""></path><path d="M 662.7 205.0 L 651.4 205.0 L 651.4 234.9" id="85,84" style=""></path><path d="M 679.7 175.0 L 662.7 175.0 L 662.7 205.0" id="87,85" style=""></path><path d="M 679.7 175.0 L 696.7 175.0 L 696.7 205.0" id="87,86" style=""></path><path d="M 706.1 145.1 L 679.7 145.1 L 679.7 175.0" id="91,87" style=""></path><path d="M 745.7 205.0 L 757.0 205.0 L 757.0 234.9" id="89,88" style=""></path><path d="M 732.5 175.0 L 745.7 175.0 L 745.7 205.0" id="90,89" style=""></path><path d="M 706.1 145.1 L 732.5 145.1 L 732.5 175.0" id="91,90" style=""></path><path d="M 667.4 115.2 L 706.1 115.2 L 706.1 145.1" id="92,91" style=""></path><path d="M 640.6 85.2 L 667.4 85.2 L 667.4 115.2" id="93,92" style=""></path><path d="M 498.9 55.3 L 640.6 55.3 L 640.6 85.2" id="94,93" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(55.4172,324.708)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(70.5059,324.708)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(85.5945,324.708)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(100.683,324.708)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(115.772,324.708)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(130.86,324.708)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(145.949,324.708)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(161.038,324.708)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(176.126,324.708)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(191.215,324.708)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(206.304,324.708)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(221.392,324.708)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(236.481,324.708)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(251.569,324.708)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(266.658,324.708)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(281.747,324.708)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(296.835,324.708)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(311.924,324.708)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(327.013,324.708)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(342.101,324.708)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(357.19,324.708)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(372.278,324.708)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(387.367,324.708)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(402.456,324.708)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.544,324.708)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(432.633,324.708)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(447.722,324.708)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(462.81,324.708)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(477.899,324.708)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(492.987,324.708)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(508.076,324.708)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(523.165,324.708)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(538.253,324.708)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(553.342,324.708)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(568.431,324.708)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(583.519,324.708)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(598.608,324.708)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(613.696,324.708)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(628.785,324.708)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(643.874,324.708)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(658.962,324.708)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(674.051,324.708)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(689.14,324.708)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(704.228,324.708)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(719.317,324.708)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(734.406,324.708)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(749.494,324.708)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(764.583,324.708)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(62.9616,234.903)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(108.227,294.773)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(119.544,264.838)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(102.569,234.903)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(82.7654,204.968)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(114.357,175.032)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(183.671,264.838)"><circle r="4.0"></circle></g><g id="Node-55" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(172.354,234.903)"><circle r="4.0"></circle></g><g id="Node-56" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(189.329,204.968)"><circle r="4.0"></circle></g><g id="Node-57" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(228.936,234.903)"><circle r="4.0"></circle></g><g id="Node-58" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(274.202,264.838)"><circle r="4.0"></circle></g><g id="Node-59" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(262.886,234.903)"><circle r="4.0"></circle></g><g id="Node-60" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(245.911,204.968)"><circle r="4.0"></circle></g><g id="Node-61" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(217.62,175.032)"><circle r="4.0"></circle></g><g id="Node-62" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(165.989,145.097)"><circle r="4.0"></circle></g><g id="Node-63" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(304.38,204.968)"><circle r="4.0"></circle></g><g id="Node-64" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(315.696,175.032)"><circle r="4.0"></circle></g><g id="Node-65" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(349.645,175.032)"><circle r="4.0"></circle></g><g id="Node-66" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(332.671,145.097)"><circle r="4.0"></circle></g><g id="Node-67" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(249.33,115.162)"><circle r="4.0"></circle></g><g id="Node-68" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(379.823,145.097)"><circle r="4.0"></circle></g><g id="Node-69" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(410,264.838)"><circle r="4.0"></circle></g><g id="Node-70" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(440.177,264.838)"><circle r="4.0"></circle></g><g id="Node-71" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(425.089,234.903)"><circle r="4.0"></circle></g><g id="Node-72" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(470.355,264.838)"><circle r="4.0"></circle></g><g id="Node-73" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(481.671,234.903)"><circle r="4.0"></circle></g><g id="Node-74" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(453.38,204.968)"><circle r="4.0"></circle></g><g id="Node-75" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(530.709,294.773)"><circle r="4.0"></circle></g><g id="Node-76" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(542.025,264.838)"><circle r="4.0"></circle></g><g id="Node-77" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(525.051,234.903)"><circle r="4.0"></circle></g><g id="Node-78" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(575.975,234.903)"><circle r="4.0"></circle></g><g id="Node-79" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(550.513,204.968)"><circle r="4.0"></circle></g><g id="Node-80" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(501.946,175.032)"><circle r="4.0"></circle></g><g id="Node-81" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(550.277,145.097)"><circle r="4.0"></circle></g><g id="Node-82" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(465.05,115.162)"><circle r="4.0"></circle></g><g id="Node-83" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(357.19,85.2272)"><circle r="4.0"></circle></g><g id="Node-84" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(651.418,234.903)"><circle r="4.0"></circle></g><g id="Node-85" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(662.735,204.968)"><circle r="4.0"></circle></g><g id="Node-86" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(696.684,204.968)"><circle r="4.0"></circle></g><g id="Node-87" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(679.709,175.032)"><circle r="4.0"></circle></g><g id="Node-88" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(757.038,234.903)"><circle r="4.0"></circle></g><g id="Node-89" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(745.722,204.968)"><circle r="4.0"></circle></g><g id="Node-90" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(732.519,175.032)"><circle r="4.0"></circle></g><g id="Node-91" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(706.114,145.097)"><circle r="4.0"></circle></g><g id="Node-92" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(667.45,115.162)"><circle r="4.0"></circle></g><g id="Node-93" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(640.573,85.2272)"><circle r="4.0"></circle></g><g id="Node-94" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(498.881,55.2921)"><circle r="4.0"></circle></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-154.805" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Input to fitting: observed character at tips only</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t2ec6c2cdef224ddd94c6d2b1b819c5cd";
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
        })(modules["toyplot.coordinates.Axis"],"tc42c33ff4ea84afeb7ada9e3dfca365e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.058928571428571, "min": -0.05892857142857143}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit the hidden model and inspect its diagnostics

The observed and hidden processes have separate constraints. `model='ER'` gives one observed transition rate per regime, while `hidden_model='SYM'` makes switching between the two regimes symmetric. This model has **three free rates**: two observed rates and one hidden switching rate. For K observed states, ER, SYM, and ARD contribute 1, K(K−1)/2, or K(K−1) parameters **per regime**, before fixed-rate constraints. Hidden switching contributes its own parameters and is shared across observed states.

`nhidden` controls the number of regimes, not the number of observed categories. More regimes quickly add weakly identified parameters. Start with a small hypothesis-driven candidate set. `nstarts` controls optimizer starts, `max_iter` limits each start, and `bounds_rates` can set positive direct-rate bounds in inverse branch-time units. By default the bounds scale inversely with mean positive branch duration. Boundary fits and disagreement between starts are useful warnings about what the data can identify.

Input Series align by exact node identity, independently of row order. Labels must be unique and unambiguous. Supply the full `state_labels` when some modeled states are absent; a Series taken directly from the simulator also carries this metadata. Missing observations are marginalized. Entered internal observed states are fixed constraints, while their hidden regimes remain unknown.


```python
fit = tree.pcm.fit_discrete_hidden_ctmc(
    observed, nstates=2, model='ER', nhidden=2, hidden_model='SYM',
    state_labels=state_labels, hidden_names=hidden_names,
    root_prior=root_prior, nstarts=10, seed=303)
pd.Series({
    'model': fit.model,
    'log likelihood': fit.log_likelihood,
    'free rates': fit.nparams,
    'converged': fit.converged,
    'boundary': fit.boundary,
    'optimizer message': fit.optimizer_message,
})
```




    model                                                    HRM2-ER/SYM
    log likelihood                                            -33.271065
    free rates                                                         3
    converged                                                       True
    boundary                                                       False
    optimizer message    CONVERGENCE: REL_REDUCTION_OF_F_<=_FACTR*EPSMCH
    dtype: object




```python
fit.optimizer_starts[['start', 'log_likelihood', 'converged', 'nit']]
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
      <th>start</th>
      <th>log_likelihood</th>
      <th>converged</th>
      <th>nit</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>15</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>-33.271083</td>
      <td>True</td>
      <td>1</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>5</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>9</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>12</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>6</td>
    </tr>
    <tr>
      <th>6</th>
      <td>6</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>14</td>
    </tr>
    <tr>
      <th>7</th>
      <td>7</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>11</td>
    </tr>
    <tr>
      <th>8</th>
      <td>8</td>
      <td>-33.964213</td>
      <td>True</td>
      <td>16</td>
    </tr>
    <tr>
      <th>9</th>
      <td>9</td>
      <td>-33.271065</td>
      <td>True</td>
      <td>15</td>
    </tr>
  </tbody>
</table>
</div>



Every start remains available, including unsuccessful starts. The returned fit retains the best likelihood even if that start did not converge; it does not conceal a better unfinished solution behind a lower-likelihood successful one. Inspect the message, boundary flag, and spread of likelihoods rather than treating a convergence flag as proof of a well-identified biological model.

### Interpret the fitted rate matrix

The compound ordering is **observed state first, then hidden regime**: absent/H1, absent/H2, present/H1, present/H2. Reading across a row of Q gives rates leaving that compound state. An absent/H1 lineage can switch to absent/H2 or change to present/H1. Its direct rate to present/H2 is zero because simultaneous observed and hidden changes are excluded. Reaching present/H2 over a finite branch is nevertheless possible through multiple events.

The two hidden labels are exchangeable. An estimated H1 is not guaranteed to correspond to the simulated H1, and a fitted regime should not be called fast or slow without inspecting its rates. The implementation retains the entered labels rather than matching them to simulation truth.


```python
compound_labels = [f'{state} / {hidden}' for state, hidden in fit.compound_states]
rate_table = pd.DataFrame(fit.qmatrix, index=compound_labels, columns=compound_labels)
rate_table.apply(lambda column: column.map('{:.3g}'.format))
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
      <th>absent / H1</th>
      <th>absent / H2</th>
      <th>present / H1</th>
      <th>present / H2</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>absent / H1</th>
      <td>-4.59e+03</td>
      <td>0.000195</td>
      <td>4.59e+03</td>
      <td>0</td>
    </tr>
    <tr>
      <th>absent / H2</th>
      <td>0.000195</td>
      <td>-10.6</td>
      <td>0</td>
      <td>10.6</td>
    </tr>
    <tr>
      <th>present / H1</th>
      <td>4.59e+03</td>
      <td>0</td>
      <td>-4.59e+03</td>
      <td>0.000195</td>
    </tr>
    <tr>
      <th>present / H2</th>
      <td>0</td>
      <td>10.6</td>
      <td>0.000195</td>
      <td>-10.6</td>
    </tr>
  </tbody>
</table>
</div>




```python
fitted_params = fit.simulation_params
pd.DataFrame({
    'observed change rate': fitted_params['observed_rates'][:, 0, 1],
    'hidden switching rate': [fitted_params['hidden_rates'][0, 1],
                              fitted_params['hidden_rates'][1, 0]],
}, index=hidden_names)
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
      <th>observed change rate</th>
      <th>hidden switching rate</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>H1</th>
      <td>4587.296877</td>
      <td>0.000195</td>
    </tr>
    <tr>
      <th>H2</th>
      <td>10.571244</td>
      <td>0.000195</td>
    </tr>
  </tbody>
</table>
</div>



For this binary ER model, the first column is the rate of changing the observed character in either direction within a regime. The second column describes switching away from the current regime. The total exit rate from a compound state is their sum, and its expected waiting time is the reciprocal of that sum. For characters with more states or ARD rates, inspect the whole row of Q because different destinations need not share a rate.

`fit.simulation_params` returns direct matrices in exactly the format used by the generator. This makes parametric simulation from a fitted model straightforward, but generating and fitting with the same code is not sufficient independent validation.

In this particular realization, the fitted observed rates rise into the thousands per time unit while the switching estimate is very small. These are **weakly identified estimates on a saturated likelihood surface**, not credible evidence for precisely that many historical changes. Once edges are long relative to waiting times, their endpoints lose information about the rate. `boundary=False` only says the estimate is away from the numerical search endpoints; it does not rule out saturation or a nearly flat likelihood. Scientific notation in the matrix distinguishes small positive switching rates from the structural zeros.

## Compare with an ordinary CTMC

We also fit an ER model with one observed transition rate throughout the tree. Both models use the same tips and the same observed root marginal: a uniform compound prior gives equal probability to absence and presence. AIC compares their observed-data likelihoods while accounting for their different parameter counts. It does not certify the historical accuracy of either reconstruction. A hidden-state model is not a regular nested comparison at all boundaries, so an ordinary chi-square likelihood-ratio test should not be assumed.


```python
ordinary = tree.pcm.fit_discrete_ctmc(
    observed, 2, model='ER', state_labels=state_labels, root_prior=[0.5, 0.5])
comparison = toytree.pcm.aic_table([ordinary, fit], nobs=tree.ntips)
comparison[['model', 'loglik', 'k', 'dAIC', 'weight_AIC', 'converged']]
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
      <td>-33.271065</td>
      <td>1</td>
      <td>0.0</td>
      <td>0.880797</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>HRM2-ER/SYM</td>
      <td>-33.271065</td>
      <td>3</td>
      <td>4.0</td>
      <td>0.119203</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



Here the two fitted models have essentially the same maximized likelihood, and the one-rate ER model receives greater AIC support. The reconstructed probabilities are correspondingly diffuse, as shown in the dedicated reconstruction tutorial. The simulation’s hidden root happened to be in the fast regime, and the observed tips contain little information for recovering the generating rate contrast.

The generating model is known in this demonstration, but model selection operates on one realized tip dataset. A homogeneous candidate can receive more support even when hidden heterogeneity generated the data. Conversely, a hidden model can fit random variation in homogeneous data. The study near the end of this page examines both cases instead of choosing a demonstration seed to guarantee recovery.

## Reconstruct from the fitted model

A saved fit can be reused without optimization. The [hidden-state reconstruction tutorial](pcm-asr-discrete-hidden.md) visualizes observed, hidden, and joint probabilities, explains hidden-label ambiguity, and compares estimated rates with a known-rate sensitivity example.


```python
reconstruction = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
    observed, nstates=2, model_fit=fit,
)
reconstruction["data"].tail()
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
      <th>habit_anc</th>
      <th>habit_anc_posterior</th>
      <th>habit_hidden_posterior</th>
      <th>habit_joint_posterior</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>90</th>
      <td>present</td>
      <td>(0.4999999999999981, 0.5000000000000017)</td>
      <td>(0.5000000000035899, 0.49999999999640987)</td>
      <td>(0.25000000000179495, 0.24999999999820316, 0.2...</td>
    </tr>
    <tr>
      <th>91</th>
      <td>present</td>
      <td>(0.4999999999999981, 0.5000000000000017)</td>
      <td>(0.5000000000035899, 0.49999999999640987)</td>
      <td>(0.25000000000179495, 0.24999999999820316, 0.2...</td>
    </tr>
    <tr>
      <th>92</th>
      <td>present</td>
      <td>(0.4999999999999981, 0.4999999999999999)</td>
      <td>(0.5000000000035899, 0.4999999999964081)</td>
      <td>(0.25000000000179495, 0.24999999999820316, 0.2...</td>
    </tr>
    <tr>
      <th>93</th>
      <td>present</td>
      <td>(0.4999999999999981, 0.5000000000000017)</td>
      <td>(0.5000000000035935, 0.4999999999964063)</td>
      <td>(0.25000000000179673, 0.24999999999820138, 0.2...</td>
    </tr>
    <tr>
      <th>94</th>
      <td>present</td>
      <td>(0.4999999999999981, 0.4999999999999999)</td>
      <td>(0.5000000000035935, 0.49999999999640454)</td>
      <td>(0.25000000000179673, 0.24999999999820138, 0.2...</td>
    </tr>
  </tbody>
</table>
</div>



### One hidden regime recovers the homogeneous model

With `nhidden=1` there is no regime switching. Using the ordinary fitted Q and the same observed root prior should give the same likelihood. This reduction is a useful consistency check and one of the independent test cases, rather than a reason to prefer the longer API for ordinary CTMC work.


```python
one_regime = tree.pcm.fit_discrete_hidden_ctmc(
    observed, 2, model='ER', nhidden=1,
    fixed_rates=ordinary.qmatrix, root_prior=ordinary.root_prior,
    state_labels=state_labels)
pd.Series({
    'ordinary log likelihood': ordinary.log_likelihood,
    'one-regime log likelihood': one_regime.log_likelihood,
    'difference': one_regime.log_likelihood - ordinary.log_likelihood,
})
```




    ordinary log likelihood     -33.271065
    one-regime log likelihood   -33.271065
    difference                    0.000000
    dtype: float64



## Validation and comparison with R

**Exact numerical checks.** Tests enumerate complete compound-state assignments on small binary, multifurcating, and zero-edge trees, comparing likelihoods and node probabilities. Additional checks verify one-regime reduction to ER/SYM/ARD, identical observed rates across regimes, label permutations, branch-unit rescaling, fixed/internal/missing evidence, and simulator frequencies against independent transition matrices. A 1,600-tip star checks a likelihood below ordinary floating-point probability range and normalized posteriors. Exact impossible transitions remain zero.

**Matched R comparisons.** Stored corHMM 2.8 fixtures cover 36 fixed-parameter cases: two or three observed states, ER/SYM/ARD observed constraints, uniform or nonuniform joint root priors, and balanced, asymmetric/non-ultrametric, and multifurcating trees. Likelihoods and every internal compound-state probability agree within numerical tolerance after mapping corHMM’s hidden-major ordering to ToyTree’s observed-major ordering. This establishes agreement for those quantities and conventions, not parity between optimizers, better accuracy, or faster fitting. corHMM 2.8 raises a matrix-dimension error for the root-only star reconstruction used during fixture development; the matched multifurcating fixtures therefore have more than one internal node, while independent star tests remain included.

**Optimized objectives are a separate comparison.** Six additional four-tip examples fit the binary ER model with two hidden regimes in both implementations, using ten starts, the same data, uniform or nonuniform joint root priors, and rate bounds $10^{-5}$ to $10$ per branch-time unit. The best log likelihoods agree within $2\times10^{-14}$, and exhaustive enumeration verifies both returned solutions. However, all six fits put the two observed-change rates at the upper bound, making them identical across hidden regimes. In the asymmetric/uniform-root example, corHMM returns a hidden switching rate near 0.00037 and ToyTree returns 3.84 with the same likelihood. The hidden rate is then unidentified: matching objectives is not evidence of matching, uniquely resolved parameters. These deliberately small cases are an optimizer diagnostic, not a statistical recovery or fair timing benchmark. corHMM 2.8 does not retain each restart's convergence status in its returned object, so the [saved comparison](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-hidden-r-optimized.json) leaves that status unknown.

**Recovery and calibration.** The reproducible study uses an independent exponential-waiting-time generator, not the public simulator or fitter’s matrix builder. It compares absent, weak, strong, and misspecified hidden heterogeneity across tree shapes and time units. Saved tasks retain convergence, boundaries, optimizer-start disagreement, rate recovery, and ancestral probabilities. Scoring compares hidden and homogeneous reconstructions using misclassification, Brier score, log loss, and probability calibration by node depth. Multiple nodes from a tree are correlated; pooled node summaries are descriptive rather than independent-binomial confidence statements.

The [confirmation study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-hidden-confirmation.json) completed all **256 binary-character datasets at 64 tips**, with 64 datasets per scenario. There were no task errors; 254 selected fits converged and two unconverged fits remain in the summaries. Each scenario includes balanced, asymmetric, star and non-ultrametric trees with rescaled branch units.

| Generating scenario | Hidden fits converged | Hidden Brier score | ER Brier score | Classification error: hidden / ER |
| --- | --- | --- | --- | --- |
| Homogeneous | 63/64 | 0.0389 | 0.0389 | 2.57% / 2.37% |
| Weak | 64/64 | 0.0637 | 0.0640 | 3.91% / 3.95% |
| Strong | 63/64 | 0.1855 | 0.1967 | 14.37% / 13.88% |
| Misspecified | 64/64 | 0.2047 | 0.1979 | 12.53% / 10.79% |

Lower Brier scores and lower classification error are preferable, but they assess different aspects of a reconstruction. Under strong heterogeneity the hidden model improved pooled Brier score and log loss while slightly increasing classification error. There was no consistent advantage across all settings. Rates had large upper tails, including under homogeneous generation, despite high convergence. The stored report includes bias, RMSE, medians, boundary frequencies, start disagreement, calibration bins and node-depth summaries; these results do not establish calibrated rate uncertainty or a universal benefit from hidden states.

The confirmation study used the numerical implementation at commit `7095951`. A subsequent safeguard excludes nonfinite optimizer scores when choosing among starts. An [audit of all 2,560 saved starts](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-hidden-selection-audit.json) found every score finite and verified that the safeguard changes none of the selected fits. Dedicated regression tests exercise the NaN/infinite-start cases, and the quick study is rerun on the safeguarded implementation.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) contains reproduction commands, generation scripts, stored R fixtures and numerical-source provenance. Fitting and scoring are separate stages; scoring reuses saved fits. These teaching plots are not a substitute for the study.

## References

- Beaulieu, J. M., O’Meara, B. C., & Donoghue, M. J. (2013). [Identifying hidden rate changes in the evolution of a binary morphological character](https://doi.org/10.1093/sysbio/syt034). *Systematic Biology*, 62, 725–737. Hidden-rate models of character evolution.
- Boyko, J. D., & Beaulieu, J. M. (2021). [Generalized hidden Markov models for phylogenetic comparative datasets](https://doi.org/10.1111/2041-210X.13534). *Methods in Ecology and Evolution*, 12, 468–478. Generalized hidden-state models, inference and ancestral reconstruction.
- [corHMM package reference](https://cran.r-project.org/web/packages/corHMM/corHMM.pdf). Documentation of the independent R implementation used for fixed-parameter fixtures; root treatment and state ordering must be matched.
