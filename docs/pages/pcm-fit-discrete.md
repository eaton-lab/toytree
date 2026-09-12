<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit discrete traits with a CTMC model (ML)

This example fits a discrete-state continuous-time Markov model on a phylogeny
and estimates transition rates by maximum likelihood. We observe a character
at the tips—such as a developmental state, a habitat category, or the presence
of a structure—and ask which model of change could have produced its
distribution across related species.

The tree matters because observations from close relatives are not independent
replicates of evolution. A cluster of species in state A may descend from one
ancestor in that state. CTMC likelihood calculations sum over the possible
unobserved ancestral states and changes along the branches instead of counting
every tip as an independent transition.

We will first simulate a **three-state character under equal rates**, visualize
it on a birth–death tree, and compare ER, SYM, and ARD. We will then examine the
fitted parameters—not just the winning model—and work through an irreversible
example motivated by Dollo's law. Smaller examples explain root priors, fixed
rates, missing observations, and fossil constraints.

For more about generating characters, see [simulate traits](pcm-simulate-traits.md).
For marginal ancestral probabilities and their visualization, see
[ancestral state reconstruction](pcm-ancestral-state-reconstruction.md).

## Rate models: what is allowed to differ?

A CTMC is described by a rate matrix $Q$. Entry $q_{ij}$ is the instantaneous
rate of moving **from row state i to column state j**. It has units of inverse
branch time. The diagonal is defined by $q_{ii}=-\sum_{j\ne i}q_{ij}$, so rows
sum to zero. A negative diagonal is not a negative transition rate: its
magnitude is the total rate of leaving that state.

| Model | Constraint | Free rates for three states | When to consider it |
| --- | --- | --- | --- |
| ER: equal rates | One rate shared by all off-diagonal transitions | 1 | A simple baseline when data are limited or there is no reason to distinguish transitions |
| SYM: symmetric rates | $q_{ij}=q_{ji}$, but state pairs may differ | 3 | Some state pairs may exchange more readily, without assuming a preferred direction |
| ARD: all rates different | Every directed transition may differ | 6 | Directional hypotheses or sufficiently informative data that can support more parameters |

These are nested constraints on the same character and tree. ARD can improve
the likelihood by using more parameters, but that alone does not make it the
most useful explanation. With only two states, ER and SYM are the same rate
model; using three states makes their differences visible here.

The likelihood calculation uses the pruning framework of [Felsenstein (1981)](#references), with discrete-character modeling background in [Lewis (2001) and Pagel (1999)](#references). We fit a character on a supplied tree; no variable-character ascertainment correction is implied.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
from IPython.display import display

np.set_printoptions(precision=4, suppress=True)
```

## Main demonstration: simulate example data under ER

The trait "X" is simulated with three states evolving under equal transition
rates. We use a birth–death tree and store the observations as a named feature.
Here branch lengths are in **millions of years (Myr)** and
the crown age is 3 Myr, so a rate of 0.8 means 0.8 transitions *to each other
state* per Myr while a lineage occupies its current state.

There are two possible destinations from every state. The total exit rate is
therefore 1.6 per Myr, and the expected number of events along a 3-Myr path is
4.8 under this ER model. This is different from the probability that a tip has
a different state than the root: several changes can return a lineage to its
starting state.


```python
# Simulate a birth–death tree with branch lengths measured in Myr.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=50,
    birth_rate=1.0,
    death_rate=0.1,
    crown_age=3.0,
    seed=12345,
)

# Store the observed tip character as a feature named X.
states = ["A", "B", "C"]
tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ER",
    state_names=states,
    rate_scalar=0.8,
    name="X",
    inplace=True,
    tips_only=True,
    seed=123,
)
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
      <td>r8</td>
      <td>A</td>
    </tr>
    <tr>
      <th>1</th>
      <td>r15</td>
      <td>C</td>
    </tr>
    <tr>
      <th>2</th>
      <td>r10</td>
      <td>A</td>
    </tr>
    <tr>
      <th>3</th>
      <td>r30</td>
      <td>A</td>
    </tr>
    <tr>
      <th>4</th>
      <td>r0</td>
      <td>A</td>
    </tr>
    <tr>
      <th>5</th>
      <td>r37</td>
      <td>A</td>
    </tr>
    <tr>
      <th>6</th>
      <td>r44</td>
      <td>B</td>
    </tr>
    <tr>
      <th>7</th>
      <td>r38</td>
      <td>C</td>
    </tr>
    <tr>
      <th>8</th>
      <td>r41</td>
      <td>C</td>
    </tr>
    <tr>
      <th>9</th>
      <td>r31</td>
      <td>A</td>
    </tr>
  </tbody>
</table>
</div>



### Visualize traits before fitting

Take a moment to look for runs of closely related tips sharing a state and for
changes between neighboring tips. Both contribute information, but the plot
does not reveal the number or direction of historical transitions. Only tips
are colored: the internal states have deliberately been left unobserved.


```python
# Keep a fixed palette so that A, B, and C mean the same colors in every figure.
state_colors = {"A": "#66c2a5", "B": "#fc8d62", "C": "#8da0cb"}
node_colors = [state_colors.get(node.X, "#dddddd") for node in tree]

canvas, axes, mark = tree.draw(
    width=850,
    height=430,
    layout="d",
    node_sizes=9,
    node_colors=node_colors,
    node_mask=(True, False, False),
    tip_labels=False,
    scale_bar=True,
    label="Observed X: A = green, B = orange, C = blue; time in Myr",
)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="tac869e2c034b4e1f895229d8b9c066e2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="430.0px" viewBox="0 0 850.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8de77a912322471799c61abd8821fd9a"><g class="toyplot-coordinates-Cartesian" id="t7c46ec3dd16f4214a99f6532979cf775"><clipPath id="t220597a52fc24964b818525e8ef35474"><rect x="34.90551181102363" y="50.0" width="750.0" height="330.0"></rect></clipPath><g clip-path="url(#t220597a52fc24964b818525e8ef35474)"></g><g class="toyplot-coordinates-Axis" id="ta546cbac59c843eea86d95e0a275f0f3" transform="translate(34.90551181102363,380.0)rotate(-90.0)"><line x1="5.789473684210526" y1="0" x2="324.2105263157895" y2="0" style=""></line><g><line x1="5.789473684210526" y1="0" x2="5.789473684210526" y2="5.0" style=""></line><line x1="111.92982456140348" y1="0" x2="111.92982456140348" y2="5.0" style=""></line><line x1="218.0701754385965" y1="0" x2="218.0701754385965" y2="5.0" style=""></line><line x1="324.2105263157895" y1="0" x2="324.2105263157895" y2="5.0" style=""></line></g><g><g transform="translate(5.789473684210526,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(111.92982456140348,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(218.0701754385965,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(324.2105263157895,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t32e47db82286409c952660ed62f98d19"><clipPath id="tdbd6fdc8176645b9894b9e025989859d"><rect x="35.0" y="35.0" width="780.0" height="360.0"></rect></clipPath><g clip-path="url(#tdbd6fdc8176645b9894b9e025989859d)"><g class="toytree-mark-Toytree" id="t0b5f99f098dc4ac8a44d25a679cfad19"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 83.9 220.5 L 55.9 220.5 L 55.9 374.2" id="56,0" style=""></path><path d="M 78.5 334.7 L 71.0 334.7 L 71.0 374.2" id="50,1" style=""></path><path d="M 78.5 334.7 L 86.0 334.7 L 86.0 374.2" id="50,2" style=""></path><path d="M 112.4 333.8 L 101.1 333.8 L 101.1 374.2" id="52,3" style=""></path><path d="M 123.7 352.7 L 116.2 352.7 L 116.2 374.2" id="51,4" style=""></path><path d="M 123.7 352.7 L 131.2 352.7 L 131.2 374.2" id="51,5" style=""></path><path d="M 129.3 295.6 L 146.3 295.6 L 146.3 374.2" id="53,6" style=""></path><path d="M 145.4 264.1 L 161.4 264.1 L 161.4 374.2" id="54,7" style=""></path><path d="M 130.2 162.2 L 176.4 162.2 L 176.4 374.2" id="57,8" style=""></path><path d="M 199.0 344.3 L 191.5 344.3 L 191.5 374.2" id="58,9" style=""></path><path d="M 199.0 344.3 L 206.6 344.3 L 206.6 374.2" id="58,10" style=""></path><path d="M 229.2 306.1 L 221.6 306.1 L 221.6 374.2" id="60,11" style=""></path><path d="M 229.2 306.1 L 236.7 306.1 L 236.7 374.2" id="60,12" style=""></path><path d="M 259.3 364.6 L 251.8 364.6 L 251.8 374.2" id="61,13" style=""></path><path d="M 259.3 364.6 L 266.8 364.6 L 266.8 374.2" id="61,14" style=""></path><path d="M 289.4 356.8 L 281.9 356.8 L 281.9 374.2" id="63,15" style=""></path><path d="M 289.4 356.8 L 296.9 356.8 L 296.9 374.2" id="63,16" style=""></path><path d="M 319.5 365.7 L 312.0 365.7 L 312.0 374.2" id="65,17" style=""></path><path d="M 319.5 365.7 L 327.1 365.7 L 327.1 374.2" id="65,18" style=""></path><path d="M 330.8 353.6 L 342.1 353.6 L 342.1 374.2" id="66,19" style=""></path><path d="M 364.7 345.7 L 357.2 345.7 L 357.2 374.2" id="68,20" style=""></path><path d="M 364.7 345.7 L 372.3 345.7 L 372.3 374.2" id="68,21" style=""></path><path d="M 376.0 192.7 L 387.3 192.7 L 387.3 374.2" id="69,22" style=""></path><path d="M 389.2 173.7 L 402.4 173.7 L 402.4 374.2" id="70,23" style=""></path><path d="M 425.0 364.1 L 417.5 364.1 L 417.5 374.2" id="71,24" style=""></path><path d="M 425.0 364.1 L 432.5 364.1 L 432.5 374.2" id="71,25" style=""></path><path d="M 455.1 344.5 L 447.6 344.5 L 447.6 374.2" id="72,26" style=""></path><path d="M 455.1 344.5 L 462.7 344.5 L 462.7 374.2" id="72,27" style=""></path><path d="M 485.3 360.4 L 477.7 360.4 L 477.7 374.2" id="74,28" style=""></path><path d="M 485.3 360.4 L 492.8 360.4 L 492.8 374.2" id="74,29" style=""></path><path d="M 515.4 343.2 L 507.9 343.2 L 507.9 374.2" id="76,30" style=""></path><path d="M 515.4 343.2 L 522.9 343.2 L 522.9 374.2" id="76,31" style=""></path><path d="M 545.5 349.4 L 538.0 349.4 L 538.0 374.2" id="78,32" style=""></path><path d="M 545.5 349.4 L 553.1 349.4 L 553.1 374.2" id="78,33" style=""></path><path d="M 575.7 348.4 L 568.1 348.4 L 568.1 374.2" id="82,34" style=""></path><path d="M 575.7 348.4 L 583.2 348.4 L 583.2 374.2" id="82,35" style=""></path><path d="M 586.9 266.3 L 598.2 266.3 L 598.2 374.2" id="83,36" style=""></path><path d="M 630.3 316.0 L 613.3 316.0 L 613.3 374.2" id="87,37" style=""></path><path d="M 635.9 342.2 L 628.4 342.2 L 628.4 374.2" id="85,38" style=""></path><path d="M 635.9 342.2 L 643.4 342.2 L 643.4 374.2" id="85,39" style=""></path><path d="M 647.2 336.1 L 658.5 336.1 L 658.5 374.2" id="86,40" style=""></path><path d="M 686.8 265.7 L 673.6 265.7 L 673.6 374.2" id="90,41" style=""></path><path d="M 699.9 311.8 L 688.6 311.8 L 688.6 374.2" id="89,42" style=""></path><path d="M 711.2 332.7 L 703.7 332.7 L 703.7 374.2" id="88,43" style=""></path><path d="M 711.2 332.7 L 718.8 332.7 L 718.8 374.2" id="88,44" style=""></path><path d="M 741.4 324.6 L 733.8 324.6 L 733.8 374.2" id="91,45" style=""></path><path d="M 741.4 324.6 L 748.9 324.6 L 748.9 374.2" id="91,46" style=""></path><path d="M 739.0 256.7 L 764.0 256.7 L 764.0 374.2" id="93,47" style=""></path><path d="M 786.6 332.7 L 779.0 332.7 L 779.0 374.2" id="94,48" style=""></path><path d="M 786.6 332.7 L 794.1 332.7 L 794.1 374.2" id="94,49" style=""></path><path d="M 111.9 244.8 L 78.5 244.8 L 78.5 334.7" id="55,50" style=""></path><path d="M 112.4 333.8 L 123.7 333.8 L 123.7 352.7" id="52,51" style=""></path><path d="M 129.3 295.6 L 112.4 295.6 L 112.4 333.8" id="53,52" style=""></path><path d="M 145.4 264.1 L 129.3 264.1 L 129.3 295.6" id="54,53" style=""></path><path d="M 111.9 244.8 L 145.4 244.8 L 145.4 264.1" id="55,54" style=""></path><path d="M 83.9 220.5 L 111.9 220.5 L 111.9 244.8" id="56,55" style=""></path><path d="M 130.2 162.2 L 83.9 162.2 L 83.9 220.5" id="57,56" style=""></path><path d="M 164.6 130.6 L 130.2 130.6 L 130.2 162.2" id="59,57" style=""></path><path d="M 164.6 130.6 L 199.0 130.6 L 199.0 344.3" id="59,58" style=""></path><path d="M 376.8 55.8 L 164.6 55.8 L 164.6 130.6" id="98,59" style=""></path><path d="M 244.2 283.7 L 229.2 283.7 L 229.2 306.1" id="62,60" style=""></path><path d="M 244.2 283.7 L 259.3 283.7 L 259.3 364.6" id="62,61" style=""></path><path d="M 266.8 282.9 L 244.2 282.9 L 244.2 283.7" id="64,62" style=""></path><path d="M 266.8 282.9 L 289.4 282.9 L 289.4 356.8" id="64,63" style=""></path><path d="M 298.8 247.9 L 266.8 247.9 L 266.8 282.9" id="67,64" style=""></path><path d="M 330.8 353.6 L 319.5 353.6 L 319.5 365.7" id="66,65" style=""></path><path d="M 298.8 247.9 L 330.8 247.9 L 330.8 353.6" id="67,66" style=""></path><path d="M 376.0 139.6 L 298.8 139.6 L 298.8 247.9" id="81,67" style=""></path><path d="M 376.0 192.7 L 364.7 192.7 L 364.7 345.7" id="69,68" style=""></path><path d="M 389.2 173.7 L 376.0 173.7 L 376.0 192.7" id="70,69" style=""></path><path d="M 453.2 141.9 L 389.2 141.9 L 389.2 173.7" id="80,70" style=""></path><path d="M 440.1 334.0 L 425.0 334.0 L 425.0 364.1" id="73,71" style=""></path><path d="M 440.1 334.0 L 455.1 334.0 L 455.1 344.5" id="73,72" style=""></path><path d="M 462.7 330.3 L 440.1 330.3 L 440.1 334.0" id="75,73" style=""></path><path d="M 462.7 330.3 L 485.3 330.3 L 485.3 360.4" id="75,74" style=""></path><path d="M 489.0 314.2 L 462.7 314.2 L 462.7 330.3" id="77,75" style=""></path><path d="M 489.0 314.2 L 515.4 314.2 L 515.4 343.2" id="77,76" style=""></path><path d="M 517.3 283.6 L 489.0 283.6 L 489.0 314.2" id="79,77" style=""></path><path d="M 517.3 283.6 L 545.5 283.6 L 545.5 349.4" id="79,78" style=""></path><path d="M 453.2 141.9 L 517.3 141.9 L 517.3 283.6" id="80,79" style=""></path><path d="M 376.0 139.6 L 453.2 139.6 L 453.2 141.9" id="81,80" style=""></path><path d="M 481.5 134.5 L 376.0 134.5 L 376.0 139.6" id="84,81" style=""></path><path d="M 586.9 266.3 L 575.7 266.3 L 575.7 348.4" id="83,82" style=""></path><path d="M 481.5 134.5 L 586.9 134.5 L 586.9 266.3" id="84,83" style=""></path><path d="M 589.0 123.7 L 481.5 123.7 L 481.5 134.5" id="97,84" style=""></path><path d="M 647.2 336.1 L 635.9 336.1 L 635.9 342.2" id="86,85" style=""></path><path d="M 630.3 316.0 L 647.2 316.0 L 647.2 336.1" id="87,86" style=""></path><path d="M 696.5 189.4 L 630.3 189.4 L 630.3 316.0" id="96,87" style=""></path><path d="M 699.9 311.8 L 711.2 311.8 L 711.2 332.7" id="89,88" style=""></path><path d="M 686.8 265.7 L 699.9 265.7 L 699.9 311.8" id="90,89" style=""></path><path d="M 714.1 263.1 L 686.8 263.1 L 686.8 265.7" id="92,90" style=""></path><path d="M 714.1 263.1 L 741.4 263.1 L 741.4 324.6" id="92,91" style=""></path><path d="M 739.0 256.7 L 714.1 256.7 L 714.1 263.1" id="93,92" style=""></path><path d="M 762.8 212.3 L 739.0 212.3 L 739.0 256.7" id="95,93" style=""></path><path d="M 762.8 212.3 L 786.6 212.3 L 786.6 332.7" id="95,94" style=""></path><path d="M 696.5 189.4 L 762.8 189.4 L 762.8 212.3" id="96,95" style=""></path><path d="M 589.0 123.7 L 696.5 123.7 L 696.5 189.4" id="97,96" style=""></path><path d="M 376.8 55.8 L 589.0 55.8 L 589.0 123.7" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(55.9055,374.211)"><circle r="4.5"></circle></g><g id="Node-1" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(70.9706,374.211)"><circle r="4.5"></circle></g><g id="Node-2" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(86.0357,374.211)"><circle r="4.5"></circle></g><g id="Node-3" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(101.101,374.211)"><circle r="4.5"></circle></g><g id="Node-4" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(116.166,374.211)"><circle r="4.5"></circle></g><g id="Node-5" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(131.231,374.211)"><circle r="4.5"></circle></g><g id="Node-6" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(146.296,374.211)"><circle r="4.5"></circle></g><g id="Node-7" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(161.361,374.211)"><circle r="4.5"></circle></g><g id="Node-8" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(176.426,374.211)"><circle r="4.5"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(191.491,374.211)"><circle r="4.5"></circle></g><g id="Node-10" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(206.556,374.211)"><circle r="4.5"></circle></g><g id="Node-11" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(221.621,374.211)"><circle r="4.5"></circle></g><g id="Node-12" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(236.686,374.211)"><circle r="4.5"></circle></g><g id="Node-13" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(251.752,374.211)"><circle r="4.5"></circle></g><g id="Node-14" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(266.817,374.211)"><circle r="4.5"></circle></g><g id="Node-15" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(281.882,374.211)"><circle r="4.5"></circle></g><g id="Node-16" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(296.947,374.211)"><circle r="4.5"></circle></g><g id="Node-17" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(312.012,374.211)"><circle r="4.5"></circle></g><g id="Node-18" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(327.077,374.211)"><circle r="4.5"></circle></g><g id="Node-19" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(342.142,374.211)"><circle r="4.5"></circle></g><g id="Node-20" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(357.207,374.211)"><circle r="4.5"></circle></g><g id="Node-21" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(372.272,374.211)"><circle r="4.5"></circle></g><g id="Node-22" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(387.337,374.211)"><circle r="4.5"></circle></g><g id="Node-23" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(402.402,374.211)"><circle r="4.5"></circle></g><g id="Node-24" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(417.467,374.211)"><circle r="4.5"></circle></g><g id="Node-25" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(432.533,374.211)"><circle r="4.5"></circle></g><g id="Node-26" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(447.598,374.211)"><circle r="4.5"></circle></g><g id="Node-27" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(462.663,374.211)"><circle r="4.5"></circle></g><g id="Node-28" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(477.728,374.211)"><circle r="4.5"></circle></g><g id="Node-29" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(492.793,374.211)"><circle r="4.5"></circle></g><g id="Node-30" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(507.858,374.211)"><circle r="4.5"></circle></g><g id="Node-31" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(522.923,374.211)"><circle r="4.5"></circle></g><g id="Node-32" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(537.988,374.211)"><circle r="4.5"></circle></g><g id="Node-33" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(553.053,374.211)"><circle r="4.5"></circle></g><g id="Node-34" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(568.118,374.211)"><circle r="4.5"></circle></g><g id="Node-35" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(583.183,374.211)"><circle r="4.5"></circle></g><g id="Node-36" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(598.248,374.211)"><circle r="4.5"></circle></g><g id="Node-37" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(613.314,374.211)"><circle r="4.5"></circle></g><g id="Node-38" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(628.379,374.211)"><circle r="4.5"></circle></g><g id="Node-39" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(643.444,374.211)"><circle r="4.5"></circle></g><g id="Node-40" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(658.509,374.211)"><circle r="4.5"></circle></g><g id="Node-41" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(673.574,374.211)"><circle r="4.5"></circle></g><g id="Node-42" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(688.639,374.211)"><circle r="4.5"></circle></g><g id="Node-43" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(703.704,374.211)"><circle r="4.5"></circle></g><g id="Node-44" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(718.769,374.211)"><circle r="4.5"></circle></g><g id="Node-45" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(733.834,374.211)"><circle r="4.5"></circle></g><g id="Node-46" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(748.899,374.211)"><circle r="4.5"></circle></g><g id="Node-47" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(763.964,374.211)"><circle r="4.5"></circle></g><g id="Node-48" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(779.029,374.211)"><circle r="4.5"></circle></g><g id="Node-49" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(794.094,374.211)"><circle r="4.5"></circle></g></g></g></g><g transform="translate(425.0,42.0)"><text x="-188.09" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed X: A = green, B = orange, C = blue; time in Myr</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8de77a912322471799c61abd8821fd9a";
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
        })(modules["toyplot.coordinates.Axis"],"ta546cbac59c843eea86d95e0a275f0f3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0545454545454547, "min": -0.05454545454545455}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Input expectations

Data can be a `pandas.Series` indexed by tip names or node indices, or a string
feature name if values are stored on the tree. Labels identify the observations;
reordering a Series does not change the fit. Duplicate or ambiguous identities
are rejected. A missing value (`np.nan`) contributes no state restriction at
that node and is marginalized in the likelihood.

`state_names` fixes the ordering of Q rows, Q columns, and root probabilities.
We pass it explicitly below so that interpretation does not depend on an
implicit label ordering. The tree must have finite, nonnegative branch lengths.
A zero-length branch allows no state change.

### Fit ER, SYM, and ARD

Each call fits the same observations with different equality constraints on
Q. The fitted object includes the log likelihood, the number of free rate
parameters, the Q matrix, and optimization diagnostics. Here we let each model
use its default root prior, derived from its stationary distribution. A later
example instead specifies the same known root state for every candidate.


```python
# Keep each result so that we can inspect it after comparing the models.
fits = {}
for model in ["ER", "SYM", "ARD"]:
    fits[model] = tree.pcm.fit_discrete_ctmc(
        data="X",
        nstates=3,
        model=model,
        state_names=states,
    )

fits["ER"]
```




    PCMDiscreteCTMCFitResult(
      model=ER, nstates=3, nparams=1
      log_likelihood=-50.4717
      state_frequencies=[0.3333, 0.3333, 0.3333]
      root_prior=[0.3333, 0.3333, 0.3333]
      relative_rates=<array 3x3>
      qmatrix=<array 3x3>
      fixed_rates=<array 3x3>
    )



### AIC model selection

We can compare candidate models using an information criterion. AIC balances
fit against complexity: `AIC = 2*k - 2*loglik`, where `k` counts estimated
parameters. Smaller values are preferred. AICc adds a correction that matters
when the number of observations is small relative to the number of parameters.

The weights summarize relative support **among these candidates**, not the
probability that a model is biologically true. Even though we generated this
character under ER, sampling variation can favor a more complex model in one
realization. Inspect the differences and weights rather than treating the
first row as a definitive discovery. We use AIC below and show AICc alongside
it. Undefined AICc values are flagged when `n <= k + 1`.


```python
comparison = toytree.pcm.aic_table(
    list(fits.values()),
    nobs=tree.ntips,
    rank_by="AIC",
)
comparison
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
      <td>ER</td>
      <td>-50.471669</td>
      <td>1</td>
      <td>102.943338</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>103.026671</td>
      <td>0.000000</td>
      <td>0.839717</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.872482</td>
      <td>1.000000</td>
      <td>0.839717</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>-50.223444</td>
      <td>3</td>
      <td>106.446888</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>106.968627</td>
      <td>3.503550</td>
      <td>0.145662</td>
      <td>5.764827</td>
      <td>3.941956</td>
      <td>0.121555</td>
      <td>7.177693</td>
      <td>0.145662</td>
      <td>5.764827</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-49.522300</td>
      <td>6</td>
      <td>111.044601</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>112.998089</td>
      <td>8.101263</td>
      <td>0.014621</td>
      <td>57.433710</td>
      <td>9.971418</td>
      <td>0.005963</td>
      <td>146.307261</td>
      <td>0.014621</td>
      <td>57.433710</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>




```python
best_name = comparison.iloc[0]["model"]
best_fit = fits[best_name]
print(f"The smallest AIC in this realization belongs to {best_name}.")

# A model comparison should always be read alongside numerical diagnostics.
pd.DataFrame(
    {
        name: {
            "free rates": fit.nparams,
            "converged": fit.converged,
            "at search boundary": fit.boundary,
            "optimizer iterations": fit.optimizer_nit,
            "message": fit.optimizer_message,
        }
        for name, fit in fits.items()
    }
).T
```

    The smallest AIC in this realization belongs to ER.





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
      <th>free rates</th>
      <th>converged</th>
      <th>at search boundary</th>
      <th>optimizer iterations</th>
      <th>message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>ER</th>
      <td>1</td>
      <td>True</td>
      <td>False</td>
      <td>4</td>
      <td>CONVERGENCE: NORM OF PROJECTED GRADIENT &lt;= PGTOL</td>
    </tr>
    <tr>
      <th>SYM</th>
      <td>3</td>
      <td>True</td>
      <td>False</td>
      <td>8</td>
      <td>CONVERGENCE: RELATIVE REDUCTION OF F &lt;= FACTR*...</td>
    </tr>
    <tr>
      <th>ARD</th>
      <td>6</td>
      <td>True</td>
      <td>False</td>
      <td>42</td>
      <td>CONVERGENCE: RELATIVE REDUCTION OF F &lt;= FACTR*...</td>
    </tr>
  </tbody>
</table>
</div>



## Interpret the fitted parameters

A model name describes constraints, not the magnitude of evolutionary change.
Display Q to see the estimated rates. In ER, every off-diagonal entry is the
same fitted value. In SYM, compare mirrored entries across the diagonal. In
ARD, compare both directions for each pair.

The field `relative_rates` retains its historical name, but the public fitter
uses **direct rates in branch-time units**. Do not divide the fitted matrix by
its largest entry or assume its average rate is one when interpreting time.
The diagonal entries in `qmatrix` complete the CTMC generator.


```python
# Compare the fitted rate to the known generating rate of 0.8 per destination/Myr.
pd.DataFrame(
    {
        "ER": [fits["ER"].qmatrix[i, j] for i in range(3) for j in range(3) if i != j],
        "SYM": [fits["SYM"].qmatrix[i, j] for i in range(3) for j in range(3) if i != j],
        "ARD": [fits["ARD"].qmatrix[i, j] for i in range(3) for j in range(3) if i != j],
        "generating rate": 0.8,
    },
    index=[f"{states[i]} → {states[j]}" for i in range(3) for j in range(3) if i != j],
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
      <th>ER</th>
      <th>SYM</th>
      <th>ARD</th>
      <th>generating rate</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A → B</th>
      <td>0.575352</td>
      <td>0.919227</td>
      <td>1.116169</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>A → C</th>
      <td>0.575352</td>
      <td>0.474186</td>
      <td>0.203730</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>B → A</th>
      <td>0.575352</td>
      <td>0.919227</td>
      <td>0.477496</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>B → C</th>
      <td>0.575352</td>
      <td>0.523052</td>
      <td>1.119934</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>C → A</th>
      <td>0.575352</td>
      <td>0.474186</td>
      <td>0.949911</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>C → B</th>
      <td>0.575352</td>
      <td>0.523052</td>
      <td>0.000001</td>
      <td>0.8</td>
    </tr>
  </tbody>
</table>
</div>




```python
Q = pd.DataFrame(
    best_fit.qmatrix,
    index=best_fit.state_labels,
    columns=best_fit.state_labels,
)
Q.index.name = "from state"
Q.columns.name = "to state"
Q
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
      <th>to state</th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>from state</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>-1.150705</td>
      <td>0.575352</td>
      <td>0.575352</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.575352</td>
      <td>-1.150705</td>
      <td>0.575352</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.575352</td>
      <td>0.575352</td>
      <td>-1.150705</td>
    </tr>
  </tbody>
</table>
</div>



### Waiting times and probabilities are different quantities

While a lineage occupies state i, its time until the next change is exponential
with mean $1/(-q_{ii})$. Conditional on a change occurring, the probability of
choosing destination j is $q_{ij}/(-q_{ii})$. A rate of zero forbids that direct
transition; an exit rate of zero makes the state absorbing.

For a finite branch of duration t, use the matrix exponential
$P(t)=\exp(Qt)$. This sums over paths with zero, one, or several changes. A
probability matrix has nonnegative entries and rows summing to one, whereas Q
has negative diagonals and rows summing to zero. Confusing Q with P(t) can lead
to interpreting a rate greater than one as an impossible probability.


```python
exit_rates = -np.diag(best_fit.qmatrix)
pd.DataFrame(
    {
        "exit rate per Myr": exit_rates,
        "mean waiting time (Myr)": 1.0 / exit_rates,
    },
    index=states,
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
      <th>exit rate per Myr</th>
      <th>mean waiting time (Myr)</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>1.150705</td>
      <td>0.869033</td>
    </tr>
    <tr>
      <th>B</th>
      <td>1.150705</td>
      <td>0.869033</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1.150705</td>
      <td>0.869033</td>
    </tr>
  </tbody>
</table>
</div>




```python
from scipy.linalg import expm

# Transition probabilities over half a million years.
branch_duration = 0.5
transition_probabilities = expm(best_fit.qmatrix * branch_duration)
pd.DataFrame(transition_probabilities, index=states, columns=states)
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
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>0.614588</td>
      <td>0.192706</td>
      <td>0.192706</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.192706</td>
      <td>0.614588</td>
      <td>0.192706</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.192706</td>
      <td>0.192706</td>
      <td>0.614588</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Visualize how the destination distribution changes with branch duration,
# starting in A. These are endpoint probabilities, not counts of transitions.
times = np.linspace(0.0, 3.0, 100)
probabilities_from_A = np.array([expm(best_fit.qmatrix * time)[0] for time in times])
canvas = toyplot.Canvas(width=720, height=340)
axes = canvas.cartesian(
    xlabel="Branch duration (Myr)",
    ylabel="P(destination | start in A)",
    ymin=0,
    ymax=1,
    label="Green: A; orange: B; blue: C",
)
for column, state in enumerate(states):
    axes.plot(times, probabilities_from_A[:, column], color=state_colors[state])
display(canvas, include=["text/html"])
```


<div class="toyplot" id="tb24bc2fca2764a08b31a2e8306626a1b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="340.0px" viewBox="0 0 720.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t56677a95b5cd4573ad5d8deeff81ff53"><g class="toyplot-coordinates-Cartesian" id="t8678b24cb6bf41a5aefc7f6fb27ba826"><clipPath id="tf720f62706244e5ebd3b3408bcacf7e5"><rect x="40.0" y="40.0" width="640.0" height="260.0"></rect></clipPath><g clip-path="url(#tf720f62706244e5ebd3b3408bcacf7e5)"><g class="toyplot-mark-Plot" style="fill:none" id="t21800307e5864833adc38f3c3926ae9d"><g class="toyplot-Series"><path d="M 50.0 50.0 L 56.26262626262626 58.15366546609294 L 62.525252525252526 65.89181680385488 L 68.78787878787878 73.23562878327863 L 75.05050505050505 80.20519709941422 L 81.31313131313132 86.81959336246949 L 87.57575757575758 93.09691728559272 L 93.83838383838383 99.05434621314441 L 100.1010101010101 104.70818212498804 L 106.36363636363635 110.07389624542327 L 112.62626262626263 115.16617137882895 L 118.88888888888889 119.99894208786532 L 125.15151515151516 124.5854328241778 L 131.4141414141414 128.93819411594518 L 137.67676767676767 133.06913691129483 L 143.93939393939394 136.9895651715642 L 150.2020202020202 140.7102068035957 L 156.46464646464648 144.24124301570973 L 162.72727272727272 147.59233617768479 L 168.98989898989902 150.772656260982 L 175.25252525252526 153.79090593156477 L 181.5151515151515 156.65534436397832 L 187.77777777777777 159.3738098418536 L 194.04040404040404 161.95374120668066 L 200.3030303030303 164.40219821354347 L 206.56565656565658 166.72588084951838 L 212.8282828282828 168.93114766759885 L 219.09090909090912 171.0240331863161 L 225.35353535353534 173.01026440266813 L 231.61616161616163 174.8952764635423 L 237.87878787878788 176.6842275385171 L 244.14141414141415 178.3820129347383 L 250.40404040404042 179.99327849249698 L 256.66666666666663 181.522433298162 L 262.92929292929296 182.97366174925656 L 269.19191919191917 184.3509350046943 L 275.45454545454544 185.65802185150545 L 281.7171717171717 186.89849901779158 L 287.97979797979804 188.07576096012622 L 294.24242424242425 189.1930291521873 L 300.5050505050505 190.25336090003614 L 306.76767676767673 191.25965770816603 L 313.03030303030306 192.214673219214 L 319.2929292929293 193.12102074906196 L 325.55555555555554 193.98118043794483 L 331.8181818181818 194.79750603713677 L 338.0808080808081 195.57223134978352 L 344.34343434343435 196.3074763435088 L 350.6060606060606 197.0052529515187 L 356.86868686868684 197.66747057807999 L 363.13131313131316 198.29594132343678 L 369.3939393939394 198.89238494246314 L 375.6565656565656 199.45843355062115 L 381.9191919191919 199.99563609010124 L 388.18181818181824 200.50546256836606 L 394.44444444444446 200.9893080806962 L 400.70707070707067 201.4484966277464 L 406.969696969697 201.88428473855583 L 413.23232323232327 202.29786490893002 L 419.4949494949495 202.6903688646002 L 425.75757575757575 203.06287065809133 L 432.0202020202021 203.41638960777206 L 438.28282828282835 203.75189308713033 L 444.54545454545456 204.07029917190476 L 450.80808080808083 204.37247915231907 L 457.07070707070704 204.65925991729048 L 463.3333333333333 204.93142621713895 L 469.59595959595964 205.18972281098678 L 475.85858585858585 205.43485650472658 L 482.12121212121207 205.66749808513381 L 488.3838383838384 205.8882841554152 L 494.6464646464646 206.09781887721738 L 500.9090909090908 206.29667562386263 L 507.1717171717172 206.4853985493342 L 513.4343434343434 206.6645040773052 L 519.6969696969697 206.83448231428724 L 525.9595959595961 206.99579839076395 L 532.2222222222222 207.14889373397887 L 538.4848484848485 207.29418727586418 L 544.7474747474747 207.4320765994048 L 551.010101010101 207.56293902659863 L 557.2727272727274 207.68713265095852 L 563.5353535353535 207.80499731740568 L 569.7979797979798 207.9168555522247 L 576.0606060606061 208.0230134456291 L 582.3232323232323 208.1237614893498 L 588.5858585858585 208.21937537154002 L 594.8484848484848 208.31011673117217 L 601.1111111111111 208.39623387398947 L 607.3737373737375 208.47796245197287 L 613.6363636363636 208.55552610818194 L 619.89898989899 208.6291370887343 L 626.1616161616163 208.69899682359892 L 632.4242424242424 208.76529647779077 L 638.6868686868687 208.8282174744777 L 644.9494949494949 208.88793199142845 L 651.2121212121212 208.9446034321624 L 657.4747474747475 208.99838687308875 L 663.7373737373737 209.0494294878592 L 670.0 209.09787095009625" style="stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tc188cc055b1e4f77862d7baebc83c160"><g class="toyplot-Series"><path d="M 50.0 290.0 L 56.26262626262626 285.92316726695356 L 62.525252525252526 282.0540915980726 L 68.78787878787878 278.38218560836066 L 75.05050505050505 274.89740145029293 L 81.31313131313132 271.59020331876525 L 87.57575757575758 268.45154135720367 L 93.83838383838383 265.4728268934278 L 100.1010101010101 262.64590893750596 L 106.36363636363635 259.96305187728836 L 112.62626262626263 257.4169143105855 L 118.88888888888889 255.00052895606734 L 125.15151515151516 252.7072835879111 L 131.4141414141414 250.5309029420274 L 137.67676767676767 248.46543154435258 L 143.93939393939394 246.50521741421792 L 150.2020202020202 244.64489659820217 L 156.46464646464648 242.87937849214515 L 162.72727272727272 241.20383191115764 L 168.98989898989902 239.61367186950903 L 175.25252525252526 238.10454703421763 L 181.5151515151515 236.6723278180108 L 187.77777777777777 235.3130950790732 L 194.04040404040404 234.02312939665964 L 200.3030303030303 232.79890089322828 L 206.56565656565658 231.6370595752408 L 212.8282828282828 230.5344261662006 L 219.09090909090912 229.48798340684192 L 225.35353535353534 228.49486779866592 L 231.61616161616163 227.55236176822888 L 237.87878787878788 226.65788623074147 L 244.14141414141415 225.80899353263084 L 250.40404040404042 225.00336075375145 L 256.66666666666663 224.238783350919 L 262.92929292929296 223.51316912537172 L 269.19191919191917 222.82453249765288 L 275.45454545454544 222.17098907424727 L 281.7171717171717 221.55075049110422 L 287.97979797979804 220.96211951993692 L 294.24242424242425 220.40348542390635 L 300.5050505050505 219.87331954998194 L 306.76767676767673 219.37017114591703 L 313.03030303030306 218.892663390393 L 319.2929292929293 218.439489625469 L 325.55555555555554 218.00940978102753 L 331.8181818181818 217.60124698143164 L 338.0808080808081 217.21388432510824 L 344.34343434343435 216.8462618282456 L 350.6060606060606 216.49737352424063 L 356.86868686868684 216.16626471095998 L 363.13131313131316 215.85202933828162 L 369.3939393939394 215.55380752876846 L 375.6565656565656 215.2707832246895 L 381.9191919191919 215.00218195494938 L 388.18181818181824 214.74726871581697 L 394.44444444444446 214.5053459596519 L 400.70707070707067 214.27575168612682 L 406.969696969697 214.0578576307221 L 413.23232323232327 213.85106754553505 L 419.4949494949495 213.6548155676999 L 425.75757575757575 213.4685646709543 L 432.0202020202021 213.29180519611393 L 438.28282828282835 213.1240534564348 L 444.54545454545456 212.96485041404765 L 450.80808080808083 212.8137604238405 L 457.07070707070704 212.67037004135472 L 463.3333333333333 212.5342868914305 L 469.59595959595964 212.40513859450664 L 475.85858585858585 212.2825717476367 L 482.12121212121207 212.1662509574331 L 488.3838383838384 212.0558579222925 L 494.6464646464646 211.95109056139137 L 500.9090909090908 211.85166218806864 L 507.1717171717172 211.75730072533295 L 513.4343434343434 211.66774796134746 L 519.6969696969697 211.58275884285638 L 525.9595959595961 211.50210080461798 L 532.2222222222222 211.42555313301057 L 538.4848484848485 211.35290636206787 L 544.7474747474747 211.28396170029757 L 551.010101010101 211.2185304867007 L 557.2727272727274 211.15643367452074 L 563.5353535353535 211.09750134129723 L 569.7979797979798 211.04157222388767 L 576.0606060606061 210.98849327718543 L 582.3232323232323 210.93811925532523 L 588.5858585858585 210.89031231423 L 594.8484848484848 210.8449416344139 L 601.1111111111111 210.80188306300522 L 607.3737373737375 210.7610187740135 L 613.6363636363636 210.7222369459091 L 619.89898989899 210.68543145563282 L 626.1616161616163 210.65050158820048 L 632.4242424242424 210.61735176110457 L 638.6868686868687 210.58589126276112 L 644.9494949494949 210.55603400428578 L 651.2121212121212 210.52769828391877 L 657.4747474747475 210.50080656345563 L 663.7373737373737 210.47528525607035 L 670.0 210.45106452495185" style="stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="teadb4a0acd1744d8926a0a0d4338cf23"><g class="toyplot-Series"><path d="M 50.0 290.0 L 56.26262626262626 285.92316726695356 L 62.525252525252526 282.05409159807255 L 68.78787878787878 278.38218560836066 L 75.05050505050505 274.89740145029293 L 81.31313131313132 271.59020331876525 L 87.57575757575758 268.45154135720367 L 93.83838383838383 265.4728268934278 L 100.1010101010101 262.64590893750596 L 106.36363636363635 259.96305187728836 L 112.62626262626263 257.4169143105855 L 118.88888888888889 255.00052895606734 L 125.15151515151516 252.7072835879111 L 131.4141414141414 250.5309029420274 L 137.67676767676767 248.46543154435258 L 143.93939393939394 246.50521741421792 L 150.2020202020202 244.64489659820217 L 156.46464646464648 242.87937849214515 L 162.72727272727272 241.20383191115764 L 168.98989898989902 239.61367186950903 L 175.25252525252526 238.1045470342176 L 181.5151515151515 236.67232781801084 L 187.77777777777777 235.31309507907318 L 194.04040404040404 234.02312939665967 L 200.3030303030303 232.79890089322825 L 206.56565656565658 231.6370595752408 L 212.8282828282828 230.5344261662006 L 219.09090909090912 229.4879834068419 L 225.35353535353534 228.49486779866592 L 231.61616161616163 227.55236176822885 L 237.87878787878788 226.65788623074147 L 244.14141414141415 225.80899353263084 L 250.40404040404042 225.00336075375145 L 256.66666666666663 224.238783350919 L 262.92929292929296 223.51316912537175 L 269.19191919191917 222.82453249765285 L 275.45454545454544 222.17098907424727 L 281.7171717171717 221.55075049110422 L 287.97979797979804 220.96211951993695 L 294.24242424242425 220.40348542390635 L 300.5050505050505 219.87331954998194 L 306.76767676767673 219.37017114591703 L 313.03030303030306 218.892663390393 L 319.2929292929293 218.43948962546904 L 325.55555555555554 218.00940978102759 L 331.8181818181818 217.60124698143164 L 338.0808080808081 217.21388432510827 L 344.34343434343435 216.8462618282456 L 350.6060606060606 216.49737352424063 L 356.86868686868684 216.16626471096 L 363.13131313131316 215.85202933828162 L 369.3939393939394 215.5538075287684 L 375.6565656565656 215.27078322468944 L 381.9191919191919 215.00218195494938 L 388.18181818181824 214.747268715817 L 394.44444444444446 214.5053459596519 L 400.70707070707067 214.27575168612685 L 406.969696969697 214.05785763072208 L 413.23232323232327 213.85106754553505 L 419.4949494949495 213.6548155676999 L 425.75757575757575 213.4685646709544 L 432.0202020202021 213.29180519611396 L 438.28282828282835 213.12405345643486 L 444.54545454545456 212.96485041404762 L 450.80808080808083 212.81376042384045 L 457.07070707070704 212.67037004135477 L 463.3333333333333 212.5342868914305 L 469.59595959595964 212.40513859450655 L 475.85858585858585 212.2825717476367 L 482.12121212121207 212.16625095743314 L 488.3838383838384 212.05585792229243 L 494.6464646464646 211.95109056139128 L 500.9090909090908 211.85166218806873 L 507.1717171717172 211.75730072533293 L 513.4343434343434 211.66774796134743 L 519.6969696969697 211.58275884285635 L 525.9595959595961 211.50210080461798 L 532.2222222222222 211.42555313301057 L 538.4848484848485 211.35290636206787 L 544.7474747474747 211.28396170029757 L 551.010101010101 211.2185304867007 L 557.2727272727274 211.15643367452083 L 563.5353535353535 211.0975013412972 L 569.7979797979798 211.04157222388767 L 576.0606060606061 210.98849327718543 L 582.3232323232323 210.93811925532515 L 588.5858585858585 210.89031231422996 L 594.8484848484848 210.8449416344139 L 601.1111111111111 210.80188306300528 L 607.3737373737375 210.7610187740136 L 613.6363636363636 210.72223694590906 L 619.89898989899 210.68543145563277 L 626.1616161616163 210.65050158820054 L 632.4242424242424 210.61735176110454 L 638.6868686868687 210.58589126276118 L 644.9494949494949 210.55603400428583 L 651.2121212121212 210.52769828391877 L 657.4747474747475 210.50080656345565 L 663.7373737373737 210.47528525607035 L 670.0 210.45106452495185" style="stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="td9ce4c9a5af746538aa2a8fd2bb3dfb7" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(620.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(206.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(413.3333333333333,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(620.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(310.0,22)"><text x="-62.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch duration (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t084e14b8ed3543b0a05ba912f275be13" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="np.float64(240.0)" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(120.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(240.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(120.0,-22)"><text x="-71.022" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">P(destination | start in A)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(360.0,42.0)"><text x="-94.507" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Green: A; orange: B; blue: C</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tb24bc2fca2764a08b31a2e8306626a1b";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t56677a95b5cd4573ad5d8deeff81ff53";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t21800307e5864833adc38f3c3926ae9d","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [1.0, 0.9660263938912794, 0.9337840966506047, 0.9031848800696723, 0.8741450120857741, 0.8465850276563771, 0.8204295113100303, 0.795606890778565, 0.7720492411458831, 0.7496920989774031, 0.7284742859215461, 0.7083377413005612, 0.6892273632325925, 0.6710908578502285, 0.6538785962029382, 0.6375434784518158, 0.6220408049850179, 0.6073281541012094, 0.5933652659263134, 0.5801139322459085, 0.5675378919518135, 0.555602731816757, 0.54427579232561, 0.5335260783054971, 0.5233241741102355, 0.5136421631270067, 0.5044535513850048, 0.4957331950570162, 0.48745723165554955, 0.4796030147352405, 0.4721490519228455, 0.4650749461052571, 0.4583613396145958, 0.4519898612576583, 0.44594307604476424, 0.44020443748044047, 0.43475824228539395, 0.4295895874258684, 0.4246843293328074, 0.4200290451992196, 0.41561099624984943, 0.41141809288264153, 0.40743886158660825, 0.4036624135455752, 0.40007841484189643, 0.3966770581785968, 0.39344903604256876, 0.39038551523538, 0.3874781127020054, 0.3847188725913334, 0.38210024448568003, 0.379615062739737, 0.37725652687241185, 0.37501818295791156, 0.3728939059651414, 0.37087788299709923, 0.3689645973843899, 0.3671488135893507, 0.36542556287945827, 0.36379012973083247, 0.3622380389246195, 0.3607650433009497, 0.35936711213695693, 0.3580404201170634, 0.3567813368653372, 0.3555864170112897, 0.35445239076192103, 0.3533761549542218, 0.35235476456363923, 0.3513854246452758, 0.35046548268577005, 0.3495924213449275, 0.3487638515672391, 0.3479775060444409, 0.3472312330112284, 0.3465229903571365, 0.34585084003848354, 0.34521294277508807, 0.34460755301723267, 0.3440330141691465, 0.3434877540558391, 0.3429702806210062, 0.34247917784414306, 0.3420131018657305, 0.3415707773098788, 0.34115099379437586, 0.3407526026185832, 0.34037451362011595, 0.3400156921917105, 0.3396751564501131, 0.33935197454924193, 0.3390452621302738, 0.33875417990167106, 0.33847793134253845, 0.33821576052300967, 0.3379669500357147, 0.3377308190326566, 0.3375067213621302, 0.3372940438005867, 0.33709220437459886]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc188cc055b1e4f77862d7baebc83c160","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.0, 0.016986803054360265, 0.03310795167469765, 0.04840755996516382, 0.06292749395711297, 0.07670748617181147, 0.08978524434498483, 0.1021965546107175, 0.11397537942705849, 0.12515395051129843, 0.13576285703922694, 0.1458311293497194, 0.15538631838370381, 0.16445457107488573, 0.1730607018985309, 0.1812282607740921, 0.1889795975074911, 0.19633592294939528, 0.20331736703684322, 0.20994303387704571, 0.21623105402409318, 0.2221986340916215, 0.22786210383719496, 0.23323696084725148, 0.2383379129448822, 0.24317891843649667, 0.24777322430749754, 0.25213340247149196, 0.25627138417222534, 0.26019849263237976, 0.26392547403857725, 0.2674625269473715, 0.27081933019270216, 0.27400506937117086, 0.2770284619776179, 0.2798977812597797, 0.282620878857303, 0.2852052062870658, 0.28765783533359623, 0.28998547740039027, 0.29219450187507523, 0.29429095355867907, 0.29628056920669593, 0.29816879322721246, 0.2999607925790519, 0.3016614709107015, 0.3032754819787157, 0.30480724238231005, 0.3062609436489973, 0.30764056370433346, 0.3089498777571599, 0.3101924686301315, 0.31137173656379386, 0.3124909085210442, 0.3135530470174292, 0.31456105850145044, 0.3155177013078049, 0.3164255932053245, 0.31728721856027065, 0.3181049351345837, 0.3188809805376904, 0.31961747834952525, 0.3203164439315216, 0.32097978994146814, 0.3216093315673312, 0.32220679149435544, 0.3227738046190396, 0.3233119225228891, 0.3238226177181805, 0.32430728767736205, 0.3247672586571146, 0.325203789327536, 0.32561807421638067, 0.3260112469777794, 0.32638438349438553, 0.3267385048214318, 0.3270745799807584, 0.32739352861245596, 0.3276962234913838, 0.3279834929154267, 0.32825612297208034, 0.32851485968949684, 0.3287604110779282, 0.3289934490671346, 0.3292146113450607, 0.3294245031028116, 0.32962369869070846, 0.329812743189942, 0.32999215390414494, 0.33016242177494365, 0.33032401272537887, 0.33047736893486324, 0.3306229100491646, 0.33076103432873094, 0.33089211973849525, 0.33101652498214257, 0.3311345904836717, 0.33124663931893483, 0.3313529780997069, 0.3314538978127006]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"teadb4a0acd1744d8926a0a0d4338cf23","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.0, 0.016986803054360265, 0.033107951674697655, 0.04840755996516381, 0.06292749395711299, 0.07670748617181145, 0.08978524434498483, 0.1021965546107175, 0.11397537942705849, 0.12515395051129846, 0.135762857039227, 0.14583112934971942, 0.1553863183837038, 0.16445457107488576, 0.1730607018985309, 0.1812282607740921, 0.1889795975074911, 0.1963359229493953, 0.20331736703684325, 0.20994303387704574, 0.2162310540240932, 0.22219863409162147, 0.22786210383719502, 0.23323696084725146, 0.23833791294488227, 0.2431789184364966, 0.24777322430749754, 0.252133402471492, 0.2562713841722253, 0.2601984926323798, 0.26392547403857725, 0.2674625269473715, 0.27081933019270216, 0.27400506937117086, 0.2770284619776178, 0.27989778125977977, 0.282620878857303, 0.2852052062870658, 0.2876578353335962, 0.2899854774003903, 0.29219450187507523, 0.2942909535586791, 0.29628056920669593, 0.29816879322721235, 0.2999607925790518, 0.30166147091070156, 0.3032754819787156, 0.30480724238231, 0.30626094364899736, 0.3076405637043334, 0.3089498777571599, 0.31019246863013156, 0.3113717365637941, 0.3124909085210442, 0.31355304701742914, 0.31456105850145044, 0.3155177013078048, 0.31642559320532454, 0.31728721856027065, 0.31810493513458377, 0.31888098053769004, 0.3196174783495252, 0.32031644393152137, 0.32097978994146825, 0.3216093315673314, 0.3222067914943552, 0.3227738046190396, 0.32331192252288926, 0.3238226177181804, 0.3243072876773621, 0.32476725865711487, 0.32520378932753624, 0.3256180742163804, 0.3260112469777795, 0.3263843834943857, 0.32673850482143185, 0.3270745799807584, 0.32739352861245596, 0.3276962234913839, 0.32798349291542683, 0.32825612297208034, 0.32851485968949673, 0.3287604110779283, 0.3289934490671347, 0.3292146113450607, 0.3294245031028119, 0.3296236986907084, 0.329812743189942, 0.3299921539041447, 0.33016242177494337, 0.3303240127253789, 0.33047736893486346, 0.3306229100491645, 0.33076103432873105, 0.33089211973849514, 0.33101652498214246, 0.33113459048367183, 0.3312466393189349, 0.3313529780997069, 0.3314538978127006]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td9ce4c9a5af746538aa2a8fd2bb3dfb7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 620.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t084e14b8ed3543b0a05ba912f275be13",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Derived stationary frequencies and the root prior

State frequencies are not fitted separately. They are the stationary
distribution implied by Q, satisfying $\pi Q=0$. An asymmetric ARD model can
therefore have nonuniform stationary frequencies. These frequencies describe
the long-time behavior of the fitted process, not simply the fractions of tips
we happened to observe in each state.

The optional `root_prior` controls the state distribution at the root for the
likelihood calculation. It is separate from the Q parameterization and does
not directly set stationary frequencies. Changing it can nevertheless change
the fitted rates because it changes the likelihood. By default, the unique
stationary distribution is used when one exists; reducible ARD models need
an explicit root prior when Q does not select a unique one.


```python
pd.DataFrame(
    {
        "stationary frequencies": best_fit.state_frequencies,
        "root prior used in fit": best_fit.root_prior,
        "observed tip fractions": tree.get_tip_data("X").value_counts(normalize=True).reindex(states),
    },
    index=states,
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
      <th>stationary frequencies</th>
      <th>root prior used in fit</th>
      <th>observed tip fractions</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>0.333333</td>
      <td>0.333333</td>
      <td>0.40</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.333333</td>
      <td>0.333333</td>
      <td>0.26</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.333333</td>
      <td>0.333333</td>
      <td>0.34</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Smaller demonstration: assess sensitivity to prior information about the root.
fit_root_C = tree.pcm.fit_discrete_ctmc(
    "X",
    nstates=3,
    model="ER",
    state_names=states,
    root_prior=[0.05, 0.05, 0.90],
)
pd.DataFrame(
    {
        "stationary root prior": fits["ER"].qmatrix[0],
        "root prior concentrated on C": fit_root_C.qmatrix[0],
    },
    index=states,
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
      <th>stationary root prior</th>
      <th>root prior concentrated on C</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>-1.150705</td>
      <td>-1.142064</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.575352</td>
      <td>0.571032</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.575352</td>
      <td>0.571032</td>
    </tr>
  </tbody>
</table>
</div>



## Second demonstration: irreversible evolution and Dollo's law

An example where `fixed_rates` is useful is when testing an irreversible model
motivated by Dollo's law: after a complex structure is lost, the same structure
is not regained. Here A represents the complex state, and B and C are two
alternative states after its loss. We prohibit B → A and C → A, while allowing
A → B, A → C, B → C, and C → B.

This is a specific model of **no regain after loss**, conditional on A already
being present at the root. It does not estimate when the structure originated,
and it is not a general single-origin Dollo model on an otherwise unrestricted
tree. Whether a biological character satisfies irreversibility remains a
hypothesis; see, for example, [a phylogenetic study of unidirectional breeding-system shifts](https://doi.org/10.1073/pnas.0506283103).

Unlike the original exploratory example that constrained ER-generated data,
we now generate a second character from the irreversible process itself. We
will still compare ER, SYM, and ARD, and then add the biologically constrained
ARD candidate. Every candidate uses the same root prior `[1, 0, 0]` so this
comparison changes the transition constraints rather than the root assumption.


```python
dollo_tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=50,
    birth_rate=1.0,
    death_rate=0.1,
    crown_age=3.0,
    seed=202,
)

generating_rates = np.array([
    [0.0, 0.35, 0.15],  # A can be lost in two ways.
    [0.0, 0.00, 0.50],  # B cannot regain A.
    [0.0, 0.30, 0.00],  # C cannot regain A.
])
dollo_trait = dollo_tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ARD",
    relative_rates=generating_rates,
    state_names=states,
    root_prior=[1.0, 0.0, 0.0],
    tips_only=True,
    name="D",
    seed=203,
)
dollo_tree = dollo_tree.set_node_data("D", dollo_trait, default=np.nan)

canvas, axes, mark = dollo_tree.draw(
    width=850,
    height=430,
    layout="d",
    node_sizes=9,
    node_colors=[state_colors.get(node.D, "#dddddd") for node in dollo_tree],
    node_mask=(True, False, False),
    tip_labels=False,
    scale_bar=True,
    label="Irreversible simulation: A can be lost, but cannot be regained",
)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t2066fca786c246fcb519ec3d11ff85fe" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="430.0px" viewBox="0 0 850.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc6c164916e3a451fba40c35592a0799a"><g class="toyplot-coordinates-Cartesian" id="t0d4cf84353e9448293c5146f3c5f9e81"><clipPath id="t29a0e03a4f2c4816abb30c0e351f5882"><rect x="34.90551181102363" y="50.0" width="750.0" height="330.0"></rect></clipPath><g clip-path="url(#t29a0e03a4f2c4816abb30c0e351f5882)"></g><g class="toyplot-coordinates-Axis" id="tfaa0b86c0e6148a6ad78362f868afd5e" transform="translate(34.90551181102363,380.0)rotate(-90.0)"><line x1="5.789473684210526" y1="0" x2="324.2105263157895" y2="0" style=""></line><g><line x1="5.789473684210526" y1="0" x2="5.789473684210526" y2="5.0" style=""></line><line x1="111.92982456140348" y1="0" x2="111.92982456140348" y2="5.0" style=""></line><line x1="218.0701754385965" y1="0" x2="218.0701754385965" y2="5.0" style=""></line><line x1="324.2105263157895" y1="0" x2="324.2105263157895" y2="5.0" style=""></line></g><g><g transform="translate(5.789473684210526,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(111.92982456140348,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(218.0701754385965,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(324.2105263157895,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td4ecca2c565040d1b55e7e19d36be811"><clipPath id="td2c806037c824382a241302766c03007"><rect x="35.0" y="35.0" width="780.0" height="360.0"></rect></clipPath><g clip-path="url(#td2c806037c824382a241302766c03007)"><g class="toytree-mark-Toytree" id="t96570f508074427ebcf76686c9792292"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 67.2 202.2 L 55.9 202.2 L 55.9 374.2" id="51,0" style=""></path><path d="M 78.5 322.7 L 71.0 322.7 L 71.0 374.2" id="50,1" style=""></path><path d="M 78.5 322.7 L 86.0 322.7 L 86.0 374.2" id="50,2" style=""></path><path d="M 108.6 374.1 L 101.1 374.1 L 101.1 374.2" id="52,3" style=""></path><path d="M 108.6 374.1 L 116.2 374.1 L 116.2 374.2" id="52,4" style=""></path><path d="M 119.9 212.3 L 131.2 212.3 L 131.2 374.2" id="53,5" style=""></path><path d="M 206.9 143.1 L 146.3 143.1 L 146.3 374.2" id="74,6" style=""></path><path d="M 178.3 259.6 L 161.4 259.6 L 161.4 374.2" id="57,7" style=""></path><path d="M 184.0 361.2 L 176.4 361.2 L 176.4 374.2" id="55,8" style=""></path><path d="M 184.0 361.2 L 191.5 361.2 L 191.5 374.2" id="55,9" style=""></path><path d="M 195.3 300.2 L 206.6 300.2 L 206.6 374.2" id="56,10" style=""></path><path d="M 229.2 364.1 L 221.6 364.1 L 221.6 374.2" id="58,11" style=""></path><path d="M 229.2 364.1 L 236.7 364.1 L 236.7 374.2" id="58,12" style=""></path><path d="M 259.3 371.2 L 251.8 371.2 L 251.8 374.2" id="59,13" style=""></path><path d="M 259.3 371.2 L 266.8 371.2 L 266.8 374.2" id="59,14" style=""></path><path d="M 289.4 372.2 L 281.9 372.2 L 281.9 374.2" id="61,15" style=""></path><path d="M 289.4 372.2 L 296.9 372.2 L 296.9 374.2" id="61,16" style=""></path><path d="M 319.5 357.7 L 312.0 357.7 L 312.0 374.2" id="62,17" style=""></path><path d="M 319.5 357.7 L 327.1 357.7 L 327.1 374.2" id="62,18" style=""></path><path d="M 323.3 304.4 L 342.1 304.4 L 342.1 374.2" id="64,19" style=""></path><path d="M 364.7 369.8 L 357.2 369.8 L 357.2 374.2" id="65,20" style=""></path><path d="M 364.7 369.8 L 372.3 369.8 L 372.3 374.2" id="65,21" style=""></path><path d="M 398.6 341.0 L 387.3 341.0 L 387.3 374.2" id="69,22" style=""></path><path d="M 409.9 361.5 L 402.4 361.5 L 402.4 374.2" id="68,23" style=""></path><path d="M 409.9 361.5 L 417.5 361.5 L 417.5 374.2" id="68,24" style=""></path><path d="M 440.1 364.9 L 432.5 364.9 L 432.5 374.2" id="70,25" style=""></path><path d="M 440.1 364.9 L 447.6 364.9 L 447.6 374.2" id="70,26" style=""></path><path d="M 470.2 315.0 L 462.7 315.0 L 462.7 374.2" id="76,27" style=""></path><path d="M 470.2 315.0 L 477.7 315.0 L 477.7 374.2" id="76,28" style=""></path><path d="M 500.3 259.7 L 492.8 259.7 L 492.8 374.2" id="77,29" style=""></path><path d="M 500.3 259.7 L 507.9 259.7 L 507.9 374.2" id="77,30" style=""></path><path d="M 530.5 306.1 L 522.9 306.1 L 522.9 374.2" id="79,31" style=""></path><path d="M 530.5 306.1 L 538.0 306.1 L 538.0 374.2" id="79,32" style=""></path><path d="M 560.6 293.8 L 553.1 293.8 L 553.1 374.2" id="80,33" style=""></path><path d="M 560.6 293.8 L 568.1 293.8 L 568.1 374.2" id="80,34" style=""></path><path d="M 590.7 331.3 L 583.2 331.3 L 583.2 374.2" id="82,35" style=""></path><path d="M 590.7 331.3 L 598.2 331.3 L 598.2 374.2" id="82,36" style=""></path><path d="M 620.8 355.3 L 613.3 355.3 L 613.3 374.2" id="83,37" style=""></path><path d="M 620.8 355.3 L 628.4 355.3 L 628.4 374.2" id="83,38" style=""></path><path d="M 632.1 336.3 L 643.4 336.3 L 643.4 374.2" id="84,39" style=""></path><path d="M 669.8 338.5 L 658.5 338.5 L 658.5 374.2" id="86,40" style=""></path><path d="M 681.1 345.9 L 673.6 345.9 L 673.6 374.2" id="85,41" style=""></path><path d="M 681.1 345.9 L 688.6 345.9 L 688.6 374.2" id="85,42" style=""></path><path d="M 711.2 370.6 L 703.7 370.6 L 703.7 374.2" id="89,43" style=""></path><path d="M 711.2 370.6 L 718.8 370.6 L 718.8 374.2" id="89,44" style=""></path><path d="M 722.5 350.3 L 733.8 350.3 L 733.8 374.2" id="90,45" style=""></path><path d="M 762.1 286.1 L 748.9 286.1 L 748.9 374.2" id="95,46" style=""></path><path d="M 775.3 294.2 L 764.0 294.2 L 764.0 374.2" id="94,47" style=""></path><path d="M 786.6 296.3 L 779.0 296.3 L 779.0 374.2" id="93,48" style=""></path><path d="M 786.6 296.3 L 794.1 296.3 L 794.1 374.2" id="93,49" style=""></path><path d="M 67.2 202.2 L 78.5 202.2 L 78.5 322.7" id="51,50" style=""></path><path d="M 93.6 153.9 L 67.2 153.9 L 67.2 202.2" id="54,51" style=""></path><path d="M 119.9 212.3 L 108.6 212.3 L 108.6 374.1" id="53,52" style=""></path><path d="M 93.6 153.9 L 119.9 153.9 L 119.9 212.3" id="54,53" style=""></path><path d="M 150.2 80.9 L 93.6 80.9 L 93.6 153.9" id="75,54" style=""></path><path d="M 195.3 300.2 L 184.0 300.2 L 184.0 361.2" id="56,55" style=""></path><path d="M 178.3 259.6 L 195.3 259.6 L 195.3 300.2" id="57,56" style=""></path><path d="M 267.5 228.4 L 178.3 228.4 L 178.3 259.6" id="73,57" style=""></path><path d="M 244.2 326.4 L 229.2 326.4 L 229.2 364.1" id="60,58" style=""></path><path d="M 244.2 326.4 L 259.3 326.4 L 259.3 371.2" id="60,59" style=""></path><path d="M 294.1 291.8 L 244.2 291.8 L 244.2 326.4" id="67,60" style=""></path><path d="M 304.5 316.3 L 289.4 316.3 L 289.4 372.2" id="63,61" style=""></path><path d="M 304.5 316.3 L 319.5 316.3 L 319.5 357.7" id="63,62" style=""></path><path d="M 323.3 304.4 L 304.5 304.4 L 304.5 316.3" id="64,63" style=""></path><path d="M 344.0 300.1 L 323.3 300.1 L 323.3 304.4" id="66,64" style=""></path><path d="M 344.0 300.1 L 364.7 300.1 L 364.7 369.8" id="66,65" style=""></path><path d="M 294.1 291.8 L 344.0 291.8 L 344.0 300.1" id="67,66" style=""></path><path d="M 356.7 268.2 L 294.1 268.2 L 294.1 291.8" id="72,67" style=""></path><path d="M 398.6 341.0 L 409.9 341.0 L 409.9 361.5" id="69,68" style=""></path><path d="M 419.4 331.7 L 398.6 331.7 L 398.6 341.0" id="71,69" style=""></path><path d="M 419.4 331.7 L 440.1 331.7 L 440.1 364.9" id="71,70" style=""></path><path d="M 356.7 268.2 L 419.4 268.2 L 419.4 331.7" id="72,71" style=""></path><path d="M 267.5 228.4 L 356.7 228.4 L 356.7 268.2" id="73,72" style=""></path><path d="M 206.9 143.1 L 267.5 143.1 L 267.5 228.4" id="74,73" style=""></path><path d="M 150.2 80.9 L 206.9 80.9 L 206.9 143.1" id="75,74" style=""></path><path d="M 367.8 55.8 L 150.2 55.8 L 150.2 80.9" id="98,75" style=""></path><path d="M 485.3 256.1 L 470.2 256.1 L 470.2 315.0" id="78,76" style=""></path><path d="M 485.3 256.1 L 500.3 256.1 L 500.3 259.7" id="78,77" style=""></path><path d="M 585.3 128.5 L 485.3 128.5 L 485.3 256.1" id="97,78" style=""></path><path d="M 545.5 293.2 L 530.5 293.2 L 530.5 306.1" id="81,79" style=""></path><path d="M 545.5 293.2 L 560.6 293.2 L 560.6 293.8" id="81,80" style=""></path><path d="M 608.6 255.5 L 545.5 255.5 L 545.5 293.2" id="92,81" style=""></path><path d="M 620.8 307.9 L 590.7 307.9 L 590.7 331.3" id="88,82" style=""></path><path d="M 632.1 336.3 L 620.8 336.3 L 620.8 355.3" id="84,83" style=""></path><path d="M 651.0 315.7 L 632.1 315.7 L 632.1 336.3" id="87,84" style=""></path><path d="M 669.8 338.5 L 681.1 338.5 L 681.1 345.9" id="86,85" style=""></path><path d="M 651.0 315.7 L 669.8 315.7 L 669.8 338.5" id="87,86" style=""></path><path d="M 620.8 307.9 L 651.0 307.9 L 651.0 315.7" id="88,87" style=""></path><path d="M 671.7 293.5 L 620.8 293.5 L 620.8 307.9" id="91,88" style=""></path><path d="M 722.5 350.3 L 711.2 350.3 L 711.2 370.6" id="90,89" style=""></path><path d="M 671.7 293.5 L 722.5 293.5 L 722.5 350.3" id="91,90" style=""></path><path d="M 608.6 255.5 L 671.7 255.5 L 671.7 293.5" id="92,91" style=""></path><path d="M 685.3 134.6 L 608.6 134.6 L 608.6 255.5" id="96,92" style=""></path><path d="M 775.3 294.2 L 786.6 294.2 L 786.6 296.3" id="94,93" style=""></path><path d="M 762.1 286.1 L 775.3 286.1 L 775.3 294.2" id="95,94" style=""></path><path d="M 685.3 134.6 L 762.1 134.6 L 762.1 286.1" id="96,95" style=""></path><path d="M 585.3 128.5 L 685.3 128.5 L 685.3 134.6" id="97,96" style=""></path><path d="M 367.8 55.8 L 585.3 55.8 L 585.3 128.5" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(55.9055,374.211)"><circle r="4.5"></circle></g><g id="Node-1" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(70.9706,374.211)"><circle r="4.5"></circle></g><g id="Node-2" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(86.0357,374.211)"><circle r="4.5"></circle></g><g id="Node-3" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(101.101,374.211)"><circle r="4.5"></circle></g><g id="Node-4" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(116.166,374.211)"><circle r="4.5"></circle></g><g id="Node-5" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(131.231,374.211)"><circle r="4.5"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(146.296,374.211)"><circle r="4.5"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(161.361,374.211)"><circle r="4.5"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(176.426,374.211)"><circle r="4.5"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(191.491,374.211)"><circle r="4.5"></circle></g><g id="Node-10" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(206.556,374.211)"><circle r="4.5"></circle></g><g id="Node-11" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(221.621,374.211)"><circle r="4.5"></circle></g><g id="Node-12" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(236.686,374.211)"><circle r="4.5"></circle></g><g id="Node-13" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(251.752,374.211)"><circle r="4.5"></circle></g><g id="Node-14" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(266.817,374.211)"><circle r="4.5"></circle></g><g id="Node-15" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(281.882,374.211)"><circle r="4.5"></circle></g><g id="Node-16" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(296.947,374.211)"><circle r="4.5"></circle></g><g id="Node-17" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(312.012,374.211)"><circle r="4.5"></circle></g><g id="Node-18" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(327.077,374.211)"><circle r="4.5"></circle></g><g id="Node-19" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(342.142,374.211)"><circle r="4.5"></circle></g><g id="Node-20" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(357.207,374.211)"><circle r="4.5"></circle></g><g id="Node-21" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(372.272,374.211)"><circle r="4.5"></circle></g><g id="Node-22" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(387.337,374.211)"><circle r="4.5"></circle></g><g id="Node-23" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(402.402,374.211)"><circle r="4.5"></circle></g><g id="Node-24" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(417.467,374.211)"><circle r="4.5"></circle></g><g id="Node-25" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(432.533,374.211)"><circle r="4.5"></circle></g><g id="Node-26" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(447.598,374.211)"><circle r="4.5"></circle></g><g id="Node-27" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(462.663,374.211)"><circle r="4.5"></circle></g><g id="Node-28" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(477.728,374.211)"><circle r="4.5"></circle></g><g id="Node-29" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(492.793,374.211)"><circle r="4.5"></circle></g><g id="Node-30" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(507.858,374.211)"><circle r="4.5"></circle></g><g id="Node-31" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(522.923,374.211)"><circle r="4.5"></circle></g><g id="Node-32" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(537.988,374.211)"><circle r="4.5"></circle></g><g id="Node-33" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(553.053,374.211)"><circle r="4.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(568.118,374.211)"><circle r="4.5"></circle></g><g id="Node-35" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(583.183,374.211)"><circle r="4.5"></circle></g><g id="Node-36" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(598.248,374.211)"><circle r="4.5"></circle></g><g id="Node-37" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(613.314,374.211)"><circle r="4.5"></circle></g><g id="Node-38" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(628.379,374.211)"><circle r="4.5"></circle></g><g id="Node-39" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(643.444,374.211)"><circle r="4.5"></circle></g><g id="Node-40" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(658.509,374.211)"><circle r="4.5"></circle></g><g id="Node-41" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(673.574,374.211)"><circle r="4.5"></circle></g><g id="Node-42" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(688.639,374.211)"><circle r="4.5"></circle></g><g id="Node-43" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(703.704,374.211)"><circle r="4.5"></circle></g><g id="Node-44" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(718.769,374.211)"><circle r="4.5"></circle></g><g id="Node-45" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(733.834,374.211)"><circle r="4.5"></circle></g><g id="Node-46" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(748.899,374.211)"><circle r="4.5"></circle></g><g id="Node-47" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(763.964,374.211)"><circle r="4.5"></circle></g><g id="Node-48" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(779.029,374.211)"><circle r="4.5"></circle></g><g id="Node-49" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(794.094,374.211)"><circle r="4.5"></circle></g></g></g></g><g transform="translate(425.0,42.0)"><text x="-203.448" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Irreversible simulation: A can be lost, but cannot be regained</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc6c164916e3a451fba40c35592a0799a";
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
        })(modules["toyplot.coordinates.Axis"],"tfaa0b86c0e6148a6ad78362f868afd5e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0545454545454547, "min": -0.05454545454545455}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Define a partially fixed rate matrix

In `fixed_rates`, **a number is fixed and `np.nan` is estimated**. These have
very different meanings: zero forbids a transition, while `np.nan` leaves it
free. Diagonal entries are ignored when defining rates and reconstructed in Q.
This candidate has four free off-diagonal rates, compared with six in ARD.
If every off-diagonal entry is numeric, no rates are estimated at all; the
function instead evaluates the likelihood of that specified process.


```python
fixed_rates = np.array([
    [0.0, np.nan, np.nan],
    [0.0, 0.0,    np.nan],
    [0.0, np.nan, 0.0],
])
pd.DataFrame(fixed_rates, index=states, columns=states)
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
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>0.0</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.0</td>
      <td>NaN</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Fit unconstrained ER/SYM/ARD under the same known root state.
dollo_candidates = {}
for model in ["ER", "SYM", "ARD"]:
    dollo_candidates[model] = dollo_tree.pcm.fit_discrete_ctmc(
        dollo_trait,
        nstates=3,
        model=model,
        state_names=states,
        root_prior=[1.0, 0.0, 0.0],
    )

irreversible_fit = dollo_tree.pcm.fit_discrete_ctmc(
    dollo_trait,
    nstates=3,
    model="ARD",
    state_names=states,
    fixed_rates=fixed_rates,
    root_prior=[1.0, 0.0, 0.0],
)

# Give the constrained candidate a distinct display name in the comparison.
from dataclasses import replace

candidates_for_table = list(dollo_candidates.values()) + [
    replace(irreversible_fit, model="ARD: no regain of A")
]
dollo_comparison = toytree.pcm.aic_table(
    candidates_for_table,
    nobs=dollo_tree.ntips,
    rank_by="AIC",
)
dollo_comparison
```

    /home/deren/miniconda3/lib/python3.11/site-packages/scipy/optimize/_numdiff.py:596: RuntimeWarning: invalid value encountered in subtract
      df = fun(x1) - f0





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
      <td>ARD: no regain of A</td>
      <td>-33.425761</td>
      <td>4</td>
      <td>74.851521</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>75.740410</td>
      <td>0.000000</td>
      <td>0.743953</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.750575</td>
      <td>1.000000</td>
      <td>0.743953</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>-36.023639</td>
      <td>3</td>
      <td>78.047277</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>78.569017</td>
      <td>3.195756</td>
      <td>0.150520</td>
      <td>4.942534</td>
      <td>2.828606</td>
      <td>0.182461</td>
      <td>4.113619</td>
      <td>0.150520</td>
      <td>4.942534</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-33.425761</td>
      <td>6</td>
      <td>78.851521</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>80.805010</td>
      <td>4.000000</td>
      <td>0.100683</td>
      <td>7.389056</td>
      <td>5.064600</td>
      <td>0.059653</td>
      <td>12.582410</td>
      <td>0.100683</td>
      <td>7.389056</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>3</th>
      <td>ER</td>
      <td>-41.460031</td>
      <td>1</td>
      <td>84.920061</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>85.003395</td>
      <td>10.068540</td>
      <td>0.004844</td>
      <td>153.587450</td>
      <td>9.262985</td>
      <td>0.007311</td>
      <td>102.667163</td>
      <td>0.004844</td>
      <td>153.587450</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame(
    {
        "generating rate": [generating_rates[i, j] for i in range(3) for j in range(3) if i != j],
        "unconstrained ARD": [dollo_candidates["ARD"].qmatrix[i, j] for i in range(3) for j in range(3) if i != j],
        "irreversible ARD": [irreversible_fit.qmatrix[i, j] for i in range(3) for j in range(3) if i != j],
    },
    index=[f"{states[i]} → {states[j]}" for i in range(3) for j in range(3) if i != j],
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
      <th>generating rate</th>
      <th>unconstrained ARD</th>
      <th>irreversible ARD</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A → B</th>
      <td>0.35</td>
      <td>3.728843e-07</td>
      <td>4.267987e-07</td>
    </tr>
    <tr>
      <th>A → C</th>
      <td>0.15</td>
      <td>3.165756e-01</td>
      <td>3.165612e-01</td>
    </tr>
    <tr>
      <th>B → A</th>
      <td>0.00</td>
      <td>4.812895e-09</td>
      <td>0.000000e+00</td>
    </tr>
    <tr>
      <th>B → C</th>
      <td>0.50</td>
      <td>9.895135e-01</td>
      <td>9.896614e-01</td>
    </tr>
    <tr>
      <th>C → A</th>
      <td>0.00</td>
      <td>4.812895e-09</td>
      <td>0.000000e+00</td>
    </tr>
    <tr>
      <th>C → B</th>
      <td>0.30</td>
      <td>1.511241e+00</td>
      <td>1.511345e+00</td>
    </tr>
  </tbody>
</table>
</div>



Read this table in two ways. First, the two prohibited rates are **exact zeros
by construction**, not estimates demonstrating that nature permits no regain.
Second, the four permitted rates are estimates and need not recover their
known values closely from one character. The unrestricted ARD model may use
large or strongly unequal rates to explain a limited set of observed changes.

AIC asks whether the extra flexibility improved fit enough to justify its
parameter cost. Agreement with the generating model is reassuring in this
example, but neither a favorable AIC weight nor a fitted rate near zero proves
Dollo's law. The root assumption, state definitions, unobserved states, and
amount of historical information all matter. Boundary restrictions also mean
that an ordinary likelihood-ratio test cannot automatically use the usual
interior-parameter chi-square reference.

### What does irreversibility imply for ancestors?

Any ancestor of a tip that still has A must also have A under this model:
there is no route back to A after loss. Posterior pies show how those hard
constraints coexist with uncertainty among B and C elsewhere. This is why
rate constraints can change a reconstruction even if the tip data are unchanged.


```python
reconstruction = dollo_tree.pcm.infer_ancestral_states_discrete_ctmc(
    dollo_trait,
    nstates=3,
    model="ARD",
    state_names=states,
    fixed_rates=fixed_rates,
    root_prior=[1.0, 0.0, 0.0],
    inplace=True,
)
canvas, axes, mark = dollo_tree.draw(
    width=850,
    height=430,
    layout="d",
    tip_labels=False,
    scale_bar=True,
    label="Conditional ancestral probabilities under the no-regain model",
)
dollo_tree.annotate.add_node_pie_markers(
    axes,
    "D_anc_posterior",
    colors=[toytree.color.ToyColor(i) for i in state_colors.values()],
    size=11,
    istroke_width=0.5,
    mask=False,
)
display(canvas, include=["text/html"])
```

    /home/deren/miniconda3/lib/python3.11/site-packages/scipy/optimize/_numdiff.py:596: RuntimeWarning: invalid value encountered in subtract
      df = fun(x1) - f0



<div class="toyplot" id="tec4635a77fb24f8abb5ada8a0cfad685" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="430.0px" viewBox="0 0 850.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t928c07d6a98e4c80a243a909e6016590"><g class="toyplot-coordinates-Cartesian" id="t3d4230e2f62040c5bcc9cc2fcde4d539"><clipPath id="t2794d38d342c40e0bebbd30cf145a7bb"><rect x="36.729980145598944" y="50.0" width="750.0" height="330.0"></rect></clipPath><g clip-path="url(#t2794d38d342c40e0bebbd30cf145a7bb)"></g><g class="toyplot-coordinates-Axis" id="te0b0587ee01643788ef99c59417f5903" transform="translate(36.729980145598944,380.0)rotate(-90.0)"><line x1="2.7049180327868854" y1="0" x2="327.2950819672131" y2="0" style=""></line><g><line x1="2.7049180327868854" y1="0" x2="2.7049180327868854" y2="5.0" style=""></line><line x1="110.90163934426228" y1="0" x2="110.90163934426228" y2="5.0" style=""></line><line x1="219.09836065573768" y1="0" x2="219.09836065573768" y2="5.0" style=""></line><line x1="327.2950819672131" y1="0" x2="327.2950819672131" y2="5.0" style=""></line></g><g><g transform="translate(2.7049180327868854,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(110.90163934426228,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(219.09836065573768,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(327.2950819672131,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3c1e0a09fd894b42a48b86b280b414c9"><clipPath id="tfb2ccf5386bf4566a45610925cfd32c7"><rect x="35.0" y="35.0" width="780.0" height="360.0"></rect></clipPath><g clip-path="url(#tfb2ccf5386bf4566a45610925cfd32c7)"><g class="toytree-mark-Toytree" id="td0b07636606d4425a92a7f98fa99a3d9"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 64.1 201.9 L 52.7 201.9 L 52.7 377.3" id="51,0" style=""></path><path d="M 75.5 324.8 L 67.9 324.8 L 67.9 377.3" id="50,1" style=""></path><path d="M 75.5 324.8 L 83.1 324.8 L 83.1 377.3" id="50,2" style=""></path><path d="M 105.9 377.2 L 98.3 377.2 L 98.3 377.3" id="52,3" style=""></path><path d="M 105.9 377.2 L 113.5 377.2 L 113.5 377.3" id="52,4" style=""></path><path d="M 117.3 212.2 L 128.7 212.2 L 128.7 377.3" id="53,5" style=""></path><path d="M 205.0 141.7 L 143.9 141.7 L 143.9 377.3" id="74,6" style=""></path><path d="M 176.2 260.5 L 159.1 260.5 L 159.1 377.3" id="57,7" style=""></path><path d="M 181.9 364.0 L 174.3 364.0 L 174.3 377.3" id="55,8" style=""></path><path d="M 181.9 364.0 L 189.5 364.0 L 189.5 377.3" id="55,9" style=""></path><path d="M 193.3 301.9 L 204.7 301.9 L 204.7 377.3" id="56,10" style=""></path><path d="M 227.5 367.0 L 219.9 367.0 L 219.9 377.3" id="58,11" style=""></path><path d="M 227.5 367.0 L 235.1 367.0 L 235.1 377.3" id="58,12" style=""></path><path d="M 257.9 374.3 L 250.3 374.3 L 250.3 377.3" id="59,13" style=""></path><path d="M 257.9 374.3 L 265.5 374.3 L 265.5 377.3" id="59,14" style=""></path><path d="M 288.2 375.3 L 280.7 375.3 L 280.7 377.3" id="61,15" style=""></path><path d="M 288.2 375.3 L 295.8 375.3 L 295.8 377.3" id="61,16" style=""></path><path d="M 318.6 360.5 L 311.0 360.5 L 311.0 377.3" id="62,17" style=""></path><path d="M 318.6 360.5 L 326.2 360.5 L 326.2 377.3" id="62,18" style=""></path><path d="M 322.4 306.2 L 341.4 306.2 L 341.4 377.3" id="64,19" style=""></path><path d="M 364.2 372.8 L 356.6 372.8 L 356.6 377.3" id="65,20" style=""></path><path d="M 364.2 372.8 L 371.8 372.8 L 371.8 377.3" id="65,21" style=""></path><path d="M 398.4 343.5 L 387.0 343.5 L 387.0 377.3" id="69,22" style=""></path><path d="M 409.8 364.3 L 402.2 364.3 L 402.2 377.3" id="68,23" style=""></path><path d="M 409.8 364.3 L 417.4 364.3 L 417.4 377.3" id="68,24" style=""></path><path d="M 440.2 367.8 L 432.6 367.8 L 432.6 377.3" id="70,25" style=""></path><path d="M 440.2 367.8 L 447.8 367.8 L 447.8 377.3" id="70,26" style=""></path><path d="M 470.6 316.9 L 463.0 316.9 L 463.0 377.3" id="76,27" style=""></path><path d="M 470.6 316.9 L 478.2 316.9 L 478.2 377.3" id="76,28" style=""></path><path d="M 501.0 260.6 L 493.4 260.6 L 493.4 377.3" id="77,29" style=""></path><path d="M 501.0 260.6 L 508.6 260.6 L 508.6 377.3" id="77,30" style=""></path><path d="M 531.4 307.9 L 523.8 307.9 L 523.8 377.3" id="79,31" style=""></path><path d="M 531.4 307.9 L 539.0 307.9 L 539.0 377.3" id="79,32" style=""></path><path d="M 561.8 295.3 L 554.2 295.3 L 554.2 377.3" id="80,33" style=""></path><path d="M 561.8 295.3 L 569.3 295.3 L 569.3 377.3" id="80,34" style=""></path><path d="M 592.1 333.6 L 584.5 333.6 L 584.5 377.3" id="82,35" style=""></path><path d="M 592.1 333.6 L 599.7 333.6 L 599.7 377.3" id="82,36" style=""></path><path d="M 622.5 358.0 L 614.9 358.0 L 614.9 377.3" id="83,37" style=""></path><path d="M 622.5 358.0 L 630.1 358.0 L 630.1 377.3" id="83,38" style=""></path><path d="M 633.9 338.7 L 645.3 338.7 L 645.3 377.3" id="84,39" style=""></path><path d="M 671.9 340.9 L 660.5 340.9 L 660.5 377.3" id="86,40" style=""></path><path d="M 683.3 348.4 L 675.7 348.4 L 675.7 377.3" id="85,41" style=""></path><path d="M 683.3 348.4 L 690.9 348.4 L 690.9 377.3" id="85,42" style=""></path><path d="M 713.7 373.7 L 706.1 373.7 L 706.1 377.3" id="89,43" style=""></path><path d="M 713.7 373.7 L 721.3 373.7 L 721.3 377.3" id="89,44" style=""></path><path d="M 725.1 353.0 L 736.5 353.0 L 736.5 377.3" id="90,45" style=""></path><path d="M 765.0 287.5 L 751.7 287.5 L 751.7 377.3" id="95,46" style=""></path><path d="M 778.3 295.7 L 766.9 295.7 L 766.9 377.3" id="94,47" style=""></path><path d="M 789.7 297.9 L 782.1 297.9 L 782.1 377.3" id="93,48" style=""></path><path d="M 789.7 297.9 L 797.3 297.9 L 797.3 377.3" id="93,49" style=""></path><path d="M 64.1 201.9 L 75.5 201.9 L 75.5 324.8" id="51,50" style=""></path><path d="M 90.7 152.7 L 64.1 152.7 L 64.1 201.9" id="54,51" style=""></path><path d="M 117.3 212.2 L 105.9 212.2 L 105.9 377.2" id="53,52" style=""></path><path d="M 90.7 152.7 L 117.3 152.7 L 117.3 212.2" id="54,53" style=""></path><path d="M 147.9 78.3 L 90.7 78.3 L 90.7 152.7" id="75,54" style=""></path><path d="M 193.3 301.9 L 181.9 301.9 L 181.9 364.0" id="56,55" style=""></path><path d="M 176.2 260.5 L 193.3 260.5 L 193.3 301.9" id="57,56" style=""></path><path d="M 266.2 228.6 L 176.2 228.6 L 176.2 260.5" id="73,57" style=""></path><path d="M 242.7 328.6 L 227.5 328.6 L 227.5 367.0" id="60,58" style=""></path><path d="M 242.7 328.6 L 257.9 328.6 L 257.9 374.3" id="60,59" style=""></path><path d="M 293.0 293.3 L 242.7 293.3 L 242.7 328.6" id="67,60" style=""></path><path d="M 303.4 318.3 L 288.2 318.3 L 288.2 375.3" id="63,61" style=""></path><path d="M 303.4 318.3 L 318.6 318.3 L 318.6 360.5" id="63,62" style=""></path><path d="M 322.4 306.2 L 303.4 306.2 L 303.4 318.3" id="64,63" style=""></path><path d="M 343.3 301.8 L 322.4 301.8 L 322.4 306.2" id="66,64" style=""></path><path d="M 343.3 301.8 L 364.2 301.8 L 364.2 372.8" id="66,65" style=""></path><path d="M 293.0 293.3 L 343.3 293.3 L 343.3 301.8" id="67,66" style=""></path><path d="M 356.1 269.2 L 293.0 269.2 L 293.0 293.3" id="72,67" style=""></path><path d="M 398.4 343.5 L 409.8 343.5 L 409.8 364.3" id="69,68" style=""></path><path d="M 419.3 334.0 L 398.4 334.0 L 398.4 343.5" id="71,69" style=""></path><path d="M 419.3 334.0 L 440.2 334.0 L 440.2 367.8" id="71,70" style=""></path><path d="M 356.1 269.2 L 419.3 269.2 L 419.3 334.0" id="72,71" style=""></path><path d="M 266.2 228.6 L 356.1 228.6 L 356.1 269.2" id="73,72" style=""></path><path d="M 205.0 141.7 L 266.2 141.7 L 266.2 228.6" id="74,73" style=""></path><path d="M 147.9 78.3 L 205.0 78.3 L 205.0 141.7" id="75,74" style=""></path><path d="M 367.3 52.7 L 147.9 52.7 L 147.9 78.3" id="98,75" style=""></path><path d="M 485.8 256.9 L 470.6 256.9 L 470.6 316.9" id="78,76" style=""></path><path d="M 485.8 256.9 L 501.0 256.9 L 501.0 260.6" id="78,77" style=""></path><path d="M 586.7 126.8 L 485.8 126.8 L 485.8 256.9" id="97,78" style=""></path><path d="M 546.6 294.7 L 531.4 294.7 L 531.4 307.9" id="81,79" style=""></path><path d="M 546.6 294.7 L 561.8 294.7 L 561.8 295.3" id="81,80" style=""></path><path d="M 610.2 256.2 L 546.6 256.2 L 546.6 294.7" id="92,81" style=""></path><path d="M 622.5 309.7 L 592.1 309.7 L 592.1 333.6" id="88,82" style=""></path><path d="M 633.9 338.7 L 622.5 338.7 L 622.5 358.0" id="84,83" style=""></path><path d="M 652.9 317.6 L 633.9 317.6 L 633.9 338.7" id="87,84" style=""></path><path d="M 671.9 340.9 L 683.3 340.9 L 683.3 348.4" id="86,85" style=""></path><path d="M 652.9 317.6 L 671.9 317.6 L 671.9 340.9" id="87,86" style=""></path><path d="M 622.5 309.7 L 652.9 309.7 L 652.9 317.6" id="88,87" style=""></path><path d="M 673.8 295.0 L 622.5 295.0 L 622.5 309.7" id="91,88" style=""></path><path d="M 725.1 353.0 L 713.7 353.0 L 713.7 373.7" id="90,89" style=""></path><path d="M 673.8 295.0 L 725.1 295.0 L 725.1 353.0" id="91,90" style=""></path><path d="M 610.2 256.2 L 673.8 256.2 L 673.8 295.0" id="92,91" style=""></path><path d="M 687.6 133.1 L 610.2 133.1 L 610.2 256.2" id="96,92" style=""></path><path d="M 778.3 295.7 L 789.7 295.7 L 789.7 297.9" id="94,93" style=""></path><path d="M 765.0 287.5 L 778.3 287.5 L 778.3 295.7" id="95,94" style=""></path><path d="M 687.6 133.1 L 765.0 133.1 L 765.0 287.5" id="96,95" style=""></path><path d="M 586.7 126.8 L 687.6 126.8 L 687.6 133.1" id="97,96" style=""></path><path d="M 367.3 52.7 L 586.7 52.7 L 586.7 126.8" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="t6618f0ce6c0b465bab16be3e77a375c2"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(52.7300,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(67.9247,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(83.1194,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(98.3141,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(113.5088,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(128.7035,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(143.8981,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(159.0928,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(174.2875,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(189.4822,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(204.6769,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(219.8716,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(235.0663,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(250.2610,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(265.4557,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(280.6504,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(295.8451,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(311.0398,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(326.2345,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(341.4292,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(356.6239,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(371.8186,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(387.0133,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(402.2080,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(417.4027,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(432.5973,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(447.7920,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(462.9867,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(478.1814,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(493.3761,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(508.5708,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(523.7655,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(538.9602,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(554.1549,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(569.3496,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(584.5443,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(599.7390,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(614.9337,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(630.1284,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(645.3231,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(660.5178,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(675.7125,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(690.9072,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(706.1019,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(721.2965,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(736.4912,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(751.6859,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(766.8806,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(782.0753,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(797.2700,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(75.5220,324.8352) rotate(-45)"><title>0.0108893, 0.243605, 0.745506</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.48713165 0.37601355 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.48713165 0.37601355 A 5.5 5.5 0 0 1 -0.15529745 5.49780715 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.15529745 5.49780715 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(64.1260,201.9030) rotate(-45)"><title>0.106322, 0.414865, 0.478813</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.3177057 3.4069662000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.3177057 3.4069662000000003 A 5.5 5.5 0 0 1 -5.45133985 -0.7299941 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.45133985 -0.7299941 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(105.9114,377.1904) rotate(-45)"><title>2.91258e-08, 1.32857e-06, 0.999999</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 1.1e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 1.1e-06 A 5.5 5.5 0 0 1 5.5 4.675e-05 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(117.3074,212.2258) rotate(-45)"><title>0.102335, 0.441908, 0.455757</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.40168245 3.297756 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.40168245 3.297756 A 5.5 5.5 0 0 1 -5.2888544500000005 -1.50931 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.2888544500000005 -1.50931 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(90.7167,152.7402) rotate(-45)"><title>0.230426, 0.245977, 0.523598</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 0.6747339499999999 5.4584551999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.6747339499999999 5.4584551999999995 A 5.5 5.5 0 0 1 -5.43965565 0.812493 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.43965565 0.812493 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(181.8849,364.0248) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(193.2809,301.8853) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(176.1869,260.4849) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(227.4690,366.9503) rotate(-45)"><title>1.2529e-05, 0.00844705, 0.99154</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.00043285000000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.00043285000000000003 A 5.5 5.5 0 0 1 5.49223235 0.29220455 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49223235 0.29220455 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(257.8584,374.2615) rotate(-45)"><title>8.737e-07, 0.000740945, 0.999258</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 3.025e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 3.025e-05 A 5.5 5.5 0 0 1 5.49994005 0.025635500000000002 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49994005 0.025635500000000002 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(242.6637,328.5513) rotate(-45)"><title>0.00117529, 0.134899, 0.863926</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49984985 0.04061475 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49984985 0.04061475 A 5.5 5.5 0 0 1 3.6092875500000003 4.15006515 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.6092875500000003 4.15006515 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(288.2477,375.2699) rotate(-45)"><title>1.02919e-11, 0.999291, 0.000709485</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 5.49994555 -0.0245179 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49994555 -0.0245179 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(318.6371,360.4509) rotate(-45)"><title>8.1069e-07, 0.464001, 0.535998</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 2.805e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 2.805e-05 A 5.5 5.5 0 0 1 -5.3599106 1.2334333 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.3599106 1.2334333 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(303.4424,318.2561) rotate(-45)"><title>7.30329e-05, 0.426798, 0.573129</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499999450000001 0.00252395 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499999450000001 0.00252395 A 5.5 5.5 0 0 1 -4.92954605 2.4391752 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.92954605 2.4391752 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(322.4358,306.1766) rotate(-45)"><title>0.000303339, 0.315269, 0.684428</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999901 0.01048245 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999901 0.01048245 A 5.5 5.5 0 0 1 -2.2024403500000003 5.0397677 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.2024403500000003 5.0397677 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(364.2212,372.8089) rotate(-45)"><title>1.50888e-09, 0.996635, 0.00336456</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 5.4987713000000005 -0.1162623 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4987713000000005 -0.1162623 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(343.3285,301.7627) rotate(-45)"><title>0.000654418, 0.295716, 0.703629</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49995325 0.022614899999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49995325 0.022614899999999997 A 5.5 5.5 0 0 1 -1.5798871 5.2682025 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.5798871 5.2682025 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(292.9961,293.2692) rotate(-45)"><title>0.00630805, 0.214058, 0.779634</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49568085 0.21793365 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49568085 0.21793365 A 5.5 5.5 0 0 1 1.0181798 5.4049336 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.0181798 5.4049336 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(409.8053,364.2893) rotate(-45)"><title>9.66657e-06, 0.0131835, 0.986807</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.00033385 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.00033385 A 5.5 5.5 0 0 1 5.48111355 0.45540274999999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.48111355 0.45540274999999997 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(398.4093,343.4876) rotate(-45)"><title>0.000331835, 0.120528, 0.879141</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499987900000001 0.0114675 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499987900000001 0.0114675 A 5.5 5.5 0 0 1 3.98893825 3.78660425 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.98893825 3.78660425 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(440.1947,367.7876) rotate(-45)"><title>2.37303e-07, 0.974111, 0.0258883</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 8.25e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 8.25e-06 A 5.5 5.5 0 1 1 5.4273989 -0.8906963999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4273989 -0.8906963999999999 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(419.3020,333.9828) rotate(-45)"><title>0.00145532, 0.256311, 0.742233</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4997701 0.05029145 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4997701 0.05029145 A 5.5 5.5 0 0 1 -0.26828615 5.4934528 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.26828615 5.4934528 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(356.1490,269.2434) rotate(-45)"><title>0.118425, 0.117294, 0.764281</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.046383 3.7251555 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.046383 3.7251555 A 5.5 5.5 0 0 1 0.49284895 5.4778735 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.49284895 5.4778735 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(266.1680,228.6269) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(205.0331,141.7344) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(147.8749,78.3083) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(470.5841,316.9216) rotate(-45)"><title>0.00206121, 0.525143, 0.472796</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49953855 0.0712283 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49953855 0.0712283 A 5.5 5.5 0 1 1 -5.41985125 -0.9355274499999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.41985125 -0.9355274499999999 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(500.9735,260.6031) rotate(-45)"><title>0.0157065, 0.480283, 0.50401</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4732392 0.5418963 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4732392 0.5418963 A 5.5 5.5 0 0 1 -5.4982543 0.13857195 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4982543 0.13857195 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(485.7788,256.8958) rotate(-45)"><title>0.0196094, 0.460216, 0.520174</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.45830615 0.675939 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.45830615 0.675939 A 5.5 5.5 0 0 1 -5.4558724 0.6953116500000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4558724 0.6953116500000001 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(531.3629,307.8663) rotate(-45)"><title>8.50216e-05, 0.619109, 0.380806</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499999450000001 0.0029381 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499999450000001 0.0029381 A 5.5 5.5 0 1 1 -4.02834135 -3.74465795 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.02834135 -3.74465795 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(561.7523,295.3438) rotate(-45)"><title>0.000181454, 0.648765, 0.351054</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999967 0.00627055 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999967 0.00627055 A 5.5 5.5 0 1 1 -3.2622111499999997 -4.4280896 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.2622111499999997 -4.4280896 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(546.5576,294.6746) rotate(-45)"><title>0.000199051, 0.645658, 0.354143</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999956 0.00687885 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999956 0.00687885 A 5.5 5.5 0 1 1 -3.3475398 -4.36394035 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.3475398 -4.36394035 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(592.1416,333.5728) rotate(-45)"><title>8.10157e-07, 0.849563, 0.150436</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 2.805e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 2.805e-05 A 5.5 5.5 0 1 1 3.2206042 -4.45844245 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.2206042 -4.45844245 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(622.5310,358.0163) rotate(-45)"><title>1.16795e-08, 0.0945051, 0.905495</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 5.5e-07 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 5.5e-07 A 5.5 5.5 0 0 1 4.55853475 3.07729785 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.55853475 3.07729785 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(633.9271,338.6819) rotate(-45)"><title>1.69233e-07, 0.545142, 0.454858</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 6.0500000000000005e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 6.0500000000000005e-06 A 5.5 5.5 0 1 1 -5.2802469499999996 -1.5391541 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.2802469499999996 -1.5391541 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(683.3098,348.4066) rotate(-45)"><title>8.36495e-09, 0.701849, 0.298151</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 5.5e-07 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 5.5e-07 A 5.5 5.5 0 1 1 -1.6387013499999998 -5.2502054 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6387013499999998 -5.2502054 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(671.9138,340.8868) rotate(-45)"><title>5.04367e-08, 0.744364, 0.255636</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 1.6499999999999999e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 1.6499999999999999e-06 A 5.5 5.5 0 1 1 -0.19472805 -5.4965515 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.19472805 -5.4965515 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(652.9204,317.6193) rotate(-45)"><title>2.59879e-06, 0.705504, 0.294494</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 8.965e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 8.965e-05 A 5.5 5.5 0 1 1 -1.51764305 -5.28646965 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.51764305 -5.28646965 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(622.5310,309.6578) rotate(-45)"><title>1.69506e-05, 0.739005, 0.260978</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.00058575 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.00058575 A 5.5 5.5 0 1 1 -0.3790611 -5.4869221 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.3790611 -5.4869221 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(713.6992,373.6609) rotate(-45)"><title>7.9311e-12, 0.99914, 0.000860033</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 5.4999197 -0.02972035 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999197 -0.02972035 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(725.0952,352.9716) rotate(-45)"><title>8.63417e-07, 0.948213, 0.0517861</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 2.97e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 2.97e-05 A 5.5 5.5 0 1 1 5.21140895 -1.7581861 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.21140895 -1.7581861 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(673.8131,294.9703) rotate(-45)"><title>0.000518807, 0.713326, 0.286155</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49997085 0.0179289 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49997085 0.0179289 A 5.5 5.5 0 1 1 -1.23871275 -5.358692899999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.23871275 -5.358692899999999 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(610.1853,256.2370) rotate(-45)"><title>0.0179178, 0.52042, 0.461663</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.46518225 0.61788595 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.46518225 0.61788595 A 5.5 5.5 0 1 1 -5.3412051 -1.3120712 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.3412051 -1.3120712 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(789.6727,297.9091) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(778.2767,295.6879) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-95" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(764.9813,287.4906) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-96" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(687.5833,133.0547) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-97" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(586.6810,126.7849) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-98" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(367.2780,52.7049) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(425.0,42.0)"><text x="-204.98799999999997" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral probabilities under the no-regain model</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t928c07d6a98e4c80a243a909e6016590";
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
        })(modules["toyplot.coordinates.Axis"],"te0b0587ee01643788ef99c59417f5903",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0250000000000004, "min": -0.025000000000000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Smaller demonstrations: missing observations and fixed internal states

Missing data are not an extra biological state. In the first example below,
one tip is unknown, so the pruning calculation sums over its possible states.
In the second, an internal state is supplied as evidence, as one might do when
a fossil can be associated with that node. Such an observation constrains the
likelihood and should only be supplied when the placement and state are
supported; it is not a convenient way to force a preferred reconstruction.

Changing which observations are supplied changes the dataset. The likelihoods
below illustrate the API; comparing their AIC values would not be a valid
model comparison on the same observations. The reconstruction notebook develops
this example with before-and-after posterior plots.


```python
# Use object dtype so missing values do not alter the discrete state labels.
observations = tree.get_node_data("X").astype(object)
with_missing_tip = observations.copy()
with_missing_tip.iloc[0] = np.nan
missing_fit = tree.pcm.fit_discrete_ctmc(
    with_missing_tip, nstates=3, model="ER", state_names=states,
)

# An illustrative internal observation, not an inferred value reused as data.
with_fossil = observations.copy()
fossil_node = tree.treenode.children[0].idx
with_fossil.loc[fossil_node] = "B"
fossil_fit = tree.pcm.fit_discrete_ctmc(
    with_fossil, nstates=3, model="ER", state_names=states,
)
pd.DataFrame(
    {
        "tip data": {"nobs": fits["ER"].nobs, "q_AB": fits["ER"].qmatrix[0, 1]},
        "one missing tip": {"nobs": missing_fit.nobs, "q_AB": missing_fit.qmatrix[0, 1]},
        "added internal evidence": {"nobs": fossil_fit.nobs, "q_AB": fossil_fit.qmatrix[0, 1]},
    }
).T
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
      <th>nobs</th>
      <th>q_AB</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>tip data</th>
      <td>50.0</td>
      <td>0.575352</td>
    </tr>
    <tr>
      <th>one missing tip</th>
      <td>49.0</td>
      <td>0.578955</td>
    </tr>
    <tr>
      <th>added internal evidence</th>
      <td>51.0</td>
      <td>0.602179</td>
    </tr>
  </tbody>
</table>
</div>



## Practical interpretation

Before drawing a biological conclusion, inspect the fitted Q and root prior,
check convergence and search boundaries, and consider whether the dataset can
identify six rates. A finite likelihood can still describe a nearly saturated
process with a poorly determined upper rate. If the rate is high enough that
branch endpoints have almost lost memory of their ancestors, still higher
rates may fit nearly equally well.

Impossible data under fixed constraints have log likelihood `-inf` and cannot
receive normalized model weights. Reconstruction raises an explicit error
because no conditional posterior exists in that case. Conversely, a very small
but possible likelihood is evaluated in the log domain; it is not rounded up
to a probability floor. Both distinctions matter when adding irreversible
constraints or observations on zero-length branches.

## Validation and comparison with R

**Exact checks.** Small-tree likelihoods and ancestral probabilities are checked by explicitly enumerating state assignments, independently of pruning. The cases include missing tips, observed internal states, separate root priors, state ordering, and fixed-rate constraints. A 1,200-tip polytomy checks a likelihood below ordinary floating-point probability range and normalized ancestral probabilities. Impossible data remain impossible rather than being assigned a clipped finite likelihood. Relevant stochastic-mapping regressions cover uniformization and rejection.

**Recovery and limits.** All discrete confirmation fits converged in the recorded study of two-state ER, SYM, and ARD models, with 64 replicates per model at 64 tips across varied tree shapes and branch units. Saturated realizations nevertheless produced extremely large fitted rates and consequently large mean error and RMSE. A finite converged likelihood is not evidence that an absolute rate is well identified. Those two-state comparisons do not establish recovery for the three-state SYM/ARD or irreversible configurations demonstrated above. With two states, ER and SYM have the same rate constraint.

**R comparison.** No direct matched R benchmark of CTMC parameter optimization or ancestral posteriors is included in the stored fixtures. The evidence here is analytic enumeration, numerical regressions, and the stated simulation study. It does not establish equivalence or superiority to an R implementation.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1981). [Evolutionary trees from DNA sequences: a maximum likelihood approach](https://pubmed.ncbi.nlm.nih.gov/7288891/). *Journal of Molecular Evolution*, 17, 368–376. The pruning framework for calculating likelihoods on a tree.

- Lewis, P. O. (2001). [A likelihood approach to estimating phylogeny from discrete morphological character data](https://pubmed.ncbi.nlm.nih.gov/12116640/). *Systematic Biology*, 50, 913–925. The Mk framework for discrete morphological evolution. Its phylogeny-estimation and ascertainment context differs from fitting a supplied tree and character here.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Igic, B., Bohs, L., & Kohn, J. R. (2006). [Ancient polymorphism reveals unidirectional breeding system shifts](https://doi.org/10.1073/pnas.0506283103). *PNAS*, 103, 1359–1363. A biological example of testing directional change; the A/B/C demonstration here is synthetic.
