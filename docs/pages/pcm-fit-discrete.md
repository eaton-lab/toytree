<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit discrete traits with a CTMC model (ML)

This page shows how to use the method `fit_discrete_ctmc` to fit and compare models
of evolution of a discrete trait on a phylogeny using maximum likelihood.
It fits a discrete-state continuous-time Markov model. We observe a character
at the tips—such as a developmental state, a habitat category, or the presence
of a structure—and ask which model of change could have produced its
distribution across related species.

The tree matters because observations from close relatives are not independent
replicates of evolution. A cluster of species in state "A" may descend from one
ancestor in that state. CTMC likelihood calculations sum over the possible
unobserved ancestral states and changes along the branches instead of counting
every tip as an independent transition.

We will first simulate a **three-state character under equal rates**, visualize
it on a birth–death tree, and compare ER, SYM, and ARD. We will then examine the
fitted parameters—not just the winning model—and work through an irreversible
example motivated by Dollo's law. Smaller examples explain root priors, fixed
rates, missing observations, and fossil constraints.

For more about generating characters, see [simulate discrete traits](pcm-simulate-discrete.md).
For marginal ancestral probabilities and their visualization, see
[ancestral state reconstruction](pcm-asr-discrete-ctmc.md).

## Rate models: what is allowed to differ?

A CTMC is described by a rate matrix $Q$. Entry $q_{ij}$ is the instantaneous
rate of moving **from row state i to column state j**. Rates are in units of changes
per branch length unit. The diagonal is defined by $q_{ii}=-\sum_{j\ne i}q_{ij}$, so rows
sum to zero. The negative on the diagonal is the total rate of leaving that state.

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
```

## Example: 3-state ER model

Here we generate a random birth death tree with a total crown height of 3 units. Let's assume
our units mean millions of years.
We next simulate a 3-state trait "X" on this tree under equal transition rates.

Consider the ``rate_scalar`` parameter here, which has a default value of 1.0.
This means 1.0 transitions *to each other state* per branch length unit (Myr)
while a lineage occupies its current state. There are two possible destinations
from every state, therefore the total exit rate is 2.0 per Myr, and the expected
number of events along a 3-Myr path is 6.0 under this ER model. That would be a
very high number of transitions on this tree. Therefore, for this example we instead
set the rate_scalar to 0.2, which corresponds to 1.2 transitions along each root to
tip path. This will leave greater phylogenetic signal in the data.


```python
# Simulate a birth–death tree with a crown age of 3.0, treated as Myr.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=50,
    birth_rate=1.0,
    death_rate=0.1,
    crown_age=3.0,
    seed=12345,
)

# Simulate a 3-state character and store the observed tip states as a feature named X.
tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ER",
    state_labels=["A", "B", "C"],
    rate_scalar=0.2,
    name="X",
    inplace=True,
    tips_only=True,
    seed=12345,
)

# show the states for a few nodes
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
      <td>C</td>
    </tr>
    <tr>
      <th>6</th>
      <td>r44</td>
      <td>B</td>
    </tr>
    <tr>
      <th>7</th>
      <td>r38</td>
      <td>A</td>
    </tr>
    <tr>
      <th>8</th>
      <td>r41</td>
      <td>A</td>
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

Take a moment to look for runs of closely related tips sharing a state. If you see very little phylogenetic signal (similarity) among close relatives, then the rate of transitions may be very high relative to the branch lengths of the tree. (Go ahead and modify the rate_scalar above and repeat this visualization to examine its affect). Here only tip states are colored. The internal states have deliberately been left unobserved.


```python
# draw the tree
canvas, axes, mark = tree.draw(
    width=650,
    height=350,
    layout="d",
    label="Trait X generated under ER",
    scale_bar=True,
)

# add node markers
nmarks = tree.annotate.add_tip_markers(
    axes=axes,
    size=8,
    color=("X", "Set2"),
    mask=(True, False, False),
);

# add legend
tree.annotate.add_legend_from_annotation_marker(axes, nmarks, label="X state");
```


<div class="toyplot" id="t335e678bafd94e4eac47277ab97c2276" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="350.0px" viewBox="0 0 650.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t810f6262146747b5a3c6d04c8870225f"><g class="toyplot-coordinates-Cartesian" id="tc830a46579b74ccdb872f078be5917d4"><clipPath id="t1f9fa924a9ec48a485bab21c78f44fc1"><rect x="34.987693330992236" y="50.0" width="550.0" height="250.0"></rect></clipPath><g clip-path="url(#t1f9fa924a9ec48a485bab21c78f44fc1)"></g><g class="toyplot-coordinates-Axis" id="tc3e7f77ad9a1422086a64a0f1a6a4bfd" transform="translate(34.987693330992236,300.0)rotate(-90.0)"><line x1="32.27350440196563" y1="0" x2="249.00205614094102" y2="0" style=""></line><g><line x1="32.27350440196563" y1="0" x2="32.27350440196563" y2="5.0" style=""></line><line x1="104.51635498162409" y1="0" x2="104.51635498162409" y2="5.0" style=""></line><line x1="176.75920556128256" y1="0" x2="176.75920556128256" y2="5.0" style=""></line><line x1="249.00205614094102" y1="0" x2="249.00205614094102" y2="5.0" style=""></line></g><g><g transform="translate(32.27350440196563,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(104.51635498162409,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(176.75920556128256,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(249.00205614094102,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8c60071b0c3e4dfa8fd0ad4504cbc414"><clipPath id="ta3366bc83bf741d0b95cd4887cf7b6d7"><rect x="35.0" y="35.0" width="580.0" height="280.0"></rect></clipPath><g clip-path="url(#ta3366bc83bf741d0b95cd4887cf7b6d7)"><g class="toytree-mark-Toytree" id="tb5d7c4e33f2a47e499e38c0e31e41e80"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 75.5 163.1 L 57.2 163.1 L 57.2 267.7" id="56,0" style=""></path><path d="M 71.9 240.8 L 67.0 240.8 L 67.0 267.7" id="50,1" style=""></path><path d="M 71.9 240.8 L 76.8 240.8 L 76.8 267.7" id="50,2" style=""></path><path d="M 94.0 240.2 L 86.7 240.2 L 86.7 267.7" id="52,3" style=""></path><path d="M 101.4 253.1 L 96.5 253.1 L 96.5 267.7" id="51,4" style=""></path><path d="M 101.4 253.1 L 106.3 253.1 L 106.3 267.7" id="51,5" style=""></path><path d="M 105.1 214.2 L 116.1 214.2 L 116.1 267.7" id="53,6" style=""></path><path d="M 115.5 192.8 L 126.0 192.8 L 126.0 267.7" id="54,7" style=""></path><path d="M 105.6 123.4 L 135.8 123.4 L 135.8 267.7" id="57,8" style=""></path><path d="M 150.5 247.3 L 145.6 247.3 L 145.6 267.7" id="58,9" style=""></path><path d="M 150.5 247.3 L 155.4 247.3 L 155.4 267.7" id="58,10" style=""></path><path d="M 170.2 221.4 L 165.3 221.4 L 165.3 267.7" id="60,11" style=""></path><path d="M 170.2 221.4 L 175.1 221.4 L 175.1 267.7" id="60,12" style=""></path><path d="M 189.8 261.2 L 184.9 261.2 L 184.9 267.7" id="61,13" style=""></path><path d="M 189.8 261.2 L 194.7 261.2 L 194.7 267.7" id="61,14" style=""></path><path d="M 209.5 255.9 L 204.5 255.9 L 204.5 267.7" id="63,15" style=""></path><path d="M 209.5 255.9 L 214.4 255.9 L 214.4 267.7" id="63,16" style=""></path><path d="M 229.1 261.9 L 224.2 261.9 L 224.2 267.7" id="65,17" style=""></path><path d="M 229.1 261.9 L 234.0 261.9 L 234.0 267.7" id="65,18" style=""></path><path d="M 236.5 253.7 L 243.8 253.7 L 243.8 267.7" id="66,19" style=""></path><path d="M 258.6 248.3 L 253.7 248.3 L 253.7 267.7" id="68,20" style=""></path><path d="M 258.6 248.3 L 263.5 248.3 L 263.5 267.7" id="68,21" style=""></path><path d="M 265.9 144.2 L 273.3 144.2 L 273.3 267.7" id="69,22" style=""></path><path d="M 274.5 131.3 L 283.1 131.3 L 283.1 267.7" id="70,23" style=""></path><path d="M 297.9 260.9 L 293.0 260.9 L 293.0 267.7" id="71,24" style=""></path><path d="M 297.9 260.9 L 302.8 260.9 L 302.8 267.7" id="71,25" style=""></path><path d="M 317.5 247.5 L 312.6 247.5 L 312.6 267.7" id="72,26" style=""></path><path d="M 317.5 247.5 L 322.4 247.5 L 322.4 267.7" id="72,27" style=""></path><path d="M 337.2 258.3 L 332.3 258.3 L 332.3 267.7" id="74,28" style=""></path><path d="M 337.2 258.3 L 342.1 258.3 L 342.1 267.7" id="74,29" style=""></path><path d="M 356.8 246.6 L 351.9 246.6 L 351.9 267.7" id="76,30" style=""></path><path d="M 356.8 246.6 L 361.7 246.6 L 361.7 267.7" id="76,31" style=""></path><path d="M 376.5 250.8 L 371.6 250.8 L 371.6 267.7" id="78,32" style=""></path><path d="M 376.5 250.8 L 381.4 250.8 L 381.4 267.7" id="78,33" style=""></path><path d="M 396.1 250.2 L 391.2 250.2 L 391.2 267.7" id="82,34" style=""></path><path d="M 396.1 250.2 L 401.0 250.2 L 401.0 267.7" id="82,35" style=""></path><path d="M 403.5 194.3 L 410.8 194.3 L 410.8 267.7" id="83,36" style=""></path><path d="M 431.7 228.1 L 420.7 228.1 L 420.7 267.7" id="87,37" style=""></path><path d="M 435.4 246.0 L 430.5 246.0 L 430.5 267.7" id="85,38" style=""></path><path d="M 435.4 246.0 L 440.3 246.0 L 440.3 267.7" id="85,39" style=""></path><path d="M 442.8 241.8 L 450.1 241.8 L 450.1 267.7" id="86,40" style=""></path><path d="M 468.6 193.8 L 460.0 193.8 L 460.0 267.7" id="90,41" style=""></path><path d="M 477.2 225.2 L 469.8 225.2 L 469.8 267.7" id="89,42" style=""></path><path d="M 484.5 239.4 L 479.6 239.4 L 479.6 267.7" id="88,43" style=""></path><path d="M 484.5 239.4 L 489.4 239.4 L 489.4 267.7" id="88,44" style=""></path><path d="M 504.2 234.0 L 499.3 234.0 L 499.3 267.7" id="91,45" style=""></path><path d="M 504.2 234.0 L 509.1 234.0 L 509.1 267.7" id="91,46" style=""></path><path d="M 502.6 187.7 L 518.9 187.7 L 518.9 267.7" id="93,47" style=""></path><path d="M 533.6 239.5 L 528.7 239.5 L 528.7 267.7" id="94,48" style=""></path><path d="M 533.6 239.5 L 538.6 239.5 L 538.6 267.7" id="94,49" style=""></path><path d="M 93.7 179.6 L 71.9 179.6 L 71.9 240.8" id="55,50" style=""></path><path d="M 94.0 240.2 L 101.4 240.2 L 101.4 253.1" id="52,51" style=""></path><path d="M 105.1 214.2 L 94.0 214.2 L 94.0 240.2" id="53,52" style=""></path><path d="M 115.5 192.8 L 105.1 192.8 L 105.1 214.2" id="54,53" style=""></path><path d="M 93.7 179.6 L 115.5 179.6 L 115.5 192.8" id="55,54" style=""></path><path d="M 75.5 163.1 L 93.7 163.1 L 93.7 179.6" id="56,55" style=""></path><path d="M 105.6 123.4 L 75.5 123.4 L 75.5 163.1" id="57,56" style=""></path><path d="M 128.1 101.9 L 105.6 101.9 L 105.6 123.4" id="59,57" style=""></path><path d="M 128.1 101.9 L 150.5 101.9 L 150.5 247.3" id="59,58" style=""></path><path d="M 266.4 51.0 L 128.1 51.0 L 128.1 101.9" id="98,59" style=""></path><path d="M 180.0 206.1 L 170.2 206.1 L 170.2 221.4" id="62,60" style=""></path><path d="M 180.0 206.1 L 189.8 206.1 L 189.8 261.2" id="62,61" style=""></path><path d="M 194.7 205.6 L 180.0 205.6 L 180.0 206.1" id="64,62" style=""></path><path d="M 194.7 205.6 L 209.5 205.6 L 209.5 255.9" id="64,63" style=""></path><path d="M 215.6 181.8 L 194.7 181.8 L 194.7 205.6" id="67,64" style=""></path><path d="M 236.5 253.7 L 229.1 253.7 L 229.1 261.9" id="66,65" style=""></path><path d="M 215.6 181.8 L 236.5 181.8 L 236.5 253.7" id="67,66" style=""></path><path d="M 265.9 108.0 L 215.6 108.0 L 215.6 181.8" id="81,67" style=""></path><path d="M 265.9 144.2 L 258.6 144.2 L 258.6 248.3" id="69,68" style=""></path><path d="M 274.5 131.3 L 265.9 131.3 L 265.9 144.2" id="70,69" style=""></path><path d="M 316.3 109.6 L 274.5 109.6 L 274.5 131.3" id="80,70" style=""></path><path d="M 307.7 240.4 L 297.9 240.4 L 297.9 260.9" id="73,71" style=""></path><path d="M 307.7 240.4 L 317.5 240.4 L 317.5 247.5" id="73,72" style=""></path><path d="M 322.4 237.8 L 307.7 237.8 L 307.7 240.4" id="75,73" style=""></path><path d="M 322.4 237.8 L 337.2 237.8 L 337.2 258.3" id="75,74" style=""></path><path d="M 339.6 226.9 L 322.4 226.9 L 322.4 237.8" id="77,75" style=""></path><path d="M 339.6 226.9 L 356.8 226.9 L 356.8 246.6" id="77,76" style=""></path><path d="M 358.0 206.1 L 339.6 206.1 L 339.6 226.9" id="79,77" style=""></path><path d="M 358.0 206.1 L 376.5 206.1 L 376.5 250.8" id="79,78" style=""></path><path d="M 316.3 109.6 L 358.0 109.6 L 358.0 206.1" id="80,79" style=""></path><path d="M 265.9 108.0 L 316.3 108.0 L 316.3 109.6" id="81,80" style=""></path><path d="M 334.7 104.5 L 265.9 104.5 L 265.9 108.0" id="84,81" style=""></path><path d="M 403.5 194.3 L 396.1 194.3 L 396.1 250.2" id="83,82" style=""></path><path d="M 334.7 104.5 L 403.5 104.5 L 403.5 194.3" id="84,83" style=""></path><path d="M 404.8 97.2 L 334.7 97.2 L 334.7 104.5" id="97,84" style=""></path><path d="M 442.8 241.8 L 435.4 241.8 L 435.4 246.0" id="86,85" style=""></path><path d="M 431.7 228.1 L 442.8 228.1 L 442.8 241.8" id="87,86" style=""></path><path d="M 474.9 142.0 L 431.7 142.0 L 431.7 228.1" id="96,87" style=""></path><path d="M 477.2 225.2 L 484.5 225.2 L 484.5 239.4" id="89,88" style=""></path><path d="M 468.6 193.8 L 477.2 193.8 L 477.2 225.2" id="90,89" style=""></path><path d="M 486.4 192.1 L 468.6 192.1 L 468.6 193.8" id="92,90" style=""></path><path d="M 486.4 192.1 L 504.2 192.1 L 504.2 234.0" id="92,91" style=""></path><path d="M 502.6 187.7 L 486.4 187.7 L 486.4 192.1" id="93,92" style=""></path><path d="M 518.1 157.5 L 502.6 157.5 L 502.6 187.7" id="95,93" style=""></path><path d="M 518.1 157.5 L 533.6 157.5 L 533.6 239.5" id="95,94" style=""></path><path d="M 474.9 142.0 L 518.1 142.0 L 518.1 157.5" id="96,95" style=""></path><path d="M 404.8 97.2 L 474.9 97.2 L 474.9 142.0" id="97,96" style=""></path><path d="M 266.4 51.0 L 404.8 51.0 L 404.8 97.2" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1877,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(67.0116,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(76.8354,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(86.6593,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(96.4832,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(106.307,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(116.131,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r44</text></g><g class="toytree-TipLabel" transform="translate(125.955,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(135.779,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r41</text></g><g class="toytree-TipLabel" transform="translate(145.603,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(155.426,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r42</text></g><g class="toytree-TipLabel" transform="translate(165.25,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r47</text></g><g class="toytree-TipLabel" transform="translate(175.074,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(184.898,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(194.722,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(204.546,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(214.37,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(224.193,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(234.017,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(243.841,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r45</text></g><g class="toytree-TipLabel" transform="translate(253.665,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(263.489,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(273.313,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(283.137,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(292.961,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(302.784,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(312.608,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(322.432,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(332.256,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(342.08,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(351.904,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r43</text></g><g class="toytree-TipLabel" transform="translate(361.728,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(371.551,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(381.375,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(391.199,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(401.023,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(410.847,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(420.671,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(430.495,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(440.319,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r49</text></g><g class="toytree-TipLabel" transform="translate(450.142,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r48</text></g><g class="toytree-TipLabel" transform="translate(459.966,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(469.79,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(479.614,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(489.438,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r40</text></g><g class="toytree-TipLabel" transform="translate(499.262,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(509.086,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r46</text></g><g class="toytree-TipLabel" transform="translate(518.909,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(528.733,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(538.557,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g><g class="toytree-Annotation-Markers" id="taf9fc2778bb84d2fa8b0d39ef45e6b03" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(57.1877,267.726)"><circle r="4.0"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(67.0116,267.726)"><circle r="4.0"></circle></g><g id="Mark-2" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(76.8354,267.726)"><circle r="4.0"></circle></g><g id="Mark-3" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(86.6593,267.726)"><circle r="4.0"></circle></g><g id="Mark-4" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(96.4832,267.726)"><circle r="4.0"></circle></g><g id="Mark-5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(106.307,267.726)"><circle r="4.0"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(116.131,267.726)"><circle r="4.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(125.955,267.726)"><circle r="4.0"></circle></g><g id="Mark-8" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(135.779,267.726)"><circle r="4.0"></circle></g><g id="Mark-9" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(145.603,267.726)"><circle r="4.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(155.426,267.726)"><circle r="4.0"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(165.25,267.726)"><circle r="4.0"></circle></g><g id="Mark-12" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(175.074,267.726)"><circle r="4.0"></circle></g><g id="Mark-13" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(184.898,267.726)"><circle r="4.0"></circle></g><g id="Mark-14" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(194.722,267.726)"><circle r="4.0"></circle></g><g id="Mark-15" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(204.546,267.726)"><circle r="4.0"></circle></g><g id="Mark-16" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(214.37,267.726)"><circle r="4.0"></circle></g><g id="Mark-17" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(224.193,267.726)"><circle r="4.0"></circle></g><g id="Mark-18" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(234.017,267.726)"><circle r="4.0"></circle></g><g id="Mark-19" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(243.841,267.726)"><circle r="4.0"></circle></g><g id="Mark-20" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(253.665,267.726)"><circle r="4.0"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(263.489,267.726)"><circle r="4.0"></circle></g><g id="Mark-22" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(273.313,267.726)"><circle r="4.0"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(283.137,267.726)"><circle r="4.0"></circle></g><g id="Mark-24" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(292.961,267.726)"><circle r="4.0"></circle></g><g id="Mark-25" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(302.784,267.726)"><circle r="4.0"></circle></g><g id="Mark-26" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(312.608,267.726)"><circle r="4.0"></circle></g><g id="Mark-27" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(322.432,267.726)"><circle r="4.0"></circle></g><g id="Mark-28" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(332.256,267.726)"><circle r="4.0"></circle></g><g id="Mark-29" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(342.08,267.726)"><circle r="4.0"></circle></g><g id="Mark-30" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(351.904,267.726)"><circle r="4.0"></circle></g><g id="Mark-31" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(361.728,267.726)"><circle r="4.0"></circle></g><g id="Mark-32" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(371.551,267.726)"><circle r="4.0"></circle></g><g id="Mark-33" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(381.375,267.726)"><circle r="4.0"></circle></g><g id="Mark-34" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(391.199,267.726)"><circle r="4.0"></circle></g><g id="Mark-35" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(401.023,267.726)"><circle r="4.0"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(410.847,267.726)"><circle r="4.0"></circle></g><g id="Mark-37" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(420.671,267.726)"><circle r="4.0"></circle></g><g id="Mark-38" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(430.495,267.726)"><circle r="4.0"></circle></g><g id="Mark-39" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(440.319,267.726)"><circle r="4.0"></circle></g><g id="Mark-40" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(450.142,267.726)"><circle r="4.0"></circle></g><g id="Mark-41" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(459.966,267.726)"><circle r="4.0"></circle></g><g id="Mark-42" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(469.79,267.726)"><circle r="4.0"></circle></g><g id="Mark-43" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(479.614,267.726)"><circle r="4.0"></circle></g><g id="Mark-44" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(489.438,267.726)"><circle r="4.0"></circle></g><g id="Mark-45" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(499.262,267.726)"><circle r="4.0"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(509.086,267.726)"><circle r="4.0"></circle></g><g id="Mark-47" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(518.909,267.726)"><circle r="4.0"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(528.733,267.726)"><circle r="4.0"></circle></g><g id="Mark-49" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(538.557,267.726)"><circle r="4.0"></circle></g></g><g id="t58aac151e72e4c7eaab3f4d8d61a53ee" class="toytree-Annotation-Legend" transform="translate(567.4742015089014,140.96221972854667)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(12.957,-15.2)"><text x="-19.674" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X state</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-90.24399999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait X generated under ER</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t810f6262146747b5a3c6d04c8870225f";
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
        })(modules["toyplot.coordinates.Axis"],"tc3e7f77ad9a1422086a64a0f1a6a4bfd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.013813738675201, "min": -0.44673630875596887}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fitting models

The primary inference method in this notebook is `fit_discrete_ctmc`.

### Input expectations

Data can be a `pandas.Series` indexed by tip names or node indices, or a string
feature name if values are stored on the tree. These inputs require that the data
is linked to node labels so that reordering the data does not affect the fit.
Duplicate or ambiguous identities are rejected. A missing value (`np.nan`) contributes
no state restriction at a node and is marginalized in the likelihood.

`state_labels` fixes the ordering of Q rows, Q columns, and root probabilities.
We pass it explicitly below so that interpretation does not depend on an
implicit label ordering. The tree must have finite, nonnegative branch lengths.
A zero-length branch allows no state change.

### Fit ER, SYM, and ARD

Here we call `fit_discrete_ctmc` three times.
Each call fits the same observations with different equality constraints Q
(i.e., different `model` settings).
The fitted object includes the log likelihood, the number of free rate
parameters, the Q matrix, and optimization diagnostics. Here we let each model
use its default root prior, derived from its stationary distribution. A later
example instead specifies the same known root state for every candidate.

State identities travel separately from node identities. The fitter reads
state order from trait metadata, pandas categorical categories, or labeled
rate/prior inputs; otherwise it sorts the observed state labels. You do not
need to repeat `state_labels` for the simulated feature above. If your model
includes states absent from the observations, declare the complete set when
attaching the data, using `metadata={"state_labels": (...)}`, or supply
`state_labels` explicitly.

A `fixed_rates` DataFrame and a state-indexed `root_prior` Series align by
label, even if their rows or columns are rearranged. Raw arrays require an
order established by explicit labels or metadata. This prevents a zero rate
or root prior from silently applying to the wrong state. See
[feature metadata](core-data.md#feature-metadata) for importing empirical data.



```python
# Keep each result so that we can inspect it after comparing the models.
fits = {}
for model in ["ER", "SYM", "ARD"]:
    fits[model] = tree.pcm.fit_discrete_ctmc(
        data="X",
        nstates=3,
        model=model,
    )

# show an example model fit object
fits["ER"]
```




    PCMDiscreteCTMCFitResult(
      model=ER, nstates=3, nobs=50, nparams=1
      log_likelihood=-40.7047
      converged=True, boundary=False
      state_labels=('A', 'B', 'C')
      state_frequencies=[0.3333, 0.3333, 0.3333]
      root_prior=[0.3333, 0.3333, 0.3333]
      qmatrix=<DataFrame 3x3>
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
realization. Inspect the differences and weights.
We use AIC below and show AICc alongside it.
Undefined AICc values are flagged when `n <= k + 1`.

`aic_table` reads `nobs` from the fitted results, so we do not need to enter the
sample size again. For these tip-only data, it is the number of observed tips.
More generally, discrete fits count nonmissing observations at both tips and
internal nodes; missing states do not contribute to this count. The stored
counts must agree across candidates. You can supply `nobs` explicitly to use a
different sample-size convention, but comparisons still require fits to the
same observations. This count is not an estimate of an effective number of
independent observations.


```python
# generate a AIC table from a list of model fit objects
comparison = toytree.pcm.aic_table(
    list(fits.values()),
    rank_by="AIC",
)

# display the table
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
      <td>-40.704698</td>
      <td>1</td>
      <td>83.409396</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>83.492729</td>
      <td>0.000000</td>
      <td>0.739369</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.785704</td>
      <td>1.000000</td>
      <td>0.739369</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>-39.821755</td>
      <td>3</td>
      <td>85.643509</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>86.165249</td>
      <td>2.234114</td>
      <td>0.241952</td>
      <td>3.055847</td>
      <td>2.672520</td>
      <td>0.206504</td>
      <td>3.804786</td>
      <td>0.241952</td>
      <td>3.055847</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-39.383092</td>
      <td>6</td>
      <td>90.766184</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>92.719672</td>
      <td>7.356788</td>
      <td>0.018679</td>
      <td>39.582781</td>
      <td>9.226943</td>
      <td>0.007792</td>
      <td>100.833610</td>
      <td>0.018679</td>
      <td>39.582781</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>



The best fit in this case is the "ER" model, selected by both AIC and AICc. It is important to also check that
the model fits converged, which you can see in the table above (`converged=True`). You can also interrogate attributes
of the model objects themselves to find more information about the model optimization diagnostics.

## Interpret the fitted parameters

Display Q to see the estimated instantaneous transition rates.
In ER, every off-diagonal entry is the same fitted value.
In SYM, compare mirrored entries across the diagonal. In
ARD, compare both directions for each pair.

The fitted `qmatrix` is the complete CTMC generator: each off-diagonal entry
is an **instantaneous transition rate per branch-length unit**, and each
diagonal is minus the sum of the other entries in its row. For example, if
branches are measured in millions of years, an entry of 0.5 is a transition
rate of 0.5 per million years. These are rates, not probabilities; the
probability of a transition over an interval also depends on its duration and
on other possible changes along the way, which we demonstrate further below.

Note that `qmatrix` is already in branch length units. This is different
from the simulation framework where we define `relative_rates` and `rate_scalar`
together to specify the generating rates.

The returned `qmatrix` is a labeled DataFrame. Use
`fit.qmatrix.loc["A", "B"]` to read the rate A → B. For positional access use
`.iloc[i, j]`; for numerical code requiring an array use `.to_numpy()`.
Its row and column order matches `fit.state_labels`, which also defines
posterior tuple positions.


### Compare rates under different models
Below we can see that the inferred rates are closest to the true generating rate in this example dataset (0.2) under the "ER" model, and vary more widely acros the other models.


```python
generating_rate = 0.2
states = fits["ER"].state_labels
state_colors = dict(zip(states, toyplot.color.brewer.palette("Set2")))

# Compare the fitted rate to the known generating rate per destination per Myr.
pd.DataFrame(
    {
        "ER": [fits["ER"].qmatrix.loc[states[i], states[j]] for i in range(3) for j in range(3) if i != j],
        "SYM": [fits["SYM"].qmatrix.loc[states[i], states[j]] for i in range(3) for j in range(3) if i != j],
        "ARD": [fits["ARD"].qmatrix.loc[states[i], states[j]] for i in range(3) for j in range(3) if i != j],
        "generating rate": generating_rate,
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
      <td>0.239474</td>
      <td>0.082400</td>
      <td>0.071533</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>A → C</th>
      <td>0.239474</td>
      <td>0.285463</td>
      <td>0.214349</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>B → A</th>
      <td>0.239474</td>
      <td>0.082400</td>
      <td>0.126129</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>B → C</th>
      <td>0.239474</td>
      <td>0.441582</td>
      <td>0.519387</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>C → A</th>
      <td>0.239474</td>
      <td>0.285463</td>
      <td>0.361622</td>
      <td>0.2</td>
    </tr>
    <tr>
      <th>C → B</th>
      <td>0.239474</td>
      <td>0.441582</td>
      <td>0.374039</td>
      <td>0.2</td>
    </tr>
  </tbody>
</table>
</div>



The fitted `qmatrix` is a labeled DataFrame. Rows identify the starting
state and columns identify the destination. Its axis order is recorded in
`state_labels`, which also defines the positions in ancestral probability tuples.


```python
best_name = comparison.iloc[0]["model"]
best_fit = fits[best_name]

# Rows are starting states; columns are destination states.
Q = best_fit.qmatrix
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
      <th>to_state</th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>from_state</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>-0.478948</td>
      <td>0.239474</td>
      <td>0.239474</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.239474</td>
      <td>-0.478948</td>
      <td>0.239474</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.239474</td>
      <td>0.239474</td>
      <td>-0.478948</td>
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
      <td>0.478948</td>
      <td>2.087907</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.478948</td>
      <td>2.087907</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.478948</td>
      <td>2.087907</td>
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
      <td>0.798818</td>
      <td>0.100591</td>
      <td>0.100591</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.100591</td>
      <td>0.798818</td>
      <td>0.100591</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.100591</td>
      <td>0.100591</td>
      <td>0.798818</td>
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
    axes.plot(times, probabilities_from_A[:, column], color=state_colors[state]);
```


<div class="toyplot" id="t7fa25cd18a544732b3a09a813d50ca1a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="340.0px" viewBox="0 0 720.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tcd0a7ed8bc5044b7af00dcde841ee7e9"><g class="toyplot-coordinates-Cartesian" id="t6e4298edabe546919cba66107055eb1f"><clipPath id="tfbbde41a508944c4b8bd2991909e414c"><rect x="40.0" y="40.0" width="640.0" height="260.0"></rect></clipPath><g clip-path="url(#tfbbde41a508944c4b8bd2991909e414c)"><g class="toyplot-mark-Plot" style="fill:none" id="t7a72682089c94f79ae4d13927f7103b6"><g class="toyplot-Series"><path d="M 50.0 50.0 L 56.26262626262626 53.44561949410567 L 62.525252525252526 56.81703715259783 L 68.78787878787878 60.115850921047006 L 75.05050505050505 63.343624333071254 L 81.31313131313132 66.50188725140157 L 87.57575757575758 69.59213659298874 L 93.83838383838383 72.61583703849449 L 100.1010101010101 75.57442172650423 L 106.36363636363635 78.4692929327891 L 112.62626262626263 81.30182273494088 L 118.88888888888889 84.07335366269308 L 125.15151515151516 86.78519933423792 L 131.4141414141414 89.43864507883976 L 137.67676767676767 92.03494854604064 L 143.93939393939394 94.57534030174651 L 150.2020202020202 97.0610244114766 L 156.46464646464648 99.49317901105246 L 162.72727272727272 101.87295686499724 L 168.98989898989902 104.20148591290955 L 175.25252525252526 106.47986980407137 L 181.5151515151515 108.70918842054292 L 187.77777777777777 110.89049838899265 L 194.04040404040404 113.02483358150509 L 200.3030303030303 115.11320560560324 L 206.56565656565658 117.15660428371905 L 212.8282828282828 119.15599812233768 L 219.09090909090912 121.11233477103922 L 225.35353535353534 123.0265414716545 L 231.61616161616163 124.89952549774863 L 237.87878787878788 126.73217458463986 L 244.14141414141415 128.52535735015832 L 250.40404040404042 130.27992370634323 L 256.66666666666663 131.99670526227456 L 262.92929292929296 133.6765157182294 L 269.19191919191917 135.32015125135024 L 275.45454545454544 136.9283908930078 L 281.7171717171717 138.50199689803733 L 287.97979797979804 140.04171510602328 L 294.24242424242425 141.5482752948038 L 300.5050505050505 143.0223915263624 L 306.76767676767673 144.4647624852708 L 313.03030303030306 145.87607180984327 L 319.2929292929293 147.25698841615974 L 325.55555555555554 148.60816681511085 L 331.8181818181818 149.93024742261545 L 338.0808080808081 151.2238568631576 L 344.34343434343435 152.48960826678663 L 350.6060606060606 153.72810155972172 L 356.86868686868684 154.9399237486977 L 363.13131313131316 156.12564919918788 L 369.3939393939394 157.28583990763514 L 375.6565656565656 158.42104576782054 L 381.9191919191919 159.53180483149544 L 388.18181818181824 160.61864356340124 L 394.44444444444446 161.68207709079698 L 400.70707070707067 162.7226094476135 L 406.969696969697 163.74073381334944 L 413.23232323232327 164.73693274682284 L 419.4949494949495 165.71167841488887 L 425.75757575757575 166.6654328162319 L 432.0202020202021 167.59864800033833 L 438.28282828282835 168.51176628175375 L 444.54545454545456 169.40522044972622 L 450.80808080808083 170.27943397333468 L 457.07070707070704 171.13482120219953 L 463.3333333333333 171.9717875628721 L 469.59595959595964 172.7907297509931 L 475.85858585858585 173.59203591931453 L 482.12121212121207 174.37608586167144 L 488.3838383838384 175.14325119299252 L 494.6464646464646 175.89389552543355 L 500.9090909090908 176.62837464071833 L 507.1717171717172 177.3470366587679 L 513.4343434343434 178.05022220269836 L 519.6969696969697 178.73826456026543 L 525.9595959595961 179.4114898418324 L 532.2222222222222 180.07021713493634 L 538.4848484848485 180.71475865552515 L 544.7474747474747 181.3454198959384 L 551.010101010101 181.96249976970066 L 557.2727272727274 182.56629075319768 L 563.5353535353535 183.15707902430017 L 569.7979797979798 183.73514459800398 L 576.0606060606061 184.30076145914765 L 582.3232323232323 184.85419769227283 L 588.5858585858585 185.39571560868805 L 594.8484848484848 185.92557187079575 L 601.1111111111111 186.44401761374215 L 607.3737373737375 186.95129856444774 L 613.6363636363636 187.44765515807376 L 619.89898989899 187.9333226519809 L 626.1616161616163 188.40853123723383 L 632.4242424242424 188.87350614770483 L 638.6868686868687 189.32846776682712 L 644.9494949494949 189.77363173205 L 651.2121212121212 190.2092090370438 L 657.4747474747475 190.6354061317046 L 663.7373737373737 191.05242502000485 L 670.0 191.46046335573672" style="stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tbc1f18f859714fa892ab29a570de8dd8"><g class="toyplot-Series"><path d="M 50.0 290.0 L 56.26262626262626 288.27719025294715 L 62.525252525252526 286.59148142370105 L 68.78787878787878 284.9420745394765 L 75.05050505050505 283.32818783346437 L 81.31313131313132 281.74905637429924 L 87.57575757575758 280.20393170350565 L 93.83838383838383 278.6920814807528 L 100.1010101010101 277.21278913674786 L 106.36363636363635 275.7653535336055 L 112.62626262626263 274.3490886325296 L 118.88888888888889 272.9633231686534 L 125.15151515151516 271.60740033288107 L 131.4141414141414 270.28067746058014 L 137.67676767676767 268.98252572697965 L 143.93939393939394 267.7123298491267 L 150.2020202020202 266.46948779426174 L 156.46464646464648 265.2534104944737 L 162.72727272727272 264.06352156750137 L 168.98989898989902 262.8992570435452 L 175.25252525252526 261.76006509796434 L 181.5151515151515 260.64540578972856 L 187.77777777777777 259.55475080550366 L 194.04040404040404 258.4875832092475 L 200.3030303030303 257.4433971971984 L 206.56565656565658 256.4216978581405 L 212.8282828282828 255.42200093883116 L 219.09090909090912 254.44383261448039 L 225.35353535353534 253.48672926417274 L 231.61616161616163 252.55023725112568 L 237.87878787878788 251.63391270768008 L 244.14141414141415 250.73732132492086 L 250.40404040404042 249.86003814682837 L 256.66666666666663 249.00164736886268 L 262.92929292929296 248.16174214088528 L 269.19191919191917 247.33992437432488 L 275.45454545454544 246.5358045534961 L 281.7171717171717 245.74900155098135 L 287.97979797979804 244.9791424469884 L 294.24242424242425 244.2258623525981 L 300.5050505050505 243.4888042368188 L 306.76767676767673 242.7676187573646 L 313.03030303030306 242.0619640950784 L 319.2929292929293 241.37150579192013 L 325.55555555555554 240.69591659244458 L 331.8181818181818 240.03487628869226 L 338.0808080808081 239.38807156842122 L 344.34343434343435 238.7551958666067 L 350.6060606060606 238.13594922013914 L 356.86868686868684 237.53003812565115 L 363.13131313131316 236.93717540040606 L 369.3939393939394 236.3570800461824 L 375.6565656565656 235.78947711608976 L 381.9191919191919 235.23409758425225 L 388.18181818181824 234.6906782182994 L 394.44444444444446 234.1589614546015 L 400.70707070707067 233.63869527619323 L 406.969696969697 233.12963309332522 L 413.23232323232327 232.63153362658858 L 419.4949494949495 232.14416079255557 L 425.75757575757575 231.66728359188406 L 432.0202020202021 231.20067599983085 L 438.28282828282835 230.74411685912312 L 444.54545454545456 230.29738977513688 L 450.80808080808083 229.8602830133327 L 457.07070707070704 229.4325893989002 L 463.3333333333333 229.01410621856397 L 469.59595959595964 228.60463512450346 L 475.85858585858585 228.20398204034274 L 482.12121212121207 227.81195706916432 L 488.3838383838384 227.42837440350377 L 494.6464646464646 227.05305223728323 L 500.9090909090908 226.6858126796408 L 507.1717171717172 226.32648167061603 L 513.4343434343434 225.9748888986508 L 519.6969696969697 225.6308677198673 L 525.9595959595961 225.2942550790838 L 532.2222222222222 224.96489143253183 L 538.4848484848485 224.6426206722374 L 544.7474747474747 224.3272900520308 L 551.010101010101 224.01875011514966 L 557.2727272727274 223.71685462340116 L 563.5353535353535 223.4214604878499 L 569.7979797979798 223.13242770099802 L 576.0606060606061 222.8496192704262 L 582.3232323232323 222.57290115386357 L 588.5858585858585 222.30214219565596 L 594.8484848484848 222.03721406460215 L 601.1111111111111 221.77799119312894 L 607.3737373737375 221.5243507177761 L 613.6363636363636 221.27617242096315 L 619.89898989899 221.03333867400957 L 626.1616161616163 220.7957343813831 L 632.4242424242424 220.56324692614757 L 638.6868686868687 220.33576611658643 L 644.9494949494949 220.113184133975 L 651.2121212121212 219.8953954814781 L 657.4747474747475 219.6822969341477 L 663.7373737373737 219.47378748999756 L 670.0 219.2697683221316" style="stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t025027749ed04acbbe947537b7423c23"><g class="toyplot-Series"><path d="M 50.0 290.0 L 56.26262626262626 288.27719025294715 L 62.525252525252526 286.59148142370105 L 68.78787878787878 284.9420745394765 L 75.05050505050505 283.32818783346437 L 81.31313131313132 281.74905637429924 L 87.57575757575758 280.20393170350565 L 93.83838383838383 278.6920814807528 L 100.1010101010101 277.21278913674786 L 106.36363636363635 275.7653535336055 L 112.62626262626263 274.3490886325296 L 118.88888888888889 272.96332316865346 L 125.15151515151516 271.60740033288107 L 131.4141414141414 270.28067746058014 L 137.67676767676767 268.9825257269797 L 143.93939393939394 267.7123298491267 L 150.2020202020202 266.46948779426174 L 156.46464646464648 265.2534104944737 L 162.72727272727272 264.06352156750137 L 168.98989898989902 262.8992570435452 L 175.25252525252526 261.76006509796434 L 181.5151515151515 260.6454057897285 L 187.77777777777777 259.55475080550366 L 194.04040404040404 258.4875832092475 L 200.3030303030303 257.4433971971984 L 206.56565656565658 256.4216978581405 L 212.8282828282828 255.42200093883116 L 219.09090909090912 254.44383261448039 L 225.35353535353534 253.48672926417274 L 231.61616161616163 252.55023725112568 L 237.87878787878788 251.63391270768008 L 244.14141414141415 250.73732132492086 L 250.40404040404042 249.86003814682837 L 256.66666666666663 249.00164736886273 L 262.92929292929296 248.16174214088528 L 269.19191919191917 247.33992437432488 L 275.45454545454544 246.5358045534961 L 281.7171717171717 245.74900155098135 L 287.97979797979804 244.97914244698836 L 294.24242424242425 244.2258623525981 L 300.5050505050505 243.4888042368188 L 306.76767676767673 242.7676187573646 L 313.03030303030306 242.06196409507837 L 319.2929292929293 241.37150579192013 L 325.55555555555554 240.69591659244458 L 331.8181818181818 240.03487628869226 L 338.0808080808081 239.38807156842122 L 344.34343434343435 238.7551958666067 L 350.6060606060606 238.13594922013914 L 356.86868686868684 237.53003812565115 L 363.13131313131316 236.93717540040606 L 369.3939393939394 236.3570800461824 L 375.6565656565656 235.7894771160897 L 381.9191919191919 235.23409758425225 L 388.18181818181824 234.69067821829935 L 394.44444444444446 234.1589614546015 L 400.70707070707067 233.63869527619326 L 406.969696969697 233.12963309332525 L 413.23232323232327 232.63153362658858 L 419.4949494949495 232.14416079255557 L 425.75757575757575 231.66728359188406 L 432.0202020202021 231.20067599983085 L 438.28282828282835 230.74411685912312 L 444.54545454545456 230.29738977513688 L 450.80808080808083 229.86028301333272 L 457.07070707070704 229.4325893989002 L 463.3333333333333 229.01410621856397 L 469.59595959595964 228.60463512450346 L 475.85858585858585 228.20398204034274 L 482.12121212121207 227.81195706916432 L 488.3838383838384 227.42837440350377 L 494.6464646464646 227.05305223728323 L 500.9090909090908 226.68581267964083 L 507.1717171717172 226.32648167061603 L 513.4343434343434 225.97488889865082 L 519.6969696969697 225.6308677198673 L 525.9595959595961 225.2942550790838 L 532.2222222222222 224.96489143253186 L 538.4848484848485 224.6426206722374 L 544.7474747474747 224.32729005203083 L 551.010101010101 224.01875011514966 L 557.2727272727274 223.7168546234012 L 563.5353535353535 223.4214604878499 L 569.7979797979798 223.13242770099802 L 576.0606060606061 222.8496192704262 L 582.3232323232323 222.57290115386357 L 588.5858585858585 222.30214219565596 L 594.8484848484848 222.03721406460215 L 601.1111111111111 221.7779911931289 L 607.3737373737375 221.52435071777612 L 613.6363636363636 221.27617242096315 L 619.89898989899 221.0333386740096 L 626.1616161616163 220.7957343813831 L 632.4242424242424 220.5632469261476 L 638.6868686868687 220.3357661165864 L 644.9494949494949 220.11318413397498 L 651.2121212121212 219.89539548147812 L 657.4747474747475 219.6822969341477 L 663.7373737373737 219.4737874899976 L 670.0 219.26976832213165" style="stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t4b67adb0f17b407a90cb6e92bd052ead" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="0" y1="0" x2="620.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(206.66666666666666,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(413.3333333333333,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(620.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(310.0,22)"><text x="-62.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch duration (Myr)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t7512f825a461440e860592ad6efd642f" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="240.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(120.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(240.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(120.0,-22)"><text x="-71.022" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">P(destination | start in A)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(360.0,42.0)"><text x="-94.507" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Green: A; orange: B; blue: C</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t7fa25cd18a544732b3a09a813d50ca1a";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tcd0a7ed8bc5044b7af00dcde841ee7e9";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7a72682089c94f79ae4d13927f7103b6","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [1.0, 0.985643252107893, 0.9715956785308424, 0.9578506211623041, 0.9444015652788698, 0.9312421364524934, 0.9183660975292136, 0.9057673456729396, 0.8934399094728991, 0.8813779461133787, 0.869575738604413, 0.8580276930721121, 0.846728336107342, 0.8356723121715011, 0.824854381058164, 0.8142694154093896, 0.8039123982855142, 0.7937784207872814, 0.7838626797291782, 0.7741604753628769, 0.7646672091497027, 0.7553783815810712, 0.7462895900458639, 0.7373965267437288, 0.7286949766433198, 0.720180815484504, 0.711850007823593, 0.70369860512067, 0.6957227438681063, 0.6879186437593807, 0.6802826058973339, 0.672811011041007, 0.6655003178902366, 0.6583470614071893, 0.6513478511740441, 0.6444993697860406, 0.6377983712791342, 0.6312416795915111, 0.6248261870582363, 0.6185488529383175, 0.61240670197349, 0.6063968229780383, 0.6005163674589864, 0.5947625482660011, 0.5891326382703714, 0.5836239690724356, 0.5782339297368433, 0.5729599655550557, 0.5677995768344928, 0.5627503177137596, 0.5578097950033839, 0.5529756670515202, 0.548245642634081, 0.5436174798687691, 0.5390889851524948, 0.5346580121216793, 0.5303224606349437, 0.5260802757777107, 0.5219294468882381, 0.5178680066046297, 0.5138940299323671, 0.5100056333319236, 0.506200973826026, 0.5024782481261407, 0.4988356917777722, 0.49527157832416857, 0.4917842184880329, 0.4883719593708621, 0.48503318366952275, 0.4817663089097023, 0.4785697866958645, 0.47544210197736014, 0.4723817723303403, 0.46938734725513376, 0.46645740748875686, 0.46359056433222734, 0.4607854589923649, 0.4580407619377652, 0.4553551722686452, 0.45272741710025677, 0.45015625095958056, 0.4476404551950097, 0.4451788373987493, 0.4427702308416501, 0.4404134939202181, 0.4381075096155298, 0.4358511849637998, 0.43364345053835107, 0.43148325994274106, 0.42936958931480107, 0.42730143684135924, 0.42527782228341304, 0.4232977865115257, 0.4213603910512298, 0.41946471763822035, 0.4176098677831249, 0.41579496234565094, 0.4140191411178975, 0.4122815624166465, 0.41058140268443033]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbc1f18f859714fa892ab29a570de8dd8","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.0, 0.007178373946053461, 0.014202160734578785, 0.021074689418847953, 0.027799217360565138, 0.03437893177375332, 0.04081695123539321, 0.04711632716353023, 0.05328004526355043, 0.05931102694331064, 0.06521213069779348, 0.07098615346394394, 0.076635831946329, 0.08216384391424947, 0.087572809470918, 0.09286529229530524, 0.09804380085724292, 0.10311078960635929, 0.10806866013541092, 0.11291976231856157, 0.11766639542514871, 0.1223108092094644, 0.1268552049770681, 0.13130173662813555, 0.13565251167834008, 0.13990959225774802, 0.14407499608820354, 0.14815069743966502, 0.15213862806594686, 0.1560406781203096, 0.15985869705133304, 0.1635944944794965, 0.16724984105488172, 0.17082646929640538, 0.17432607441297795, 0.17775031510697975, 0.18110081436043296, 0.18437916020424444, 0.18758690647088178, 0.1907255735308412, 0.193796649013255, 0.1968015885109808, 0.19974181627050674, 0.20261872586699947, 0.20543368086481428, 0.2081880154637822, 0.2108830351315783, 0.21352001722247216, 0.21610021158275358, 0.21862484114312017, 0.2210951024983081, 0.22351216647423996, 0.22587717868295948, 0.2281912600656155, 0.23045550742375256, 0.23267099393916046, 0.23483876968252815, 0.23695986211114478, 0.23903527655588097, 0.2410659966976852, 0.24305298503381645, 0.24499718333403814, 0.24689951308698702, 0.24876087593692964, 0.25058215411111384, 0.2523642108379158, 0.25410789075598356, 0.2558140203145689, 0.25748340816523857, 0.2591168455451487, 0.26071510665206765, 0.2622789490113199, 0.26380911383482997, 0.26530632637243323, 0.2667712962556216, 0.2682047178338863, 0.2696072705038175, 0.27097961903111745, 0.27232241386567746, 0.27363629144987167, 0.2749218745202098, 0.27617977240249514, 0.27741058130062535, 0.27861488457917494, 0.2797932530398909, 0.2809462451922351, 0.2820744075181001, 0.28317827473082435, 0.2842583700286294, 0.2853152053425995, 0.28634928157932027, 0.2873610888582935, 0.28835110674423703, 0.2893198044743851, 0.2902676411808899, 0.2911950661084375, 0.2921025188271746, 0.29299042944105125, 0.29385921879167676, 0.29470929865778495]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t025027749ed04acbbe947537b7423c23","data","plot data",["x", "y0"],[[0.0, 0.030303030303030304, 0.06060606060606061, 0.09090909090909091, 0.12121212121212122, 0.15151515151515152, 0.18181818181818182, 0.21212121212121213, 0.24242424242424243, 0.2727272727272727, 0.30303030303030304, 0.33333333333333337, 0.36363636363636365, 0.3939393939393939, 0.42424242424242425, 0.4545454545454546, 0.48484848484848486, 0.5151515151515151, 0.5454545454545454, 0.5757575757575758, 0.6060606060606061, 0.6363636363636364, 0.6666666666666667, 0.696969696969697, 0.7272727272727273, 0.7575757575757576, 0.7878787878787878, 0.8181818181818182, 0.8484848484848485, 0.8787878787878788, 0.9090909090909092, 0.9393939393939394, 0.9696969696969697, 1.0, 1.0303030303030303, 1.0606060606060606, 1.0909090909090908, 1.1212121212121213, 1.1515151515151516, 1.1818181818181819, 1.2121212121212122, 1.2424242424242424, 1.2727272727272727, 1.303030303030303, 1.3333333333333335, 1.3636363636363638, 1.393939393939394, 1.4242424242424243, 1.4545454545454546, 1.4848484848484849, 1.5151515151515151, 1.5454545454545454, 1.5757575757575757, 1.6060606060606062, 1.6363636363636365, 1.6666666666666667, 1.696969696969697, 1.7272727272727273, 1.7575757575757576, 1.7878787878787878, 1.8181818181818183, 1.8484848484848486, 1.878787878787879, 1.9090909090909092, 1.9393939393939394, 1.9696969696969697, 2.0, 2.0303030303030303, 2.0606060606060606, 2.090909090909091, 2.121212121212121, 2.1515151515151514, 2.1818181818181817, 2.2121212121212124, 2.2424242424242427, 2.272727272727273, 2.303030303030303, 2.3333333333333335, 2.3636363636363638, 2.393939393939394, 2.4242424242424243, 2.4545454545454546, 2.484848484848485, 2.515151515151515, 2.5454545454545454, 2.5757575757575757, 2.606060606060606, 2.6363636363636362, 2.666666666666667, 2.6969696969696972, 2.7272727272727275, 2.757575757575758, 2.787878787878788, 2.8181818181818183, 2.8484848484848486, 2.878787878787879, 2.909090909090909, 2.9393939393939394, 2.9696969696969697, 3.0], [0.0, 0.007178373946053461, 0.014202160734578785, 0.021074689418847953, 0.027799217360565138, 0.03437893177375332, 0.04081695123539321, 0.04711632716353023, 0.05328004526355043, 0.059311026943310634, 0.0652121306977935, 0.07098615346394392, 0.076635831946329, 0.08216384391424947, 0.08757280947091799, 0.09286529229530524, 0.09804380085724292, 0.1031107896063593, 0.1080686601354109, 0.11291976231856157, 0.11766639542514871, 0.12231080920946441, 0.12685520497706806, 0.13130173662813557, 0.13565251167834008, 0.13990959225774802, 0.1440749960882035, 0.14815069743966502, 0.15213862806594688, 0.1560406781203096, 0.15985869705133304, 0.16359449447949648, 0.16724984105488172, 0.17082646929640535, 0.17432607441297793, 0.17775031510697975, 0.18110081436043296, 0.18437916020424444, 0.1875869064708818, 0.1907255735308412, 0.19379664901325502, 0.19680158851098084, 0.19974181627050677, 0.20261872586699947, 0.20543368086481428, 0.2081880154637822, 0.21088303513157827, 0.21352001722247216, 0.2161002115827536, 0.2186248411431202, 0.2210951024983081, 0.22351216647423996, 0.2258771786829595, 0.2281912600656155, 0.2304555074237526, 0.23267099393916046, 0.23483876968252818, 0.23695986211114475, 0.23903527655588097, 0.2410659966976852, 0.24305298503381642, 0.2449971833340381, 0.246899513086987, 0.24876087593692964, 0.2505821541111138, 0.25236421083791577, 0.25410789075598356, 0.25581402031456885, 0.25748340816523857, 0.2591168455451487, 0.26071510665206765, 0.2622789490113199, 0.26380911383482986, 0.26530632637243323, 0.26677129625562157, 0.2682047178338863, 0.26960727050381755, 0.2709796190311174, 0.27232241386567746, 0.2736362914498716, 0.2749218745202098, 0.2761797724024951, 0.27741058130062535, 0.27861488457917494, 0.2797932530398909, 0.2809462451922351, 0.2820744075181001, 0.28317827473082435, 0.2842583700286295, 0.2853152053425996, 0.28634928157932027, 0.2873610888582934, 0.2883511067442371, 0.289319804474385, 0.29026764118089, 0.2911950661084376, 0.29210251882717453, 0.29299042944105125, 0.29385921879167665, 0.2947092986577849]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4b67adb0f17b407a90cb6e92bd052ead",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 620.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7512f825a461440e860592ad6efd642f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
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
      <td>0.44</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.333333</td>
      <td>0.333333</td>
      <td>0.20</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.333333</td>
      <td>0.333333</td>
      <td>0.36</td>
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
    root_prior=pd.Series([0.05, 0.05, 0.90], index=states),
)
pd.DataFrame(
    {
        "stationary root prior": fits["ER"].qmatrix.loc["A"],
        "root prior concentrated on C": fit_root_C.qmatrix.loc["A"],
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
      <td>-0.478948</td>
      <td>-0.504196</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.239474</td>
      <td>0.252098</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.239474</td>
      <td>0.252098</td>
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
    state_labels=states,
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
    tip_labels_style={"font-size": 9},
    scale_bar=True,
    label="Irreversible simulation: A can be lost, but cannot be regained",
);
```


<div class="toyplot" id="tb5a954d9208e4ec9a069e0312ce9679a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="430.0px" viewBox="0 0 850.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t756df75930be42d4b4ae580e2fd97dcb"><g class="toyplot-coordinates-Cartesian" id="t100bd534bdd94b8481524934b65c4872"><clipPath id="tc2f970142ba84a18ba0d72530d4feadb"><rect x="34.998488569809176" y="50.0" width="750.0" height="330.0"></rect></clipPath><g clip-path="url(#tc2f970142ba84a18ba0d72530d4feadb)"></g><g class="toyplot-coordinates-Axis" id="tffc31a7f61f04e3c8779204a7573527c" transform="translate(34.998488569809176,380.0)rotate(-90.0)"><line x1="27.73798285704234" y1="0" x2="324.05720774353676" y2="0" style=""></line><g><line x1="27.73798285704234" y1="0" x2="27.73798285704234" y2="5.0" style=""></line><line x1="126.51105781920714" y1="0" x2="126.51105781920714" y2="5.0" style=""></line><line x1="225.28413278137194" y1="0" x2="225.28413278137194" y2="5.0" style=""></line><line x1="324.05720774353676" y1="0" x2="324.05720774353676" y2="5.0" style=""></line></g><g><g transform="translate(27.73798285704234,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(126.51105781920714,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(225.28413278137194,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(324.05720774353676,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tbe83b7a1186c4fcbbd55a5222342756e"><clipPath id="t3e8bbd2e738346a39850c300da25094a"><rect x="35.0" y="35.0" width="780.0" height="360.0"></rect></clipPath><g clip-path="url(#t3e8bbd2e738346a39850c300da25094a)"><g class="toytree-mark-Toytree" id="t57c3d946d5a846d5b17d6e8c0c941eac"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 67.3 192.1 L 56.0 192.1 L 56.0 352.3" id="51,0" style=""></path><path d="M 78.6 304.4 L 71.1 304.4 L 71.1 352.3" id="50,1" style=""></path><path d="M 78.6 304.4 L 86.1 304.4 L 86.1 352.3" id="50,2" style=""></path><path d="M 108.7 352.2 L 101.2 352.2 L 101.2 352.3" id="52,3" style=""></path><path d="M 108.7 352.2 L 116.2 352.2 L 116.2 352.3" id="52,4" style=""></path><path d="M 120.0 201.6 L 131.3 201.6 L 131.3 352.3" id="53,5" style=""></path><path d="M 207.0 137.2 L 146.4 137.2 L 146.4 352.3" id="74,6" style=""></path><path d="M 178.4 245.6 L 161.4 245.6 L 161.4 352.3" id="57,7" style=""></path><path d="M 184.0 340.1 L 176.5 340.1 L 176.5 352.3" id="55,8" style=""></path><path d="M 184.0 340.1 L 191.6 340.1 L 191.6 352.3" id="55,9" style=""></path><path d="M 195.3 283.4 L 206.6 283.4 L 206.6 352.3" id="56,10" style=""></path><path d="M 229.2 342.8 L 221.7 342.8 L 221.7 352.3" id="58,11" style=""></path><path d="M 229.2 342.8 L 236.7 342.8 L 236.7 352.3" id="58,12" style=""></path><path d="M 259.3 349.5 L 251.8 349.5 L 251.8 352.3" id="59,13" style=""></path><path d="M 259.3 349.5 L 266.9 349.5 L 266.9 352.3" id="59,14" style=""></path><path d="M 289.4 350.4 L 281.9 350.4 L 281.9 352.3" id="61,15" style=""></path><path d="M 289.4 350.4 L 297.0 350.4 L 297.0 352.3" id="61,16" style=""></path><path d="M 319.6 336.9 L 312.0 336.9 L 312.0 352.3" id="62,17" style=""></path><path d="M 319.6 336.9 L 327.1 336.9 L 327.1 352.3" id="62,18" style=""></path><path d="M 323.3 287.3 L 342.2 287.3 L 342.2 352.3" id="64,19" style=""></path><path d="M 364.8 348.2 L 357.2 348.2 L 357.2 352.3" id="65,20" style=""></path><path d="M 364.8 348.2 L 372.3 348.2 L 372.3 352.3" id="65,21" style=""></path><path d="M 398.6 321.4 L 387.3 321.4 L 387.3 352.3" id="69,22" style=""></path><path d="M 409.9 340.4 L 402.4 340.4 L 402.4 352.3" id="68,23" style=""></path><path d="M 409.9 340.4 L 417.5 340.4 L 417.5 352.3" id="68,24" style=""></path><path d="M 440.1 343.6 L 432.5 343.6 L 432.5 352.3" id="70,25" style=""></path><path d="M 440.1 343.6 L 447.6 343.6 L 447.6 352.3" id="70,26" style=""></path><path d="M 470.2 297.1 L 462.7 297.1 L 462.7 352.3" id="76,27" style=""></path><path d="M 470.2 297.1 L 477.7 297.1 L 477.7 352.3" id="76,28" style=""></path><path d="M 500.3 245.7 L 492.8 245.7 L 492.8 352.3" id="77,29" style=""></path><path d="M 500.3 245.7 L 507.8 245.7 L 507.8 352.3" id="77,30" style=""></path><path d="M 530.4 288.9 L 522.9 288.9 L 522.9 352.3" id="79,31" style=""></path><path d="M 530.4 288.9 L 538.0 288.9 L 538.0 352.3" id="79,32" style=""></path><path d="M 560.6 277.4 L 553.0 277.4 L 553.0 352.3" id="80,33" style=""></path><path d="M 560.6 277.4 L 568.1 277.4 L 568.1 352.3" id="80,34" style=""></path><path d="M 590.7 312.3 L 583.1 312.3 L 583.1 352.3" id="82,35" style=""></path><path d="M 590.7 312.3 L 598.2 312.3 L 598.2 352.3" id="82,36" style=""></path><path d="M 620.8 334.7 L 613.3 334.7 L 613.3 352.3" id="83,37" style=""></path><path d="M 620.8 334.7 L 628.3 334.7 L 628.3 352.3" id="83,38" style=""></path><path d="M 632.1 317.0 L 643.4 317.0 L 643.4 352.3" id="84,39" style=""></path><path d="M 669.7 319.0 L 658.4 319.0 L 658.4 352.3" id="86,40" style=""></path><path d="M 681.0 325.9 L 673.5 325.9 L 673.5 352.3" id="85,41" style=""></path><path d="M 681.0 325.9 L 688.6 325.9 L 688.6 352.3" id="85,42" style=""></path><path d="M 711.2 348.9 L 703.6 348.9 L 703.6 352.3" id="89,43" style=""></path><path d="M 711.2 348.9 L 718.7 348.9 L 718.7 352.3" id="89,44" style=""></path><path d="M 722.5 330.1 L 733.8 330.1 L 733.8 352.3" id="90,45" style=""></path><path d="M 762.0 270.3 L 748.8 270.3 L 748.8 352.3" id="95,46" style=""></path><path d="M 775.2 277.8 L 763.9 277.8 L 763.9 352.3" id="94,47" style=""></path><path d="M 786.5 279.8 L 778.9 279.8 L 778.9 352.3" id="93,48" style=""></path><path d="M 786.5 279.8 L 794.0 279.8 L 794.0 352.3" id="93,49" style=""></path><path d="M 67.3 192.1 L 78.6 192.1 L 78.6 304.4" id="51,50" style=""></path><path d="M 93.7 147.3 L 67.3 147.3 L 67.3 192.1" id="54,51" style=""></path><path d="M 120.0 201.6 L 108.7 201.6 L 108.7 352.2" id="53,52" style=""></path><path d="M 93.7 147.3 L 120.0 147.3 L 120.0 201.6" id="54,53" style=""></path><path d="M 150.3 79.3 L 93.7 79.3 L 93.7 147.3" id="75,54" style=""></path><path d="M 195.3 283.4 L 184.0 283.4 L 184.0 340.1" id="56,55" style=""></path><path d="M 178.4 245.6 L 195.3 245.6 L 195.3 283.4" id="57,56" style=""></path><path d="M 267.6 216.5 L 178.4 216.5 L 178.4 245.6" id="73,57" style=""></path><path d="M 244.3 307.8 L 229.2 307.8 L 229.2 342.8" id="60,58" style=""></path><path d="M 244.3 307.8 L 259.3 307.8 L 259.3 349.5" id="60,59" style=""></path><path d="M 294.2 275.6 L 244.3 275.6 L 244.3 307.8" id="67,60" style=""></path><path d="M 304.5 298.4 L 289.4 298.4 L 289.4 350.4" id="63,61" style=""></path><path d="M 304.5 298.4 L 319.6 298.4 L 319.6 336.9" id="63,62" style=""></path><path d="M 323.3 287.3 L 304.5 287.3 L 304.5 298.4" id="64,63" style=""></path><path d="M 344.0 283.3 L 323.3 283.3 L 323.3 287.3" id="66,64" style=""></path><path d="M 344.0 283.3 L 364.8 283.3 L 364.8 348.2" id="66,65" style=""></path><path d="M 294.2 275.6 L 344.0 275.6 L 344.0 283.3" id="67,66" style=""></path><path d="M 356.8 253.6 L 294.2 253.6 L 294.2 275.6" id="72,67" style=""></path><path d="M 398.6 321.4 L 409.9 321.4 L 409.9 340.4" id="69,68" style=""></path><path d="M 419.4 312.7 L 398.6 312.7 L 398.6 321.4" id="71,69" style=""></path><path d="M 419.4 312.7 L 440.1 312.7 L 440.1 343.6" id="71,70" style=""></path><path d="M 356.8 253.6 L 419.4 253.6 L 419.4 312.7" id="72,71" style=""></path><path d="M 267.6 216.5 L 356.8 216.5 L 356.8 253.6" id="73,72" style=""></path><path d="M 207.0 137.2 L 267.6 137.2 L 267.6 216.5" id="74,73" style=""></path><path d="M 150.3 79.3 L 207.0 79.3 L 207.0 137.2" id="75,74" style=""></path><path d="M 367.8 55.9 L 150.3 55.9 L 150.3 79.3" id="98,75" style=""></path><path d="M 485.2 242.3 L 470.2 242.3 L 470.2 297.1" id="78,76" style=""></path><path d="M 485.2 242.3 L 500.3 242.3 L 500.3 245.7" id="78,77" style=""></path><path d="M 585.3 123.6 L 485.2 123.6 L 485.2 242.3" id="97,78" style=""></path><path d="M 545.5 276.8 L 530.4 276.8 L 530.4 288.9" id="81,79" style=""></path><path d="M 545.5 276.8 L 560.6 276.8 L 560.6 277.4" id="81,80" style=""></path><path d="M 608.6 241.7 L 545.5 241.7 L 545.5 276.8" id="92,81" style=""></path><path d="M 620.8 290.5 L 590.7 290.5 L 590.7 312.3" id="88,82" style=""></path><path d="M 632.1 317.0 L 620.8 317.0 L 620.8 334.7" id="84,83" style=""></path><path d="M 650.9 297.8 L 632.1 297.8 L 632.1 317.0" id="87,84" style=""></path><path d="M 669.7 319.0 L 681.0 319.0 L 681.0 325.9" id="86,85" style=""></path><path d="M 650.9 297.8 L 669.7 297.8 L 669.7 319.0" id="87,86" style=""></path><path d="M 620.8 290.5 L 650.9 290.5 L 650.9 297.8" id="88,87" style=""></path><path d="M 671.6 277.1 L 620.8 277.1 L 620.8 290.5" id="91,88" style=""></path><path d="M 722.5 330.1 L 711.2 330.1 L 711.2 348.9" id="90,89" style=""></path><path d="M 671.6 277.1 L 722.5 277.1 L 722.5 330.1" id="91,90" style=""></path><path d="M 608.6 241.7 L 671.6 241.7 L 671.6 277.1" id="92,91" style=""></path><path d="M 685.3 129.3 L 608.6 129.3 L 608.6 241.7" id="96,92" style=""></path><path d="M 775.2 277.8 L 786.5 277.8 L 786.5 279.8" id="94,93" style=""></path><path d="M 762.0 270.3 L 775.2 270.3 L 775.2 277.8" id="95,94" style=""></path><path d="M 685.3 129.3 L 762.0 129.3 L 762.0 270.3" id="96,95" style=""></path><path d="M 585.3 123.6 L 685.3 123.6 L 685.3 129.3" id="97,96" style=""></path><path d="M 367.8 55.9 L 585.3 55.9 L 585.3 123.6" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(55.9985,352.262)"><circle r="4.5"></circle></g><g id="Node-1" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(71.0598,352.262)"><circle r="4.5"></circle></g><g id="Node-2" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(86.1211,352.262)"><circle r="4.5"></circle></g><g id="Node-3" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(101.182,352.262)"><circle r="4.5"></circle></g><g id="Node-4" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(116.244,352.262)"><circle r="4.5"></circle></g><g id="Node-5" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(131.305,352.262)"><circle r="4.5"></circle></g><g id="Node-6" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(146.366,352.262)"><circle r="4.5"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(161.427,352.262)"><circle r="4.5"></circle></g><g id="Node-8" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(176.489,352.262)"><circle r="4.5"></circle></g><g id="Node-9" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(191.55,352.262)"><circle r="4.5"></circle></g><g id="Node-10" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(206.611,352.262)"><circle r="4.5"></circle></g><g id="Node-11" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(221.673,352.262)"><circle r="4.5"></circle></g><g id="Node-12" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(236.734,352.262)"><circle r="4.5"></circle></g><g id="Node-13" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(251.795,352.262)"><circle r="4.5"></circle></g><g id="Node-14" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(266.856,352.262)"><circle r="4.5"></circle></g><g id="Node-15" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(281.918,352.262)"><circle r="4.5"></circle></g><g id="Node-16" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(296.979,352.262)"><circle r="4.5"></circle></g><g id="Node-17" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(312.04,352.262)"><circle r="4.5"></circle></g><g id="Node-18" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(327.102,352.262)"><circle r="4.5"></circle></g><g id="Node-19" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(342.163,352.262)"><circle r="4.5"></circle></g><g id="Node-20" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(357.224,352.262)"><circle r="4.5"></circle></g><g id="Node-21" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(372.285,352.262)"><circle r="4.5"></circle></g><g id="Node-22" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(387.347,352.262)"><circle r="4.5"></circle></g><g id="Node-23" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(402.408,352.262)"><circle r="4.5"></circle></g><g id="Node-24" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(417.469,352.262)"><circle r="4.5"></circle></g><g id="Node-25" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(432.531,352.262)"><circle r="4.5"></circle></g><g id="Node-26" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(447.592,352.262)"><circle r="4.5"></circle></g><g id="Node-27" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(462.653,352.262)"><circle r="4.5"></circle></g><g id="Node-28" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(477.715,352.262)"><circle r="4.5"></circle></g><g id="Node-29" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(492.776,352.262)"><circle r="4.5"></circle></g><g id="Node-30" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(507.837,352.262)"><circle r="4.5"></circle></g><g id="Node-31" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(522.898,352.262)"><circle r="4.5"></circle></g><g id="Node-32" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(537.96,352.262)"><circle r="4.5"></circle></g><g id="Node-33" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(553.021,352.262)"><circle r="4.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(568.082,352.262)"><circle r="4.5"></circle></g><g id="Node-35" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(583.144,352.262)"><circle r="4.5"></circle></g><g id="Node-36" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(598.205,352.262)"><circle r="4.5"></circle></g><g id="Node-37" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(613.266,352.262)"><circle r="4.5"></circle></g><g id="Node-38" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(628.327,352.262)"><circle r="4.5"></circle></g><g id="Node-39" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(643.389,352.262)"><circle r="4.5"></circle></g><g id="Node-40" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(658.45,352.262)"><circle r="4.5"></circle></g><g id="Node-41" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(673.511,352.262)"><circle r="4.5"></circle></g><g id="Node-42" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(688.573,352.262)"><circle r="4.5"></circle></g><g id="Node-43" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(703.634,352.262)"><circle r="4.5"></circle></g><g id="Node-44" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(718.695,352.262)"><circle r="4.5"></circle></g><g id="Node-45" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(733.756,352.262)"><circle r="4.5"></circle></g><g id="Node-46" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(748.818,352.262)"><circle r="4.5"></circle></g><g id="Node-47" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(763.879,352.262)"><circle r="4.5"></circle></g><g id="Node-48" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(778.94,352.262)"><circle r="4.5"></circle></g><g id="Node-49" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(794.002,352.262)"><circle r="4.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(55.9985,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r42</text></g><g class="toytree-TipLabel" transform="translate(71.0598,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(86.1211,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(101.182,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(116.244,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(131.305,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(146.366,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(161.427,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r40</text></g><g class="toytree-TipLabel" transform="translate(176.489,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r41</text></g><g class="toytree-TipLabel" transform="translate(191.55,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r49</text></g><g class="toytree-TipLabel" transform="translate(206.611,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r43</text></g><g class="toytree-TipLabel" transform="translate(221.673,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(236.734,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r48</text></g><g class="toytree-TipLabel" transform="translate(251.795,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(266.856,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(281.918,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(296.979,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r46</text></g><g class="toytree-TipLabel" transform="translate(312.04,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(327.102,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(342.163,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(357.224,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(372.285,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(387.347,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(402.408,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(417.469,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(432.531,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(447.592,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r47</text></g><g class="toytree-TipLabel" transform="translate(462.653,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(477.715,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(492.776,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(507.837,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(522.898,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(537.96,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(553.021,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(568.082,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(583.144,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(598.205,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(613.266,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(628.327,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(643.389,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(658.45,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(673.511,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r45</text></g><g class="toytree-TipLabel" transform="translate(688.573,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r44</text></g><g class="toytree-TipLabel" transform="translate(703.634,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(718.695,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(733.756,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(748.818,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(763.879,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(778.94,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(794.002,352.262)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g></g></g></g><g transform="translate(425.0,42.0)"><text x="-203.448" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Irreversible simulation: A can be lost, but cannot be regained</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t756df75930be42d4b4ae580e2fd97dcb";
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
        })(modules["toyplot.coordinates.Axis"],"tffc31a7f61f04e3c8779204a7573527c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0601661157024798, "min": -0.2808253450413225}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Define a partially fixed rate matrix

In `fixed_rates`, **a number is fixed and `np.nan` is estimated**. These have
very different meanings: zero forbids a transition, while `np.nan` leaves it
free. Diagonal entries are ignored when defining rates and reconstructed in Q.
This candidate has four free off-diagonal rates, compared with six in ARD.
If every off-diagonal entry is numeric, no rates are estimated at all; the
function instead evaluates the likelihood of that specified process.


```python
fixed_rates = pd.DataFrame([
    [0.0, np.nan, np.nan],
    [0.0, 0.0,    np.nan],
    [0.0, np.nan, 0.0],
], index=states, columns=states)
fixed_rates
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
        root_prior=[1.0, 0.0, 0.0],
    )

irreversible_fit = dollo_tree.pcm.fit_discrete_ctmc(
    dollo_trait,
    nstates=3,
    model="ARD",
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
    rank_by="AIC",
)
dollo_comparison
```

    /home/deren/miniconda3/envs/toytree-dev/lib/python3.12/site-packages/scipy/optimize/_numdiff.py:592: RuntimeWarning: invalid value encountered in subtract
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
      <td>74.851522</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>75.740411</td>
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
      <td>78.047278</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>78.569017</td>
      <td>3.195755</td>
      <td>0.150521</td>
      <td>4.942532</td>
      <td>2.828606</td>
      <td>0.182461</td>
      <td>4.113617</td>
      <td>0.150521</td>
      <td>4.942532</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-33.425761</td>
      <td>6</td>
      <td>78.851522</td>
      <td>True</td>
      <td>50</td>
      <td>True</td>
      <td>80.805011</td>
      <td>4.000000</td>
      <td>0.100683</td>
      <td>7.389057</td>
      <td>5.064600</td>
      <td>0.059653</td>
      <td>12.582410</td>
      <td>0.100683</td>
      <td>7.389057</td>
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
      <td>10.068539</td>
      <td>0.004844</td>
      <td>153.587374</td>
      <td>9.262984</td>
      <td>0.007311</td>
      <td>102.667112</td>
      <td>0.004844</td>
      <td>153.587374</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame(
    {
        "generating rate": [generating_rates[i, j] for i in range(3) for j in range(3) if i != j],
        "unconstrained ARD": [dollo_candidates["ARD"].qmatrix.loc[states[i], states[j]] for i in range(3) for j in range(3) if i != j],
        "irreversible ARD": [irreversible_fit.qmatrix.loc[states[i], states[j]] for i in range(3) for j in range(3) if i != j],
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
      <td>1.489112e-06</td>
      <td>6.681139e-07</td>
    </tr>
    <tr>
      <th>A → C</th>
      <td>0.15</td>
      <td>3.165532e-01</td>
      <td>3.167062e-01</td>
    </tr>
    <tr>
      <th>B → A</th>
      <td>0.00</td>
      <td>7.771535e-09</td>
      <td>0.000000e+00</td>
    </tr>
    <tr>
      <th>B → C</th>
      <td>0.50</td>
      <td>9.894781e-01</td>
      <td>9.893399e-01</td>
    </tr>
    <tr>
      <th>C → A</th>
      <td>0.00</td>
      <td>4.875663e-09</td>
      <td>0.000000e+00</td>
    </tr>
    <tr>
      <th>C → B</th>
      <td>0.30</td>
      <td>1.511222e+00</td>
      <td>1.511141e+00</td>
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

This short illustration retains the irreversible-model constraint. The [discrete reconstruction tutorial](pcm-asr-discrete-ctmc.md) develops probability pies, model sensitivity, and internal observations in detail.


```python
reconstruction = dollo_tree.pcm.infer_ancestral_states_discrete_ctmc(
    dollo_trait,
    nstates=3,
    model="ARD",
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
);
```

    /home/deren/miniconda3/envs/toytree-dev/lib/python3.12/site-packages/scipy/optimize/_numdiff.py:592: RuntimeWarning: invalid value encountered in subtract
      df = fun(x1) - f0



<div class="toyplot" id="tc955e42be18c4a1ca7411678982890e5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="850.0px" height="430.0px" viewBox="0 0 850.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta02972b9fc0e438ca4632703a649ff68"><g class="toyplot-coordinates-Cartesian" id="t74c69a6f0de944e6b194adc074f3e31d"><clipPath id="tc20cd9099ff44399ae4fbc41896e3f11"><rect x="36.729980145598944" y="50.0" width="750.0" height="330.0"></rect></clipPath><g clip-path="url(#tc20cd9099ff44399ae4fbc41896e3f11)"></g><g class="toyplot-coordinates-Axis" id="t58450993a78b40c79f2c4b93225d3bf6" transform="translate(36.729980145598944,380.0)rotate(-90.0)"><line x1="2.7049180327868854" y1="0" x2="327.2950819672131" y2="0" style=""></line><g><line x1="2.7049180327868854" y1="0" x2="2.7049180327868854" y2="5.0" style=""></line><line x1="110.90163934426228" y1="0" x2="110.90163934426228" y2="5.0" style=""></line><line x1="219.09836065573768" y1="0" x2="219.09836065573768" y2="5.0" style=""></line><line x1="327.2950819672131" y1="0" x2="327.2950819672131" y2="5.0" style=""></line></g><g><g transform="translate(2.7049180327868854,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(110.90163934426228,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(219.09836065573768,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(327.2950819672131,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t296b403b48fe482f91c53ae0484ae595"><clipPath id="t8900f07cbd6c4ddaaa90e45517413b9e"><rect x="35.0" y="35.0" width="780.0" height="360.0"></rect></clipPath><g clip-path="url(#t8900f07cbd6c4ddaaa90e45517413b9e)"><g class="toytree-mark-Toytree" id="taeecb7dd1b0243468a66810c07ecf775"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 64.1 201.9 L 52.7 201.9 L 52.7 377.3" id="51,0" style=""></path><path d="M 75.5 324.8 L 67.9 324.8 L 67.9 377.3" id="50,1" style=""></path><path d="M 75.5 324.8 L 83.1 324.8 L 83.1 377.3" id="50,2" style=""></path><path d="M 105.9 377.2 L 98.3 377.2 L 98.3 377.3" id="52,3" style=""></path><path d="M 105.9 377.2 L 113.5 377.2 L 113.5 377.3" id="52,4" style=""></path><path d="M 117.3 212.2 L 128.7 212.2 L 128.7 377.3" id="53,5" style=""></path><path d="M 205.0 141.7 L 143.9 141.7 L 143.9 377.3" id="74,6" style=""></path><path d="M 176.2 260.5 L 159.1 260.5 L 159.1 377.3" id="57,7" style=""></path><path d="M 181.9 364.0 L 174.3 364.0 L 174.3 377.3" id="55,8" style=""></path><path d="M 181.9 364.0 L 189.5 364.0 L 189.5 377.3" id="55,9" style=""></path><path d="M 193.3 301.9 L 204.7 301.9 L 204.7 377.3" id="56,10" style=""></path><path d="M 227.5 367.0 L 219.9 367.0 L 219.9 377.3" id="58,11" style=""></path><path d="M 227.5 367.0 L 235.1 367.0 L 235.1 377.3" id="58,12" style=""></path><path d="M 257.9 374.3 L 250.3 374.3 L 250.3 377.3" id="59,13" style=""></path><path d="M 257.9 374.3 L 265.5 374.3 L 265.5 377.3" id="59,14" style=""></path><path d="M 288.2 375.3 L 280.7 375.3 L 280.7 377.3" id="61,15" style=""></path><path d="M 288.2 375.3 L 295.8 375.3 L 295.8 377.3" id="61,16" style=""></path><path d="M 318.6 360.5 L 311.0 360.5 L 311.0 377.3" id="62,17" style=""></path><path d="M 318.6 360.5 L 326.2 360.5 L 326.2 377.3" id="62,18" style=""></path><path d="M 322.4 306.2 L 341.4 306.2 L 341.4 377.3" id="64,19" style=""></path><path d="M 364.2 372.8 L 356.6 372.8 L 356.6 377.3" id="65,20" style=""></path><path d="M 364.2 372.8 L 371.8 372.8 L 371.8 377.3" id="65,21" style=""></path><path d="M 398.4 343.5 L 387.0 343.5 L 387.0 377.3" id="69,22" style=""></path><path d="M 409.8 364.3 L 402.2 364.3 L 402.2 377.3" id="68,23" style=""></path><path d="M 409.8 364.3 L 417.4 364.3 L 417.4 377.3" id="68,24" style=""></path><path d="M 440.2 367.8 L 432.6 367.8 L 432.6 377.3" id="70,25" style=""></path><path d="M 440.2 367.8 L 447.8 367.8 L 447.8 377.3" id="70,26" style=""></path><path d="M 470.6 316.9 L 463.0 316.9 L 463.0 377.3" id="76,27" style=""></path><path d="M 470.6 316.9 L 478.2 316.9 L 478.2 377.3" id="76,28" style=""></path><path d="M 501.0 260.6 L 493.4 260.6 L 493.4 377.3" id="77,29" style=""></path><path d="M 501.0 260.6 L 508.6 260.6 L 508.6 377.3" id="77,30" style=""></path><path d="M 531.4 307.9 L 523.8 307.9 L 523.8 377.3" id="79,31" style=""></path><path d="M 531.4 307.9 L 539.0 307.9 L 539.0 377.3" id="79,32" style=""></path><path d="M 561.8 295.3 L 554.2 295.3 L 554.2 377.3" id="80,33" style=""></path><path d="M 561.8 295.3 L 569.3 295.3 L 569.3 377.3" id="80,34" style=""></path><path d="M 592.1 333.6 L 584.5 333.6 L 584.5 377.3" id="82,35" style=""></path><path d="M 592.1 333.6 L 599.7 333.6 L 599.7 377.3" id="82,36" style=""></path><path d="M 622.5 358.0 L 614.9 358.0 L 614.9 377.3" id="83,37" style=""></path><path d="M 622.5 358.0 L 630.1 358.0 L 630.1 377.3" id="83,38" style=""></path><path d="M 633.9 338.7 L 645.3 338.7 L 645.3 377.3" id="84,39" style=""></path><path d="M 671.9 340.9 L 660.5 340.9 L 660.5 377.3" id="86,40" style=""></path><path d="M 683.3 348.4 L 675.7 348.4 L 675.7 377.3" id="85,41" style=""></path><path d="M 683.3 348.4 L 690.9 348.4 L 690.9 377.3" id="85,42" style=""></path><path d="M 713.7 373.7 L 706.1 373.7 L 706.1 377.3" id="89,43" style=""></path><path d="M 713.7 373.7 L 721.3 373.7 L 721.3 377.3" id="89,44" style=""></path><path d="M 725.1 353.0 L 736.5 353.0 L 736.5 377.3" id="90,45" style=""></path><path d="M 765.0 287.5 L 751.7 287.5 L 751.7 377.3" id="95,46" style=""></path><path d="M 778.3 295.7 L 766.9 295.7 L 766.9 377.3" id="94,47" style=""></path><path d="M 789.7 297.9 L 782.1 297.9 L 782.1 377.3" id="93,48" style=""></path><path d="M 789.7 297.9 L 797.3 297.9 L 797.3 377.3" id="93,49" style=""></path><path d="M 64.1 201.9 L 75.5 201.9 L 75.5 324.8" id="51,50" style=""></path><path d="M 90.7 152.7 L 64.1 152.7 L 64.1 201.9" id="54,51" style=""></path><path d="M 117.3 212.2 L 105.9 212.2 L 105.9 377.2" id="53,52" style=""></path><path d="M 90.7 152.7 L 117.3 152.7 L 117.3 212.2" id="54,53" style=""></path><path d="M 147.9 78.3 L 90.7 78.3 L 90.7 152.7" id="75,54" style=""></path><path d="M 193.3 301.9 L 181.9 301.9 L 181.9 364.0" id="56,55" style=""></path><path d="M 176.2 260.5 L 193.3 260.5 L 193.3 301.9" id="57,56" style=""></path><path d="M 266.2 228.6 L 176.2 228.6 L 176.2 260.5" id="73,57" style=""></path><path d="M 242.7 328.6 L 227.5 328.6 L 227.5 367.0" id="60,58" style=""></path><path d="M 242.7 328.6 L 257.9 328.6 L 257.9 374.3" id="60,59" style=""></path><path d="M 293.0 293.3 L 242.7 293.3 L 242.7 328.6" id="67,60" style=""></path><path d="M 303.4 318.3 L 288.2 318.3 L 288.2 375.3" id="63,61" style=""></path><path d="M 303.4 318.3 L 318.6 318.3 L 318.6 360.5" id="63,62" style=""></path><path d="M 322.4 306.2 L 303.4 306.2 L 303.4 318.3" id="64,63" style=""></path><path d="M 343.3 301.8 L 322.4 301.8 L 322.4 306.2" id="66,64" style=""></path><path d="M 343.3 301.8 L 364.2 301.8 L 364.2 372.8" id="66,65" style=""></path><path d="M 293.0 293.3 L 343.3 293.3 L 343.3 301.8" id="67,66" style=""></path><path d="M 356.1 269.2 L 293.0 269.2 L 293.0 293.3" id="72,67" style=""></path><path d="M 398.4 343.5 L 409.8 343.5 L 409.8 364.3" id="69,68" style=""></path><path d="M 419.3 334.0 L 398.4 334.0 L 398.4 343.5" id="71,69" style=""></path><path d="M 419.3 334.0 L 440.2 334.0 L 440.2 367.8" id="71,70" style=""></path><path d="M 356.1 269.2 L 419.3 269.2 L 419.3 334.0" id="72,71" style=""></path><path d="M 266.2 228.6 L 356.1 228.6 L 356.1 269.2" id="73,72" style=""></path><path d="M 205.0 141.7 L 266.2 141.7 L 266.2 228.6" id="74,73" style=""></path><path d="M 147.9 78.3 L 205.0 78.3 L 205.0 141.7" id="75,74" style=""></path><path d="M 367.3 52.7 L 147.9 52.7 L 147.9 78.3" id="98,75" style=""></path><path d="M 485.8 256.9 L 470.6 256.9 L 470.6 316.9" id="78,76" style=""></path><path d="M 485.8 256.9 L 501.0 256.9 L 501.0 260.6" id="78,77" style=""></path><path d="M 586.7 126.8 L 485.8 126.8 L 485.8 256.9" id="97,78" style=""></path><path d="M 546.6 294.7 L 531.4 294.7 L 531.4 307.9" id="81,79" style=""></path><path d="M 546.6 294.7 L 561.8 294.7 L 561.8 295.3" id="81,80" style=""></path><path d="M 610.2 256.2 L 546.6 256.2 L 546.6 294.7" id="92,81" style=""></path><path d="M 622.5 309.7 L 592.1 309.7 L 592.1 333.6" id="88,82" style=""></path><path d="M 633.9 338.7 L 622.5 338.7 L 622.5 358.0" id="84,83" style=""></path><path d="M 652.9 317.6 L 633.9 317.6 L 633.9 338.7" id="87,84" style=""></path><path d="M 671.9 340.9 L 683.3 340.9 L 683.3 348.4" id="86,85" style=""></path><path d="M 652.9 317.6 L 671.9 317.6 L 671.9 340.9" id="87,86" style=""></path><path d="M 622.5 309.7 L 652.9 309.7 L 652.9 317.6" id="88,87" style=""></path><path d="M 673.8 295.0 L 622.5 295.0 L 622.5 309.7" id="91,88" style=""></path><path d="M 725.1 353.0 L 713.7 353.0 L 713.7 373.7" id="90,89" style=""></path><path d="M 673.8 295.0 L 725.1 295.0 L 725.1 353.0" id="91,90" style=""></path><path d="M 610.2 256.2 L 673.8 256.2 L 673.8 295.0" id="92,91" style=""></path><path d="M 687.6 133.1 L 610.2 133.1 L 610.2 256.2" id="96,92" style=""></path><path d="M 778.3 295.7 L 789.7 295.7 L 789.7 297.9" id="94,93" style=""></path><path d="M 765.0 287.5 L 778.3 287.5 L 778.3 295.7" id="95,94" style=""></path><path d="M 687.6 133.1 L 765.0 133.1 L 765.0 287.5" id="96,95" style=""></path><path d="M 586.7 126.8 L 687.6 126.8 L 687.6 133.1" id="97,96" style=""></path><path d="M 367.3 52.7 L 586.7 52.7 L 586.7 126.8" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="te8844b12dab74097bfe75666144f4b7f"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(52.7300,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(67.9247,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(83.1194,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(98.3141,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(113.5088,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(128.7035,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(143.8981,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(159.0928,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(174.2875,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(189.4822,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(204.6769,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(219.8716,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(235.0663,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(250.2610,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(265.4557,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(280.6504,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(295.8451,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(311.0398,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(326.2345,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(341.4292,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(356.6239,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(371.8186,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(387.0133,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(402.2080,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(417.4027,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(432.5973,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(447.7920,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(462.9867,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(478.1814,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(493.3761,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(508.5708,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(523.7655,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(538.9602,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(554.1549,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(569.3496,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(584.5443,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(599.7390,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(614.9337,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(630.1284,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(645.3231,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(660.5178,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(675.7125,377.2951) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(690.9072,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(706.1019,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(721.2965,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(736.4912,377.2951) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(751.6859,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(766.8806,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(782.0753,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(797.2700,377.2951) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(75.5220,324.8352) rotate(-45)"><title>0.0109001, 0.243533, 0.745567</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.48710635 0.37638535 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.48710635 0.37638535 A 5.5 5.5 0 0 1 -0.15317060000000002 5.49786655 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.15317060000000002 5.49786655 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(64.1260,201.9030) rotate(-45)"><title>0.106392, 0.41481, 0.478798</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.3162009 3.40887195 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.3162009 3.40887195 A 5.5 5.5 0 0 1 -5.45127 -0.73051825 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.45127 -0.73051825 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(105.9114,377.1904) rotate(-45)"><title>2.91544e-08, 1.32789e-06, 0.999999</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 1.1e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 1.1e-06 A 5.5 5.5 0 0 1 5.5 4.675e-05 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(117.3074,212.2258) rotate(-45)"><title>0.102399, 0.441863, 0.455739</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.4003701500000005 3.2995061 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.4003701500000005 3.2995061 A 5.5 5.5 0 0 1 -5.288679 -1.509926 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.288679 -1.509926 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(90.7167,152.7402) rotate(-45)"><title>0.230536, 0.245929, 0.523535</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 0.67094115 5.4589227 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.67094115 5.4589227 A 5.5 5.5 0 0 1 -5.43997575 0.8103463500000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.43997575 0.8103463500000001 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(181.8849,364.0248) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(193.2809,301.8853) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(176.1869,260.4849) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(227.4690,366.9503) rotate(-45)"><title>1.25501e-05, 0.0084409, 0.991547</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.00043394999999999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.00043394999999999995 A 5.5 5.5 0 0 1 5.4922439 0.2919928 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4922439 0.2919928 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(257.8584,374.2615) rotate(-45)"><title>8.7519e-07, 0.000740408, 0.999259</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 3.025e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 3.025e-05 A 5.5 5.5 0 0 1 5.4999406 0.0256168 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999406 0.0256168 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(242.6637,328.5513) rotate(-45)"><title>0.00117683, 0.134828, 0.863995</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49984985 0.04066755 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49984985 0.04066755 A 5.5 5.5 0 0 1 3.6110876999999997 4.1484993 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.6110876999999997 4.1484993 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(288.2477,375.2699) rotate(-45)"><title>1.0317e-11, 0.999291, 0.000709321</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 5.49994555 -0.024512400000000004 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49994555 -0.024512400000000004 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(318.6371,360.4509) rotate(-45)"><title>8.12754e-07, 0.463959, 0.536041</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 2.805e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 2.805e-05 A 5.5 5.5 0 0 1 -5.35958225 1.2348583499999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.35958225 1.2348583499999999 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(303.4424,318.2561) rotate(-45)"><title>7.31887e-05, 0.426731, 0.573196</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499999450000001 0.00252945 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499999450000001 0.00252945 A 5.5 5.5 0 0 1 -4.92852635 2.4412355 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.92852635 2.4412355 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(322.4358,306.1766) rotate(-45)"><title>0.000303896, 0.315184, 0.684513</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999901 0.0105017 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999901 0.0105017 A 5.5 5.5 0 0 1 -2.1997613 5.04093755 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.1997613 5.04093755 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(364.2212,372.8089) rotate(-45)"><title>1.51155e-09, 0.996636, 0.00336372</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 5.49877185 -0.11623315000000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49877185 -0.11623315000000001 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(343.3285,301.7627) rotate(-45)"><title>0.000655442, 0.295631, 0.703714</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49995325 0.0226501 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49995325 0.0226501 A 5.5 5.5 0 0 1 -1.5770931 5.269039599999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.5770931 5.269039599999999 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(292.9961,293.2692) rotate(-45)"><title>0.0063144, 0.213969, 0.779716</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49567205 0.21815255 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49567205 0.21815255 A 5.5 5.5 0 0 1 1.0209716 5.40440725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.0209716 5.40440725 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(409.8053,364.2893) rotate(-45)"><title>9.68224e-06, 0.0131742, 0.986816</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0003344 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0003344 A 5.5 5.5 0 0 1 5.4811404999999995 0.45508265000000003 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4811404999999995 0.45508265000000003 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(398.4093,343.4876) rotate(-45)"><title>0.000332245, 0.120475, 0.879193</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499987900000001 0.011481799999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499987900000001 0.011481799999999999 A 5.5 5.5 0 0 1 3.9901851 3.7852903 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.9901851 3.7852903 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(440.1947,367.7876) rotate(-45)"><title>2.37582e-07, 0.974114, 0.0258853</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 8.25e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 8.25e-06 A 5.5 5.5 0 1 1 5.42741595 -0.890593 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.42741595 -0.890593 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(419.3020,333.9828) rotate(-45)"><title>0.00145668, 0.256242, 0.742301</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49976955 0.0503382 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49976955 0.0503382 A 5.5 5.5 0 0 1 -0.2659415 5.49356665 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.2659415 5.49356665 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(356.1490,269.2434) rotate(-45)"><title>0.118479, 0.117238, 0.764283</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.0451301 3.7265162000000003 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.0451301 3.7265162000000003 A 5.5 5.5 0 0 1 0.4929265 5.4778668999999995 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.4929265 5.4778668999999995 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(266.1680,228.6269) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(205.0331,141.7344) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(147.8749,78.3083) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(470.5841,316.9216) rotate(-45)"><title>0.00206295, 0.525143, 0.472794</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499538 0.07128825 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499538 0.07128825 A 5.5 5.5 0 1 1 -5.4198397 -0.93559565 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4198397 -0.93559565 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(500.9735,260.6031) rotate(-45)"><title>0.0157156, 0.480302, 0.503982</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4732084 0.5422108999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4732084 0.5422108999999999 A 5.5 5.5 0 0 1 -5.4982785 0.1375924 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4982785 0.1375924 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(485.7788,256.8958) rotate(-45)"><title>0.0196198, 0.460233, 0.520147</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4582616 0.6762970500000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4582616 0.6762970500000001 A 5.5 5.5 0 0 1 -5.45599065 0.69438105 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.45599065 0.69438105 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(531.3629,307.8663) rotate(-45)"><title>8.51254e-05, 0.619148, 0.380767</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499999450000001 0.0029419500000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499999450000001 0.0029419500000000005 A 5.5 5.5 0 1 1 -4.027413500000001 -3.7456562 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.027413500000001 -3.7456562 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(561.7523,295.3438) rotate(-45)"><title>0.000181644, 0.648812, 0.351007</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49999615 0.0062771500000000004 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49999615 0.0062771500000000004 A 5.5 5.5 0 1 1 -3.26090325 -4.429053199999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.26090325 -4.429053199999999 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(546.5576,294.6746) rotate(-45)"><title>0.000199255, 0.645704, 0.354097</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999956 0.006886000000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999956 0.006886000000000001 A 5.5 5.5 0 1 1 -3.34626545 -4.3649177 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.34626545 -4.3649177 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(592.1416,333.5728) rotate(-45)"><title>8.11163e-07, 0.84961, 0.150389</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 2.805e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 2.805e-05 A 5.5 5.5 0 1 1 3.2219208999999998 -4.45749095 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.2219208999999998 -4.45749095 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(622.5310,358.0163) rotate(-45)"><title>1.17044e-08, 0.0944851, 0.905515</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 5.5e-07 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 5.5e-07 A 5.5 5.5 0 0 1 4.5589203000000005 3.07672695 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5589203000000005 3.07672695 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(633.9271,338.6819) rotate(-45)"><title>1.69533e-07, 0.545171, 0.454829</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 6.0500000000000005e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 6.0500000000000005e-06 A 5.5 5.5 0 1 1 -5.2799615 -1.540132 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.2799615 -1.540132 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(683.3098,348.4066) rotate(-45)"><title>8.38324e-09, 0.701882, 0.298118</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 5.5e-07 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 5.5e-07 A 5.5 5.5 0 1 1 -1.6376217 -5.25054255 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6376217 -5.25054255 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(671.9138,340.8868) rotate(-45)"><title>5.05303e-08, 0.744397, 0.255603</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 1.6499999999999999e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 1.6499999999999999e-06 A 5.5 5.5 0 1 1 -0.1935758 -5.496592199999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.1935758 -5.496592199999999 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(652.9204,317.6193) rotate(-45)"><title>2.60239e-06, 0.705545, 0.294453</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 9.02e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 9.02e-05 A 5.5 5.5 0 1 1 -1.5162807000000003 -5.28686015 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.5162807000000003 -5.28686015 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(622.5310,309.6578) rotate(-45)"><title>1.69671e-05, 0.739051, 0.260932</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0005863 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0005863 A 5.5 5.5 0 1 1 -0.37749305 -5.4870299000000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.37749305 -5.4870299000000005 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(713.6992,373.6609) rotate(-45)"><title>7.93911e-12, 0.99914, 0.00085953</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 5.4999197 -0.029703300000000002 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999197 -0.029703300000000002 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(725.0952,352.9716) rotate(-45)"><title>8.64013e-07, 0.948236, 0.0517636</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 2.97e-05 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 2.97e-05 A 5.5 5.5 0 1 1 5.211657 -1.7574513 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.211657 -1.7574513 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(673.8131,294.9703) rotate(-45)"><title>0.000519071, 0.713376, 0.286105</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49997085 0.017937699999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49997085 0.017937699999999997 A 5.5 5.5 0 1 1 -1.2370082999999998 -5.3590867 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2370082999999998 -5.3590867 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(610.1853,256.2370) rotate(-45)"><title>0.0179214, 0.520463, 0.461616</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.46516795 0.61801025 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.46516795 0.61801025 A 5.5 5.5 0 1 1 -5.340819 -1.313642 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.340819 -1.313642 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(789.6727,297.9091) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(778.2767,295.6879) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-95" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(764.9813,287.4906) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-96" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(687.5833,133.0547) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-97" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(586.6810,126.7849) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-98" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(367.2780,52.7049) rotate(-45)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(425.0,42.0)"><text x="-204.98799999999997" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral probabilities under the no-regain model</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "ta02972b9fc0e438ca4632703a649ff68";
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
        })(modules["toyplot.coordinates.Axis"],"t58450993a78b40c79f2c4b93225d3bf6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0250000000000004, "min": -0.025000000000000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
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
    with_missing_tip, nstates=3, model="ER",
)

# An illustrative internal observation, not an inferred value reused as data.
with_fossil = observations.copy()
fossil_node = tree.treenode.children[0].idx
with_fossil.loc[fossil_node] = "B"
fossil_fit = tree.pcm.fit_discrete_ctmc(
    with_fossil, nstates=3, model="ER",
)
pd.DataFrame(
    {
        "tip data": {"nobs": fits["ER"].nobs, "q_AB": fits["ER"].qmatrix.loc["A", "B"]},
        "one missing tip": {"nobs": missing_fit.nobs, "q_AB": missing_fit.qmatrix.loc["A", "B"]},
        "added internal evidence": {"nobs": fossil_fit.nobs, "q_AB": fossil_fit.qmatrix.loc["A", "B"]},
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
      <td>0.239474</td>
    </tr>
    <tr>
      <th>one missing tip</th>
      <td>49.0</td>
      <td>0.258528</td>
    </tr>
    <tr>
      <th>added internal evidence</th>
      <td>51.0</td>
      <td>0.294116</td>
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
