<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fitting and comparing discrete CTMC models

Do all changes between character states occur at the same rate, or does the direction of change matter? A continuous-time Markov chain (CTMC) describes how a lineage moves between discrete states along a phylogeny. Here we use `fit_discrete_ctmc` to estimate those rates by maximum likelihood and compare ER, SYM, and ARD models.

Related species share evolutionary history. A cluster of tips in state A may descend from one ancestor in that state. The likelihood accounts for this shared ancestry by summing over unobserved ancestral states and possible changes along branches.

We begin with a simulated three-state character, compare rate models, and interpret the fitted process in terms of waiting times and branch transition probabilities. A second example asks whether a complex state can be regained after loss. Both examples use the same rate matrix across branches and through time.

For generating characters, see [simulating discrete traits](pcm-simulate-discrete.md). For probabilities of particular ancestral states, continue to [ancestral reconstruction](pcm-asr-discrete-ctmc.md).


```python
import numpy as np
import pandas as pd
import toytree
```

## What do ER, SYM, and ARD assume?

A CTMC is described by a rate matrix $Q$. Entry $q_{ij}$ is the instantaneous
rate of moving **from row state i to column state j**. Rates are in units of changes
per branch length unit. The diagonal is defined by $q_{ii}=-\sum_{j\ne i}q_{ij}$, so rows
sum to zero. The negative of the diagonal entry is the total rate of leaving that state.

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

## A three-state example

We simulate character X on a 50-tip birth–death tree with a crown age of 3 Myr. The states A, B, and C represent three alternative categories with no assumed ordering.

With the default relative rates of one, `rate_scalar=0.2` gives a rate of 0.2 per Myr to each other state. Each state has two possible destinations, so the total exit rate is 0.4 per Myr. This corresponds to **1.2 expected transitions** along a 3-Myr root-to-tip path. The realized history varies among lineages.

Only the tip states are supplied for fitting. The generating rates give us a reference for interpreting the estimates, while the missing ancestors make this an inference problem.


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



### View the observed character

Runs of related tips sharing a state illustrate the phylogenetic structure that the model must explain. Faster evolution can weaken this resemblance by allowing repeated changes along branches. The drawing shows the observations available to the fitter, with internal states left unknown.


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


<div class="toyplot" id="t0454e1f51df443e98dd47680d24e5f71" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="350.0px" viewBox="0 0 650.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta03366c8ef364faaa706d840f4b89de0"><g class="toyplot-coordinates-Cartesian" id="t75e71a3362044e1b868f6c0a1f623298"><clipPath id="tf9195a40dba9473e81cc3659c1bc2335"><rect x="34.987693330992236" y="50.0" width="550.0" height="250.0"></rect></clipPath><g clip-path="url(#tf9195a40dba9473e81cc3659c1bc2335)"></g><g class="toyplot-coordinates-Axis" id="teb6c3b2074134bd5a518a69b1aaf14b7" transform="translate(34.987693330992236,300.0)rotate(-90.0)"><line x1="32.27350440196563" y1="0" x2="249.00205614094102" y2="0" style=""></line><g><line x1="32.27350440196563" y1="0" x2="32.27350440196563" y2="5.0" style=""></line><line x1="104.51635498162409" y1="0" x2="104.51635498162409" y2="5.0" style=""></line><line x1="176.75920556128256" y1="0" x2="176.75920556128256" y2="5.0" style=""></line><line x1="249.00205614094102" y1="0" x2="249.00205614094102" y2="5.0" style=""></line></g><g><g transform="translate(32.27350440196563,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(104.51635498162409,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(176.75920556128256,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(249.00205614094102,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t45367f118f8e434db451db328fdb7256"><clipPath id="teb5531c25015410a946e4f467631bd02"><rect x="35.0" y="35.0" width="580.0" height="280.0"></rect></clipPath><g clip-path="url(#teb5531c25015410a946e4f467631bd02)"><g class="toytree-mark-Toytree" id="t930dcb512cc14a1c832ea514f4ec8175"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 75.5 163.1 L 57.2 163.1 L 57.2 267.7" id="56,0" style=""></path><path d="M 71.9 240.8 L 67.0 240.8 L 67.0 267.7" id="50,1" style=""></path><path d="M 71.9 240.8 L 76.8 240.8 L 76.8 267.7" id="50,2" style=""></path><path d="M 94.0 240.2 L 86.7 240.2 L 86.7 267.7" id="52,3" style=""></path><path d="M 101.4 253.1 L 96.5 253.1 L 96.5 267.7" id="51,4" style=""></path><path d="M 101.4 253.1 L 106.3 253.1 L 106.3 267.7" id="51,5" style=""></path><path d="M 105.1 214.2 L 116.1 214.2 L 116.1 267.7" id="53,6" style=""></path><path d="M 115.5 192.8 L 126.0 192.8 L 126.0 267.7" id="54,7" style=""></path><path d="M 105.6 123.4 L 135.8 123.4 L 135.8 267.7" id="57,8" style=""></path><path d="M 150.5 247.3 L 145.6 247.3 L 145.6 267.7" id="58,9" style=""></path><path d="M 150.5 247.3 L 155.4 247.3 L 155.4 267.7" id="58,10" style=""></path><path d="M 170.2 221.4 L 165.3 221.4 L 165.3 267.7" id="60,11" style=""></path><path d="M 170.2 221.4 L 175.1 221.4 L 175.1 267.7" id="60,12" style=""></path><path d="M 189.8 261.2 L 184.9 261.2 L 184.9 267.7" id="61,13" style=""></path><path d="M 189.8 261.2 L 194.7 261.2 L 194.7 267.7" id="61,14" style=""></path><path d="M 209.5 255.9 L 204.5 255.9 L 204.5 267.7" id="63,15" style=""></path><path d="M 209.5 255.9 L 214.4 255.9 L 214.4 267.7" id="63,16" style=""></path><path d="M 229.1 261.9 L 224.2 261.9 L 224.2 267.7" id="65,17" style=""></path><path d="M 229.1 261.9 L 234.0 261.9 L 234.0 267.7" id="65,18" style=""></path><path d="M 236.5 253.7 L 243.8 253.7 L 243.8 267.7" id="66,19" style=""></path><path d="M 258.6 248.3 L 253.7 248.3 L 253.7 267.7" id="68,20" style=""></path><path d="M 258.6 248.3 L 263.5 248.3 L 263.5 267.7" id="68,21" style=""></path><path d="M 265.9 144.2 L 273.3 144.2 L 273.3 267.7" id="69,22" style=""></path><path d="M 274.5 131.3 L 283.1 131.3 L 283.1 267.7" id="70,23" style=""></path><path d="M 297.9 260.9 L 293.0 260.9 L 293.0 267.7" id="71,24" style=""></path><path d="M 297.9 260.9 L 302.8 260.9 L 302.8 267.7" id="71,25" style=""></path><path d="M 317.5 247.5 L 312.6 247.5 L 312.6 267.7" id="72,26" style=""></path><path d="M 317.5 247.5 L 322.4 247.5 L 322.4 267.7" id="72,27" style=""></path><path d="M 337.2 258.3 L 332.3 258.3 L 332.3 267.7" id="74,28" style=""></path><path d="M 337.2 258.3 L 342.1 258.3 L 342.1 267.7" id="74,29" style=""></path><path d="M 356.8 246.6 L 351.9 246.6 L 351.9 267.7" id="76,30" style=""></path><path d="M 356.8 246.6 L 361.7 246.6 L 361.7 267.7" id="76,31" style=""></path><path d="M 376.5 250.8 L 371.6 250.8 L 371.6 267.7" id="78,32" style=""></path><path d="M 376.5 250.8 L 381.4 250.8 L 381.4 267.7" id="78,33" style=""></path><path d="M 396.1 250.2 L 391.2 250.2 L 391.2 267.7" id="82,34" style=""></path><path d="M 396.1 250.2 L 401.0 250.2 L 401.0 267.7" id="82,35" style=""></path><path d="M 403.5 194.3 L 410.8 194.3 L 410.8 267.7" id="83,36" style=""></path><path d="M 431.7 228.1 L 420.7 228.1 L 420.7 267.7" id="87,37" style=""></path><path d="M 435.4 246.0 L 430.5 246.0 L 430.5 267.7" id="85,38" style=""></path><path d="M 435.4 246.0 L 440.3 246.0 L 440.3 267.7" id="85,39" style=""></path><path d="M 442.8 241.8 L 450.1 241.8 L 450.1 267.7" id="86,40" style=""></path><path d="M 468.6 193.8 L 460.0 193.8 L 460.0 267.7" id="90,41" style=""></path><path d="M 477.2 225.2 L 469.8 225.2 L 469.8 267.7" id="89,42" style=""></path><path d="M 484.5 239.4 L 479.6 239.4 L 479.6 267.7" id="88,43" style=""></path><path d="M 484.5 239.4 L 489.4 239.4 L 489.4 267.7" id="88,44" style=""></path><path d="M 504.2 234.0 L 499.3 234.0 L 499.3 267.7" id="91,45" style=""></path><path d="M 504.2 234.0 L 509.1 234.0 L 509.1 267.7" id="91,46" style=""></path><path d="M 502.6 187.7 L 518.9 187.7 L 518.9 267.7" id="93,47" style=""></path><path d="M 533.6 239.5 L 528.7 239.5 L 528.7 267.7" id="94,48" style=""></path><path d="M 533.6 239.5 L 538.6 239.5 L 538.6 267.7" id="94,49" style=""></path><path d="M 93.7 179.6 L 71.9 179.6 L 71.9 240.8" id="55,50" style=""></path><path d="M 94.0 240.2 L 101.4 240.2 L 101.4 253.1" id="52,51" style=""></path><path d="M 105.1 214.2 L 94.0 214.2 L 94.0 240.2" id="53,52" style=""></path><path d="M 115.5 192.8 L 105.1 192.8 L 105.1 214.2" id="54,53" style=""></path><path d="M 93.7 179.6 L 115.5 179.6 L 115.5 192.8" id="55,54" style=""></path><path d="M 75.5 163.1 L 93.7 163.1 L 93.7 179.6" id="56,55" style=""></path><path d="M 105.6 123.4 L 75.5 123.4 L 75.5 163.1" id="57,56" style=""></path><path d="M 128.1 101.9 L 105.6 101.9 L 105.6 123.4" id="59,57" style=""></path><path d="M 128.1 101.9 L 150.5 101.9 L 150.5 247.3" id="59,58" style=""></path><path d="M 266.4 51.0 L 128.1 51.0 L 128.1 101.9" id="98,59" style=""></path><path d="M 180.0 206.1 L 170.2 206.1 L 170.2 221.4" id="62,60" style=""></path><path d="M 180.0 206.1 L 189.8 206.1 L 189.8 261.2" id="62,61" style=""></path><path d="M 194.7 205.6 L 180.0 205.6 L 180.0 206.1" id="64,62" style=""></path><path d="M 194.7 205.6 L 209.5 205.6 L 209.5 255.9" id="64,63" style=""></path><path d="M 215.6 181.8 L 194.7 181.8 L 194.7 205.6" id="67,64" style=""></path><path d="M 236.5 253.7 L 229.1 253.7 L 229.1 261.9" id="66,65" style=""></path><path d="M 215.6 181.8 L 236.5 181.8 L 236.5 253.7" id="67,66" style=""></path><path d="M 265.9 108.0 L 215.6 108.0 L 215.6 181.8" id="81,67" style=""></path><path d="M 265.9 144.2 L 258.6 144.2 L 258.6 248.3" id="69,68" style=""></path><path d="M 274.5 131.3 L 265.9 131.3 L 265.9 144.2" id="70,69" style=""></path><path d="M 316.3 109.6 L 274.5 109.6 L 274.5 131.3" id="80,70" style=""></path><path d="M 307.7 240.4 L 297.9 240.4 L 297.9 260.9" id="73,71" style=""></path><path d="M 307.7 240.4 L 317.5 240.4 L 317.5 247.5" id="73,72" style=""></path><path d="M 322.4 237.8 L 307.7 237.8 L 307.7 240.4" id="75,73" style=""></path><path d="M 322.4 237.8 L 337.2 237.8 L 337.2 258.3" id="75,74" style=""></path><path d="M 339.6 226.9 L 322.4 226.9 L 322.4 237.8" id="77,75" style=""></path><path d="M 339.6 226.9 L 356.8 226.9 L 356.8 246.6" id="77,76" style=""></path><path d="M 358.0 206.1 L 339.6 206.1 L 339.6 226.9" id="79,77" style=""></path><path d="M 358.0 206.1 L 376.5 206.1 L 376.5 250.8" id="79,78" style=""></path><path d="M 316.3 109.6 L 358.0 109.6 L 358.0 206.1" id="80,79" style=""></path><path d="M 265.9 108.0 L 316.3 108.0 L 316.3 109.6" id="81,80" style=""></path><path d="M 334.7 104.5 L 265.9 104.5 L 265.9 108.0" id="84,81" style=""></path><path d="M 403.5 194.3 L 396.1 194.3 L 396.1 250.2" id="83,82" style=""></path><path d="M 334.7 104.5 L 403.5 104.5 L 403.5 194.3" id="84,83" style=""></path><path d="M 404.8 97.2 L 334.7 97.2 L 334.7 104.5" id="97,84" style=""></path><path d="M 442.8 241.8 L 435.4 241.8 L 435.4 246.0" id="86,85" style=""></path><path d="M 431.7 228.1 L 442.8 228.1 L 442.8 241.8" id="87,86" style=""></path><path d="M 474.9 142.0 L 431.7 142.0 L 431.7 228.1" id="96,87" style=""></path><path d="M 477.2 225.2 L 484.5 225.2 L 484.5 239.4" id="89,88" style=""></path><path d="M 468.6 193.8 L 477.2 193.8 L 477.2 225.2" id="90,89" style=""></path><path d="M 486.4 192.1 L 468.6 192.1 L 468.6 193.8" id="92,90" style=""></path><path d="M 486.4 192.1 L 504.2 192.1 L 504.2 234.0" id="92,91" style=""></path><path d="M 502.6 187.7 L 486.4 187.7 L 486.4 192.1" id="93,92" style=""></path><path d="M 518.1 157.5 L 502.6 157.5 L 502.6 187.7" id="95,93" style=""></path><path d="M 518.1 157.5 L 533.6 157.5 L 533.6 239.5" id="95,94" style=""></path><path d="M 474.9 142.0 L 518.1 142.0 L 518.1 157.5" id="96,95" style=""></path><path d="M 404.8 97.2 L 474.9 97.2 L 474.9 142.0" id="97,96" style=""></path><path d="M 266.4 51.0 L 404.8 51.0 L 404.8 97.2" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1877,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(67.0116,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(76.8354,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(86.6593,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(96.4832,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(106.307,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(116.131,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r44</text></g><g class="toytree-TipLabel" transform="translate(125.955,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(135.779,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r41</text></g><g class="toytree-TipLabel" transform="translate(145.603,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(155.426,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r42</text></g><g class="toytree-TipLabel" transform="translate(165.25,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r47</text></g><g class="toytree-TipLabel" transform="translate(175.074,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(184.898,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(194.722,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(204.546,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(214.37,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(224.193,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(234.017,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(243.841,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r45</text></g><g class="toytree-TipLabel" transform="translate(253.665,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(263.489,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(273.313,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(283.137,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(292.961,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(302.784,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(312.608,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(322.432,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(332.256,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(342.08,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(351.904,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r43</text></g><g class="toytree-TipLabel" transform="translate(361.728,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(371.551,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(381.375,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(391.199,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(401.023,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(410.847,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(420.671,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(430.495,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(440.319,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r49</text></g><g class="toytree-TipLabel" transform="translate(450.142,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r48</text></g><g class="toytree-TipLabel" transform="translate(459.966,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(469.79,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(479.614,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(489.438,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r40</text></g><g class="toytree-TipLabel" transform="translate(499.262,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(509.086,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r46</text></g><g class="toytree-TipLabel" transform="translate(518.909,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(528.733,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(538.557,267.726)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g><g class="toytree-Annotation-Markers" id="t1cf461d4ed654c7c96ca7fc362cb4fc5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(57.1877,267.726)"><circle r="4.0"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(67.0116,267.726)"><circle r="4.0"></circle></g><g id="Mark-2" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(76.8354,267.726)"><circle r="4.0"></circle></g><g id="Mark-3" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(86.6593,267.726)"><circle r="4.0"></circle></g><g id="Mark-4" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(96.4832,267.726)"><circle r="4.0"></circle></g><g id="Mark-5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(106.307,267.726)"><circle r="4.0"></circle></g><g id="Mark-6" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(116.131,267.726)"><circle r="4.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(125.955,267.726)"><circle r="4.0"></circle></g><g id="Mark-8" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(135.779,267.726)"><circle r="4.0"></circle></g><g id="Mark-9" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(145.603,267.726)"><circle r="4.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(155.426,267.726)"><circle r="4.0"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(165.25,267.726)"><circle r="4.0"></circle></g><g id="Mark-12" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(175.074,267.726)"><circle r="4.0"></circle></g><g id="Mark-13" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(184.898,267.726)"><circle r="4.0"></circle></g><g id="Mark-14" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(194.722,267.726)"><circle r="4.0"></circle></g><g id="Mark-15" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(204.546,267.726)"><circle r="4.0"></circle></g><g id="Mark-16" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(214.37,267.726)"><circle r="4.0"></circle></g><g id="Mark-17" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(224.193,267.726)"><circle r="4.0"></circle></g><g id="Mark-18" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(234.017,267.726)"><circle r="4.0"></circle></g><g id="Mark-19" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(243.841,267.726)"><circle r="4.0"></circle></g><g id="Mark-20" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(253.665,267.726)"><circle r="4.0"></circle></g><g id="Mark-21" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(263.489,267.726)"><circle r="4.0"></circle></g><g id="Mark-22" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(273.313,267.726)"><circle r="4.0"></circle></g><g id="Mark-23" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(283.137,267.726)"><circle r="4.0"></circle></g><g id="Mark-24" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(292.961,267.726)"><circle r="4.0"></circle></g><g id="Mark-25" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(302.784,267.726)"><circle r="4.0"></circle></g><g id="Mark-26" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(312.608,267.726)"><circle r="4.0"></circle></g><g id="Mark-27" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(322.432,267.726)"><circle r="4.0"></circle></g><g id="Mark-28" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(332.256,267.726)"><circle r="4.0"></circle></g><g id="Mark-29" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(342.08,267.726)"><circle r="4.0"></circle></g><g id="Mark-30" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(351.904,267.726)"><circle r="4.0"></circle></g><g id="Mark-31" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(361.728,267.726)"><circle r="4.0"></circle></g><g id="Mark-32" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(371.551,267.726)"><circle r="4.0"></circle></g><g id="Mark-33" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(381.375,267.726)"><circle r="4.0"></circle></g><g id="Mark-34" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(391.199,267.726)"><circle r="4.0"></circle></g><g id="Mark-35" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(401.023,267.726)"><circle r="4.0"></circle></g><g id="Mark-36" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(410.847,267.726)"><circle r="4.0"></circle></g><g id="Mark-37" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(420.671,267.726)"><circle r="4.0"></circle></g><g id="Mark-38" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(430.495,267.726)"><circle r="4.0"></circle></g><g id="Mark-39" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(440.319,267.726)"><circle r="4.0"></circle></g><g id="Mark-40" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(450.142,267.726)"><circle r="4.0"></circle></g><g id="Mark-41" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(459.966,267.726)"><circle r="4.0"></circle></g><g id="Mark-42" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(469.79,267.726)"><circle r="4.0"></circle></g><g id="Mark-43" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(479.614,267.726)"><circle r="4.0"></circle></g><g id="Mark-44" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(489.438,267.726)"><circle r="4.0"></circle></g><g id="Mark-45" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(499.262,267.726)"><circle r="4.0"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(509.086,267.726)"><circle r="4.0"></circle></g><g id="Mark-47" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(518.909,267.726)"><circle r="4.0"></circle></g><g id="Mark-48" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(528.733,267.726)"><circle r="4.0"></circle></g><g id="Mark-49" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(538.557,267.726)"><circle r="4.0"></circle></g></g><g id="t80d2fef4265d48ad8fbf1cf8c0d65224" class="toytree-Annotation-Legend" transform="translate(567.4742015089014,140.96221972854667)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(12.957,-15.2)"><text x="-19.674" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X state</text></g></g></g><g transform="translate(325.0,42.0)"><text x="-90.24399999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait X generated under ER</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "ta03366c8ef364faaa706d840f4b89de0";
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
        })(modules["toyplot.coordinates.Axis"],"teb6c3b2074134bd5a518a69b1aaf14b7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.013813738675201, "min": -0.44673630875596887}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit and compare transition-rate models

We first fit ER to learn what the result contains, then allow progressively more rates under SYM and ARD. The comparison asks whether that additional flexibility improves the explanation of the observed character enough to justify the extra parameters.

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

### Fit the equal-rates model

`fit_discrete_ctmc` returns the likelihood, fitted rate matrix, parameter count, and optimization diagnostics. The declared `state_labels` order applies to matrix rows and columns and to positional root probabilities. Labeled matrices also allow named access, such as `fit.qmatrix.loc["A", "B"]`.


```python
# fit a 3-state "equal-rates" CTMC model to the data "X"
fit = tree.pcm.fit_discrete_ctmc(data="X", nstates=3, model="ER", state_labels=["A", "B", "C"])

# show the returned model fit object
print(fit)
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


The fitted Q matrix gives the rate for each directed change. Under ER, all off-diagonal entries share the same estimate:


```python
# show Q stored in the result object
fit.qmatrix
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



### Allow more flexible rates

Each candidate uses the same observations. Here we retain the default root assumption: the root distribution is the stationary distribution implied by each candidate's Q. It is uniform for ER and SYM and can be nonuniform for ARD. Thus this comparison includes the consequences of each model's stationary root assumption. The later no-regain example instead fixes the same root state for every candidate.


```python
# Keep each result so that we can inspect it after comparing the models.
fits = {}
for model in ["ER", "SYM", "ARD"]:
    fits[model] = tree.pcm.fit_discrete_ctmc(
        data="X", nstates=3, model=model, state_labels=["A", "B", "C"],
    )
```

### Compare support with AIC

AIC balances likelihood against parameter count: `AIC = 2*k - 2*loglik`. Smaller values are preferred. The weights summarize relative support among the candidates supplied to `aic_table`. They do not give the probability that a model is biologically true.

All candidates must use the same observations. Here we compare AIC, retain the fitted objects for checking their diagnostics, and display only the columns needed to interpret the ranking.

??? info "AICc and the observation count"

    The returned table also includes AICc, a small-sample correction undefined when `n <= k + 1`. By default, `nobs` counts nonmissing observed tips and internal nodes. It does not estimate an effective number of independent observations. You can supply `nobs` explicitly to use another sample-size convention, but the candidates must still describe the same observations.


```python
table = toytree.pcm.aic_table(fits.values(), rank_by="AIC")
table[["model", "loglik", "k", "AIC", "dAIC", "weight_AIC", "converged"]].round(3)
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
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ER</td>
      <td>-40.705</td>
      <td>1</td>
      <td>83.409</td>
      <td>0.000</td>
      <td>0.739</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SYM</td>
      <td>-39.822</td>
      <td>3</td>
      <td>85.644</td>
      <td>2.234</td>
      <td>0.242</td>
      <td>True</td>
    </tr>
    <tr>
      <th>2</th>
      <td>ARD</td>
      <td>-39.383</td>
      <td>6</td>
      <td>90.766</td>
      <td>7.357</td>
      <td>0.019</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



ER has the lowest AIC in this example, with approximately 74% of the AIC weight; SYM retains about 24%. SYM and ARD improve the likelihood, but their additional parameters cost more than those improvements gain in this comparison. ER therefore provides a useful working model for interpreting the rates below. These weights describe support within the candidate set.

Check convergence and boundary diagnostics before interpreting a ranking. Successful optimization alone does not establish that every rate is well determined.

## What do the fitted rates imply?

The ER estimate is about 0.239 per Myr for each destination, compared with the generating value of 0.2. To understand the evolutionary process this describes, we can translate Q into the expected waiting time until a change and the probabilities of different states at the end of a branch.


```python
# Use ER, the lowest-AIC candidate in this example.
best_fit = fits["ER"]
best_fit.qmatrix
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



### Waiting times

The waiting time between state transitions can be modeled as exponential.
While a lineage occupies state i, its mean time until the next change
is $1/(-q_{ii})$.


```python
# get the exit rates (-q_ii)
exit_rates = -np.diag(best_fit.qmatrix)

# show inst. transition rates and waiting times to a transition
# as a labeled dataframe
pd.DataFrame(
    {
        "exit rate per Myr": exit_rates,
        "mean waiting time (Myr)": 1.0 / exit_rates,
    },
    index=best_fit.state_labels,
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



### From rates to transition probabilities

When the exit rate is positive, the probability that the **next change** goes from i to j is $q_{ij}/(-q_{ii})$. A zero off-diagonal rate forbids that direct move. A state is absorbing only when all its outgoing rates are zero, in which case there is no next change to condition on.

Under ER, a lineage leaving A is equally likely to move to B or C:


```python
# probability of transitioning from A to B conditional on a change occurring
best_fit.qmatrix.loc["A", "B"] / -best_fit.qmatrix.loc["A", "A"]
```




    0.5



For a branch of duration t, the matrix $P(t)=e^{Qt}$ gives the probabilities of its endpoint states conditional on its starting state. Starting in A, the fitted model gives about a 66% probability of ending in A after 1 Myr and about 17% each of ending in B or C. Ending in A includes histories that left A and returned.


```python
from scipy.linalg import expm

```


```python
# Transition probabilities over one million years.
branch_duration = 1.0
transition_probabilities = expm(best_fit.qmatrix * branch_duration)

# show as a labeled dataframe
pd.DataFrame(transition_probabilities, index=best_fit.state_labels, columns=best_fit.state_labels)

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
      <td>0.658347</td>
      <td>0.170826</td>
      <td>0.170826</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.170826</td>
      <td>0.658347</td>
      <td>0.170826</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.170826</td>
      <td>0.170826</td>
      <td>0.658347</td>
    </tr>
  </tbody>
</table>
</div>



After 10 Myr, each endpoint state has probability close to one third under this fitted ER model. The process has nearly lost its dependence on the starting state and approached its stationary distribution. This explains why a high rate can be difficult to estimate precisely: still faster evolution may produce almost the same endpoint probabilities.


```python
# Transition probabilities over ten million years.
branch_duration = 10.0
transition_probabilities = expm(best_fit.qmatrix * branch_duration)

# show as a labeled dataframe
pd.DataFrame(transition_probabilities, index=best_fit.state_labels, columns=best_fit.state_labels)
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
      <td>0.333839</td>
      <td>0.333081</td>
      <td>0.333081</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.333081</td>
      <td>0.333839</td>
      <td>0.333081</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.333081</td>
      <td>0.333081</td>
      <td>0.333839</td>
    </tr>
  </tbody>
</table>
</div>



## How does the root assumption affect the fit?

The root distribution supplies information about the character before the observed tips. Changing that assumption can change the rates that best explain the data, even though the transition constraints stay the same.

The default uses the unique stationary distribution implied by Q, satisfying $\pi Q=0$. Stationary frequencies describe the long-time behavior of the process and are not estimated as separate parameters or set to the observed tip fractions. An ARD model can imply nonuniform frequencies. If Q has no unique stationary distribution, supply an explicit root prior.

Here we keep ER but assign 90% prior probability to C at the root. A labeled Series makes the correspondence between states and probabilities explicit.


```python
# Smaller demonstration: assess sensitivity to prior information about the root.
fit_root_C = tree.pcm.fit_discrete_ctmc(
    "X",
    nstates=3,
    model="ER",
    root_prior=pd.Series([0.05, 0.05, 0.90], index=["A", "B", "C"]),
)
```


```python
# Q matrix rates are higher when root is biased to state C
pd.DataFrame(
    {
        "stationary root prior": fits["ER"].qmatrix.loc["A"],
        "biased root prior": fit_root_C.qmatrix.loc["A"],
    },
    index=fits["ER"].state_labels,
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
      <th>biased root prior</th>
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



The larger fitted rate under the C-biased prior shows that root information can affect rate estimation even under ER. Use root assumptions that match the biological question, and examine sensitivity when that information is uncertain.

## Testing a no-regain model

Could a complex character be lost but never regained? We can express that hypothesis by fixing particular transition rates to zero and comparing it with models that allow return transitions.

Let A represent the complex state and B and C represent alternatives after its loss. We prohibit B → A and C → A, while allowing A → B, A → C, B → C, and C → B. We simulate a second character under this process on the same tree.

This is a model of **no regain after loss**, conditional on A already being present at the root. It does not estimate the origin of A or implement a general single-origin Dollo model. The biological hypothesis requires evidence about the character itself; [Igic et al. (2006)](#references) provide an empirical example of testing directional change.

Every candidate below uses the same root prior `[1, 0, 0]`. The comparison therefore asks about transition constraints under a shared root assumption.


```python
# define a relative rates matrix for the simulation
generating_rates = np.array([
    [0.0, 0.35, 0.15],  # A can be lost in two ways.
    [0.0, 0.00, 0.50],  # B cannot regain A.
    [0.0, 0.30, 0.00],  # C cannot regain A.
])

# generate data under this model, requiring root in state A
dollo_tree = tree.copy()
dollo_trait = "Dollo"
state_labels = ["A", "B", "C"]
dollo_tree.pcm.simulate_discrete_trait(
    nstates=3,
    model="ARD",
    relative_rates=generating_rates,
    state_labels=["A", "B", "C"],
    root_prior=[1.0, 0.0, 0.0],
    tips_only=True,
    name="Dollo",
    inplace=True,
    seed=203,
)

# draw the tree
canvas, axes, mark = dollo_tree.draw(
    width=700,
    height=400,
    layout="d",
    scale_bar=True,
    label="Irreversible simulation: state A can be lost but not regained",
)

# add simulated tip node states
tip_marks = dollo_tree.annotate.add_tip_markers(axes, color=("Dollo", "Set2"), size=9);

# add legend
dollo_tree.annotate.add_legend_from_annotation_marker(axes, mark=tip_marks, label="Trait states");
```


<div class="toyplot" id="t1a461ec97fe3495ea8b98c57dcc795a4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="400.0px" viewBox="0 0 700.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te0be5d67bfa54f95ba2059f23a753018"><g class="toyplot-coordinates-Cartesian" id="tae0cd1bc612442ba89e84e0a02f38ff9"><clipPath id="t4ea2c0397a76463592b7370a74d6635e"><rect x="34.9770411340375" y="50.0" width="600.0" height="300.0"></rect></clipPath><g clip-path="url(#t4ea2c0397a76463592b7370a74d6635e)"></g><g class="toyplot-coordinates-Axis" id="t3ed0b6024d4048eb98f3c04d8e7d0c43" transform="translate(34.9770411340375,350.0)rotate(-90.0)"><line x1="32.30053828921554" y1="0" x2="299.00122021369157" y2="0" style=""></line><g><line x1="32.30053828921554" y1="0" x2="32.30053828921554" y2="5.0" style=""></line><line x1="121.2007655973742" y1="0" x2="121.2007655973742" y2="5.0" style=""></line><line x1="210.10099290553288" y1="0" x2="210.10099290553288" y2="5.0" style=""></line><line x1="299.0012202136915" y1="0" x2="299.0012202136915" y2="5.0" style=""></line></g><g><g transform="translate(32.30053828921554,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(121.2007655973742,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(210.10099290553288,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(299.0012202136915,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb128e801b62541a19869ec6d82cf7f76"><clipPath id="t2dc9208be22849d3a0eece9ddc24edf3"><rect x="35.0" y="35.0" width="630.0" height="330.0"></rect></clipPath><g clip-path="url(#t2dc9208be22849d3a0eece9ddc24edf3)"><g class="toytree-mark-Toytree" id="t972bbc42324f438a8b7c1ad3889427b1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 76.4 188.9 L 57.2 188.9 L 57.2 317.7" id="56,0" style=""></path><path d="M 72.7 284.6 L 67.5 284.6 L 67.5 317.7" id="50,1" style=""></path><path d="M 72.7 284.6 L 77.9 284.6 L 77.9 317.7" id="50,2" style=""></path><path d="M 96.0 283.8 L 88.2 283.8 L 88.2 317.7" id="52,3" style=""></path><path d="M 103.7 299.7 L 98.6 299.7 L 98.6 317.7" id="51,4" style=""></path><path d="M 103.7 299.7 L 108.9 299.7 L 108.9 317.7" id="51,5" style=""></path><path d="M 107.6 251.8 L 119.2 251.8 L 119.2 317.7" id="53,6" style=""></path><path d="M 118.6 225.5 L 129.6 225.5 L 129.6 317.7" id="54,7" style=""></path><path d="M 108.2 140.1 L 139.9 140.1 L 139.9 317.7" id="57,8" style=""></path><path d="M 155.4 292.6 L 150.3 292.6 L 150.3 317.7" id="58,9" style=""></path><path d="M 155.4 292.6 L 160.6 292.6 L 160.6 317.7" id="58,10" style=""></path><path d="M 176.1 260.6 L 171.0 260.6 L 171.0 317.7" id="60,11" style=""></path><path d="M 176.1 260.6 L 181.3 260.6 L 181.3 317.7" id="60,12" style=""></path><path d="M 196.8 309.7 L 191.7 309.7 L 191.7 317.7" id="61,13" style=""></path><path d="M 196.8 309.7 L 202.0 309.7 L 202.0 317.7" id="61,14" style=""></path><path d="M 217.5 303.1 L 212.3 303.1 L 212.3 317.7" id="63,15" style=""></path><path d="M 217.5 303.1 L 222.7 303.1 L 222.7 317.7" id="63,16" style=""></path><path d="M 238.2 310.6 L 233.0 310.6 L 233.0 317.7" id="65,17" style=""></path><path d="M 238.2 310.6 L 243.4 310.6 L 243.4 317.7" id="65,18" style=""></path><path d="M 246.0 300.4 L 253.7 300.4 L 253.7 317.7" id="66,19" style=""></path><path d="M 269.2 293.8 L 264.1 293.8 L 264.1 317.7" id="68,20" style=""></path><path d="M 269.2 293.8 L 274.4 293.8 L 274.4 317.7" id="68,21" style=""></path><path d="M 277.0 165.6 L 284.8 165.6 L 284.8 317.7" id="69,22" style=""></path><path d="M 286.0 149.8 L 295.1 149.8 L 295.1 317.7" id="70,23" style=""></path><path d="M 310.6 309.3 L 305.4 309.3 L 305.4 317.7" id="71,24" style=""></path><path d="M 310.6 309.3 L 315.8 309.3 L 315.8 317.7" id="71,25" style=""></path><path d="M 331.3 292.8 L 326.1 292.8 L 326.1 317.7" id="72,26" style=""></path><path d="M 331.3 292.8 L 336.5 292.8 L 336.5 317.7" id="72,27" style=""></path><path d="M 352.0 306.1 L 346.8 306.1 L 346.8 317.7" id="74,28" style=""></path><path d="M 352.0 306.1 L 357.2 306.1 L 357.2 317.7" id="74,29" style=""></path><path d="M 372.7 291.8 L 367.5 291.8 L 367.5 317.7" id="76,30" style=""></path><path d="M 372.7 291.8 L 377.9 291.8 L 377.9 317.7" id="76,31" style=""></path><path d="M 393.4 296.9 L 388.2 296.9 L 388.2 317.7" id="78,32" style=""></path><path d="M 393.4 296.9 L 398.5 296.9 L 398.5 317.7" id="78,33" style=""></path><path d="M 414.1 296.1 L 408.9 296.1 L 408.9 317.7" id="82,34" style=""></path><path d="M 414.1 296.1 L 419.2 296.1 L 419.2 317.7" id="82,35" style=""></path><path d="M 421.8 227.3 L 429.6 227.3 L 429.6 317.7" id="83,36" style=""></path><path d="M 451.6 268.9 L 439.9 268.9 L 439.9 317.7" id="87,37" style=""></path><path d="M 455.4 290.9 L 450.3 290.9 L 450.3 317.7" id="85,38" style=""></path><path d="M 455.4 290.9 L 460.6 290.9 L 460.6 317.7" id="85,39" style=""></path><path d="M 463.2 285.8 L 471.0 285.8 L 471.0 317.7" id="86,40" style=""></path><path d="M 490.4 226.8 L 481.3 226.8 L 481.3 317.7" id="90,41" style=""></path><path d="M 499.4 265.4 L 491.6 265.4 L 491.6 317.7" id="89,42" style=""></path><path d="M 507.2 282.9 L 502.0 282.9 L 502.0 317.7" id="88,43" style=""></path><path d="M 507.2 282.9 L 512.3 282.9 L 512.3 317.7" id="88,44" style=""></path><path d="M 527.8 276.2 L 522.7 276.2 L 522.7 317.7" id="91,45" style=""></path><path d="M 527.8 276.2 L 533.0 276.2 L 533.0 317.7" id="91,46" style=""></path><path d="M 526.2 219.3 L 543.4 219.3 L 543.4 317.7" id="93,47" style=""></path><path d="M 558.9 282.9 L 553.7 282.9 L 553.7 317.7" id="94,48" style=""></path><path d="M 558.9 282.9 L 564.1 282.9 L 564.1 317.7" id="94,49" style=""></path><path d="M 95.6 209.3 L 72.7 209.3 L 72.7 284.6" id="55,50" style=""></path><path d="M 96.0 283.8 L 103.7 283.8 L 103.7 299.7" id="52,51" style=""></path><path d="M 107.6 251.8 L 96.0 251.8 L 96.0 283.8" id="53,52" style=""></path><path d="M 118.6 225.5 L 107.6 225.5 L 107.6 251.8" id="54,53" style=""></path><path d="M 95.6 209.3 L 118.6 209.3 L 118.6 225.5" id="55,54" style=""></path><path d="M 76.4 188.9 L 95.6 188.9 L 95.6 209.3" id="56,55" style=""></path><path d="M 108.2 140.1 L 76.4 140.1 L 76.4 188.9" id="57,56" style=""></path><path d="M 131.8 113.7 L 108.2 113.7 L 108.2 140.1" id="59,57" style=""></path><path d="M 131.8 113.7 L 155.4 113.7 L 155.4 292.6" id="59,58" style=""></path><path d="M 277.5 51.0 L 131.8 51.0 L 131.8 113.7" id="98,59" style=""></path><path d="M 186.5 241.9 L 176.1 241.9 L 176.1 260.6" id="62,60" style=""></path><path d="M 186.5 241.9 L 196.8 241.9 L 196.8 309.7" id="62,61" style=""></path><path d="M 202.0 241.2 L 186.5 241.2 L 186.5 241.9" id="64,62" style=""></path><path d="M 202.0 241.2 L 217.5 241.2 L 217.5 303.1" id="64,63" style=""></path><path d="M 224.0 211.9 L 202.0 211.9 L 202.0 241.2" id="67,64" style=""></path><path d="M 246.0 300.4 L 238.2 300.4 L 238.2 310.6" id="66,65" style=""></path><path d="M 224.0 211.9 L 246.0 211.9 L 246.0 300.4" id="67,66" style=""></path><path d="M 277.0 121.2 L 224.0 121.2 L 224.0 211.9" id="81,67" style=""></path><path d="M 277.0 165.6 L 269.2 165.6 L 269.2 293.8" id="69,68" style=""></path><path d="M 286.0 149.8 L 277.0 149.8 L 277.0 165.6" id="70,69" style=""></path><path d="M 330.0 123.1 L 286.0 123.1 L 286.0 149.8" id="80,70" style=""></path><path d="M 321.0 284.1 L 310.6 284.1 L 310.6 309.3" id="73,71" style=""></path><path d="M 321.0 284.1 L 331.3 284.1 L 331.3 292.8" id="73,72" style=""></path><path d="M 336.5 280.9 L 321.0 280.9 L 321.0 284.1" id="75,73" style=""></path><path d="M 336.5 280.9 L 352.0 280.9 L 352.0 306.1" id="75,74" style=""></path><path d="M 354.6 267.4 L 336.5 267.4 L 336.5 280.9" id="77,75" style=""></path><path d="M 354.6 267.4 L 372.7 267.4 L 372.7 291.8" id="77,76" style=""></path><path d="M 374.0 241.8 L 354.6 241.8 L 354.6 267.4" id="79,77" style=""></path><path d="M 374.0 241.8 L 393.4 241.8 L 393.4 296.9" id="79,78" style=""></path><path d="M 330.0 123.1 L 374.0 123.1 L 374.0 241.8" id="80,79" style=""></path><path d="M 277.0 121.2 L 330.0 121.2 L 330.0 123.1" id="81,80" style=""></path><path d="M 349.4 116.9 L 277.0 116.9 L 277.0 121.2" id="84,81" style=""></path><path d="M 421.8 227.3 L 414.1 227.3 L 414.1 296.1" id="83,82" style=""></path><path d="M 349.4 116.9 L 421.8 116.9 L 421.8 227.3" id="84,83" style=""></path><path d="M 423.2 107.9 L 349.4 107.9 L 349.4 116.9" id="97,84" style=""></path><path d="M 463.2 285.8 L 455.4 285.8 L 455.4 290.9" id="86,85" style=""></path><path d="M 451.6 268.9 L 463.2 268.9 L 463.2 285.8" id="87,86" style=""></path><path d="M 497.1 162.9 L 451.6 162.9 L 451.6 268.9" id="96,87" style=""></path><path d="M 499.4 265.4 L 507.2 265.4 L 507.2 282.9" id="89,88" style=""></path><path d="M 490.4 226.8 L 499.4 226.8 L 499.4 265.4" id="90,89" style=""></path><path d="M 509.1 224.6 L 490.4 224.6 L 490.4 226.8" id="92,90" style=""></path><path d="M 509.1 224.6 L 527.8 224.6 L 527.8 276.2" id="92,91" style=""></path><path d="M 526.2 219.3 L 509.1 219.3 L 509.1 224.6" id="93,92" style=""></path><path d="M 542.6 182.1 L 526.2 182.1 L 526.2 219.3" id="95,93" style=""></path><path d="M 542.6 182.1 L 558.9 182.1 L 558.9 282.9" id="95,94" style=""></path><path d="M 497.1 162.9 L 542.6 162.9 L 542.6 182.1" id="96,95" style=""></path><path d="M 423.2 107.9 L 497.1 107.9 L 497.1 162.9" id="97,96" style=""></path><path d="M 277.5 51.0 L 423.2 51.0 L 423.2 107.9" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.177,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(67.5215,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(77.8659,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(88.2104,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(98.5548,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(108.899,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(119.244,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r44</text></g><g class="toytree-TipLabel" transform="translate(129.588,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(139.933,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r41</text></g><g class="toytree-TipLabel" transform="translate(150.277,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(160.622,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r42</text></g><g class="toytree-TipLabel" transform="translate(170.966,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r47</text></g><g class="toytree-TipLabel" transform="translate(181.31,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(191.655,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(201.999,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(212.344,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(222.688,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(233.033,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(243.377,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(253.722,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r45</text></g><g class="toytree-TipLabel" transform="translate(264.066,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(274.41,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(284.755,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(295.099,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(305.444,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(315.788,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(326.133,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(336.477,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(346.822,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(357.166,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(367.51,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r43</text></g><g class="toytree-TipLabel" transform="translate(377.855,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(388.199,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(398.544,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(408.888,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(419.233,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(429.577,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(439.922,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(450.266,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(460.61,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r49</text></g><g class="toytree-TipLabel" transform="translate(470.955,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r48</text></g><g class="toytree-TipLabel" transform="translate(481.299,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(491.644,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(501.988,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(512.333,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r40</text></g><g class="toytree-TipLabel" transform="translate(522.677,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(533.022,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r46</text></g><g class="toytree-TipLabel" transform="translate(543.366,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(553.71,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(564.055,317.699)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g><g class="toytree-Annotation-Markers" id="ta594dc30c73b4ad3b6248cbcf9e5aca6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(57.177,317.699)"><circle r="4.5"></circle></g><g id="Mark-1" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(67.5215,317.699)"><circle r="4.5"></circle></g><g id="Mark-2" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(77.8659,317.699)"><circle r="4.5"></circle></g><g id="Mark-3" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(88.2104,317.699)"><circle r="4.5"></circle></g><g id="Mark-4" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(98.5548,317.699)"><circle r="4.5"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(108.899,317.699)"><circle r="4.5"></circle></g><g id="Mark-6" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(119.244,317.699)"><circle r="4.5"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(129.588,317.699)"><circle r="4.5"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(139.933,317.699)"><circle r="4.5"></circle></g><g id="Mark-9" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(150.277,317.699)"><circle r="4.5"></circle></g><g id="Mark-10" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(160.622,317.699)"><circle r="4.5"></circle></g><g id="Mark-11" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(170.966,317.699)"><circle r="4.5"></circle></g><g id="Mark-12" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(181.31,317.699)"><circle r="4.5"></circle></g><g id="Mark-13" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(191.655,317.699)"><circle r="4.5"></circle></g><g id="Mark-14" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(201.999,317.699)"><circle r="4.5"></circle></g><g id="Mark-15" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(212.344,317.699)"><circle r="4.5"></circle></g><g id="Mark-16" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(222.688,317.699)"><circle r="4.5"></circle></g><g id="Mark-17" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(233.033,317.699)"><circle r="4.5"></circle></g><g id="Mark-18" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(243.377,317.699)"><circle r="4.5"></circle></g><g id="Mark-19" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(253.722,317.699)"><circle r="4.5"></circle></g><g id="Mark-20" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(264.066,317.699)"><circle r="4.5"></circle></g><g id="Mark-21" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(274.41,317.699)"><circle r="4.5"></circle></g><g id="Mark-22" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(284.755,317.699)"><circle r="4.5"></circle></g><g id="Mark-23" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(295.099,317.699)"><circle r="4.5"></circle></g><g id="Mark-24" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(305.444,317.699)"><circle r="4.5"></circle></g><g id="Mark-25" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(315.788,317.699)"><circle r="4.5"></circle></g><g id="Mark-26" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(326.133,317.699)"><circle r="4.5"></circle></g><g id="Mark-27" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(336.477,317.699)"><circle r="4.5"></circle></g><g id="Mark-28" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(346.822,317.699)"><circle r="4.5"></circle></g><g id="Mark-29" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(357.166,317.699)"><circle r="4.5"></circle></g><g id="Mark-30" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(367.51,317.699)"><circle r="4.5"></circle></g><g id="Mark-31" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(377.855,317.699)"><circle r="4.5"></circle></g><g id="Mark-32" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(388.199,317.699)"><circle r="4.5"></circle></g><g id="Mark-33" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(398.544,317.699)"><circle r="4.5"></circle></g><g id="Mark-34" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(408.888,317.699)"><circle r="4.5"></circle></g><g id="Mark-35" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(419.233,317.699)"><circle r="4.5"></circle></g><g id="Mark-36" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(429.577,317.699)"><circle r="4.5"></circle></g><g id="Mark-37" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(439.922,317.699)"><circle r="4.5"></circle></g><g id="Mark-38" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(450.266,317.699)"><circle r="4.5"></circle></g><g id="Mark-39" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(460.61,317.699)"><circle r="4.5"></circle></g><g id="Mark-40" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(470.955,317.699)"><circle r="4.5"></circle></g><g id="Mark-41" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(481.299,317.699)"><circle r="4.5"></circle></g><g id="Mark-42" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(491.644,317.699)"><circle r="4.5"></circle></g><g id="Mark-43" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(501.988,317.699)"><circle r="4.5"></circle></g><g id="Mark-44" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(512.333,317.699)"><circle r="4.5"></circle></g><g id="Mark-45" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(522.677,317.699)"><circle r="4.5"></circle></g><g id="Mark-46" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(533.022,317.699)"><circle r="4.5"></circle></g><g id="Mark-47" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(543.366,317.699)"><circle r="4.5"></circle></g><g id="Mark-48" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(553.71,317.699)"><circle r="4.5"></circle></g><g id="Mark-49" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(564.055,317.699)"><circle r="4.5"></circle></g></g><g id="t12a24ba560bb4299b3ad75facafacd8f" class="toytree-Annotation-Legend" transform="translate(605.3079324199011,165.94912074854645)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(12.957,-15.2)"><text x="-32.01" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait states</text></g></g></g><g transform="translate(350.0,42.0)"><text x="-197.61" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Irreversible simulation: state A can be lost but not regained</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te0be5d67bfa54f95ba2059f23a753018";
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
        })(modules["toyplot.coordinates.Axis"],"t3ed0b6024d4048eb98f3c04d8e7d0c43",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0112348395111113, "min": -0.3633347097893327}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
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
], index=state_labels, columns=state_labels)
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

```

    /home/deren/miniconda3/envs/toytree-dev/lib/python3.12/site-packages/scipy/optimize/_numdiff.py:592: RuntimeWarning: invalid value encountered in subtract
      df = fun(x1) - f0



```python
# Give the constrained candidate a distinct display name in the comparison.
from dataclasses import replace

```


```python
candidates_for_table = list(dollo_candidates.values()) + [
    replace(irreversible_fit, model="ARD: no regain of A")
]
dollo_comparison = toytree.pcm.aic_table(
    candidates_for_table,
    rank_by="AIC",
)
dollo_comparison[["model", "loglik", "k", "AIC", "weight_AIC", "converged"]].round(3)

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
      <th>weight_AIC</th>
      <th>converged</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ARD: no regain of A</td>
      <td>-34.134</td>
      <td>4</td>
      <td>76.268</td>
      <td>0.854</td>
      <td>True</td>
    </tr>
    <tr>
      <th>1</th>
      <td>ARD</td>
      <td>-34.134</td>
      <td>6</td>
      <td>80.268</td>
      <td>0.116</td>
      <td>True</td>
    </tr>
    <tr>
      <th>2</th>
      <td>SYM</td>
      <td>-38.909</td>
      <td>3</td>
      <td>83.818</td>
      <td>0.020</td>
      <td>True</td>
    </tr>
    <tr>
      <th>3</th>
      <td>ER</td>
      <td>-41.501</td>
      <td>1</td>
      <td>85.001</td>
      <td>0.011</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.DataFrame(
    {
        "generating rate": [generating_rates[i, j] for i in range(3) for j in range(3) if i != j],
        "unconstrained ARD": [dollo_candidates["ARD"].qmatrix.loc[state_labels[i], state_labels[j]] for i in range(3) for j in range(3) if i != j],
        "irreversible ARD": [irreversible_fit.qmatrix.loc[state_labels[i], state_labels[j]] for i in range(3) for j in range(3) if i != j],
    },
    index=[f"{state_labels[i]} → {state_labels[j]}" for i in range(3) for j in range(3) if i != j],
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
      <td>6.025005e-01</td>
      <td>6.025717e-01</td>
    </tr>
    <tr>
      <th>A → C</th>
      <td>0.15</td>
      <td>1.328042e-07</td>
      <td>3.820037e-07</td>
    </tr>
    <tr>
      <th>B → A</th>
      <td>0.00</td>
      <td>4.304304e-09</td>
      <td>0.000000e+00</td>
    </tr>
    <tr>
      <th>B → C</th>
      <td>0.50</td>
      <td>9.983550e-01</td>
      <td>9.986042e-01</td>
    </tr>
    <tr>
      <th>C → A</th>
      <td>0.00</td>
      <td>4.304304e-09</td>
      <td>0.000000e+00</td>
    </tr>
    <tr>
      <th>C → B</th>
      <td>0.30</td>
      <td>2.854238e-01</td>
      <td>2.854324e-01</td>
    </tr>
  </tbody>
</table>
</div>



The no-regain candidate has the lowest AIC, with about 85% of the weight. Its likelihood is essentially the same as unrestricted ARD's, while it estimates two fewer rates. Unrestricted ARD already puts both return rates close to zero.

The permitted rates are less accurately recovered. For example, A → B is estimated near 0.60 rather than the generating 0.35, and A → C is estimated near zero despite its generating value of 0.15. A useful model comparison therefore need not imply precise recovery of every rate from one character.

The two prohibited rates are fixed at exact zero by the hypothesis. Support for this candidate in one simulated dataset does not establish biological irreversibility. Ordinary likelihood-ratio tests also require care because zero-rate restrictions lie on a parameter boundary.

The optimizer may emit a numerical-difference warning while exploring impossible parameter combinations. The reported fits converge to finite likelihoods; inspect the fitted rates and diagnostics along with that warning.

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
    width=650,
    height=430,
    layout="d",
    tip_labels=False,
    scale_bar=True,
    label="Conditional ancestral probabilities under the no-regain model",
)
dollo_tree.annotate.add_node_pie_markers(
    axes,
    "Dollo_anc_posterior",
    colors="Set2",
    size=11,
    istroke_width=0.5,
    mask=False,
);
```

    /home/deren/miniconda3/envs/toytree-dev/lib/python3.12/site-packages/scipy/optimize/_numdiff.py:592: RuntimeWarning: invalid value encountered in subtract
      df = fun(x1) - f0



<div class="toyplot" id="t59afc2f25f6242ad8787fb42832a4073" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="430.0px" viewBox="0 0 650.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te0b26f4a4f3248448c7d652ccb09c2c7"><g class="toyplot-coordinates-Cartesian" id="t9acc9e073204475eb19915004b2d1a59"><clipPath id="t6020264b795b4d8f9198b59a10ffc1cf"><rect x="40.11111111111111" y="50.0" width="550.0" height="330.0"></rect></clipPath><g clip-path="url(#t6020264b795b4d8f9198b59a10ffc1cf)"></g><g class="toyplot-coordinates-Axis" id="ta401a6a3a9e9406fb4b8cb8e2dd2bf72" transform="translate(40.11111111111111,380.0)rotate(-90.0)"><line x1="6.021897810218979" y1="0" x2="323.978102189781" y2="0" style=""></line><g><line x1="6.021897810218979" y1="0" x2="6.021897810218979" y2="5.0" style=""></line><line x1="112.00729927007299" y1="0" x2="112.00729927007299" y2="5.0" style=""></line><line x1="217.99270072992695" y1="0" x2="217.99270072992695" y2="5.0" style=""></line><line x1="323.97810218978094" y1="0" x2="323.97810218978094" y2="5.0" style=""></line></g><g><g transform="translate(6.021897810218979,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(112.00729927007299,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(217.99270072992695,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(323.97810218978094,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t9ae9ce387e3a462bade03dadd34dd8ca"><clipPath id="tc39ac6ba284d444ba53e353e82af92f4"><rect x="35.0" y="35.0" width="580.0" height="360.0"></rect></clipPath><g clip-path="url(#tc39ac6ba284d444ba53e353e82af92f4)"><g class="toytree-mark-Toytree" id="ta16efea4154e4a2fa431ed0bf182babd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 76.5 220.5 L 56.1 220.5 L 56.1 374.0" id="56,0" style=""></path><path d="M 72.6 334.5 L 67.1 334.5 L 67.1 374.0" id="50,1" style=""></path><path d="M 72.6 334.5 L 78.1 334.5 L 78.1 374.0" id="50,2" style=""></path><path d="M 97.3 333.6 L 89.0 333.6 L 89.0 374.0" id="52,3" style=""></path><path d="M 105.5 352.5 L 100.0 352.5 L 100.0 374.0" id="51,4" style=""></path><path d="M 105.5 352.5 L 111.0 352.5 L 111.0 374.0" id="51,5" style=""></path><path d="M 109.6 295.5 L 122.0 295.5 L 122.0 374.0" id="53,6" style=""></path><path d="M 121.3 264.0 L 132.9 264.0 L 132.9 374.0" id="54,7" style=""></path><path d="M 110.2 162.2 L 143.9 162.2 L 143.9 374.0" id="57,8" style=""></path><path d="M 160.4 344.1 L 154.9 344.1 L 154.9 374.0" id="58,9" style=""></path><path d="M 160.4 344.1 L 165.9 344.1 L 165.9 374.0" id="58,10" style=""></path><path d="M 182.3 306.0 L 176.8 306.0 L 176.8 374.0" id="60,11" style=""></path><path d="M 182.3 306.0 L 187.8 306.0 L 187.8 374.0" id="60,12" style=""></path><path d="M 204.3 364.4 L 198.8 364.4 L 198.8 374.0" id="61,13" style=""></path><path d="M 204.3 364.4 L 209.8 364.4 L 209.8 374.0" id="61,14" style=""></path><path d="M 226.2 356.6 L 220.7 356.6 L 220.7 374.0" id="63,15" style=""></path><path d="M 226.2 356.6 L 231.7 356.6 L 231.7 374.0" id="63,16" style=""></path><path d="M 248.2 365.5 L 242.7 365.5 L 242.7 374.0" id="65,17" style=""></path><path d="M 248.2 365.5 L 253.7 365.5 L 253.7 374.0" id="65,18" style=""></path><path d="M 256.4 353.4 L 264.6 353.4 L 264.6 374.0" id="66,19" style=""></path><path d="M 281.1 345.5 L 275.6 345.5 L 275.6 374.0" id="68,20" style=""></path><path d="M 281.1 345.5 L 286.6 345.5 L 286.6 374.0" id="68,21" style=""></path><path d="M 289.3 192.7 L 297.6 192.7 L 297.6 374.0" id="69,22" style=""></path><path d="M 298.9 173.8 L 308.5 173.8 L 308.5 374.0" id="70,23" style=""></path><path d="M 325.0 363.9 L 319.5 363.9 L 319.5 374.0" id="71,24" style=""></path><path d="M 325.0 363.9 L 330.5 363.9 L 330.5 374.0" id="71,25" style=""></path><path d="M 347.0 344.3 L 341.5 344.3 L 341.5 374.0" id="72,26" style=""></path><path d="M 347.0 344.3 L 352.4 344.3 L 352.4 374.0" id="72,27" style=""></path><path d="M 368.9 360.2 L 363.4 360.2 L 363.4 374.0" id="74,28" style=""></path><path d="M 368.9 360.2 L 374.4 360.2 L 374.4 374.0" id="74,29" style=""></path><path d="M 390.9 343.1 L 385.4 343.1 L 385.4 374.0" id="76,30" style=""></path><path d="M 390.9 343.1 L 396.3 343.1 L 396.3 374.0" id="76,31" style=""></path><path d="M 412.8 349.2 L 407.3 349.2 L 407.3 374.0" id="78,32" style=""></path><path d="M 412.8 349.2 L 418.3 349.2 L 418.3 374.0" id="78,33" style=""></path><path d="M 434.8 348.2 L 429.3 348.2 L 429.3 374.0" id="82,34" style=""></path><path d="M 434.8 348.2 L 440.2 348.2 L 440.2 374.0" id="82,35" style=""></path><path d="M 443.0 266.2 L 451.2 266.2 L 451.2 374.0" id="83,36" style=""></path><path d="M 474.5 315.8 L 462.2 315.8 L 462.2 374.0" id="87,37" style=""></path><path d="M 478.7 342.0 L 473.2 342.0 L 473.2 374.0" id="85,38" style=""></path><path d="M 478.7 342.0 L 484.1 342.0 L 484.1 374.0" id="85,39" style=""></path><path d="M 486.9 336.0 L 495.1 336.0 L 495.1 374.0" id="86,40" style=""></path><path d="M 515.7 265.6 L 506.1 265.6 L 506.1 374.0" id="90,41" style=""></path><path d="M 525.3 311.6 L 517.1 311.6 L 517.1 374.0" id="89,42" style=""></path><path d="M 533.5 332.5 L 528.0 332.5 L 528.0 374.0" id="88,43" style=""></path><path d="M 533.5 332.5 L 539.0 332.5 L 539.0 374.0" id="88,44" style=""></path><path d="M 555.5 324.5 L 550.0 324.5 L 550.0 374.0" id="91,45" style=""></path><path d="M 555.5 324.5 L 561.0 324.5 L 561.0 374.0" id="91,46" style=""></path><path d="M 553.8 256.6 L 571.9 256.6 L 571.9 374.0" id="93,47" style=""></path><path d="M 588.4 332.5 L 582.9 332.5 L 582.9 374.0" id="94,48" style=""></path><path d="M 588.4 332.5 L 593.9 332.5 L 593.9 374.0" id="94,49" style=""></path><path d="M 96.9 244.8 L 72.6 244.8 L 72.6 334.5" id="55,50" style=""></path><path d="M 97.3 333.6 L 105.5 333.6 L 105.5 352.5" id="52,51" style=""></path><path d="M 109.6 295.5 L 97.3 295.5 L 97.3 333.6" id="53,52" style=""></path><path d="M 121.3 264.0 L 109.6 264.0 L 109.6 295.5" id="54,53" style=""></path><path d="M 96.9 244.8 L 121.3 244.8 L 121.3 264.0" id="55,54" style=""></path><path d="M 76.5 220.5 L 96.9 220.5 L 96.9 244.8" id="56,55" style=""></path><path d="M 110.2 162.2 L 76.5 162.2 L 76.5 220.5" id="57,56" style=""></path><path d="M 135.3 130.7 L 110.2 130.7 L 110.2 162.2" id="59,57" style=""></path><path d="M 135.3 130.7 L 160.4 130.7 L 160.4 344.1" id="59,58" style=""></path><path d="M 289.9 56.0 L 135.3 56.0 L 135.3 130.7" id="98,59" style=""></path><path d="M 193.3 283.6 L 182.3 283.6 L 182.3 306.0" id="62,60" style=""></path><path d="M 193.3 283.6 L 204.3 283.6 L 204.3 364.4" id="62,61" style=""></path><path d="M 209.8 282.8 L 193.3 282.8 L 193.3 283.6" id="64,62" style=""></path><path d="M 209.8 282.8 L 226.2 282.8 L 226.2 356.6" id="64,63" style=""></path><path d="M 233.1 247.9 L 209.8 247.9 L 209.8 282.8" id="67,64" style=""></path><path d="M 256.4 353.4 L 248.2 353.4 L 248.2 365.5" id="66,65" style=""></path><path d="M 233.1 247.9 L 256.4 247.9 L 256.4 353.4" id="67,66" style=""></path><path d="M 289.3 139.7 L 233.1 139.7 L 233.1 247.9" id="81,67" style=""></path><path d="M 289.3 192.7 L 281.1 192.7 L 281.1 345.5" id="69,68" style=""></path><path d="M 298.9 173.8 L 289.3 173.8 L 289.3 192.7" id="70,69" style=""></path><path d="M 345.6 142.0 L 298.9 142.0 L 298.9 173.8" id="80,70" style=""></path><path d="M 336.0 333.9 L 325.0 333.9 L 325.0 363.9" id="73,71" style=""></path><path d="M 336.0 333.9 L 347.0 333.9 L 347.0 344.3" id="73,72" style=""></path><path d="M 352.4 330.1 L 336.0 330.1 L 336.0 333.9" id="75,73" style=""></path><path d="M 352.4 330.1 L 368.9 330.1 L 368.9 360.2" id="75,74" style=""></path><path d="M 371.6 314.1 L 352.4 314.1 L 352.4 330.1" id="77,75" style=""></path><path d="M 371.6 314.1 L 390.9 314.1 L 390.9 343.1" id="77,76" style=""></path><path d="M 392.2 283.5 L 371.6 283.5 L 371.6 314.1" id="79,77" style=""></path><path d="M 392.2 283.5 L 412.8 283.5 L 412.8 349.2" id="79,78" style=""></path><path d="M 345.6 142.0 L 392.2 142.0 L 392.2 283.5" id="80,79" style=""></path><path d="M 289.3 139.7 L 345.6 139.7 L 345.6 142.0" id="81,80" style=""></path><path d="M 366.2 134.6 L 289.3 134.6 L 289.3 139.7" id="84,81" style=""></path><path d="M 443.0 266.2 L 434.8 266.2 L 434.8 348.2" id="83,82" style=""></path><path d="M 366.2 134.6 L 443.0 134.6 L 443.0 266.2" id="84,83" style=""></path><path d="M 444.5 123.9 L 366.2 123.9 L 366.2 134.6" id="97,84" style=""></path><path d="M 486.9 336.0 L 478.7 336.0 L 478.7 342.0" id="86,85" style=""></path><path d="M 474.5 315.8 L 486.9 315.8 L 486.9 336.0" id="87,86" style=""></path><path d="M 522.8 189.5 L 474.5 189.5 L 474.5 315.8" id="96,87" style=""></path><path d="M 525.3 311.6 L 533.5 311.6 L 533.5 332.5" id="89,88" style=""></path><path d="M 515.7 265.6 L 525.3 265.6 L 525.3 311.6" id="90,89" style=""></path><path d="M 535.6 263.0 L 515.7 263.0 L 515.7 265.6" id="92,90" style=""></path><path d="M 535.6 263.0 L 555.5 263.0 L 555.5 324.5" id="92,91" style=""></path><path d="M 553.8 256.6 L 535.6 256.6 L 535.6 263.0" id="93,92" style=""></path><path d="M 571.1 212.3 L 553.8 212.3 L 553.8 256.6" id="95,93" style=""></path><path d="M 571.1 212.3 L 588.4 212.3 L 588.4 332.5" id="95,94" style=""></path><path d="M 522.8 189.5 L 571.1 189.5 L 571.1 212.3" id="96,95" style=""></path><path d="M 444.5 123.9 L 522.8 123.9 L 522.8 189.5" id="97,96" style=""></path><path d="M 289.9 56.0 L 444.5 56.0 L 444.5 123.9" id="98,97" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="t3561cc45596c464eb82dd1241f9aca4a"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(56.1111,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(67.0862,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(78.0612,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(89.0363,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(100.0113,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(110.9864,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(121.9615,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(132.9365,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(143.9116,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(154.8866,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(165.8617,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(176.8367,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(187.8118,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(198.7868,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(209.7619,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(220.7370,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(231.7120,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(242.6871,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(253.6621,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(264.6372,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(275.6122,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(286.5873,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(297.5624,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(308.5374,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(319.5125,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(330.4875,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(341.4626,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(352.4376,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(363.4127,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(374.3878,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(385.3628,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(396.3379,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(407.3129,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(418.2880,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(429.2630,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(440.2381,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(451.2132,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(462.1882,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(473.1633,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(484.1383,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(495.1134,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(506.0884,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(517.0635,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(528.0385,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(539.0136,373.9781) rotate(-45.0)"><title>0, 0, 1</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(549.9887,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(560.9637,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-47" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(571.9388,373.9781) rotate(-45.0)"><title>0, 1, 0</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-48" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(582.9138,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-49" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(593.8889,373.9781) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-50" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(72.5737,334.5282) rotate(-45.0)"><title>0.000145375, 0.0616133, 0.938241</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999978 0.0050237 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999978 0.0050237 A 5.5 5.5 0 0 1 5.091086 2.081068 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.091086 2.081068 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-51" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(105.4989,352.5465) rotate(-45.0)"><title>8.4626e-06, 0.353317, 0.646675</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0002926 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0002926 A 5.5 5.5 0 0 1 -3.3250679 4.38108715 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.3250679 4.38108715 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-52" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(97.2676,333.5848) rotate(-45.0)"><title>0.000126399, 0.278311, 0.721563</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49999835 0.0043681 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49999835 0.0043681 A 5.5 5.5 0 0 1 -0.9774886 5.4124411 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.9774886 5.4124411 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-53" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(109.6145,295.4682) rotate(-45.0)"><title>0.00251142, 0.34698, 0.650508</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49931525 0.08678505 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49931525 0.08678505 A 5.5 5.5 0 0 1 -3.2185895500000004 4.45989665 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.2185895500000004 4.45989665 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-54" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(121.2755,264.0081) rotate(-45.0)"><title>0.0152297, 0.537035, 0.447735</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.47483805 0.5254985999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.47483805 0.5254985999999999 A 5.5 5.5 0 1 1 -5.2060926499999995 -1.7738655 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.2060926499999995 -1.7738655 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-55" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(96.9246,244.7574) rotate(-45.0)"><title>0.0293406, 0.549334, 0.421325</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4068036 1.008205 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4068036 1.008205 A 5.5 5.5 0 1 1 -4.84158015 -2.6094255 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.84158015 -2.6094255 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-56" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(76.5179,220.4506) rotate(-45.0)"><title>0.0991138, 0.587586, 0.3133</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.46752515 3.2079927 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.46752515 3.2079927 A 5.5 5.5 0 1 1 -2.1302820000000002 -5.0706898 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.1302820000000002 -5.0706898 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-57" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(110.2147,162.2304) rotate(-45.0)"><title>0.310378, 0.50548, 0.184142</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 -2.0368315 5.1089445 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.0368315 5.1089445 A 5.5 5.5 0 1 1 2.2114895 -5.0358032999999995 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.2114895 -5.0358032999999995 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-58" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(160.3741,344.0782) rotate(-45.0)"><title>0.00014228, 0.0334633, 0.966394</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999978 0.004917 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999978 0.004917 A 5.5 5.5 0 0 1 5.3778483 1.15271365 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.3778483 1.15271365 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-59" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(135.2944,130.7451) rotate(-45.0)"><title>0.42585, 0.450245, 0.123905</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 -4.9137951499999994 2.4707518 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.9137951499999994 2.4707518 A 5.5 5.5 0 0 1 3.91574205 -3.8622485 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.91574205 -3.8622485 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-60" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(182.3243,305.9589) rotate(-45.0)"><title>4.88e-05, 0.0602632, 0.939688</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0016863000000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0016863000000000002 A 5.5 5.5 0 0 1 5.1097915 2.03470685 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.1097915 2.03470685 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-61" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(204.2744,364.3959) rotate(-45.0)"><title>8.95582e-09, 0.00185184, 0.998148</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 5.5e-07 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 5.5e-07 A 5.5 5.5 0 0 1 5.49962765 0.0639936 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49962765 0.0639936 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-62" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(193.2993,283.6051) rotate(-45.0)"><title>0.000280798, 0.0910485, 0.908671</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999912 0.00970365 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999912 0.00970365 A 5.5 5.5 0 0 1 4.619027050000001 2.9857311 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.619027050000001 2.9857311 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-63" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(226.2245,356.5993) rotate(-45.0)"><title>1.23271e-07, 0.00580706, 0.994193</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 4.4e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 4.4e-06 A 5.5 5.5 0 0 1 5.4963391999999995 0.20063725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4963391999999995 0.20063725 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-64" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(209.7619,282.8048) rotate(-45.0)"><title>0.000327728, 0.0935471, 0.906125</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49998845 0.011325600000000002 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49998845 0.011325600000000002 A 5.5 5.5 0 0 1 4.57068425 3.0592232 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.57068425 3.0592232 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-65" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(248.1746,365.4959) rotate(-45.0)"><title>2.519e-09, 0.00058597, 0.999414</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999626 0.020249899999999998 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999626 0.020249899999999998 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-66" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(256.4059,353.3557) rotate(-45.0)"><title>3.12012e-06, 0.0082636, 0.991733</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.00010779999999999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.00010779999999999999 A 5.5 5.5 0 0 1 5.4925827 0.285549 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4925827 0.285549 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-67" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(233.0839,247.8597) rotate(-45.0)"><title>0.0218678, 0.299993, 0.678139</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.448165250000001 0.7533212499999999 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.448165250000001 0.7533212499999999 A 5.5 5.5 0 0 1 -2.3998106 4.94882905 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.3998106 4.94882905 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-68" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(281.0998,345.4977) rotate(-45.0)"><title>0.000445981, 0.0560138, 0.94354</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499978550000001 0.0154121 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499978550000001 0.0154121 A 5.5 5.5 0 0 1 5.15753865 1.9104431499999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.15753865 1.9104431499999999 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-69" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(289.3311,192.7053) rotate(-45.0)"><title>0.795203, 0.191122, 0.0136751</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 1 1 1.5411781000000002 -5.27965625 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 1.5411781000000002 -5.27965625 A 5.5 5.5 0 0 1 5.47970995 -0.4719968 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.47970995 -0.4719968 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-70" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(298.9342,173.8020) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-71" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(325.0000,363.9297) rotate(-45.0)"><title>3.43669e-08, 0.0236759, 0.976324</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 1.1e-06 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 1.1e-06 A 5.5 5.5 0 0 1 5.439255800000001 0.8151682 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.439255800000001 0.8151682 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-72" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(346.9501,344.3177) rotate(-45.0)"><title>2.57235e-05, 0.878148, 0.121826</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0008888 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0008888 A 5.5 5.5 0 1 1 3.96587345 -3.81075475 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.96587345 -3.81075475 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-73" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(335.9751,333.8718) rotate(-45.0)"><title>0.000127873, 0.901883, 0.0979895</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49999835 0.00441925 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49999835 0.00441925 A 5.5 5.5 0 1 1 4.49007515 -3.1763539499999998 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.49007515 -3.1763539499999998 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-74" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(368.9002,360.1525) rotate(-45.0)"><title>2.11459e-05, 0.998496, 0.00148238</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.5 0.0007309500000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.5 0.0007309500000000001 A 5.5 5.5 0 1 1 5.499761299999999 -0.05122645 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499761299999999 -0.05122645 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-75" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(352.4376,330.1451) rotate(-45.0)"><title>0.000549495, 0.94884, 0.0506103</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499967 0.0189893 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499967 0.0189893 A 5.5 5.5 0 1 1 5.224255299999999 -1.71963935 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.224255299999999 -1.71963935 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-76" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(390.8503,343.0530) rotate(-45.0)"><title>0.000927723, 0.874625, 0.124447</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4999065 0.0320595 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4999065 0.0320595 A 5.5 5.5 0 1 1 3.90257505 -3.8755524500000003 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.90257505 -3.8755524500000003 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-77" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(371.6440,314.0657) rotate(-45.0)"><title>0.0103231, 0.94923, 0.0404471</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.488434600000001 0.35649185000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.488434600000001 0.35649185000000005 A 5.5 5.5 0 1 1 5.3233438500000005 -1.3827550000000002 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.3233438500000005 -1.3827550000000002 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-78" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(412.8005,349.1655) rotate(-45.0)"><title>0.00646431, 0.988947, 0.0045883</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.49546415 0.22332914999999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49546415 0.22332914999999998 A 5.5 5.5 0 1 1 5.49771475 -0.15853804999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.49771475 -0.15853804999999999 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-79" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(392.2222,283.5427) rotate(-45.0)"><title>0.10754, 0.863146, 0.0293147</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.29151305 3.4399007499999996 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.29151305 3.4399007499999996 A 5.5 5.5 0 1 1 5.40696695 -1.0073261 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.40696695 -1.0073261 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-80" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(345.5782,141.9579) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-81" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(289.3311,139.6637) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-82" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(434.7506,348.2386) rotate(-45.0)"><title>5.08717e-05, 0.0253218, 0.974627</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499999450000001 0.0017578000000000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499999450000001 0.0017578000000000001 A 5.5 5.5 0 0 1 5.43025615 0.87310795 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.43025615 0.87310795 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-83" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(442.9819,266.2123) rotate(-45.0)"><title>0.0387862, 0.338466, 0.622747</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.33748435 1.32712525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.33748435 1.32712525 A 5.5 5.5 0 0 1 -3.9437403499999997 3.8336551 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.9437403499999997 3.8336551 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-84" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(366.1565,134.5829) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-85" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(478.6508,342.0471) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-86" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(486.8821,335.9566) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-87" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(474.5351,315.8449) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-88" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(533.5261,332.4900) rotate(-45.0)"><title>7.19108e-05, 0.0709239, 0.929004</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.499999450000001 0.0024849 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.499999450000001 0.0024849 A 5.5 5.5 0 0 1 4.9617997 2.3728770999999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.9617997 2.3728770999999997 A 5.5 5.5 0 1 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-89" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(525.2948,311.6154) rotate(-45.0)"><title>0.00119329, 0.187069, 0.811738</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.4998454500000005 0.041236800000000004 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.4998454500000005 0.041236800000000004 A 5.5 5.5 0 0 1 2.08040855 5.0913555 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.08040855 5.0913555 A 5.5 5.5 0 1 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-90" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(515.6916,265.5889) rotate(-45.0)"><title>0.0536236, 0.798814, 0.147562</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.19076195 1.81823785 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.19076195 1.81823785 A 5.5 5.5 0 1 1 3.3005918 -4.39955615 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.3005918 -4.39955615 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-91" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(555.4762,324.4797) rotate(-45.0)"><title>0.0155248, 0.957393, 0.0270825</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 5.47385465 0.53564665 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.47385465 0.53564665 A 5.5 5.5 0 1 1 5.42056295 -0.93139475 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.42056295 -0.93139475 A 5.5 5.5 0 0 1 5.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-92" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(535.5839,262.9939) rotate(-45.0)"><title>0.0700333, 0.845011, 0.0849561</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 4.97605845 2.34282785 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.97605845 2.34282785 A 5.5 5.5 0 1 1 4.73485265 -2.7984231000000004 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 4.73485265 -2.7984231000000004 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-93" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(553.7613,256.6383) rotate(-45.0)"><title>0.156988, 0.790981, 0.052031</title><path d="M 0 0 L 5.5 0.0 A 5.5 5.5 0 0 1 3.03440445 4.58719855 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.03440445 4.58719855 A 5.5 5.5 0 1 1 5.20869635 -1.7662050999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.20869635 -1.7662050999999999 A 5.5 5.5 0 0 1 5.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-94" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(588.4014,332.5311) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-95" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(571.0813,212.2727) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-96" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(522.8082,189.4732) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-97" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(444.4824,123.8537) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-98" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(289.8884,56.0219) rotate(-45.0)"><title>1, 0, 0</title><circle r="5.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="5.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(325.0,42.0)"><text x="-204.98799999999997" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral probabilities under the no-regain model</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te0b26f4a4f3248448c7d652ccb09c2c7";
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
        })(modules["toyplot.coordinates.Axis"],"ta401a6a3a9e9406fb4b8cb8e2dd2bf72",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0568181818181825, "min": -0.05681818181818183}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 330.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Compare ancestral support under identical data and root assumptions.
unrestricted = dollo_tree.pcm.infer_ancestral_states_discrete_ctmc(
    dollo_trait, nstates=3, model="ARD", root_prior=[1.0, 0.0, 0.0],
)
internal_nodes = list(range(dollo_tree.ntips, dollo_tree.nnodes))
def ancestral_frame(res):
    return pd.DataFrame(
        res["data"]["Dollo_anc_posterior"].tolist(),
        index=res["data"].index, columns=res["model_fit"].state_labels,
    )
p_free = ancestral_frame(unrestricted)
p_fixed = ancestral_frame(reconstruction)
# Rank internal nodes by the largest change in any state probability.
changes = (p_fixed - p_free).abs().max(axis=1).loc[internal_nodes]
comparison_nodes = changes.nlargest(3).index
pd.concat({
    "unrestricted ARD": p_free.loc[comparison_nodes],
    "no regain": p_fixed.loc[comparison_nodes],
}, names=["model", "node"]).round(3)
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
      <th></th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>model</th>
      <th>node</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th rowspan="3" valign="top">unrestricted ARD</th>
      <th>57</th>
      <td>0.310</td>
      <td>0.506</td>
      <td>0.184</td>
    </tr>
    <tr>
      <th>59</th>
      <td>0.426</td>
      <td>0.450</td>
      <td>0.124</td>
    </tr>
    <tr>
      <th>56</th>
      <td>0.099</td>
      <td>0.588</td>
      <td>0.313</td>
    </tr>
    <tr>
      <th rowspan="3" valign="top">no regain</th>
      <th>57</th>
      <td>0.310</td>
      <td>0.505</td>
      <td>0.184</td>
    </tr>
    <tr>
      <th>59</th>
      <td>0.426</td>
      <td>0.450</td>
      <td>0.124</td>
    </tr>
    <tr>
      <th>56</th>
      <td>0.099</td>
      <td>0.588</td>
      <td>0.313</td>
    </tr>
  </tbody>
</table>
</div>



Even at the three internal nodes with the largest probability changes, the two reconstructions are nearly identical at the displayed precision. The unrestricted model's near-zero return rates make its reconstructed ancestors almost identical to those under the explicit no-regain constraint. In this dataset, the main benefit of the constrained candidate is its simpler rate model.

Ancestors of observed A tips are forced to A under the no-regain hypothesis. Elsewhere, the pies retain uncertainty among possible states. The [reconstruction tutorial](pcm-asr-discrete-ctmc.md#how-sensitive-are-ancestors-to-the-rate-model) develops comparisons where model choice has a more visible effect.

## Missing observations and internal evidence

A missing value contributes no state restriction at that node. An observed internal state constrains the likelihood just as an observed tip does. Both can affect rate estimates.

The [ancestral reconstruction tutorial](pcm-asr-discrete-ctmc.md#what-changes-when-an-internal-state-is-observed) demonstrates adding internal evidence and, separately, hiding one tip. It shows how each change affects ancestral probabilities. Comparing AIC across these different observation sets would not be a model comparison on the same evidence.

## What can we conclude from this analysis?

The first example supports a simple ER description and shows how its fitted rate translates into waiting times and endpoint probabilities. The second tests a specific directional hypothesis by declaring which changes are possible. Together they show how to connect a rate matrix to an evolutionary question.

Before drawing a biological conclusion, inspect Q, the root assumption, convergence, and search boundaries. A nearly saturated character can yield a finite, converged likelihood while leaving the upper rate poorly determined. One character may also contain too little information to distinguish six directed rates.

Fixed constraints can make observations impossible, giving log likelihood `-inf`; no conditional reconstruction exists in that case. Very small but possible likelihoods are evaluated in the log domain. These cases are distinguished explicitly rather than assigning impossible histories a small positive probability.

## Validation

**Exact checks.** Small-tree likelihoods and ancestral probabilities are checked by explicitly enumerating state assignments, independently of pruning. The cases include missing tips, observed internal states, separate root priors, state ordering, and fixed-rate constraints. A 1,200-tip polytomy checks a likelihood below ordinary floating-point probability range and normalized ancestral probabilities. Impossible data remain impossible rather than being assigned a clipped finite likelihood. Relevant stochastic-mapping regressions cover uniformization and rejection.

**Recovery and limits.** All discrete confirmation fits converged in the recorded study of two-state ER, SYM, and ARD models, with 64 replicates per model at 64 tips across varied tree shapes and branch units. Saturated realizations nevertheless produced extremely large fitted rates and consequently large mean error and RMSE. A finite converged likelihood is not evidence that an absolute rate is well identified. Those two-state comparisons do not establish recovery for the three-state SYM/ARD or irreversible configurations demonstrated above. With two states, ER and SYM have the same rate constraint.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1981). [Evolutionary trees from DNA sequences: a maximum likelihood approach](https://pubmed.ncbi.nlm.nih.gov/7288891/). *Journal of Molecular Evolution*, 17, 368–376. The pruning framework for calculating likelihoods on a tree.

- Lewis, P. O. (2001). [A likelihood approach to estimating phylogeny from discrete morphological character data](https://pubmed.ncbi.nlm.nih.gov/12116640/). *Systematic Biology*, 50, 913–925. The Mk framework for discrete morphological evolution. Its phylogeny-estimation and ascertainment context differs from fitting a supplied tree and character here.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Igic, B., Bohs, L., & Kohn, J. R. (2006). [Ancient polymorphism reveals unidirectional breeding system shifts](https://doi.org/10.1073/pnas.0506283103). *PNAS*, 103, 1359–1363. A biological example of testing directional change; the A/B/C demonstration here is synthetic.
