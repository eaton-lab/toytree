<div class="nb-md-page-hook" aria-hidden="true"></div>

# Compare trees

Tree distances summarize differences in relationships, branch lengths, or both. Draw the inputs first: a number is much easier to interpret when the changed relationships are visible.


```python
import toytree
import pandas as pd
```


```python
# These trees share one internal split and differ in the other.
first = toytree.tree("(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
second = toytree.tree("(((a:1,c:1):1,b:1):1,(d:1,e:1):1);")

# Draw the two inputs before comparing their relationships.
toytree.mtree([first, second]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, label=["First", "Second"],
    use_edge_lengths=False,
);
```


<div class="toyplot" id="tf044bb04ca944e4ebf39e2f4eebfc47c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta39e20961e2a4597bd78fa0fca3e11bf"><g class="toyplot-coordinates-Cartesian" id="tf2f0b43c854847c59cf6b2e36341ade2"><clipPath id="t76d270f0e9ba49fda117861e94f339df"><rect x="20.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#t76d270f0e9ba49fda117861e94f339df)"><g class="toytree-mark-Toytree" id="t4fbe403c39ff4163ba3afd1ca06bea62"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 185.2 218.7 L 185.2 241.7 L 262.3 241.7" id="5,0" style=""></path><path d="M 185.2 218.7 L 185.2 195.8 L 262.3 195.8" id="5,1" style=""></path><path d="M 108.1 184.4 L 108.1 150.0 L 262.3 150.0" id="6,2" style=""></path><path d="M 185.2 81.3 L 185.2 104.2 L 262.3 104.2" id="7,3" style=""></path><path d="M 185.2 81.3 L 185.2 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 108.1 184.4 L 108.1 218.7 L 185.2 218.7" id="6,5" style=""></path><path d="M 31.0 132.8 L 31.0 184.4 L 108.1 184.4" id="8,6" style=""></path><path d="M 31.0 132.8 L 31.0 81.3 L 185.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-15.169000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">First</text></g></g><g class="toyplot-coordinates-Cartesian" id="t3b11e96e04424132abe1234ad3db805f"><clipPath id="t0af450d1e9944ec5ba9a9275d689a919"><rect x="310.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#t0af450d1e9944ec5ba9a9275d689a919)"><g class="toytree-mark-Toytree" id="t3dae0184cccf429eab093dae59512fd5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 475.2 218.7 L 475.2 241.7 L 552.3 241.7" id="5,0" style=""></path><path d="M 475.2 218.7 L 475.2 195.8 L 552.3 195.8" id="5,1" style=""></path><path d="M 398.1 184.4 L 398.1 150.0 L 552.3 150.0" id="6,2" style=""></path><path d="M 475.2 81.3 L 475.2 104.2 L 552.3 104.2" id="7,3" style=""></path><path d="M 475.2 81.3 L 475.2 58.3 L 552.3 58.3" id="7,4" style=""></path><path d="M 398.1 184.4 L 398.1 218.7 L 475.2 218.7" id="6,5" style=""></path><path d="M 321.0 132.8 L 321.0 184.4 L 398.1 184.4" id="8,6" style=""></path><path d="M 321.0 132.8 L 321.0 81.3 L 475.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-25.284000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## A first comparison

The first tree groups `a` with `b`; the second groups `a` with `c`. Both retain the split separating `d,e` from the other tips.


```python
# Count internal splits present in only one tree.
first.distance.get_treedist_rf(second)
```




    2



The result is 2: one split appears only in the first tree and one only in the second. It is not a count of the rearrangement moves needed to transform one tree into the other.

## Choose a comparison

| Question | Method family |
|---|---|
| Which splits are absent from the other tree? | [RF and RFI](distance-rf.md) |
| How similar are the best matching splits? | [Generalized split distances](distance-generalized.md) |
| How often do four-tip relationships disagree or remain unresolved? | [Quartet comparisons](distance-quartets.md) |
| How different are lengths on corresponding branches? | [Branch-score distance](distance-branch-score.md) |

All these comparisons use unrooted relationships; changing the root alone does not create disagreement. Topological methods ignore lengths and support values, including zero lengths. A zero-length branch is still a resolved relationship unless explicitly collapsed. Branch-score distance includes terminal lengths and combines the two basal edges representing one unrooted split.

## Match taxa explicitly

Both inputs must have identical, unique, nonempty tip names. Internal node names are irrelevant for correspondence. A missing or duplicated name raises an error. If biological justification supports restricting the comparison to common taxa, prune copies explicitly first; the score then answers a question about that reduced taxon set.

## Compare several trees

Use repeated pairwise calls to build a small labeled table. Choose one metric and normalization convention for every pair.


```python
# Add a partially resolved tree to the comparison.
star = toytree.tree("(a,b,c,d,e);")
trees = [first, second, star]

# Compute RF distances for every pair of trees.
rf_distances = [
    [x.distance.get_treedist_rf(y) for y in trees]
    for x in trees
]
```


```python
# Display the computed distances in a labeled table.
labels = ["First", "Second", "Star"]
pd.DataFrame(rf_distances, index=labels, columns=labels)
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
      <th>First</th>
      <th>Second</th>
      <th>Star</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>First</th>
      <td>0</td>
      <td>2</td>
      <td>2</td>
    </tr>
    <tr>
      <th>Second</th>
      <td>2</td>
      <td>0</td>
      <td>2</td>
    </tr>
    <tr>
      <th>Star</th>
      <td>2</td>
      <td>2</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



The star tree has no informative splits, so its raw RF distance from either binary input is 2. That happens to equal the distance between the two conflicting binary trees, even though the biological interpretation differs: missing resolution versus conflicting resolution. The quartet tutorial separates these cases.

## Interpret the scale

RF, RFI, MSI, SPI, and MCI all default to raw distances. Set `normalize=True` explicitly for normalized comparisons. MS does not support normalization, and branch-score distance retains the units of branch lengths. Normalization is not a confidence measure, a p-value, or evidence that different metrics measure the same thing.

NNI and SPR move generators are described under [rearrangements](mod-rearrange.md); unfinished move-distance helpers are not supported distance estimators. For automated comparisons, see the [CLI workflow](cli-analysis.md#compare-trees).

`distance --list --json` reports metric capabilities; `distance --schema` describes option dependencies and output conventions. Comparison results use atomic publication. Choose a separate output path to retain both input trees.

## Validation

Our tests compare definitions with hand-worked trees, independent split and quartet enumeration, and small exhaustive matching problems. Recorded ape comparisons cover selected RF, path-length, and branch-score cases. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/distance/README.md) for reproducible checks and their limits.

## References

[Robinson and Foulds (1981)](https://doi.org/10.1016/0025-5564(81)90043-2) define split-based tree comparison. [Smith (2020)](https://doi.org/10.1093/bioinformatics/btaa614) develops information-based generalized comparisons.
