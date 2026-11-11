<div class="nb-md-page-hook" aria-hidden="true"></div>

# MRP matrix encoding

`get_mrp_matrix` exposes the binary characters used by [supertree inference](infer-mrp.md). This component is useful for teaching and inspecting how source trees contribute evidence. It does not infer a tree.


```python
import toytree
```

## Combine overlapping sources

These three trees share some taxa but each omits one of the six names. The first two show the `a,b` and `c,d` pairs; the third contributes the `e,f` pair. Their information can be combined into a tree on all six taxa. The drawing roots are arbitrary, and branch lengths are not used.


```python
# Read three source trees with overlapping taxon samples.
sources = toytree.mtree([
    "((a,b),((c,d),e));",
    "((a,b),((c,d),f));",
    "(a,((c,d),(e,f)));",
])

# Display the relationships contributed by each source.
sources.draw(
    shape=(1, 3), layout="r", width=680, height=280,
    tip_labels_style={"font-size": 14},
    label=["Source 1", "Source 2", "Source 3"],
    use_edge_lengths=False,
);
```


<div class="toyplot" id="tf49be702ba454265a2735094388141fa" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="280.0px" viewBox="0 0 680.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5a9ccb8d5bdc4668891f595655864c49"><g class="toyplot-coordinates-Cartesian" id="tec683f0ebb314e519ce90fedfadf774b"><clipPath id="t2e0790abed264806990a103c417c387c"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#t2e0790abed264806990a103c417c387c)"><g class="toytree-mark-Toytree" id="t113b1c97a4514e9285e246e62d8f20f2"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 143.0 201.2 L 143.0 221.7 L 199.0 221.7" id="5,0" style=""></path><path d="M 143.0 201.2 L 143.0 180.8 L 199.0 180.8" id="5,1" style=""></path><path d="M 143.0 119.6 L 143.0 140.0 L 199.0 140.0" id="6,2" style=""></path><path d="M 143.0 119.6 L 143.0 99.2 L 199.0 99.2" id="6,3" style=""></path><path d="M 87.0 89.0 L 87.0 58.3 L 199.0 58.3" id="7,4" style=""></path><path d="M 31.0 145.1 L 31.0 201.2 L 143.0 201.2" id="8,5" style=""></path><path d="M 87.0 89.0 L 87.0 119.6 L 143.0 119.6" id="7,6" style=""></path><path d="M 31.0 145.1 L 31.0 89.0 L 87.0 89.0" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(199.045,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(199.045,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(199.045,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(199.045,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-29.568" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Source 1</text></g></g><g class="toyplot-coordinates-Cartesian" id="tdf64cd659f59488997143b3af7eb9da6"><clipPath id="t853c8f29bb88431a80168893f5471daa"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t853c8f29bb88431a80168893f5471daa)"><g class="toytree-mark-Toytree" id="t58ed7ec38dba42dfb1023c928c9e39ea"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 369.7 201.2 L 369.7 221.7 L 425.7 221.7" id="5,0" style=""></path><path d="M 369.7 201.2 L 369.7 180.8 L 425.7 180.8" id="5,1" style=""></path><path d="M 369.7 119.6 L 369.7 140.0 L 425.7 140.0" id="6,2" style=""></path><path d="M 369.7 119.6 L 369.7 99.2 L 425.7 99.2" id="6,3" style=""></path><path d="M 313.7 89.0 L 313.7 58.3 L 425.7 58.3" id="7,4" style=""></path><path d="M 257.7 145.1 L 257.7 201.2 L 369.7 201.2" id="8,5" style=""></path><path d="M 313.7 89.0 L 313.7 119.6 L 369.7 119.6" id="7,6" style=""></path><path d="M 257.7 145.1 L 257.7 89.0 L 313.7 89.0" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(425.711,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(425.711,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(425.711,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(425.711,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-29.568" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Source 2</text></g></g><g class="toyplot-coordinates-Cartesian" id="t626d93aceee5421ea8fbc07d7d30d0d1"><clipPath id="t2a5bcbc444664a5d8708494adb64d5d6"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t2a5bcbc444664a5d8708494adb64d5d6)"><g class="toytree-mark-Toytree" id="t93f09447b08c47e9ae35f1f073a3edcc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 484.3 170.6 L 484.3 221.7 L 652.4 221.7" id="8,0" style=""></path><path d="M 596.4 160.4 L 596.4 180.8 L 652.4 180.8" id="5,1" style=""></path><path d="M 596.4 160.4 L 596.4 140.0 L 652.4 140.0" id="5,2" style=""></path><path d="M 596.4 78.8 L 596.4 99.2 L 652.4 99.2" id="6,3" style=""></path><path d="M 596.4 78.8 L 596.4 58.3 L 652.4 58.3" id="6,4" style=""></path><path d="M 540.3 119.6 L 540.3 160.4 L 596.4 160.4" id="7,5" style=""></path><path d="M 540.3 119.6 L 540.3 78.8 L 596.4 78.8" id="7,6" style=""></path><path d="M 484.3 170.6 L 484.3 119.6 L 540.3 119.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(652.378,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(652.378,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(652.378,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(652.378,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-29.568" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Source 3</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Inspect the matrix

`get_mrp_matrix` returns a DataFrame whose rows are the union of taxa. Each column identifies a source tree and one of its informative splits, using zero-based indices. An informative unrooted split has at least two tips on each side. `0` and `1` distinguish its sides; reversing those two codes would not change the parsimony score. `<NA>` means that the source did not sample the taxon.


```python
# Encode the source relationships without modifying the input trees.
matrix = toytree.infer.get_mrp_matrix(sources)
```


```python
# Display the binary characters and missing observations.
matrix
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead tr th {
        text-align: left;
    }

    .dataframe thead tr:last-of-type th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr>
      <th>source</th>
      <th colspan="2" halign="left">0</th>
      <th colspan="2" halign="left">1</th>
      <th colspan="2" halign="left">2</th>
    </tr>
    <tr>
      <th>split</th>
      <th>0</th>
      <th>1</th>
      <th>0</th>
      <th>1</th>
      <th>0</th>
      <th>1</th>
    </tr>
    <tr>
      <th>taxon</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
    </tr>
    <tr>
      <th>b</th>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
    </tr>
    <tr>
      <th>c</th>
      <td>1</td>
      <td>1</td>
      <td>1</td>
      <td>1</td>
      <td>0</td>
      <td>1</td>
    </tr>
    <tr>
      <th>d</th>
      <td>1</td>
      <td>1</td>
      <td>1</td>
      <td>1</td>
      <td>0</td>
      <td>1</td>
    </tr>
    <tr>
      <th>e</th>
      <td>1</td>
      <td>0</td>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
      <td>1</td>
      <td>0</td>
    </tr>
    <tr>
      <th>f</th>
      <td>&lt;NA&gt;</td>
      <td>&lt;NA&gt;</td>
      <td>1</td>
      <td>0</td>
      <td>1</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



The matrix contains six characters. Each source split receives equal weight, including repeated observations from different trees. Larger or more resolved source trees therefore contribute more characters. This implementation does not normalize each source to equal total weight, or use its support values as weights.

## How the matrix is searched

Each start adds taxa in random order, choosing parsimonious placements, then improves the tree with NNI. By default, two ratchet rounds temporarily increase the weights of a random subset of characters before restoring the original objective. This can escape an NNI local optimum. After each restored descent, 32 sampled subtree-prune/regraft (SPR) proposals provide another chance to improve the tree. All reported scores use the original weights. These heuristics do not guarantee a global optimum or exhaust the SPR neighborhood.

Use `ratchet_iterations=0` and `spr_candidates=0` for guided NNI alone, or increase these controls to explore more escape moves. `start_method="random"` disables guided placement. More exploration is not always better under a fixed budget: it competes with additional starts.

The default `max_evaluations=50000` counts score computations, including partial trees during guided addition. Cached pattern scores do not consume the budget; recomputation after cache eviction does. Remaining evaluations are divided among remaining starts, and guided addition reserves at least half of each allocation for subsequent search. An optional `max_time` sets a soft time limit in seconds. A complete starting tree is always scored, even if initialization exceeds that limit.

## Validation and interpretation

Absent taxa are unknown states, not a third observed character state. Source branch lengths and supports do not enter this encoding. See the [MRP validation record](https://github.com/eaton-lab/toytree/blob/master/validation/mrp/README.md) for independent score checks and exhaustive small-tree comparisons.

[Ragan (1992)](https://doi.org/10.1016/1055-7903(92)90035-F) describes the matrix-representation approach. Continue with [Supertrees](infer-mrp.md#infer-the-supertree) to fit this criterion.
