<div class="nb-md-page-hook" aria-hidden="true"></div>

# Robinson–Foulds distances

RF compares exact internal splits. A split separates the tips on the two sides of an edge; its orientation and root placement do not matter. Start with a count before introducing information weights.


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


<div class="toyplot" id="t6e97de608b214bf9ae7e042602a81f20" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf5abf367f9554057a970418638f5ae7c"><g class="toyplot-coordinates-Cartesian" id="ta8452086c578419ca096d3b6fb9cbedd"><clipPath id="tbdd28dc2989a4724814ca451d6fa49b1"><rect x="20.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#tbdd28dc2989a4724814ca451d6fa49b1)"><g class="toytree-mark-Toytree" id="tb52fe403fbdf4783a7b12400170723e5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 185.2 218.7 L 185.2 241.7 L 262.3 241.7" id="5,0" style=""></path><path d="M 185.2 218.7 L 185.2 195.8 L 262.3 195.8" id="5,1" style=""></path><path d="M 108.1 184.4 L 108.1 150.0 L 262.3 150.0" id="6,2" style=""></path><path d="M 185.2 81.3 L 185.2 104.2 L 262.3 104.2" id="7,3" style=""></path><path d="M 185.2 81.3 L 185.2 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 108.1 184.4 L 108.1 218.7 L 185.2 218.7" id="6,5" style=""></path><path d="M 31.0 132.8 L 31.0 184.4 L 108.1 184.4" id="8,6" style=""></path><path d="M 31.0 132.8 L 31.0 81.3 L 185.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-15.169000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">First</text></g></g><g class="toyplot-coordinates-Cartesian" id="t35caae1bcd314fabb06c995a308b1041"><clipPath id="tf03f9a6e8d274cfcb8fec9d44f983fe1"><rect x="310.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#tf03f9a6e8d274cfcb8fec9d44f983fe1)"><g class="toytree-mark-Toytree" id="tb1d30e364d1944d1a18a6301632d888c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 475.2 218.7 L 475.2 241.7 L 552.3 241.7" id="5,0" style=""></path><path d="M 475.2 218.7 L 475.2 195.8 L 552.3 195.8" id="5,1" style=""></path><path d="M 398.1 184.4 L 398.1 150.0 L 552.3 150.0" id="6,2" style=""></path><path d="M 475.2 81.3 L 475.2 104.2 L 552.3 104.2" id="7,3" style=""></path><path d="M 475.2 81.3 L 475.2 58.3 L 552.3 58.3" id="7,4" style=""></path><path d="M 398.1 184.4 L 398.1 218.7 L 475.2 218.7" id="6,5" style=""></path><path d="M 321.0 132.8 L 321.0 184.4 L 398.1 184.4" id="8,6" style=""></path><path d="M 321.0 132.8 L 321.0 81.3 L 475.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-25.284000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## get_treedist_rf

List the splits to see why the count differs from a count of moved tips.


```python
# Inspect the informative splits in each input.
for label, tree in [("First", first), ("Second", second)]:
    print(label, list(tree.iter_bipartitions(type=tuple, sort=True)))
```

    First [(('a', 'b'), ('c', 'd', 'e')), (('d', 'e'), ('a', 'b', 'c'))]
    Second [(('a', 'c'), ('b', 'd', 'e')), (('d', 'e'), ('a', 'b', 'c'))]



```python
# Count the splits that differ between the trees.
rf = first.distance.get_treedist_rf(second, normalize=False)

# Normalize by the total number of splits in the two trees.
rf_normalized = first.distance.get_treedist_rf(second, normalize=True)
```


```python
# Display the computed scores together.
pd.Series({
    "RF": rf,
    "Normalized RF": rf_normalized,
})
```




    RF               2.0
    Normalized RF    0.5
    dtype: float64



There are two unique splits in each tree. One is shared; the other two contribute to the symmetric difference. Raw RF is 2; normalized RF is `2 / (2 + 2) = 0.5`. The denominator is the number of splits actually present across both trees, not an assumed fully resolved maximum.

Two trees without informative splits return zero, including normalized RF. This describes identical empty split representations, not strong biological agreement. Against a resolved tree, normalized RF is one.

## get_treedist_rfi

RFI weights disagreements by the information content of each split: `−log2(probability of that split)` under the uniform distribution over labeled unrooted binary trees. Information is measured in bits; it is not the probability itself. Splits that are rarer under this reference distribution contribute more. [Smith (2020)](https://doi.org/10.1093/bioinformatics/btaa614) explains this distinction.


```python
# Weight the differing splits by their information content.
rfi = first.distance.get_treedist_rfi(second, normalize=False)

# Compute the normalized information-weighted distance.
rfi_normalized = first.distance.get_treedist_rfi(second, normalize=True)
```


```python
# Display the computed scores together.
pd.Series({
    "RFI (bits)": rfi,
    "Normalized RFI": rfi_normalized,
})
```




    RFI (bits)        4.643856
    Normalized RFI    0.500000
    dtype: float64



The raw score is about 4.644 bits. Here all informative splits have the same size, so weighting does not change the normalized result of 0.5. On larger trees with differently sized splits, RF and RFI need not rank disagreements the same way.

Both methods accept polytomies and ignore branch lengths. Unary edges representing a repeated split are counted only once. Neither score measures root disagreement or the number of NNI/SPR moves.

## Validation

Our tests enumerate splits independently, verify all pairs among the 15 five-tip binary topologies, and check empty split sets. Information weights are checked against exact combinatorics and at sizes that previously overflowed. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/distance/README.md) for reproducible checks and their limits.

## References

[Robinson and Foulds (1981)](https://doi.org/10.1016/0025-5564(81)90043-2) define split-based tree comparison. [Smith (2020)](https://doi.org/10.1093/bioinformatics/btaa614) develops information-based generalized comparisons.
