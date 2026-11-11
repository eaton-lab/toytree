<div class="nb-md-page-hook" aria-hidden="true"></div>

# Supertrees with MRP

A **supertree** combines relationships from trees that sample different, overlapping sets of taxa. Unlike a [consensus tree](infer-consensus.md), it can include the union of their tip names. This is useful when separate studies or datasets cover different parts of a larger group.

Matrix representation with parsimony (MRP) converts each informative source split into a binary character and searches for a tree requiring few character changes. A taxon absent from a source is **unknown**, not evidence for either side of that split. Sources can disagree; the result is a compromise under this criterion, not a species-tree model or a confidence calculation. [Ragan (1992)](https://doi.org/10.1016/1055-7903(92)90035-F) describes the matrix-representation approach.

This implementation treats source trees as **unrooted**, ignores their branch lengths and support, and uses a bounded heuristic search with guided starts, NNI, and optional escape moves; it does not guarantee the global parsimony optimum.

See [Phylogenetic inference](infer.md) for related tools and [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) for a combined workflow.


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


<div class="toyplot" id="ta2f1bc8be6ee4f3488b436dc43bf4ed4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="280.0px" viewBox="0 0 680.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te6cccaa06f834f95bfd50869b01085b3"><g class="toyplot-coordinates-Cartesian" id="ta7c1b414c4a74e5a9d1501061583c749"><clipPath id="te4d09d137e804018b587c573a3583dce"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#te4d09d137e804018b587c573a3583dce)"><g class="toytree-mark-Toytree" id="ta4f769948db94fb69f6e3abd6ac88569"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 143.0 201.2 L 143.0 221.7 L 199.0 221.7" id="5,0" style=""></path><path d="M 143.0 201.2 L 143.0 180.8 L 199.0 180.8" id="5,1" style=""></path><path d="M 143.0 119.6 L 143.0 140.0 L 199.0 140.0" id="6,2" style=""></path><path d="M 143.0 119.6 L 143.0 99.2 L 199.0 99.2" id="6,3" style=""></path><path d="M 87.0 89.0 L 87.0 58.3 L 199.0 58.3" id="7,4" style=""></path><path d="M 31.0 145.1 L 31.0 201.2 L 143.0 201.2" id="8,5" style=""></path><path d="M 87.0 89.0 L 87.0 119.6 L 143.0 119.6" id="7,6" style=""></path><path d="M 31.0 145.1 L 31.0 89.0 L 87.0 89.0" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(199.045,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(199.045,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(199.045,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(199.045,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-29.568" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Source 1</text></g></g><g class="toyplot-coordinates-Cartesian" id="tabc84ad93390487ba39ec7fdfc5946cc"><clipPath id="t7946e3856de94ca2a9cb2ab83fd7df4c"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t7946e3856de94ca2a9cb2ab83fd7df4c)"><g class="toytree-mark-Toytree" id="tb742c1dbaa5b4fd697ebf8ee7d9bd816"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 369.7 201.2 L 369.7 221.7 L 425.7 221.7" id="5,0" style=""></path><path d="M 369.7 201.2 L 369.7 180.8 L 425.7 180.8" id="5,1" style=""></path><path d="M 369.7 119.6 L 369.7 140.0 L 425.7 140.0" id="6,2" style=""></path><path d="M 369.7 119.6 L 369.7 99.2 L 425.7 99.2" id="6,3" style=""></path><path d="M 313.7 89.0 L 313.7 58.3 L 425.7 58.3" id="7,4" style=""></path><path d="M 257.7 145.1 L 257.7 201.2 L 369.7 201.2" id="8,5" style=""></path><path d="M 313.7 89.0 L 313.7 119.6 L 369.7 119.6" id="7,6" style=""></path><path d="M 257.7 145.1 L 257.7 89.0 L 313.7 89.0" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(425.711,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(425.711,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(425.711,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(425.711,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-29.568" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Source 2</text></g></g><g class="toyplot-coordinates-Cartesian" id="t53a83781b7f442bea0d469e6983455b9"><clipPath id="t7d1acbc61293452ba7f659f65b774cd9"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t7d1acbc61293452ba7f659f65b774cd9)"><g class="toytree-mark-Toytree" id="ta62df00994cc46d68d3ed426f7800a3d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 484.3 170.6 L 484.3 221.7 L 652.4 221.7" id="8,0" style=""></path><path d="M 596.4 160.4 L 596.4 180.8 L 652.4 180.8" id="5,1" style=""></path><path d="M 596.4 160.4 L 596.4 140.0 L 652.4 140.0" id="5,2" style=""></path><path d="M 596.4 78.8 L 596.4 99.2 L 652.4 99.2" id="6,3" style=""></path><path d="M 596.4 78.8 L 596.4 58.3 L 652.4 58.3" id="6,4" style=""></path><path d="M 540.3 119.6 L 540.3 160.4 L 596.4 160.4" id="7,5" style=""></path><path d="M 540.3 119.6 L 540.3 78.8 L 596.4 78.8" id="7,6" style=""></path><path d="M 484.3 170.6 L 484.3 119.6 L 540.3 119.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(652.378,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(652.378,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(652.378,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(652.378,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-29.568" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Source 3</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


<a id="inspect-the-matrix"></a>

Each informative source split contributes a binary character; absent taxa are unknown. Repeated splits count repeatedly, so larger or more resolved sources can contribute more weight. See [MRP matrix encoding](infer-mrp-matrix.md) to inspect the characters.

## Infer the supertree

`mrp_supertree` returns a ToyTree by default. Here `full=True` also returns the score, tied best trees encountered, and search diagnostics. A seed makes the guided starts and search moves reproducible when using evaluation budgets rather than wall-clock limits.


```python
# Search from ten starting trees, retaining the best encountered result.
fit = toytree.infer.mrp_supertree(
    sources, nstarts=10, seed=12, max_evaluations=10000, full=True,
)
```


```python
# Inspect search completion before interpreting the result.
print("Score:", fit["score"])
print("Completed starts:", fit["completed_starts"])
print("Score computations:", fit["evaluations"])
print("Stopping reason:", fit["stopping_reason"])
print("Tied best trees encountered:", len(fit["best_trees"]))
```

    Score: 6
    Completed starts: 10
    Score computations: 113
    Stopping reason: nni_local_optima
    Tied best trees encountered: 1



```python
# Draw topology only: returned edge lengths are unit placeholders.
supertree = fit["tree"]

# Draw the best encountered topology.
supertree.draw(
    layout="r", width=500, height=280,
    tip_labels_style={"font-size": 14},
    use_edge_lengths=False,
);
```


<div class="toyplot" id="t23b2173cbc1b4cddbd49860c12791611" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="280.0px" viewBox="0 0 500.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t91bf03bcb9c04413ac16924d9a338a9c"><g class="toyplot-coordinates-Cartesian" id="t5be7e51c2a364329a6be26687c355372"><clipPath id="taf63ccf02760499198678f1e3c04fb42"><rect x="35.0" y="35.0" width="430.0" height="210.0"></rect></clipPath><g clip-path="url(#taf63ccf02760499198678f1e3c04fb42)"><g class="toytree-mark-Toytree" id="t492727b3a4614350ac5b53cd13f5358c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 172.7 L 51.0 221.7 L 427.3 221.7" id="9,0" style=""></path><path d="M 51.0 172.7 L 51.0 189.0 L 427.3 189.0" id="9,1" style=""></path><path d="M 301.9 140.0 L 301.9 156.3 L 427.3 156.3" id="6,2" style=""></path><path d="M 301.9 140.0 L 301.9 123.7 L 427.3 123.7" id="6,3" style=""></path><path d="M 301.9 74.7 L 301.9 91.0 L 427.3 91.0" id="7,4" style=""></path><path d="M 301.9 74.7 L 301.9 58.3 L 427.3 58.3" id="7,5" style=""></path><path d="M 176.4 107.3 L 176.4 140.0 L 301.9 140.0" id="8,6" style=""></path><path d="M 176.4 107.3 L 176.4 74.7 L 301.9 74.7" id="8,7" style=""></path><path d="M 51.0 172.7 L 51.0 107.3 L 176.4 107.3" id="9,8" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(427.292,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(427.292,189)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(427.292,156.333)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.292,123.667)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(427.292,91.0002)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(427.292,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The best score is six: each of the six informative characters needs one change, so this particular result reaches the character-wise lower bound. The recovered unrooted tree contains all three pairs, even though no source samples all six taxa. This bound establishes the optimum for this example; search completion alone does not establish optimality in general.

Returned nonroot lengths are one, the root stem is zero, and support values are unknown. These placeholders are not evolutionary distances or inferred branch support.

## Conflicting sources and tied solutions

The two quartet trees below disagree, and each contributes one character. Either displayed topology costs one change for its own split and two for the other, totaling three. The third possible quartet costs four. There is therefore no unique best topology under equally weighted MRP.


```python
# Give two incompatible quartet splits equal weight.
conflicting = toytree.mtree([
    "((a,b),(c,d));",
    "((a,c),(b,d));",
])

# Show the competing source relationships.
conflicting.draw(
    shape=(1, 2), layout="r", width=580, height=280,
    tip_labels_style={"font-size": 14},
    label=["AB | CD", "AC | BD"], use_edge_lengths=False,
);
```


<div class="toyplot" id="tc08c5e7dd2754b23bc244379d4cf3774" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf40274dc3fe84051a2633937b0a5ad52"><g class="toyplot-coordinates-Cartesian" id="t439e075e85ac4fc8ada8847be94c3442"><clipPath id="tbdce4399cb8b452e9f8e5e44ab3e709a"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tbdce4399cb8b452e9f8e5e44ab3e709a)"><g class="toytree-mark-Toytree" id="t7e284f483595497faeebd2266e1fe279"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 194.4 L 146.7 221.7 L 262.3 221.7" id="4,0" style=""></path><path d="M 146.7 194.4 L 146.7 167.2 L 262.3 167.2" id="4,1" style=""></path><path d="M 146.7 85.6 L 146.7 112.8 L 262.3 112.8" id="5,2" style=""></path><path d="M 146.7 85.6 L 146.7 58.3 L 262.3 58.3" id="5,3" style=""></path><path d="M 31.0 140.0 L 31.0 194.4 L 146.7 194.4" id="6,4" style=""></path><path d="M 31.0 140.0 L 31.0 85.6 L 146.7 85.6" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-26.068" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">AB | CD</text></g></g><g class="toyplot-coordinates-Cartesian" id="t49e373182cfe4bd3b78d4c480ec5edb7"><clipPath id="tb2f2d0dbf3d74062a7d5f54f0b63431a"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tb2f2d0dbf3d74062a7d5f54f0b63431a)"><g class="toytree-mark-Toytree" id="tb2b00ad514cd42e296b54976f0927c53"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 436.7 194.4 L 436.7 221.7 L 552.3 221.7" id="4,0" style=""></path><path d="M 436.7 194.4 L 436.7 167.2 L 552.3 167.2" id="4,1" style=""></path><path d="M 436.7 85.6 L 436.7 112.8 L 552.3 112.8" id="5,2" style=""></path><path d="M 436.7 85.6 L 436.7 58.3 L 552.3 58.3" id="5,3" style=""></path><path d="M 321.0 140.0 L 321.0 194.4 L 436.7 194.4" id="6,4" style=""></path><path d="M 321.0 140.0 L 321.0 85.6 L 436.7 85.6" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-26.068" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">AC | BD</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# Retain tied candidates instead of treating one selection as unique.
ambiguous = toytree.infer.mrp_supertree(conflicting, seed=7, full=True)

# Show the best score and the number of tied candidates encountered.
print("Score:", ambiguous["score"])
print("Tied best trees:", len(ambiguous["best_trees"]))
```

    Score: 3
    Tied best trees: 2


Both displayed topologies are found as tied best results. `tree` selects one deterministically by its split-set key; `best_trees` retains up to `max_trees=100` tied best candidates encountered. `best_trees_truncated` reports whether any tied candidates were omitted. This is neither an exhaustive set of optima nor a sample of their probabilities. In particular, do not read the frequency of a topology among starting runs as support.

If one quartet source were repeated, its character would receive another unit of weight and break this tie. Repeated trees count as repeated evidence under this criterion; assess whether that weighting is appropriate for the sources you have.

## Search limits and missing information

Use `nstarts` and `max_evaluations` to control search effort, and optionally `max_time` for a soft time limit. `ratchet_iterations` and `spr_candidates` control extra exploration beyond NNI; setting both to zero uses guided NNI alone. More exploration competes with additional starts under a fixed budget. See the [MRP component tutorial](infer-mrp-matrix.md#how-the-matrix-is-searched) for how these controls operate.

If a budget prevents completion, the method warns and returns the best encountered complete tree. Inspect `stopping_reason`, `completed_starts`, and `start_results`; `improvements` records when better original scores were found. Completing all requested phases establishes local NNI convergence, not global optimality. Wall-clock limits can change results between runs despite the same seed.

Every taxon must occur in at least one informative character, and informative source coverage must connect the taxon union. Disconnected coverage or entirely unsupported taxa raise an explanatory error. Connected coverage is necessary under this interface but does not ensure identifiable relationships: weak overlap can leave many equally good placements. If none of the sources has any informative split, the result is an unresolved star on the full union, with no search performed.

Our validation compares bounded runs at 30, 60, 100, and 200 taxa. Guided starts improve the sampled larger-tree results, but short time budgets still interrupt searches. Use the linked measurements to guide budget choices rather than treating tree size alone as a guarantee of completion.


## Validation

We developed tests for source encoding, unknown states, exact parsimony scores, input preservation, and reproducible bounded search. Scores agree with independent phangorn calculations across all 105 binary six-taxon topologies. Exhaustive small-tree studies distinguish actual optimum recovery from merely reaching a local optimum. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/master/validation/mrp/README.md) for fixtures, results, and limitations.

## References

[Ragan (1992)](https://doi.org/10.1016/1055-7903(92)90035-F) introduces matrix representation of trees. [phangorn's supertree documentation](https://klausvigo.github.io/phangorn/reference/superTree.html) describes an independent MRP implementation. The ratchet follows the temporary-reweighting idea of [Nixon (1999)](https://doi.org/10.1111/j.1096-0031.1999.tb00277.x); this implementation is not a reproduction of phangorn's full search strategy.
