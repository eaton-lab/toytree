<div class="nb-md-page-hook" aria-hidden="true"></div>

# Consensus trees

<a id="inference-consensus-trees"></a>

A collection of trees can contain relationships that recur and others that conflict. A consensus tree summarizes that collection in one diagram: it retains compatible relationships that meet a frequency threshold and leaves some relationships unresolved. The goal is to see which relationships recur, not to choose a single input tree as the winner.

What a frequency means depends on the collection. Bootstrap replicates summarize resampling variation; posterior samples summarize an analysis under its model; gene trees describe relationships inferred for different loci. A consensus of gene trees is not, by itself, a species-tree inference method. The consensus can also combine splits that never appeared together in any one input tree.

Start with five trees on the same named tips. Three contain the pair `d,e`, one contains `c,e`, and one leaves that part unresolved. All five contain the split separating `a,b` from the other three tips.

See [Phylogenetic inference](infer.md) for related tools and [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) for a combined workflow.


```python
import toytree
```


```python
# Create three distinct arrangements on the same five tips.
first = toytree.tree("((a:1,b:1)AB:2,c:1,(d:1,e:1)DE:1);")

# Change the arrangement outside the shared a,b group.
second = toytree.tree("((a:1,b:1)AB:2,d:1,(c:1,e:1)CE:1);")

# Leave those remaining relationships unresolved in the third input.
unresolved = toytree.tree("((a:1,b:1)AB:2,c:1,d:1,e:1);")

# Build a collection of five trees; each entry contributes one observation.
trees = toytree.mtree([first, first, first, second, unresolved])

# Show the distinct inputs and how often each appears in the collection.
toytree.mtree([first, second, unresolved]).draw(
    shape=(1, 3), layout="r", width=580, height=280,
    tip_labels_style={"font-size": 14},
    label=["3 of 5 trees", "1 of 5 trees", "1 of 5 trees"],
    use_edge_lengths=False,
);
```


<div class="toyplot" id="t7124714a708f4d99b38ffb200eed752e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2dcf0198814a4dd687968bc5bd86de52"><g class="toyplot-coordinates-Cartesian" id="t828e52e814cb484ba4fb7149cf4dcd59"><clipPath id="ta8d34f39934b476396770ee733efac07"><rect x="20.0" y="40.0" width="173.33333333333334" height="200.0"></rect></clipPath><g clip-path="url(#ta8d34f39934b476396770ee733efac07)"><g class="toytree-mark-Toytree" id="tef62cc5d5efd405c81567e98bd759c5d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 98.4 201.2 L 98.4 221.7 L 165.8 221.7" id="5,0" style=""></path><path d="M 98.4 201.2 L 98.4 180.8 L 165.8 180.8" id="5,1" style=""></path><path d="M 31.0 140.0 L 31.0 140.0 L 165.8 140.0" id="7,2" style=""></path><path d="M 98.4 78.8 L 98.4 99.2 L 165.8 99.2" id="6,3" style=""></path><path d="M 98.4 78.8 L 98.4 58.3 L 165.8 58.3" id="6,4" style=""></path><path d="M 31.0 140.0 L 31.0 201.2 L 98.4 201.2" id="7,5" style=""></path><path d="M 31.0 140.0 L 31.0 78.8 L 98.4 78.8" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(165.784,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(165.784,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(165.784,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(165.784,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(165.784,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(106.66666666666667,42.0)"><text x="-36.96" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">3 of 5 trees</text></g></g><g class="toyplot-coordinates-Cartesian" id="tf809744b64f24c52941591f1e535f12b"><clipPath id="t1048522eede246d2a05e4e945bd2a2db"><rect x="213.33333333333334" y="40.0" width="173.33333333333334" height="200.0"></rect></clipPath><g clip-path="url(#t1048522eede246d2a05e4e945bd2a2db)"><g class="toytree-mark-Toytree" id="te300d59c428f48cd8be1e91847f02232"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 291.7 201.2 L 291.7 221.7 L 359.1 221.7" id="5,0" style=""></path><path d="M 291.7 201.2 L 291.7 180.8 L 359.1 180.8" id="5,1" style=""></path><path d="M 224.3 140.0 L 224.3 140.0 L 359.1 140.0" id="7,2" style=""></path><path d="M 291.7 78.8 L 291.7 99.2 L 359.1 99.2" id="6,3" style=""></path><path d="M 291.7 78.8 L 291.7 58.3 L 359.1 58.3" id="6,4" style=""></path><path d="M 224.3 140.0 L 224.3 201.2 L 291.7 201.2" id="7,5" style=""></path><path d="M 224.3 140.0 L 224.3 78.8 L 291.7 78.8" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(359.117,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(359.117,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(359.117,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(359.117,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(359.117,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(300.0,42.0)"><text x="-36.96" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">1 of 5 trees</text></g></g><g class="toyplot-coordinates-Cartesian" id="t54872a2d2d3b4abe9686b6389a3f5eff"><clipPath id="tafde6a819f214ecba4d636e50c12fd55"><rect x="406.6666666666667" y="40.0" width="173.33333333333331" height="200.0"></rect></clipPath><g clip-path="url(#tafde6a819f214ecba4d636e50c12fd55)"><g class="toytree-mark-Toytree" id="td310c19367ef4882a29a629961a4207e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 485.1 201.2 L 485.1 221.7 L 552.5 221.7" id="5,0" style=""></path><path d="M 485.1 201.2 L 485.1 180.8 L 552.5 180.8" id="5,1" style=""></path><path d="M 417.7 124.7 L 417.7 140.0 L 552.5 140.0" id="6,2" style=""></path><path d="M 417.7 124.7 L 417.7 99.2 L 552.5 99.2" id="6,3" style=""></path><path d="M 417.7 124.7 L 417.7 58.3 L 552.5 58.3" id="6,4" style=""></path><path d="M 417.7 124.7 L 417.7 201.2 L 485.1 201.2" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.451,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.451,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.451,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.451,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.451,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(493.33333333333337,42.0)"><text x="-36.96" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">1 of 5 trees</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The drawings use unit edges so that the relationships are easy to compare. Repeated entries count repeatedly; the functions do not deduplicate topologies or accept separate tree weights.

<a id="input-requirements"></a>
## Prepare the inputs

Supply a `MultiTree`, list, or iterable of ToyTrees. Every tree must have the same set of unique, nonempty tip names. Their order may differ. Branch lengths must be finite and nonnegative; zero lengths are allowed. If taxa differ, make a biologically justified selection and [prune copies first](mod-prune.md).

Consensus topology uses **unrooted splits**, even when input trees have a root. A split separates the tips on the two sides of an edge; rerooting does not change it. A right-facing drawing below is a convenient presentation, not an inferred ancestral direction. See [RF distances](distance-rf.md) for another visual explanation of splits.

<a id="consensus_tree-topology-and-support"></a>
## consensus_tree

Keep splits appearing in at least half the trees. The method returns a new tree and leaves the input collection unchanged.


```python
# Infer a consensus using an inclusive frequency threshold of 0.5.
consensus = toytree.infer.consensus_tree(trees, min_freq=0.5)

# Draw the consensus topology before adding support annotations.
canvas, axes, mark = consensus.draw(
    layout="r", width=480, height=280,
    tip_labels_style={"font-size": 14}, use_edge_lengths=False,
    node_labels=False,
)

# Annotate internal-edge support above the branches.
consensus.annotate.add_edge_labels(
    axes, labels="support", mask=(False, True, False),
    font_size=14, color="black", yshift=-12,
)

# Render the annotated figure.
canvas
```




<div class="toyplot" id="t583700a802574bbaaedf3200b1fc1bd5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="480.0px" height="280.0px" viewBox="0 0 480.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t942dea049c9e49bdac59849960598711"><g class="toyplot-coordinates-Cartesian" id="tf5c55e52ec324d1a813a7f9f8c06b7d1"><clipPath id="tb299e16ce4f6425cbb6ff186c142ae72"><rect x="35.0" y="35.0" width="410.0" height="210.0"></rect></clipPath><g clip-path="url(#tb299e16ce4f6425cbb6ff186c142ae72)"><g class="toytree-mark-Toytree" id="t2a4a75633c7743eeb90a3add38b5f466"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 229.1 201.2 L 229.1 221.7 L 407.3 221.7" id="5,0" style=""></path><path d="M 229.1 201.2 L 229.1 180.8 L 407.3 180.8" id="5,1" style=""></path><path d="M 229.1 119.6 L 229.1 140.0 L 407.3 140.0" id="6,2" style=""></path><path d="M 229.1 119.6 L 229.1 99.2 L 407.3 99.2" id="6,3" style=""></path><path d="M 51.0 126.4 L 51.0 58.3 L 407.3 58.3" id="7,4" style=""></path><path d="M 51.0 126.4 L 51.0 201.2 L 229.1 201.2" id="7,5" style=""></path><path d="M 51.0 126.4 L 51.0 119.6 L 229.1 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(407.3,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(407.3,180.833)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(407.3,140)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(407.3,99.1668)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(407.3,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g><g class="toyplot-mark-Text" id="tfcf1f241202d4117aec8fea3cb56215e"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(140.0721674107423,201.24979835457333)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g class="toyplot-Datum" transform="translate(140.0721674107423,119.5834005484756)"><text x="-9.73" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



The `a,b` split has support 1.0 because it occurs in all five inputs. The `d,e` split has support 0.6 because it occurs in three. Support here is a proportion of the supplied trees, not a new confidence calculation. Tips and the arbitrary root have no split-support label.

## Choose a frequency threshold

`min_freq=1.0` gives a **strict consensus**: only splits present in every input remain. Compare it with the 0.5 result using the same collection.


```python
# Require every input tree to contain each retained split.
strict = toytree.infer.consensus_tree(trees, min_freq=1.0)

# Compare the two consensus topologies side-by-side.
comparison = toytree.mtree([consensus, strict])

# Draw the selected trees in separate panels.
canvas, axes, marks = comparison.draw(
    shape=(1, 2), layout="r", width=580, height=280,
    tip_labels_style={"font-size": 14},
    label=["At least half", "Every tree"], use_edge_lengths=False,
    node_labels=False,
)

# Annotate internal-edge support above the branches in both panels.
for tree, axis in zip(comparison, axes):
    tree.annotate.add_edge_labels(
        axis, labels="support", mask=(False, True, False),
        font_size=14, color="black", yshift=-12,
    )

# Render the annotated figure.
canvas
```




<div class="toyplot" id="te7088e6fe3d448f4a5a94abe26a8ba27" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf1a3db7c5dbd44568ea8c8b9b151d237"><g class="toyplot-coordinates-Cartesian" id="tb4645694b216477fa3ced0374509e132"><clipPath id="tb2d56dd07f1b4990a0886df0b7be1ceb"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tb2d56dd07f1b4990a0886df0b7be1ceb)"><g class="toytree-mark-Toytree" id="t7b8c7b7c6ecb4c50acb344550cd2cd91"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 201.2 L 146.7 221.7 L 262.3 221.7" id="5,0" style=""></path><path d="M 146.7 201.2 L 146.7 180.8 L 262.3 180.8" id="5,1" style=""></path><path d="M 146.7 119.6 L 146.7 140.0 L 262.3 140.0" id="6,2" style=""></path><path d="M 146.7 119.6 L 146.7 99.2 L 262.3 99.2" id="6,3" style=""></path><path d="M 31.0 126.4 L 31.0 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 31.0 126.4 L 31.0 201.2 L 146.7 201.2" id="7,5" style=""></path><path d="M 31.0 126.4 L 31.0 119.6 L 146.7 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g><g class="toyplot-mark-Text" id="t874414d0f1f14dac80ca12eb2eadf882"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(88.82330590811812,201.24979835457333)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g class="toyplot-Datum" transform="translate(88.82330590811812,119.5834005484756)"><text x="-9.73" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-39.676" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">At least half</text></g></g><g class="toyplot-coordinates-Cartesian" id="t484f801caf15471a90dada7732a35c70"><clipPath id="t9a6a202cd7ed4dd28db6a5fcf3689c3e"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t9a6a202cd7ed4dd28db6a5fcf3689c3e)"><g class="toytree-mark-Toytree" id="t6ba4635369844b11b2a1acfaed181265"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 436.7 201.2 L 436.7 221.7 L 552.3 221.7" id="5,0" style=""></path><path d="M 436.7 201.2 L 436.7 180.8 L 552.3 180.8" id="5,1" style=""></path><path d="M 321.0 124.7 L 321.0 140.0 L 552.3 140.0" id="6,2" style=""></path><path d="M 321.0 124.7 L 321.0 99.2 L 552.3 99.2" id="6,3" style=""></path><path d="M 321.0 124.7 L 321.0 58.3 L 552.3 58.3" id="6,4" style=""></path><path d="M 321.0 124.7 L 321.0 201.2 L 436.7 201.2" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g><g class="toyplot-mark-Text" id="t1402125e188946c5b01b2bc08779e8b6"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(378.8233059081181,201.24979835457333)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-33.852000000000004" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Every tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



The strict consensus retains `a,b` but loses `d,e`. Its polytomy records insufficient agreement under this rule; it does not establish that those lineages diverged simultaneously.

The cutoff is **inclusive** (`frequency >= min_freq`). A split occurring exactly half the time can therefore survive if it has no tied conflict. This differs from a strictly greater-than-half definition of majority rule. The default `min_freq=0.0` also considers compatible minority splits in descending frequency order. Equal-frequency conflicts are collapsed rather than resolved by choosing an arbitrary winner. Consequently the default should not be described simply as majority rule. [PHYLIP's consensus documentation](https://phylipweb.github.io/phylip/doc/consense.html) explains the distinction between strict, majority, and extended-majority rules; ToyTree's boundary and tie conventions are stated here explicitly.

## Tied conflicts

Give the first two arrangements equal weight. Both contain `a,b`, but their incompatible `d,e` and `c,e` splits each occur half the time.


```python
# Infer a consensus from two equally represented, conflicting arrangements.
tied = toytree.infer.consensus_tree([first, second], min_freq=0.5)

# Compare an input with the unresolved consensus.
toytree.mtree([first, tied]).draw(
    shape=(1, 2), layout="r", width=580, height=280,
    tip_labels_style={"font-size": 14},
    label=["One input", "Tied consensus"], use_edge_lengths=False,
);
```


<div class="toyplot" id="t51eb27c266724634a77f2b84f148590a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf4781e902c364a8c9e3593f1840673e4"><g class="toyplot-coordinates-Cartesian" id="t44ad08109fa6478a9d2fcea3f57ec405"><clipPath id="t8777b38f3e6240a2bae272e9e4e1459f"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t8777b38f3e6240a2bae272e9e4e1459f)"><g class="toytree-mark-Toytree" id="t1b5d87132c494577abe02c7501975d50"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 201.2 L 146.7 221.7 L 262.3 221.7" id="5,0" style=""></path><path d="M 146.7 201.2 L 146.7 180.8 L 262.3 180.8" id="5,1" style=""></path><path d="M 31.0 140.0 L 31.0 140.0 L 262.3 140.0" id="7,2" style=""></path><path d="M 146.7 78.8 L 146.7 99.2 L 262.3 99.2" id="6,3" style=""></path><path d="M 146.7 78.8 L 146.7 58.3 L 262.3 58.3" id="6,4" style=""></path><path d="M 31.0 140.0 L 31.0 201.2 L 146.7 201.2" id="7,5" style=""></path><path d="M 31.0 140.0 L 31.0 78.8 L 146.7 78.8" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-32.669" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">One input</text></g></g><g class="toyplot-coordinates-Cartesian" id="t88983ba62916427e92a2cf0766474ecb"><clipPath id="t6e06effa39d347cdb5075b2a22e9facf"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t6e06effa39d347cdb5075b2a22e9facf)"><g class="toytree-mark-Toytree" id="tf50cf7e0c32c4d98b25ee0b292ceeff7"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 436.7 201.2 L 436.7 221.7 L 552.3 221.7" id="5,0" style=""></path><path d="M 436.7 201.2 L 436.7 180.8 L 552.3 180.8" id="5,1" style=""></path><path d="M 321.0 124.7 L 321.0 140.0 L 552.3 140.0" id="6,2" style=""></path><path d="M 321.0 124.7 L 321.0 99.2 L 552.3 99.2" id="6,3" style=""></path><path d="M 321.0 124.7 L 321.0 58.3 L 552.3 58.3" id="6,4" style=""></path><path d="M 321.0 124.7 L 321.0 201.2 L 436.7 201.2" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-52.906" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tied consensus</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Neither competing pair survives; `a,b` remains. Swapping the order of the two inputs does not choose a different pair. A lower threshold cannot make incompatible tied splits coexist in a tree.

<a id="consensus-output-fields"></a>
## Branch lengths and support

Topology support counts trees containing a split. Its branch length is the mean length **among those trees**, not a mean that substitutes zero when the split is missing. The automatic `dist_*` fields describe those samples. Two basal edges representing one unrooted split are added before sampling, as are serial unary edges. Stored root stems do not define splits and are excluded.

The same consensus can be drawn with its numerical lengths. Scale bars are useful here because the question now concerns branch length.


```python
# Draw the consensus using its mean branch lengths.
canvas, axes, mark = consensus.draw(
    layout="r", width=480, height=280, scale_bar=True,
    tip_labels_style={"font-size": 14},
    node_labels=False,
)

# Annotate internal-edge support above the branches.
consensus.annotate.add_edge_labels(
    axes, labels="support", mask=(False, True, False),
    font_size=14, color="black", yshift=-12,
)

# Render the annotated figure.
canvas
```




<div class="toyplot" id="td0593c1a9b5147d1a4291e52501c6ad6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="480.0px" height="280.0px" viewBox="0 0 480.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6f3e2e90bdd94d58b2bb891c703525da"><g class="toyplot-coordinates-Cartesian" id="ta30db95e43264e249750750d362323ad"><clipPath id="ta658043bde294badba8b91804e77e44f"><rect x="50.0" y="65.06639780609777" width="380.0" height="180.0"></rect></clipPath><g clip-path="url(#ta658043bde294badba8b91804e77e44f)"></g><g class="toyplot-coordinates-Axis" id="tec7fad929fe5427497641d68e1cc03ff" transform="translate(50.0,245.06639780609777)"><line x1="0.9963268478078936" y1="0" x2="357.2996890995457" y2="0" style=""></line><g><line x1="0.9963268478078936" y1="0" x2="0.9963268478078936" y2="-5.0" style=""></line><line x1="119.76411426505383" y1="0" x2="119.76411426505383" y2="-5.0" style=""></line><line x1="238.53190168229975" y1="0" x2="238.53190168229975" y2="-5.0" style=""></line><line x1="357.2996890995457" y1="0" x2="357.2996890995457" y2="-5.0" style=""></line></g><g><g transform="translate(0.9963268478078936,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(119.76411426505383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(238.53190168229975,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(357.2996890995457,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t91dc816731e144cfa42bf1f179a1b35c"><clipPath id="t969053167b954b34a8b01126a61f02a1"><rect x="35.0" y="35.0" width="410.0" height="210.0"></rect></clipPath><g clip-path="url(#t969053167b954b34a8b01126a61f02a1)"><g class="toytree-mark-Toytree" id="tf2c2b223911f435ba3ed3826dda0a8f1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 288.5 201.2 L 288.5 221.7 L 407.3 221.7" id="5,0" style=""></path><path d="M 288.5 201.2 L 288.5 180.8 L 407.3 180.8" id="5,1" style=""></path><path d="M 169.8 119.6 L 169.8 140.0 L 288.5 140.0" id="6,2" style=""></path><path d="M 169.8 119.6 L 169.8 99.2 L 288.5 99.2" id="6,3" style=""></path><path d="M 51.0 126.4 L 51.0 58.3 L 169.8 58.3" id="7,4" style=""></path><path d="M 51.0 126.4 L 51.0 201.2 L 288.5 201.2" id="7,5" style=""></path><path d="M 51.0 126.4 L 51.0 119.6 L 169.8 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(407.3,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(407.3,180.833)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(288.532,140)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(288.532,99.1668)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(169.764,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g><g class="toyplot-mark-Text" id="tbb9f7a58eb1749cfb1f78e7bb39bf19f"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(169.76411426505382,201.24979835457333)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g class="toyplot-Datum" transform="translate(110.38022055643086,119.5834005484756)"><text x="-9.73" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6f3e2e90bdd94d58b2bb891c703525da";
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
        })(modules["toyplot.coordinates.Axis"],"tec7fad929fe5427497641d68e1cc03ff",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.19113188343490245, "min": -3.008388864265928}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 380.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>




```python
# Select the ancestor of d and e to inspect their shared incoming edge.
edge = consensus.get_mrca_node("d", "e")

# Show its frequency, mean length, and number of contributing lengths.
print(edge.support)
print(edge.dist_mean)
print(edge.dist_count)
```

    0.6
    1.0
    3


The output is 0.6, 1.0, and 3: three of five trees contain this split, and all three assign it length one. In general, the available numeric feature count can be smaller than the number of matching trees if values are missing.

| Summary suffix | Meaning |
|---|---|
| `_mean`, `_median` | Average and median of the available samples |
| `_std` | Population standard deviation (`ddof=0`), not a confidence interval |
| `_min`, `_max`, `_range` | Smallest value, largest value, and their difference |
| `_count` | Number of contributing finite numeric values |

A one-tip consensus retains its tip name. With two tips there is one unrooted path and no identifiable root position: the result splits its mean length into two equal halves for display. This preserves the tip-to-tip distance.

<a id="consensus_features-default-mapping"></a>
## consensus_features

Use `consensus_features` to summarize numeric annotations on an existing target tree. It returns a new annotated tree, refreshes internal support from the source frequencies, and leaves source trees unchanged. With no features requested, it maps **support alone**. Request numeric features explicitly; there is no default distance-feature mapping. Unrooted mapping returns an unrooted copy, while the rooted workflow below retains the target root.

Here we add a deliberately simple numeric feature to the shared `a,b` node in each source. An internal node can be selected by name if it has one, by index, or through the common ancestor of named descendants; see [node queries](core-query.md).

<a id="additional-features-features"></a>


```python
# Work with independent copies before adding example annotations.
annotated = [tree.copy() for tree in trees]

# Give the shared a,b node five known numeric values.
for tree, value in zip(annotated, [2, 4, 6, 8, 10]):
    ancestor = tree.get_mrca_node("a", "b")
    tree.set_node_data("rate", {ancestor.idx: value}, inplace=True)

# Summarize the requested node feature on the consensus topology.
summarized = toytree.infer.consensus_features(
    consensus, annotated, features="rate",
)
```


```python
# Compare the target with the mapped mean at the a,b node.
comparison = toytree.mtree([consensus, summarized])

# Draw the selected trees in separate panels.
canvas, axes, marks = comparison.draw(
    shape=(1, 2), layout="r", width=580, height=280,
    tip_labels_style={"font-size": 14},
    label=["Target", "Mapped rate mean"], use_edge_lengths=False,
    node_labels=False,
)

# Add the mapped value only to the annotated copy.
mask = summarized.get_node_mask(summarized.get_mrca_node("a", "b"))

# Annotate the corresponding panel.
comparison[1].annotate.add_node_labels(
    axes[1], labels="rate_mean", mask=mask, font_size=12, xshift=-12, yshift=-10,
)

# Render the annotated figure.
canvas
```




<div class="toyplot" id="t8d0e847ab92641eba831adee64479f83" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tca67590761614924a81210f9a791bfa1"><g class="toyplot-coordinates-Cartesian" id="tc61d5ab01f8c4588b93608e27b01887f"><clipPath id="td40c87c9edb9453bbc260d656ebd92ac"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#td40c87c9edb9453bbc260d656ebd92ac)"><g class="toytree-mark-Toytree" id="taf9fe6f96a3a498c8da29f1abfb2fd14"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 201.2 L 146.7 221.7 L 262.3 221.7" id="5,0" style=""></path><path d="M 146.7 201.2 L 146.7 180.8 L 262.3 180.8" id="5,1" style=""></path><path d="M 146.7 119.6 L 146.7 140.0 L 262.3 140.0" id="6,2" style=""></path><path d="M 146.7 119.6 L 146.7 99.2 L 262.3 99.2" id="6,3" style=""></path><path d="M 31.0 126.4 L 31.0 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 31.0 126.4 L 31.0 201.2 L 146.7 201.2" id="7,5" style=""></path><path d="M 31.0 126.4 L 31.0 119.6 L 146.7 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-21.392" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Target</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb7a3321931144f1d9a8276c3fadfaf68"><clipPath id="te3a1224f03f84f8e952b81c0acde896a"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#te3a1224f03f84f8e952b81c0acde896a)"><g class="toytree-mark-Toytree" id="td4f63ef0233d4c19a0f1d9408674e251"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 436.7 201.2 L 436.7 221.7 L 552.3 221.7" id="5,0" style=""></path><path d="M 436.7 201.2 L 436.7 180.8 L 552.3 180.8" id="5,1" style=""></path><path d="M 436.7 119.6 L 436.7 140.0 L 552.3 140.0" id="6,2" style=""></path><path d="M 436.7 119.6 L 436.7 99.2 L 552.3 99.2" id="6,3" style=""></path><path d="M 321.0 126.4 L 321.0 58.3 L 552.3 58.3" id="7,4" style=""></path><path d="M 321.0 126.4 L 321.0 201.2 L 436.7 201.2" id="7,5" style=""></path><path d="M 321.0 126.4 L 321.0 119.6 L 436.7 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g><g class="toyplot-mark-Text" id="t3e00dcf693ca460c8bc7006323e3483a"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(436.6518352762248,201.24979835457333)"><text x="-15.336" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">6</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-61.46" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Mapped rate mean</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>




```python
# Select the mapped node and inspect its summary values.
node = summarized.get_mrca_node("a", "b")

# Show the mean, population standard deviation, and sample count.
print(node.rate_mean)
print(node.rate_std)
print(node.rate_count)
```

    6.0
    2.82842712474619
    5


The mean is 6, the population standard deviation is about 2.83, and the count is 5. The annotation does not change any branch length. In this example `rate` is a node feature; values associated with an incoming branch should be declared with `metadata={"association": "edge"}` when setting data. Request them through `edge_features`, or let `features` route their declared ownership automatically. Ownership must agree across sources. Built-in `dist` and `support` are already edge features. See [branch data](core-data.md).

Features declared categorical or probabilities are rejected, even if their underlying values are numeric. For ordinary numeric features, nonnumeric, missing, and nonfinite values are omitted. A requested summary with no observations is `NaN` with count zero, replacing stale summaries on the target. Generated `FEATURE_statistic` names are reserved summary slots: their values and metadata are refreshed together. Do not request a raw feature whose name overlaps another generated summary. Summaries retain node/edge ownership and record their source feature and statistic in metadata notes; shared source notes are nested under `source_notes`. Unrelated annotations remain. An internal split absent from all sources receives support zero. `support_mean`, if requested, summarizes the input support annotations; it is distinct from the newly calculated split frequency in `support`.

Only branch length is additive. If multiple basal or unary edges representing one unrooted split carry conflicting finite values for another requested feature, mapping raises an error rather than selecting one arbitrarily. Reconcile those annotations first. Unrooted node-feature matching uses the internal representatives of a split, so it does not reconstruct a uniquely identified ancestral node. Use the rooted workflow for ancestral heights.

<a id="conditional-mapping-conditionaltrue"></a>
## Conditional terminal-edge summaries

Internal edge summaries always require the corresponding split. Terminal edges, by contrast, exist in every input. With `conditional=False`, their summaries include every available value. With `conditional=True`, include a terminal edge only when the tip has the same **local attachment** as in the target: the other tips must be partitioned identically among the branches incident to its neighboring node. This comparison ignores arbitrary rooting and unary subdivisions.

The example below changes the length of `c` in the second arrangement. Its attachment also differs between the two arrangements.


```python
# Make a copy with a longer terminal edge to c.
longer = second.set_node_data("dist", {"c": 5})

# Include every available terminal length.
all_lengths = toytree.infer.consensus_features(
    first, [first, longer], edge_features="dist", conditional=False,
)

# Include terminal lengths only when their local attachment matches the target.
matched_lengths = toytree.infer.consensus_features(
    first, [first, longer], edge_features="dist", conditional=True,
)
```


```python
# Show the mean and count for c under each sampling rule.
all_c = all_lengths.get_nodes("c")[0]

# Select the corresponding terminal edge under conditional sampling.
matched_c = matched_lengths.get_nodes("c")[0]

# Compare means and the number of contributing lengths.
print(all_c.dist_mean, all_c.dist_count)
print(matched_c.dist_mean, matched_c.dist_count)
```

    3.0 2
    1.0 1


The unconditional summary is mean 3 from two values, 1 and 5. The conditional summary is mean 1 from the one source with a matching attachment. Both sample `c`'s own edge; neither substitutes an adjacent internal branch. These summaries annotate the target rather than changing its drawn branch lengths. For a less resolved target, local attachments may match fewer sources or none. Choose the rule according to what you want to summarize.

<a id="ultrametric-mode-ultrametrictrue"></a>
## Rooted height summaries

Set `ultrametric=True` when source trees are rooted and ultrametric. This switches matching from unrooted splits to rooted descendant clades and automatically requests `height` summaries. The target must also be explicitly rooted; this mode does not infer its root or turn it into a dated tree. Source heights must use comparable units. `conditional` has no additional effect in this rooted workflow.


```python
# Create two time trees with the same clades but different ages.
younger = toytree.tree("((a:1,b:1)AB:3,(c:2,d:2)CD:2)R;")

# Keep the same clades but specify older divergence times.
older = toytree.tree("((a:2,b:2)AB:3,(c:3,d:3)CD:2)R;")

# Annotate the younger target with mean sampled heights.
height_summary = toytree.infer.consensus_features(
    younger, [younger, older], ultrametric=True,
)
```


```python
# Show names on the target and mean heights on its annotated copy.
comparison = toytree.mtree([younger, height_summary])

# Draw the selected trees in separate panels.
canvas, axes, marks = comparison.draw(
    shape=(1, 2), layout="r", width=580, height=280,
    tip_labels_style={"font-size": 14}, scale_bar=True,
    label=["Named target", "Mean heights (labels)"],
    node_labels=False,
)

# Annotate the corresponding panel.
comparison[0].annotate.add_node_labels(
    axes[0], labels="name", mask=(False, True, True),
    font_size=12, xshift=-12, yshift=-10,
)

# Annotate the corresponding panel.
comparison[1].annotate.add_node_labels(
    axes[1], labels="height_mean", mask=(False, True, True),
    font_size=12, xshift=-12, yshift=-10,
)

# Render the annotated figure.
canvas
```




<div class="toyplot" id="tcc3051b0aa5b4e919e2981befe80183c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbc8a1ba75ad74dd19ac83c9c865cadf3"><g class="toyplot-coordinates-Cartesian" id="t4aa80f6bec8e492d95328e30437dd553"><clipPath id="tba24c862a0fb4f1aaf8a41640e416537"><rect x="30.0" y="65.08298201205173" width="250.0" height="160.0"></rect></clipPath><g clip-path="url(#tba24c862a0fb4f1aaf8a41640e416537)"></g><g class="toyplot-coordinates-Axis" id="ta2553eba7cf94d61ad827f6fb6514121" transform="translate(30.0,225.08298201205173)"><line x1="16.068693799583887" y1="0" x2="232.50271549523632" y2="0" style=""></line><g><line x1="16.068693799583887" y1="0" x2="16.068693799583887" y2="-5.0" style=""></line><line x1="70.177199223497" y1="0" x2="70.177199223497" y2="-5.0" style=""></line><line x1="124.28570464741011" y1="0" x2="124.28570464741011" y2="-5.0" style=""></line><line x1="178.39421007132322" y1="0" x2="178.39421007132322" y2="-5.0" style=""></line><line x1="232.50271549523632" y1="0" x2="232.50271549523632" y2="-5.0" style=""></line></g><g><g transform="translate(16.068693799583887,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(70.177199223497,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(124.28570464741011,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(178.39421007132322,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.50271549523632,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t564db6f5cbf74f789a4e8cc0655f9d10"><clipPath id="t26c9cd032b39445895f9f785d5071e74"><rect x="20.0" y="40.0" width="270.0" height="180.0"></rect></clipPath><g clip-path="url(#t26c9cd032b39445895f9f785d5071e74)"><g class="toytree-mark-Toytree" id="t530d89827edb4430ab04b4df52de4e20"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 208.4 177.8 L 208.4 201.7 L 262.5 201.7" id="4,0" style=""></path><path d="M 208.4 177.8 L 208.4 153.9 L 262.5 153.9" id="4,1" style=""></path><path d="M 154.3 82.2 L 154.3 106.1 L 262.5 106.1" id="5,2" style=""></path><path d="M 154.3 82.2 L 154.3 58.3 L 262.5 58.3" id="5,3" style=""></path><path d="M 46.1 130.0 L 46.1 177.8 L 208.4 177.8" id="6,4" style=""></path><path d="M 46.1 130.0 L 46.1 82.2 L 154.3 82.2" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.503,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.503,153.894)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.503,106.106)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.503,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toyplot-mark-Text" id="t8ae6771e88ee41da80955b45bedcb45d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(208.39421007132322,177.78865467470115)"><text x="-20.003999999999998" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">AB</text></g><g class="toyplot-Datum" transform="translate(154.2857046474101,82.21134532529882)"><text x="-20.664" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">CD</text></g><g class="toyplot-Datum" transform="translate(46.06869379958388,129.99999999999997)"><text x="-16.332" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">R</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-44.73" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Named target</text></g></g><g class="toyplot-coordinates-Cartesian" id="t2a52ad09f96a414cbe07dfaa087b467f"><clipPath id="tc2254683618a41ddadc5925bce6b1eef"><rect x="320.0" y="65.08298201205173" width="250.0" height="160.0"></rect></clipPath><g clip-path="url(#tc2254683618a41ddadc5925bce6b1eef)"></g><g class="toyplot-coordinates-Axis" id="t5e9230efb0664cf1b8ef119469d0f613" transform="translate(320.0,225.08298201205173)"><line x1="19.937697728132903" y1="0" x2="232.56774747310143" y2="0" style=""></line><g><line x1="19.937697728132903" y1="0" x2="19.937697728132903" y2="-5.0" style=""></line><line x1="73.09521016437503" y1="0" x2="73.09521016437503" y2="-5.0" style=""></line><line x1="126.25272260061718" y1="0" x2="126.25272260061718" y2="-5.0" style=""></line><line x1="179.4102350368593" y1="0" x2="179.4102350368593" y2="-5.0" style=""></line><line x1="232.56774747310143" y1="0" x2="232.56774747310143" y2="-5.0" style=""></line></g><g><g transform="translate(19.937697728132903,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(73.09521016437503,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(126.25272260061718,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(179.4102350368593,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.56774747310143,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1c2c348d321a4372b23bf176b4d48c76"><clipPath id="t4a1c8199dc984a4aa0e6b599d21e0229"><rect x="310.0" y="40.0" width="270.0" height="180.0"></rect></clipPath><g clip-path="url(#t4a1c8199dc984a4aa0e6b599d21e0229)"><g class="toytree-mark-Toytree" id="t4c102c53b1fa45d4ac0d4ea331592e9f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 499.4 177.8 L 499.4 201.7 L 552.6 201.7" id="4,0" style=""></path><path d="M 499.4 177.8 L 499.4 153.9 L 552.6 153.9" id="4,1" style=""></path><path d="M 446.3 82.2 L 446.3 106.1 L 552.6 106.1" id="5,2" style=""></path><path d="M 446.3 82.2 L 446.3 58.3 L 552.6 58.3" id="5,3" style=""></path><path d="M 339.9 130.0 L 339.9 177.8 L 499.4 177.8" id="6,4" style=""></path><path d="M 339.9 130.0 L 339.9 82.2 L 446.3 82.2" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.568,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.568,153.894)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.568,106.106)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.568,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toyplot-mark-Text" id="t0dd8539020394bd0894a38ade1a618bf"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(499.4102350368593,177.78865467470115)"><text x="-20.340000000000003" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g class="toyplot-Datum" transform="translate(446.2527226006172,82.21134532529882)"><text x="-20.340000000000003" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g class="toyplot-Datum" transform="translate(339.93769772813295,129.99999999999997)"><text x="-20.340000000000003" y="-6.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">4.5</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-71.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Mean heights (labels)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tbc8a1ba75ad74dd19ac83c9c865cadf3";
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
        })(modules["toyplot.coordinates.Axis"],"ta2553eba7cf94d61ad827f6fb6514121",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.323374012416, "min": -4.296971680767999}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t5e9230efb0664cf1b8ef119469d0f613",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3279358218240001, "min": -4.375068298239999}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



The mean heights are 1.5 for `AB`, 2.5 for `CD`, and 4.5 for the root. The right-hand labels summarize the two inputs, but both panels retain the younger target's geometry. Mapping does not replace its node ages with the means. With differing topologies, conditional mean heights need not even define a consistent set of branch lengths; do not interpret the annotated copy as a newly fitted time tree. See [time-tree methods](make-ultrametric.md) for that separate task.

## MultiTree shortcuts

`trees.get_consensus_tree(min_freq=0.5)` calls the same inference routine. `trees.get_consensus_features(target, ...)` wraps feature mapping. Both interfaces use `conditional=False` by default and accept support-only mapping. Choose `conditional=True` explicitly when terminal-edge summaries should require matching local attachments.


```python
# Use the collection interface with explicit options.
wrapped = trees.get_consensus_tree(min_freq=0.5)

# Request distance summaries and choose the terminal sampling rule explicitly.
wrapped_features = trees.get_consensus_features(
    wrapped, edge_features=["dist"], conditional=False,
)
```

## Support-only mapping and portable summaries

A supplied topology can receive split support without generating other summaries. Inspect summary metadata before sending a mapped tree into another analysis. The [CLI collection workflow](cli-analysis.md#summarize-a-tree-collection) performs the same operations with `consensus --target` and writes metadata-preserving Newick.

`consensus --schema` lists target/feature dependencies and tree-dependent checks. Either source trees or the target may use stdin, but not both. See the workflow guide for atomic output and retaining separate input and summary files.


```python
# Map frequencies onto the first input topology without feature summaries.
supported = toytree.infer.consensus_features(first, trees)

# Support for the d,e split is three of five source trees.
print(supported.get_mrca_node("d", "e").support)

# Inspect the numeric summary interpretation and ownership.
print(summarized.feature_metadata["rate_mean"])
```

    0.6
    {'association': 'node', 'notes': {'source_feature': 'rate', 'statistic': 'mean'}}


<a id="validation-and-error-examples"></a>
## Validation

We developed regression tests and independent graph-based checks of split frequencies, branch-length aggregation, feature samples, and unchanged inputs. They include small trees, unary nodes, conflicting ties, rerooting, missing values, and invalid inputs. Recorded comparisons with ape 5.8.1 agree on topology and split support for the specified strict and majority examples; they do not validate branch summaries or every threshold convention. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/consensus/README.md) for reproducible checks and limitations.

## References

[PHYLIP: Consense](https://phylipweb.github.io/phylip/doc/consense.html) describes the goals and distinctions among consensus rules. [ape: consensus](https://search.r-project.org/CRAN/refmans/ape/html/consensus.html) documents the rooted and unrooted reference workflows used in our recorded comparison.
