<div class="nb-md-page-hook" aria-hidden="true"></div>

# MultiTree

The `toytree.MultiTree` class object is used to represent a collection of `ToyTree` objects and includes attributes and methods for describing this set or performing operations on it. Common examples of tree sets include bootstrap replicate samples or posterior distributions of sampled trees; common operations on sets of trees include *consensus tree inference*, computing discordance or distance statistics, and plotting tree grids or cloud trees.


```python
import toytree
```

## Generating MultiTrees

A MultiTree stores an ordered collection of ToyTree objects. Use `toytree.mtree()` to parse Newick or NEXUS from text, a file, or a URL, or to independently copy an ordered iterable of existing trees. Newick records end in semicolons; separating newlines are convenient but not required. Serialized inputs and existing ToyTree objects cannot be mixed in one input collection.

### From tree data
Below is an example multi-newick string representing multiple trees as newick strings separated by newlines. You can create a MultiTree from this input data, entered as a string or filepath, by passing it to the `toytree.mtree()` convenience parsing function. Each tree will be parsed individually and stored as a list of `ToyTree` objects contained within a returned `MultiTree` object.


```python
multinewick = """\
(((a:1,b:1):1,(d:1.5,e:1.5):0.5):1,c:3);
(((a:1,d:1):1,(b:1,e:1):1):1,c:3);
(((a:1.5,b:1.5):1,(d:1,e:1):1.5):1,c:3.5);
(((a:1.25,b:1.25):0.75,(d:1,e:1):1):1,c:3);
(((a:1,b:1):1,(d:1.5,e:1.5):0.5):1,c:3);
(((b:1,a:1):1,(d:1.5,e:1.5):0.5):2,c:4);
(((a:1.5,b:1.5):0.5,(d:1,e:1):1):1,c:3);
(((b:1.5,d:1.5):0.5,(a:1,e:1):1):1,c:3);
"""
```


```python
# create an mtree from a string, list of strings, url, or file.
mtree1 = toytree.mtree(multinewick)
mtree1
```




    <toytree.MultiTree ntrees=8>



### From a collection of trees
Similarly, you can create a `MultiTree` by providing a collection of `ToyTree` objects to the `toytree.mtree` function. Here we generate a list of 50 random coalescent trees and pass the list as input to create a new `MultiTree`.


```python
# generate 50 reproducible coalescent trees, each with 6 tips
coaltrees = [toytree.rtree.coalescent_tree(nsample=6, seed=i) for i in range(50)]
```


```python
# create a MultiTree from a list of ToyTrees
mtree2 = toytree.mtree(coaltrees)
mtree2
```




    <toytree.MultiTree ntrees=50>



### Shared trees or independent copies

`MultiTree(trees)` copies the outer list and shares its tree objects. Appending to the original list does not change the collection; editing a shared tree does. In contrast, `toytree.mtree(trees)` independently copies each supplied tree.

A deep `MultiTree.copy()` preserves repeated-reference relationships within its copy. If two entries refer to one tree, editing that tree affects both entries. Parsing the same tree twice with `toytree.mtree([tree, tree])` creates independent entries.


```python
source = toytree.tree("((a:1,b:1):1,c:2);")
shared = toytree.MultiTree([source])
independent = toytree.mtree([source])

shared[0] is source, independent[0] is source
```




    (True, False)



## Indexable and Iterable

Integer indexing and iteration return the stored trees. Slicing returns a new **list of references** to those trees: changing a member's data also changes that member in the collection. Use `mtree.copy()` for an independent collection, or `mtree[0].copy()` for one independent tree.

The public `.treelist` remains editable for adding, removing, or reordering members. Processing methods check that every member is a ToyTree.


```python
# get first tree
mtree1[0]
```




    <toytree.ToyTree at 0x7524be655be0>




```python
# get all trees
mtree1[:]
```




    [<toytree.ToyTree at 0x7524be655be0>,
     <toytree.ToyTree at 0x7524be657140>,
     <toytree.ToyTree at 0x7524be657410>,
     <toytree.ToyTree at 0x7524be6576e0>,
     <toytree.ToyTree at 0x7524be6579b0>,
     <toytree.ToyTree at 0x7524be657c80>,
     <toytree.ToyTree at 0x7524be657f50>,
     <toytree.ToyTree at 0x7524be678260>]




```python
# slice the first three trees
mtree1[:3]
```




    [<toytree.ToyTree at 0x7524be655be0>,
     <toytree.ToyTree at 0x7524be657140>,
     <toytree.ToyTree at 0x7524be657410>]




```python
# iterate over ToyTrees in a MultiTree
for tree in mtree1:
    print(tree)
```

    <toytree.ToyTree at 0x7524be655be0>
    <toytree.ToyTree at 0x7524be657140>
    <toytree.ToyTree at 0x7524be657410>
    <toytree.ToyTree at 0x7524be6576e0>
    <toytree.ToyTree at 0x7524be6579b0>
    <toytree.ToyTree at 0x7524be657c80>
    <toytree.ToyTree at 0x7524be657f50>
    <toytree.ToyTree at 0x7524be678260>



```python
# re-arrange trees in the treelist to send the first to be last
mtree1.treelist = mtree1.treelist[1:] + [mtree1.treelist[0]]
mtree1[:]
```




    [<toytree.ToyTree at 0x7524be657140>,
     <toytree.ToyTree at 0x7524be657410>,
     <toytree.ToyTree at 0x7524be6576e0>,
     <toytree.ToyTree at 0x7524be6579b0>,
     <toytree.ToyTree at 0x7524be657c80>,
     <toytree.ToyTree at 0x7524be657f50>,
     <toytree.ToyTree at 0x7524be678260>,
     <toytree.ToyTree at 0x7524be655be0>]



## Attributes and types of tree sets

Collections can contain unrelated trees, which is useful for grid drawings. Consensus inference requires identical, unique tip names; topology comparison returns false for differing valid tip sets.

`all_tree_tip_labels_same()` compares names and their multiplicities, ignoring order. `all_tree_topologies_same(include_root=False)` compares unrooted topologies; set `include_root=True` to distinguish root placement. Topology comparison and grouping require unique, nonempty tip names.

`all_tree_tips_aligned()` checks **tip heights only**, against zero. Its finite, nonnegative `atol` is measured in branch-length units; `rtol` has no effect against the zero reference. An empty direct `MultiTree([])` is allowed, but these predicates require at least one member.


```python
mtree1.ntrees
```




    8




```python
mtree1.all_tree_tip_labels_same()
```




    True




```python
mtree1.all_tree_topologies_same()
```




    False




```python
mtree1.all_tree_tips_aligned()
```




    True



## Consensus trees

A consensus tree summarizes compatible splits across the collection. The default `min_freq=0.0` considers compatible minority splits as well. Use `min_freq=0.5` for an inclusive half-frequency cutoff, or `min_freq=1.0` for splits present in every source tree. Tied conflicting splits collapse.

The returned ToyTree is unrooted, with split frequencies in `support` and edge-length summaries such as `dist_mean` and `dist_std`. See [consensus inference](infer-consensus.md) for feature mapping and the scientific interpretation of summaries.


```python
# get a consensus tree
ctree = mtree1.get_consensus_tree()

# plot the unrooted tree showing 'support' values
c, a, m = ctree.draw(layout="unr", height=350)
ctree.annotate.add_edge_labels(a, "support", color="grey");
```


<div class="toyplot" id="tef21cae799b84f46b76dbbef6645254f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="314.0px" height="350.0px" viewBox="0 0 314.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfc76731288ed4bf2bff5d2204cd167a7"><g class="toyplot-coordinates-Cartesian" id="t8a58d42ff3cc4c46a8216c3faf5dd6d7"><clipPath id="t9a7d83b58d2647f3ad4941d1b7795831"><rect x="35.0" y="35.0" width="244.0" height="280.0"></rect></clipPath><g clip-path="url(#t9a7d83b58d2647f3ad4941d1b7795831)"><g class="toytree-mark-Toytree" id="tb2c6482855374bd2bf77a668bbcc61de"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.0 138.6 L 241.5 164.0" id="5,0" style=""></path><path d="M 199.0 138.6 L 238.5 107.5" id="5,1" style=""></path><path d="M 127.7 117.2 L 127.2 72.7" id="6,2" style=""></path><path d="M 127.7 117.2 L 72.7 113.1" id="6,3" style=""></path><path d="M 158.5 135.2 L 85.0 277.9" id="7,4" style=""></path><path d="M 158.5 135.2 L 199.0 138.6" id="7,5" style=""></path><path d="M 158.5 135.2 L 127.7 117.2" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(241.463,163.964)rotate(24.4322)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(238.514,107.482)rotate(-24.4123)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(127.192,72.7046)rotate(69.0544)"><text x="-21.672" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(72.6629,113.132)rotate(18.6055)"><text x="-21.672" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(85.0089,277.928)rotate(-68.5337)"><text x="-21.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g><g class="toyplot-mark-Text" id="t7300b5f8c8184ec6a5e9f51043254ba6"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(178.78096357640433,136.91538479317956)"><text x="-11.676" y="3.066" style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g><g class="toyplot-Datum" transform="translate(143.1268216007924,126.17806803198243)"><text x="-11.676" y="3.066" style="fill:rgb(50.2%,50.2%,50.2%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.75</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Unique trees
Given a set of trees it is useful to be able to pull out just the unique topologies from the set. The function `get_unique_topologies()` returns a list of `(tree, int)` tuples from a `MultiTree` with each unique topology paired with its number of occurrences in the set. Note, this condenses all trees with the same topology into a single representative, using the first occurrence as the returned tree, thus branch length variation is not retained.

Representatives are references to the first stored tree in each group, not copies. Counts sort from most to least frequent, with first-occurrence order breaking ties. Use `representative.copy()` before editing it independently. `include_root=True` distinguishes root placements. Empty collections return an empty list.


```python
# get (tree, count) for each unique topology in the MultiTree
mtree1.get_unique_topologies()
```




    [(<toytree.ToyTree at 0x7524be657410>, 6),
     (<toytree.ToyTree at 0x7524be657140>, 1),
     (<toytree.ToyTree at 0x7524be678260>, 1)]



## Drawing with MultiTrees

### Grid tree drawings
See [MultiTree.draw()](drawing-tree-grids.md) for a detailed description of MultiTree grid drawings.

The `MultiTree.draw()` method returns a drawing with multiple trees displayed on a grid. The `shape` and `idxs` arguments can be used to designate the grid layout and select which trees to show. All standard tree drawing style arguments are accepted. The `fixed_order` argument is often useful in this context to fix the order of tips to emphasize discordance among trees in a set.

`idxs` accepts integer indices, including negatives and repeats, in the requested order. The complete selection is checked before truncation to the number of grid cells. `idxs=[]` produces a blank grid; it does not mean "all trees".


```python
# draw a 2x4 grid of trees 8 trees from a collection
mtree1.draw(
    ts="o", shape=(2, 4), width=600, height=300, fixed_order=["c", "b", "e", "a", "d"]
);
```


<div class="toyplot" id="tc114a70361ef4873957bccfea7762a8b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="300.0px" viewBox="0 0 600.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t12dbe755a1a148fc8f337b21684f25ca"><g class="toyplot-coordinates-Cartesian" id="tf06cfb3ad9344d6b82a220b722867bb3"><clipPath id="t01b71a7bf4bd4e90970caed002b079bc"><rect x="20.0" y="30.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t01b71a7bf4bd4e90970caed002b079bc)"><g class="toytree-mark-Toytree" id="t2d05cc36cb6c44a1bc85736054b99434"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 81.5 55.7 L 104.6 65.5" id="5,0" style=""></path><path d="M 81.5 55.7 L 104.6 46.0" id="5,1" style=""></path><path d="M 81.5 94.8 L 104.6 104.5" id="6,2" style=""></path><path d="M 81.5 94.8 L 104.6 85.0" id="6,3" style=""></path><path d="M 35.4 99.6 L 104.6 124.0" id="8,4" style=""></path><path d="M 58.5 75.2 L 81.5 55.7" id="7,5" style=""></path><path d="M 58.5 75.2 L 81.5 94.8" id="7,6" style=""></path><path d="M 35.4 99.6 L 58.5 75.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 104.6 65.5 L 104.6 65.5"></path><path d="M 104.6 46.0 L 104.6 46.0"></path><path d="M 104.6 104.5 L 104.6 104.5"></path><path d="M 104.6 85.0 L 104.6 85.0"></path><path d="M 104.6 124.0 L 104.6 124.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(81.5441,55.7408)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(81.5441,94.7531)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(58.495,75.2469)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(35.4459,99.6296)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(104.593,65.4938)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(104.593,45.9877)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(104.593,104.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(104.593,85)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(104.593,124.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb9a010fc3194424c98b42f5439e57a41"><clipPath id="t7c0357205e4249e0b2bcaa02ce03a124"><rect x="170.0" y="30.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t7c0357205e4249e0b2bcaa02ce03a124)"><g class="toytree-mark-Toytree" id="t31eaed2556b648a1b0919a356a1f5180"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 225.0 85.0 L 254.6 65.5" id="5,0" style=""></path><path d="M 225.0 85.0 L 254.6 104.5" id="5,1" style=""></path><path d="M 234.8 65.5 L 254.6 46.0" id="6,2" style=""></path><path d="M 234.8 65.5 L 254.6 85.0" id="6,3" style=""></path><path d="M 185.4 99.6 L 254.6 124.0" id="8,4" style=""></path><path d="M 205.2 75.2 L 225.0 85.0" id="7,5" style=""></path><path d="M 205.2 75.2 L 234.8 65.5" id="7,6" style=""></path><path d="M 185.4 99.6 L 205.2 75.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 254.6 65.5 L 254.6 65.5"></path><path d="M 254.6 104.5 L 254.6 104.5"></path><path d="M 254.6 46.0 L 254.6 46.0"></path><path d="M 254.6 85.0 L 254.6 85.0"></path><path d="M 254.6 124.0 L 254.6 124.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(224.959,85)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(234.837,65.4938)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(205.202,75.2469)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(185.446,99.6296)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(254.593,65.4938)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(254.593,104.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(254.593,45.9877)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(254.593,85)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(254.593,124.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfafd1b7bf46149aaa7969cc2b0854332"><clipPath id="t96ecf21e46624c728fc663c584bb812c"><rect x="320.0" y="30.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t96ecf21e46624c728fc663c584bb812c)"><g class="toytree-mark-Toytree" id="t39ed4ea9b8e74ddbada89c3128da86d8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 375.8 85.0 L 404.6 65.5" id="5,0" style=""></path><path d="M 375.8 85.0 L 404.6 104.5" id="5,1" style=""></path><path d="M 381.5 65.5 L 404.6 46.0" id="6,2" style=""></path><path d="M 381.5 65.5 L 404.6 85.0" id="6,3" style=""></path><path d="M 335.4 99.6 L 404.6 124.0" id="8,4" style=""></path><path d="M 358.5 75.2 L 375.8 85.0" id="7,5" style=""></path><path d="M 358.5 75.2 L 381.5 65.5" id="7,6" style=""></path><path d="M 335.4 99.6 L 358.5 75.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 404.6 65.5 L 404.6 65.5"></path><path d="M 404.6 104.5 L 404.6 104.5"></path><path d="M 404.6 46.0 L 404.6 46.0"></path><path d="M 404.6 85.0 L 404.6 85.0"></path><path d="M 404.6 124.0 L 404.6 124.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(375.782,85)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(381.544,65.4938)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(358.495,75.2469)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(335.446,99.6296)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(404.593,65.4938)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(404.593,104.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(404.593,45.9877)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(404.593,85)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(404.593,124.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf8a251609ebd4f2ea2f0cb67a847fcbc"><clipPath id="t8f08ae2ba1234604a983a45a39a0c01c"><rect x="470.0" y="30.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t8f08ae2ba1234604a983a45a39a0c01c)"><g class="toytree-mark-Toytree" id="t75b848af555c42958969dba7d1d77784"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 531.5 85.0 L 554.6 65.5" id="5,0" style=""></path><path d="M 531.5 85.0 L 554.6 104.5" id="5,1" style=""></path><path d="M 520.0 65.5 L 554.6 46.0" id="6,2" style=""></path><path d="M 520.0 65.5 L 554.6 85.0" id="6,3" style=""></path><path d="M 485.4 99.6 L 554.6 124.0" id="8,4" style=""></path><path d="M 508.5 75.2 L 531.5 85.0" id="7,5" style=""></path><path d="M 508.5 75.2 L 520.0 65.5" id="7,6" style=""></path><path d="M 485.4 99.6 L 508.5 75.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 554.6 65.5 L 554.6 65.5"></path><path d="M 554.6 104.5 L 554.6 104.5"></path><path d="M 554.6 46.0 L 554.6 46.0"></path><path d="M 554.6 85.0 L 554.6 85.0"></path><path d="M 554.6 124.0 L 554.6 124.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(531.544,85)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(520.02,65.4938)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(508.495,75.2469)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(485.446,99.6296)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(554.593,65.4938)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(554.593,104.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(554.593,45.9877)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(554.593,85)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(554.593,124.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t65cefbf765ac4a33b42e11d7d6bf6439"><clipPath id="t53eec857f4bd482dbe1cc65ae4bcb0e7"><rect x="20.0" y="160.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t53eec857f4bd482dbe1cc65ae4bcb0e7)"><g class="toytree-mark-Toytree" id="t398fe243d2a649cc9bda51e54c2b13bb"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 87.3 215.0 L 104.6 234.5" id="5,0" style=""></path><path d="M 87.3 215.0 L 104.6 195.5" id="5,1" style=""></path><path d="M 78.7 195.5 L 104.6 176.0" id="6,2" style=""></path><path d="M 78.7 195.5 L 104.6 215.0" id="6,3" style=""></path><path d="M 35.4 229.6 L 104.6 254.0" id="8,4" style=""></path><path d="M 70.0 205.2 L 87.3 215.0" id="7,5" style=""></path><path d="M 70.0 205.2 L 78.7 195.5" id="7,6" style=""></path><path d="M 35.4 229.6 L 70.0 205.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 104.6 234.5 L 104.6 234.5"></path><path d="M 104.6 195.5 L 104.6 195.5"></path><path d="M 104.6 176.0 L 104.6 176.0"></path><path d="M 104.6 215.0 L 104.6 215.0"></path><path d="M 104.6 254.0 L 104.6 254.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(87.3063,215)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(78.6629,195.494)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(70.0195,205.247)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(35.4459,229.63)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(104.593,234.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(104.593,195.494)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(104.593,175.988)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(104.593,215)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(104.593,254.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfb5d32e139d04384ab2970f08d7a1819"><clipPath id="t3404693e97454b6d81785ada607f05cb"><rect x="170.0" y="160.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t3404693e97454b6d81785ada607f05cb)"><g class="toytree-mark-Toytree" id="t7e36086b85274f309a21ee3e086d7931"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 220.0 215.0 L 254.6 195.5" id="5,0" style=""></path><path d="M 220.0 215.0 L 254.6 234.5" id="5,1" style=""></path><path d="M 231.5 195.5 L 254.6 176.0" id="6,2" style=""></path><path d="M 231.5 195.5 L 254.6 215.0" id="6,3" style=""></path><path d="M 185.4 229.6 L 254.6 254.0" id="8,4" style=""></path><path d="M 208.5 205.2 L 220.0 215.0" id="7,5" style=""></path><path d="M 208.5 205.2 L 231.5 195.5" id="7,6" style=""></path><path d="M 185.4 229.6 L 208.5 205.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 254.6 195.5 L 254.6 195.5"></path><path d="M 254.6 234.5 L 254.6 234.5"></path><path d="M 254.6 176.0 L 254.6 176.0"></path><path d="M 254.6 215.0 L 254.6 215.0"></path><path d="M 254.6 254.0 L 254.6 254.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(220.02,215)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(231.544,195.494)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(208.495,205.247)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(185.446,229.63)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(254.593,195.494)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(254.593,234.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(254.593,175.988)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(254.593,215)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(254.593,254.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7e6eb6e5ccff45d4868d435b7ff0edb5"><clipPath id="t0e33b6e3e23d42738f9c63579571d79a"><rect x="320.0" y="160.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#t0e33b6e3e23d42738f9c63579571d79a)"><g class="toytree-mark-Toytree" id="t18f76a14ff7c48ff93b46b6f4dc92356"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 370.0 205.2 L 404.6 234.5" id="5,0" style=""></path><path d="M 370.0 205.2 L 404.6 176.0" id="5,1" style=""></path><path d="M 381.5 205.2 L 404.6 195.5" id="6,2" style=""></path><path d="M 381.5 205.2 L 404.6 215.0" id="6,3" style=""></path><path d="M 335.4 229.6 L 404.6 254.0" id="8,4" style=""></path><path d="M 358.5 205.2 L 370.0 205.2" id="7,5" style=""></path><path d="M 358.5 205.2 L 381.5 205.2" id="7,6" style=""></path><path d="M 335.4 229.6 L 358.5 205.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 404.6 234.5 L 404.6 234.5"></path><path d="M 404.6 176.0 L 404.6 176.0"></path><path d="M 404.6 195.5 L 404.6 195.5"></path><path d="M 404.6 215.0 L 404.6 215.0"></path><path d="M 404.6 254.0 L 404.6 254.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(370.02,205.247)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(381.544,205.247)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(358.495,205.247)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(335.446,229.63)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(404.593,234.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(404.593,175.988)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(404.593,195.494)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(404.593,215)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(404.593,254.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t170b388a76fc49abbcc15318017aeeba"><clipPath id="taf620a1d5ab545eea79969d8dd0665ca"><rect x="470.0" y="160.0" width="110.0" height="110.0"></rect></clipPath><g clip-path="url(#taf620a1d5ab545eea79969d8dd0665ca)"><g class="toytree-mark-Toytree" id="t57b8fcdc487144b8b61cd606685f193a"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 531.5 215.0 L 554.6 195.5" id="5,0" style=""></path><path d="M 531.5 215.0 L 554.6 234.5" id="5,1" style=""></path><path d="M 520.0 195.5 L 554.6 176.0" id="6,2" style=""></path><path d="M 520.0 195.5 L 554.6 215.0" id="6,3" style=""></path><path d="M 485.4 229.6 L 554.6 254.0" id="8,4" style=""></path><path d="M 508.5 205.2 L 531.5 215.0" id="7,5" style=""></path><path d="M 508.5 205.2 L 520.0 195.5" id="7,6" style=""></path><path d="M 485.4 229.6 L 508.5 205.2" id="8,7" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 554.6 195.5 L 554.6 195.5"></path><path d="M 554.6 234.5 L 554.6 234.5"></path><path d="M 554.6 176.0 L 554.6 176.0"></path><path d="M 554.6 215.0 L 554.6 215.0"></path><path d="M 554.6 254.0 L 554.6 254.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(531.544,215)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(520.02,195.494)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(508.495,205.247)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(485.446,229.63)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(554.593,195.494)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(554.593,234.506)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(554.593,175.988)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(554.593,215)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(554.593,254.012)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Cloud tree drawings
See [MultiTree.draw_cloud_tree()](drawing-cloud-trees.md) for a detailed description of MultiTree cloud tree drawings.

It is sometimes even more informative to plot a number of trees on top of each other to visualize their discordance. These are sometimes called “densitree” plots, or here, “cloud tree plots”.

Cloud drawing uses the same index rules but requires at least one selected tree. Per-tree options follow the selected render order, including repeated selections.


```python
# draw a cloud tree
mtree1.draw_cloud_tree(
    scale_bar=True,
    edge_style={
        "stroke-opacity": 0.1,
        "stroke-width": 3,
    },
);
```


<div class="toyplot" id="tea4c4a4be0764210886746fbbb432fe6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t913db0d08442412a8feb21ae5c832378"><g class="toyplot-coordinates-Cartesian" id="ta485ce8f2b314c16a7cbf0795062419a"><clipPath id="t15ebfd4387984075af76ca6181766af8"><rect x="50.0" y="59.34476420858974" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t15ebfd4387984075af76ca6181766af8)"></g><g class="toyplot-coordinates-Axis" id="tf8d398fced654538afa1031a220b12c8" transform="translate(50.0,234.34476420858974)"><line x1="1.482169837163175" y1="0" x2="178.58561019266625" y2="0" style=""></line><g><line x1="1.482169837163175" y1="0" x2="1.482169837163175" y2="-5.0" style=""></line><line x1="45.758029926038944" y1="0" x2="45.758029926038944" y2="-5.0" style=""></line><line x1="90.0338900149147" y1="0" x2="90.0338900149147" y2="-5.0" style=""></line><line x1="134.30975010379046" y1="0" x2="134.30975010379046" y2="-5.0" style=""></line><line x1="178.58561019266625" y1="0" x2="178.58561019266625" y2="-5.0" style=""></line></g><g><g transform="translate(1.482169837163175,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(45.758029926038944,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(90.0338900149147,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(134.30975010379046,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(178.58561019266625,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tdecabb5591f04281803f21b6c986ed08"><clipPath id="t228bd0ccea19422cb5f976390bf6c366"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t228bd0ccea19422cb5f976390bf6c366)"><g class="toytree-mark-Toytree" id="t6aaf896dd4134e669c0d7a5caf9fd542"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 184.3 177.7 L 228.6 217.8" id="5,0" style=""></path><path d="M 184.3 177.7 L 228.6 137.5" id="5,1" style=""></path><path d="M 184.3 137.5 L 228.6 177.7" id="6,2" style=""></path><path d="M 184.3 137.5 L 228.6 97.3" id="6,3" style=""></path><path d="M 95.8 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 184.3 177.7" id="7,5" style=""></path><path d="M 140.0 157.6 L 184.3 137.5" id="7,6" style=""></path><path d="M 95.8 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(228.586,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(228.586,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(228.586,177.672)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(228.586,97.3276)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(228.586,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g><g class="toytree-mark-Toytree" id="t8a9b2651e17f4076b489bb506156fcc3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 162.2 197.8 L 228.6 217.8" id="5,0" style=""></path><path d="M 162.2 197.8 L 228.6 177.7" id="5,1" style=""></path><path d="M 184.3 117.4 L 228.6 137.5" id="6,2" style=""></path><path d="M 184.3 117.4 L 228.6 97.3" id="6,3" style=""></path><path d="M 73.6 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 117.9 157.6 L 162.2 197.8" id="7,5" style=""></path><path d="M 117.9 157.6 L 184.3 117.4" id="7,6" style=""></path><path d="M 73.6 137.5 L 117.9 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-Toytree" id="t09d7eb106a624f07855155b3c32350bc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 173.2 197.8 L 228.6 217.8" id="5,0" style=""></path><path d="M 173.2 197.8 L 228.6 177.7" id="5,1" style=""></path><path d="M 184.3 117.4 L 228.6 137.5" id="6,2" style=""></path><path d="M 184.3 117.4 L 228.6 97.3" id="6,3" style=""></path><path d="M 95.8 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 173.2 197.8" id="7,5" style=""></path><path d="M 140.0 157.6 L 184.3 117.4" id="7,6" style=""></path><path d="M 95.8 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-Toytree" id="te03c5b655f5542beb5b4825f9ff1ba32"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 184.3 197.8 L 228.6 217.8" id="5,0" style=""></path><path d="M 184.3 197.8 L 228.6 177.7" id="5,1" style=""></path><path d="M 162.2 117.4 L 228.6 137.5" id="6,2" style=""></path><path d="M 162.2 117.4 L 228.6 97.3" id="6,3" style=""></path><path d="M 95.8 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 184.3 197.8" id="7,5" style=""></path><path d="M 140.0 157.6 L 162.2 117.4" id="7,6" style=""></path><path d="M 95.8 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-Toytree" id="t66c77180484746b19d7b70e8cf1593d3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 184.3 197.8 L 228.6 177.7" id="5,0" style=""></path><path d="M 184.3 197.8 L 228.6 217.8" id="5,1" style=""></path><path d="M 162.2 117.4 L 228.6 137.5" id="6,2" style=""></path><path d="M 162.2 117.4 L 228.6 97.3" id="6,3" style=""></path><path d="M 51.5 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 184.3 197.8" id="7,5" style=""></path><path d="M 140.0 157.6 L 162.2 117.4" id="7,6" style=""></path><path d="M 51.5 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-Toytree" id="t4abda88cc4504c8ebbffddde509f77c4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 162.2 197.8 L 228.6 217.8" id="5,0" style=""></path><path d="M 162.2 197.8 L 228.6 177.7" id="5,1" style=""></path><path d="M 184.3 117.4 L 228.6 137.5" id="6,2" style=""></path><path d="M 184.3 117.4 L 228.6 97.3" id="6,3" style=""></path><path d="M 95.8 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 162.2 197.8" id="7,5" style=""></path><path d="M 140.0 157.6 L 184.3 117.4" id="7,6" style=""></path><path d="M 95.8 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-Toytree" id="t2616ed9b67264c108bf13baa4637bb8d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 162.2 157.6 L 228.6 177.7" id="5,0" style=""></path><path d="M 162.2 157.6 L 228.6 137.5" id="5,1" style=""></path><path d="M 184.3 157.6 L 228.6 217.8" id="6,2" style=""></path><path d="M 184.3 157.6 L 228.6 97.3" id="6,3" style=""></path><path d="M 95.8 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 162.2 157.6" id="7,5" style=""></path><path d="M 140.0 157.6 L 184.3 157.6" id="7,6" style=""></path><path d="M 95.8 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-Toytree" id="tf42dd847217d452ebcec77f964ba0930"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:0.1;stroke-linecap:round;stroke-linejoin:round;stroke-width:3;fill:none"><path d="M 184.3 197.8 L 228.6 217.8" id="5,0" style=""></path><path d="M 184.3 197.8 L 228.6 177.7" id="5,1" style=""></path><path d="M 162.2 117.4 L 228.6 137.5" id="6,2" style=""></path><path d="M 162.2 117.4 L 228.6 97.3" id="6,3" style=""></path><path d="M 95.8 137.5 L 228.6 57.2" id="8,4" style=""></path><path d="M 140.0 157.6 L 184.3 197.8" id="7,5" style=""></path><path d="M 140.0 157.6 L 162.2 117.4" id="7,6" style=""></path><path d="M 95.8 137.5 L 140.0 157.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t913db0d08442412a8feb21ae5c832378";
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
        })(modules["toyplot.coordinates.Axis"],"tf8d398fced654538afa1031a220b12c8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4836583584000005, "min": -4.0334758}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Atomic collection edits

`root()` and `unroot()` return independent collections by default. With `inplace=True`, every result is prepared before any original member changes. A failure on any member leaves all original trees and the inferred drawing-order cache unchanged. Successful edits retain the MultiTree and member ToyTree identities, but replace Nodes: refresh any previously held Node references.

Names, regular expressions, and indices resolve separately against each original tree. Indices are local positions, not biological correspondences across different topologies. A Node object can be used only when it belongs to every distinct member; use names for ordinary multi-tree collections. Repeated references to one tree are edited once.

Empty collection edits are no-ops after argument validation. Rooting follows the single-tree rules for branch lengths, stems, and registered edge features; it does not recompute scientific annotations. See [rooting](rooting.md) for those semantics.


```python
# Keep the original collection and root an independent copy.
rooted = mtree1.root("c")

# Commit a validated edit to all members of that copy.
unrooted = rooted.unroot(inplace=True)
unrooted is rooted
```




    True



An unmatched selection raises before publication. Here the second tree lacks `c`, so neither member changes:


```python
collection = toytree.mtree(["((a,b),c);", "((a,b),d);"])
before = collection.write()

try:
    collection.root("c", inplace=True)
except (ValueError, toytree.ToytreeError) as error:
    print(error)

collection.write() == before
```

    No Node names match query: {'c'}





    True



## Validation

Regression tests check copy/reference ownership, failures on later members and during final preparation, tip-only alignment, topology identities, drawing selections, and metadata-preserving Newick/NEXUS cycles. The [collection validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/multitree/README.md) describes the scope and reproduction commands.
