<div class="nb-md-page-hook" aria-hidden="true"></div>

# Rooting and branch data

Rerooting changes which node is the child endpoint of a branch. This matters because ToyTree stores branch data on that child node: a support value or branch-specific color must follow its branch when the direction changes. A genuine node feature, such as a node name, instead stays with that node.

The distinction is important when preparing rooted figures from trees carrying support values, as emphasized by [Czech, Huerta-Cepas, and Stamatakis (2017)](#references). Start with [outgroup rooting](mod-rooting-outgroup.md) if you only need to choose a root.

## Support values

`dist` and `support` are treated as branch features automatically. Assign two illustrative support values, then root on one of their splits.


```python
import toytree
```


```python
# Internal names make the two supported splits easy to select.
tree = toytree.tree("((a:1,b:1)AB:2,(c:1,d:1)CD:2,out:3);")
tree = tree.set_node_data("support", {"AB": 90, "CD": 75})
rooted = tree.root("a", "b")

# Show support on the plotted branches rather than as node labels.
canvas, axes, mark = rooted.draw(width=560)
rooted.annotate.add_edge_labels(axes, labels="support", yshift=-8);
```


<div class="toyplot" id="t9ffb1836446d4293b4cb7acbbcc10a16" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="275.0px" viewBox="0 0 560.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7bce6950a9fd4cecb275e481f31febdd"><g class="toyplot-coordinates-Cartesian" id="t72a33a59897d4859a30a708383baada8"><clipPath id="t97c59d3629c94088ba19cce1f63c3823"><rect x="35.0" y="35.0" width="490.0" height="205.0"></rect></clipPath><g clip-path="url(#t97c59d3629c94088ba19cce1f63c3823)"><g class="toytree-mark-Toytree" id="t112bd327001b45428ba35694b419bb42"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 157.9 197.8 L 157.9 217.8 L 264.7 217.8" id="5,0" style=""></path><path d="M 157.9 197.8 L 157.9 177.7 L 264.7 177.7" id="5,1" style=""></path><path d="M 371.6 117.4 L 371.6 137.5 L 478.5 137.5" id="6,2" style=""></path><path d="M 371.6 117.4 L 371.6 97.3 L 478.5 97.3" id="6,3" style=""></path><path d="M 157.9 87.3 L 157.9 57.2 L 478.5 57.2" id="7,4" style=""></path><path d="M 51.0 142.5 L 51.0 197.8 L 157.9 197.8" id="8,5" style=""></path><path d="M 157.9 87.3 L 157.9 117.4 L 371.6 117.4" id="7,6" style=""></path><path d="M 51.0 142.5 L 51.0 87.3 L 157.9 87.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(264.732,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(264.732,177.672)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(478.469,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(478.469,97.3276)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(478.469,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out</text></g></g></g><g class="toyplot-mark-Text" id="t6a44f9bee40b43ecb2277245aac8acd3"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(104.42946954054906,197.75857315644234)"><text x="-6.672000000000001" y="-4.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">90</text></g><g class="toyplot-Datum" transform="translate(264.73194902820853,117.41380894785256)"><text x="-6.672000000000001" y="-4.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">75</text></g><g class="toyplot-Datum" transform="translate(104.42946954054906,87.28452236963139)"><text x="-6.672000000000001" y="-4.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">90</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The split separating `a, b` has support 90 both before and after rooting. At the new root it is represented by two basal branches, so a drawing can display 90 twice. These are two portions of one underlying unrooted split, not two independent support estimates.

For a figure, you can show the basal support only once while retaining both stored values.


```python
# Hide one of the duplicated basal labels, without changing stored support.
hidden = rooted.treenode.children[1]
show = [not n.is_leaf() and n is not hidden for n in rooted]
canvas, axes, mark = rooted.draw(width=560)
rooted.annotate.add_edge_labels(
    axes, labels="support", mask=show, yshift=-8,
);
```


<div class="toyplot" id="t9fa54dbae1df47708386446a2e64bf4a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="275.0px" viewBox="0 0 560.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8ec0998a4ea54732a6abc6f30af50d52"><g class="toyplot-coordinates-Cartesian" id="t0c54dda2b609421f85a9eeeda71198c5"><clipPath id="t2a2e95d52cc9415798d6bcc932911939"><rect x="35.0" y="35.0" width="490.0" height="205.0"></rect></clipPath><g clip-path="url(#t2a2e95d52cc9415798d6bcc932911939)"><g class="toytree-mark-Toytree" id="t6c9fa04bd71c4460be1e3a6b0b238c82"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 157.9 197.8 L 157.9 217.8 L 264.7 217.8" id="5,0" style=""></path><path d="M 157.9 197.8 L 157.9 177.7 L 264.7 177.7" id="5,1" style=""></path><path d="M 371.6 117.4 L 371.6 137.5 L 478.5 137.5" id="6,2" style=""></path><path d="M 371.6 117.4 L 371.6 97.3 L 478.5 97.3" id="6,3" style=""></path><path d="M 157.9 87.3 L 157.9 57.2 L 478.5 57.2" id="7,4" style=""></path><path d="M 51.0 142.5 L 51.0 197.8 L 157.9 197.8" id="8,5" style=""></path><path d="M 157.9 87.3 L 157.9 117.4 L 371.6 117.4" id="7,6" style=""></path><path d="M 51.0 142.5 L 51.0 87.3 L 157.9 87.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(264.732,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(264.732,177.672)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(478.469,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(478.469,97.3276)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(478.469,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out</text></g></g></g><g class="toyplot-mark-Text" id="t94f5d24bdcd9465aaceb58ad39efe719"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(104.42946954054906,197.75857315644234)"><text x="-6.672000000000001" y="-4.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">90</text></g><g class="toyplot-Datum" transform="translate(264.73194902820853,117.41380894785256)"><text x="-6.672000000000001" y="-4.934" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">75</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The figure now labels each supported unrooted split once. [Edge labels](anno-add-edge-labels.md) and [edge markers](anno-add-edge-markers.md) provide further styling options.

## Custom branch features

Tell ToyTree when a custom feature belongs to a branch using `edge_features`. Here a color identifies each of the same two supported splits.


```python
# Attach colors to the branches represented by the named child nodes.
colored = tree.set_node_data(
    "branch_color", {"AB": "#2166ac", "CD": "#b2182b"},
    default="#262626",
)

# Move the root while keeping the colors attached to their splits.
colored = colored.root("c", edge_features=["branch_color"])
colored.draw(
    edge_colors=colored.get_node_data("branch_color", missing="#262626"),
    edge_widths=3,
);
```


<div class="toyplot" id="t3aab332eb1004ad3b387eddb22ed451f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t88e0e2c362f44d95be5044214e638310"><g class="toyplot-coordinates-Cartesian" id="t3470bf76023c401f93336fd9a537412f"><clipPath id="tffa0ba78c8af46698e9f17d9f7e87876"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tffa0ba78c8af46698e9f17d9f7e87876)"><g class="toytree-mark-Toytree" id="tff4933b27c1849fdb86865273cf5a425"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.5 175.1 L 51.5 217.8 L 66.7 217.8" id="8,0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 66.7 132.5 L 66.7 177.7 L 97.0 177.7" id="7,1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 188.1 117.4 L 188.1 137.5 L 218.4 137.5" id="5,2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 188.1 117.4 L 188.1 97.3 L 218.4 97.3" id="5,3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 127.4 87.3 L 127.4 57.2 L 218.4 57.2" id="6,4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 127.4 87.3 L 127.4 117.4 L 188.1 117.4" id="6,5" style="stroke:rgb(12.9%,40.0%,67.5%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 66.7 132.5 L 66.7 87.3 L 127.4 87.3" id="7,6" style="stroke:rgb(69.8%,9.4%,16.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 51.5 175.1 L 51.5 132.5 L 66.7 132.5" id="8,7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(66.6712,217.804)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(97.0251,177.652)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(218.441,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(218.441,97.3482)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(218.441,57.1963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Blue still identifies the `a, b` split and red the `c, d` split, even though some parent–child directions have reversed. The feature is registered on the returned tree for subsequent rooting and unrooting operations. You can also register it beforehand with `tree.edge_features.add("branch_color")`.

Only declare genuinely branch-associated features this way. A node name or other node-specific measurement should not be moved just because its incident branch changes direction.

## Names, indices, and the old root

Node indices are recalculated after rooting, and the old degree-two root is removed during unrooting. Identify a clade by its tip names, or an unrooted split by its two tip sets, when comparing trees with different roots. Do not assume an old integer index still denotes the same branch.

Rooting preserves the unrooted metric, but it does not preserve every possible interpretation of metadata. Arbitrary attributes on a removed root node may be lost. When the two basal portions have conflicting branch annotations, there is no general way to combine them automatically; reconcile those values before unrooting. Record the original root split and position separately if you will need to restore them exactly.

## Preserve annotations through CLI pipelines

The nested `root` commands automatically preserve supported feature values,
types, and scientific metadata. Registered edge annotations follow their
splits; `--edge-features` declares additional branch annotations when needed.

```bash
toytree root outgroup -i TREE.nwk -n c --edge-features branch_color \
  | toytree draw --edge-colors branch_color -o ROOTED.svg
```

There are no metadata-export switches on `root`. Use a downstream
`toytree io -m` command for extended NHX, or `toytree io -x` for plain
Newick retaining support and branch lengths. Add `-s` to remove support,
`-l` to omit branch lengths, or both for topology only. Nested containers and some strings need
metadata-preserving output and cannot be faithfully represented as ordinary
Newick. Attributes of a removed root node still follow the structural
limitations described above.

## Validation

Tests track custom branch features by named tip splits through repeated root/unroot operations and compare named tip-to-tip distances. They also check copy behavior and invalid placements before mutation. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rooting).

## References

- Czech, L., Huerta-Cepas, J., and Stamatakis, A. (2017). [A critical review on the use of support values in tree viewers and bioinformatics toolkits](https://doi.org/10.1093/molbev/msx055). *Molecular Biology and Evolution*, 34, 1535–1542.
