<div class="nb-md-page-hook" aria-hidden="true"></div>

# Drawing basics

`ToyTree.draw()` creates a tree figure with a single call. Start with the default drawing, then add arguments to change the parts you want. This page introduces the basic workflow; [Drawing options](drawing-options.md) explains every argument. The [annotation subpackage](annotate-intro.md) provides another way to style a drawing after it has been created, including labels, markers, data layers, and axes.

## First drawing

Create a small tree and draw it. In a Jupyter notebook, the figure appears automatically. A trailing semicolon suppresses the printed return value without hiding the figure.


```python
import toytree

```


```python
# Create an example tree and draw it with the default settings.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=6, seed=123, crown_age=1.0,
)
tree.draw();

```


<div class="toyplot" id="t6cd82516a8714952843f4f3922cecd11" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6823ad8e9bb14f5388bd1a3f91966c10"><g class="toyplot-coordinates-Cartesian" id="t9ec84c8b6bf0416495e76f15ea17d0dd"><clipPath id="ta6fa3d59389047d883245ba21f8576b9"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#ta6fa3d59389047d883245ba21f8576b9)"><g class="toytree-mark-Toytree" id="t4b5e5270964c44089688db1524af93e9"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 203.2 201.8 L 203.2 217.8 L 224.7 217.8" id="6,0" style=""></path><path d="M 203.2 201.8 L 203.2 185.7 L 224.7 185.7" id="6,1" style=""></path><path d="M 126.7 177.7 L 126.7 153.6 L 224.7 153.6" id="7,2" style=""></path><path d="M 218.7 105.4 L 218.7 121.4 L 224.7 121.4" id="8,3" style=""></path><path d="M 218.7 105.4 L 218.7 89.3 L 224.7 89.3" id="8,4" style=""></path><path d="M 198.7 81.3 L 198.7 57.2 L 224.7 57.2" id="9,5" style=""></path><path d="M 126.7 177.7 L 126.7 201.8 L 203.2 201.8" id="7,6" style=""></path><path d="M 51.0 129.5 L 51.0 177.7 L 126.7 177.7" id="10,7" style=""></path><path d="M 198.7 81.3 L 198.7 105.4 L 218.7 105.4" id="9,8" style=""></path><path d="M 51.0 129.5 L 51.0 81.3 L 198.7 81.3" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,185.707)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,153.569)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,121.431)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,89.2931)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The default drawing shows a right-facing tree with tip names. Branch lengths determine the distances from parent to child. You can draw a tree loaded from a file in exactly the same way.

## Drawing objects

Capture the three returned objects when you want to save the figure or add something to it.

| Object | What it represents |
| --- | --- |
| `canvas` | The whole figure, which you can save to a file |
| `axes` | The coordinate space containing the tree and any added annotations |
| `mark` | The drawn tree, including its coordinates and visual properties |

These objects come from the Toyplot drawing system used by Toytree. See [Coordinates and axes](drawing-coordinates.md) when you need to combine plots.


```python
# Retain the drawing objects for later use.
canvas, axes, mark = tree.draw()
```


<div class="toyplot" id="t112d22a6f54f4e56b5ef7b8423d1b707" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t33658e9833d0425ba6b2efffd9bcbc95"><g class="toyplot-coordinates-Cartesian" id="t89c797e7e8cc42c8b584d8153b34fbf1"><clipPath id="t67ffcb3760d946f6811e7bfcdf0c2856"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t67ffcb3760d946f6811e7bfcdf0c2856)"><g class="toytree-mark-Toytree" id="tba10e5212f6249bab10d1bb9d3946cae"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 203.2 201.8 L 203.2 217.8 L 224.7 217.8" id="6,0" style=""></path><path d="M 203.2 201.8 L 203.2 185.7 L 224.7 185.7" id="6,1" style=""></path><path d="M 126.7 177.7 L 126.7 153.6 L 224.7 153.6" id="7,2" style=""></path><path d="M 218.7 105.4 L 218.7 121.4 L 224.7 121.4" id="8,3" style=""></path><path d="M 218.7 105.4 L 218.7 89.3 L 224.7 89.3" id="8,4" style=""></path><path d="M 198.7 81.3 L 198.7 57.2 L 224.7 57.2" id="9,5" style=""></path><path d="M 126.7 177.7 L 126.7 201.8 L 203.2 201.8" id="7,6" style=""></path><path d="M 51.0 129.5 L 51.0 177.7 L 126.7 177.7" id="10,7" style=""></path><path d="M 198.7 81.3 L 198.7 105.4 L 218.7 105.4" id="9,8" style=""></path><path d="M 51.0 129.5 L 51.0 81.3 L 198.7 81.3" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,185.707)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,153.569)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,121.431)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,89.2931)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Capturing the objects does not change the drawing. Later examples use `axes` to attach annotations and `canvas` to save the complete figure.

## Basic options

Pass options to `draw()` to change its appearance. Here `layout` changes the direction, while `node_sizes` and `node_colors` make the internal nodes visible.


```python
# Draw downward and highlight the internal nodes.
tree.draw(
    layout="d",
    node_sizes=10,
    node_colors="darkcyan",
);
```


<div class="toyplot" id="t17094d3425604cd39754e305ff6c2493" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8f1934408b8d4515a51e0a06ccf73568"><g class="toyplot-coordinates-Cartesian" id="t5a9153f3bd9a4a12a854438b41097651"><clipPath id="tf19ccbeb8fed4a14924af339609ede47"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#tf19ccbeb8fed4a14924af339609ede47)"><g class="toytree-mark-Toytree" id="tf5bdb72a3dbe4505a3b49b0166f78cf8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 75.8 203.6 L 57.2 203.6 L 57.2 224.4" id="6,0" style=""></path><path d="M 75.8 203.6 L 94.3 203.6 L 94.3 224.4" id="6,1" style=""></path><path d="M 103.6 129.6 L 131.4 129.6 L 131.4 224.4" id="7,2" style=""></path><path d="M 187.1 218.6 L 168.6 218.6 L 168.6 224.4" id="8,3" style=""></path><path d="M 187.1 218.6 L 205.7 218.6 L 205.7 224.4" id="8,4" style=""></path><path d="M 215.0 199.2 L 242.8 199.2 L 242.8 224.4" id="9,5" style=""></path><path d="M 103.6 129.6 L 75.8 129.6 L 75.8 203.6" id="7,6" style=""></path><path d="M 159.3 56.5 L 103.6 56.5 L 103.6 129.6" id="10,7" style=""></path><path d="M 215.0 199.2 L 187.1 199.2 L 187.1 218.6" id="9,8" style=""></path><path d="M 159.3 56.5 L 215.0 56.5 L 215.0 199.2" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-6" transform="translate(75.758,203.611)"><circle r="5.0"></circle></g><g id="Node-7" transform="translate(103.599,129.625)"><circle r="5.0"></circle></g><g id="Node-8" transform="translate(187.121,218.609)"><circle r="5.0"></circle></g><g id="Node-9" transform="translate(214.962,199.23)"><circle r="5.0"></circle></g><g id="Node-10" transform="translate(159.28,56.4773)"><circle r="5.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1975,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(94.3185,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(131.44,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(168.56,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(205.681,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(242.802,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


These options change the figure, not the tree's topology or stored data. To hide tip names, use `tip_labels=False`; to color branches uniformly, use `edge_colors="darkcyan"`. The [options guide](drawing-options.md) shows how to apply different values to different nodes or tips.

## Tree styles

A built-in style chooses several drawing options together. Use `tree_style` to select one, then supply other arguments to override individual settings. `ts` is a shorter alias for `tree_style`.


```python
# Start with the built-in coalescent style.
tree.draw(tree_style="c");
```


<div class="toyplot" id="t7ab63d7cb89845c8bbd5e2da723153bd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0594120030fd46e2b61ead0739a6a604"><g class="toyplot-coordinates-Cartesian" id="t18d8a85a00b047b4ba73a15e9bcbf839"><clipPath id="t46d54f85ae4d436386a4d43c57b638d4"><rect x="34.965349652427065" y="50.0" width="200.0" height="200.0"></rect></clipPath><g clip-path="url(#t46d54f85ae4d436386a4d43c57b638d4)"></g><g class="toyplot-coordinates-Axis" id="td5083ec510c141029e96ff8fba1b89e3" transform="translate(34.965349652427065,250.0)rotate(-90.0)"><line x1="22.293203075840932" y1="0" x2="195.0826709290981" y2="0" style=""></line><g><line x1="22.293203075840932" y1="0" x2="22.293203075840932" y2="5.0" style=""></line><line x1="108.68793700246951" y1="0" x2="108.68793700246951" y2="5.0" style=""></line><line x1="195.0826709290981" y1="0" x2="195.0826709290981" y2="5.0" style=""></line></g><g><g transform="translate(22.293203075840932,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(108.68793700246951,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.0826709290981,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3be8fdcb0377452dbc8907167fdbcbf3"><clipPath id="t3a431a6a0d0440f08048b38cd0c8066e"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#t3a431a6a0d0440f08048b38cd0c8066e)"><g class="toytree-mark-Toytree" id="t52563e7b718241e4b1fbb419c35f82d0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 75.7 206.3 L 57.2 227.7" id="6,0" style=""></path><path d="M 75.7 206.3 L 94.3 227.7" id="6,1" style=""></path><path d="M 103.6 130.2 L 131.4 227.7" id="7,2" style=""></path><path d="M 187.1 221.7 L 168.6 227.7" id="8,3" style=""></path><path d="M 187.1 221.7 L 205.7 227.7" id="8,4" style=""></path><path d="M 215.0 201.8 L 242.8 227.7" id="9,5" style=""></path><path d="M 103.6 130.2 L 75.7 206.3" id="7,6" style=""></path><path d="M 159.3 54.9 L 103.6 130.2" id="10,7" style=""></path><path d="M 215.0 201.8 L 187.1 221.7" id="9,8" style=""></path><path d="M 159.3 54.9 L 215.0 201.8" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(57.1653,227.707)"><circle r="3.5"></circle></g><g id="Node-1" transform="translate(94.2992,227.707)"><circle r="3.5"></circle></g><g id="Node-2" transform="translate(131.433,227.707)"><circle r="3.5"></circle></g><g id="Node-3" transform="translate(168.567,227.707)"><circle r="3.5"></circle></g><g id="Node-4" transform="translate(205.701,227.707)"><circle r="3.5"></circle></g><g id="Node-5" transform="translate(242.835,227.707)"><circle r="3.5"></circle></g><g id="Node-6" transform="translate(75.7323,206.296)"><circle r="3.5"></circle></g><g id="Node-7" transform="translate(103.583,130.175)"><circle r="3.5"></circle></g><g id="Node-8" transform="translate(187.134,221.726)"><circle r="3.5"></circle></g><g id="Node-9" transform="translate(214.984,201.788)"><circle r="3.5"></circle></g><g id="Node-10" transform="translate(159.283,54.9173)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1653,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(94.2992,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(131.433,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(168.567,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(205.701,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(242.835,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t0594120030fd46e2b61ead0739a6a604";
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
        })(modules["toyplot.coordinates.Axis"],"td5083ec510c141029e96ff8fba1b89e3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0284585, "min": -0.12901945559999994}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Keep that style, but change the node markers.
tree.draw(
    tree_style="c",
    node_markers="s",
    node_sizes=10,
    node_colors="salmon",
);
```


<div class="toyplot" id="t7304a864c20f460e9517c6ebd93e7b84" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te5cff0862e6f4c7cb1b2ce13c9f03bd7"><g class="toyplot-coordinates-Cartesian" id="tea642746b0fb4a71b4984f5237654c12"><clipPath id="t684d371a234147fdb1df9b117f36692a"><rect x="34.965349652427065" y="50.0" width="200.0" height="200.0"></rect></clipPath><g clip-path="url(#t684d371a234147fdb1df9b117f36692a)"></g><g class="toyplot-coordinates-Axis" id="t7108034e20c3406ba2f0fa7a14d353bd" transform="translate(34.965349652427065,250.0)rotate(-90.0)"><line x1="22.25490020118299" y1="0" x2="193.61845547433873" y2="0" style=""></line><g><line x1="22.25490020118299" y1="0" x2="22.25490020118299" y2="5.0" style=""></line><line x1="107.93667783776087" y1="0" x2="107.93667783776087" y2="5.0" style=""></line><line x1="193.61845547433873" y1="0" x2="193.61845547433873" y2="5.0" style=""></line></g><g><g transform="translate(22.25490020118299,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(107.93667783776087,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(193.61845547433873,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tab89e6411e234cdfb2c0efe0437352ac"><clipPath id="t6e2a504f92804cffab7b62746c9545f5"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#t6e2a504f92804cffab7b62746c9545f5)"><g class="toytree-mark-Toytree" id="t9233f68fd4394476acb58f4d33b1873f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 75.7 206.5 L 57.2 227.7" id="6,0" style=""></path><path d="M 75.7 206.5 L 94.3 227.7" id="6,1" style=""></path><path d="M 103.6 131.0 L 131.4 227.7" id="7,2" style=""></path><path d="M 187.1 221.8 L 168.6 227.7" id="8,3" style=""></path><path d="M 187.1 221.8 L 205.7 227.7" id="8,4" style=""></path><path d="M 215.0 202.0 L 242.8 227.7" id="9,5" style=""></path><path d="M 103.6 131.0 L 75.7 206.5" id="7,6" style=""></path><path d="M 159.3 56.4 L 103.6 131.0" id="10,7" style=""></path><path d="M 215.0 202.0 L 187.1 221.8" id="9,8" style=""></path><path d="M 159.3 56.4 L 215.0 202.0" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(57.1653,227.745)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-1" transform="translate(94.2992,227.745)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-2" transform="translate(131.433,227.745)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-3" transform="translate(168.567,227.745)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-4" transform="translate(205.701,227.745)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-5" transform="translate(242.835,227.745)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-6" transform="translate(75.7323,206.511)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-7" transform="translate(103.583,131.018)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-8" transform="translate(187.134,221.814)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-9" transform="translate(214.984,202.04)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g><g id="Node-10" transform="translate(159.283,56.3815)"><rect x="-5.0" y="-5.0" width="10" height="10"></rect></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1653,227.745)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(94.2992,227.745)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(131.433,227.745)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(168.567,227.745)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(205.701,227.745)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(242.835,227.745)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te5cff0862e6f4c7cb1b2ce13c9f03bd7";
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
        })(modules["toyplot.coordinates.Axis"],"t7108034e20c3406ba2f0fa7a14d353bd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0372398, "min": -0.1298695055999999}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The second drawing keeps the style's layout while replacing its marker shape, size, and color. Browse [Tree styles](drawing-tree-styles.md) for the other starting styles.

## Reusable styles

Keep a collection of drawing arguments in a dictionary when several figures should share the same appearance. The `**` syntax passes each dictionary entry as an argument to `draw()`. This is useful for comparing trees without repeatedly writing the styling code.


```python
# Define a style that can be applied to different trees.
my_style = {
    "layout": "d",
    "edge_widths": 2,
    "tip_labels_colors": "darkcyan",
    "node_sizes": 10,
    "node_colors": "goldenrod",
    "node_mask": False,
}

# Apply it to the example tree.
tree.draw(**my_style);
```


<div class="toyplot" id="t9566ed03dba840f38fa4a06cc2741302" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4e47b2f224bd46b6bce06b69766f255a"><g class="toyplot-coordinates-Cartesian" id="t71aa89df6d954f168384ab82ad503f84"><clipPath id="teaae20d7e90c4b13b4446e891ef64131"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#teaae20d7e90c4b13b4446e891ef64131)"><g class="toytree-mark-Toytree" id="ta71b1c6de5f64c18aba2e38b3fd203a6"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 75.8 203.6 L 57.2 203.6 L 57.2 224.4" id="6,0" style="stroke-width:2"></path><path d="M 75.8 203.6 L 94.3 203.6 L 94.3 224.4" id="6,1" style="stroke-width:2"></path><path d="M 103.6 129.6 L 131.4 129.6 L 131.4 224.4" id="7,2" style="stroke-width:2"></path><path d="M 187.1 218.6 L 168.6 218.6 L 168.6 224.4" id="8,3" style="stroke-width:2"></path><path d="M 187.1 218.6 L 205.7 218.6 L 205.7 224.4" id="8,4" style="stroke-width:2"></path><path d="M 215.0 199.2 L 242.8 199.2 L 242.8 224.4" id="9,5" style="stroke-width:2"></path><path d="M 103.6 129.6 L 75.8 129.6 L 75.8 203.6" id="7,6" style="stroke-width:2"></path><path d="M 159.3 56.5 L 103.6 56.5 L 103.6 129.6" id="10,7" style="stroke-width:2"></path><path d="M 215.0 199.2 L 187.1 199.2 L 187.1 218.6" id="9,8" style="stroke-width:2"></path><path d="M 159.3 56.5 L 215.0 56.5 L 215.0 199.2" id="10,9" style="stroke-width:2"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(57.1975,224.422)"><circle r="5.0"></circle></g><g id="Node-1" transform="translate(94.3185,224.422)"><circle r="5.0"></circle></g><g id="Node-2" transform="translate(131.44,224.422)"><circle r="5.0"></circle></g><g id="Node-3" transform="translate(168.56,224.422)"><circle r="5.0"></circle></g><g id="Node-4" transform="translate(205.681,224.422)"><circle r="5.0"></circle></g><g id="Node-5" transform="translate(242.802,224.422)"><circle r="5.0"></circle></g><g id="Node-6" transform="translate(75.758,203.611)"><circle r="5.0"></circle></g><g id="Node-7" transform="translate(103.599,129.625)"><circle r="5.0"></circle></g><g id="Node-8" transform="translate(187.121,218.609)"><circle r="5.0"></circle></g><g id="Node-9" transform="translate(214.962,199.23)"><circle r="5.0"></circle></g><g id="Node-10" transform="translate(159.28,56.4773)"><circle r="5.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1975,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(94.3185,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(131.44,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(168.56,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(205.681,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(242.802,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# Reuse the same choices on a second tree.
other_tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=6, seed=321, crown_age=1.0,
)
other_tree.draw(**my_style);
```


<div class="toyplot" id="t9e2bb2cbec384781901ee0b45ce95fb8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t62e4a34e4a81429ca75397075c68f87d"><g class="toyplot-coordinates-Cartesian" id="te0d07aaf1d704c83a7cd9d44e9cb35ae"><clipPath id="tcf91af9ecc21429caa0f3edfc3453433"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#tcf91af9ecc21429caa0f3edfc3453433)"><g class="toytree-mark-Toytree" id="t3ea33ca9a92042eeb7b49cdffeac25c6"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 85.0 121.4 L 57.2 121.4 L 57.2 224.4" id="7,0" style="stroke-width:2"></path><path d="M 112.9 163.2 L 94.3 163.2 L 94.3 224.4" id="6,1" style="stroke-width:2"></path><path d="M 112.9 163.2 L 131.4 163.2 L 131.4 224.4" id="6,2" style="stroke-width:2"></path><path d="M 187.1 134.0 L 168.6 134.0 L 168.6 224.4" id="8,3" style="stroke-width:2"></path><path d="M 187.1 134.0 L 205.7 134.0 L 205.7 224.4" id="8,4" style="stroke-width:2"></path><path d="M 189.4 56.5 L 242.8 56.5 L 242.8 224.4" id="10,5" style="stroke-width:2"></path><path d="M 85.0 121.4 L 112.9 121.4 L 112.9 163.2" id="7,6" style="stroke-width:2"></path><path d="M 136.1 81.0 L 85.0 81.0 L 85.0 121.4" id="9,7" style="stroke-width:2"></path><path d="M 136.1 81.0 L 187.1 81.0 L 187.1 134.0" id="9,8" style="stroke-width:2"></path><path d="M 189.4 56.5 L 136.1 56.5 L 136.1 81.0" id="10,9" style="stroke-width:2"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(57.1975,224.422)"><circle r="5.0"></circle></g><g id="Node-1" transform="translate(94.3185,224.422)"><circle r="5.0"></circle></g><g id="Node-2" transform="translate(131.44,224.422)"><circle r="5.0"></circle></g><g id="Node-3" transform="translate(168.56,224.422)"><circle r="5.0"></circle></g><g id="Node-4" transform="translate(205.681,224.422)"><circle r="5.0"></circle></g><g id="Node-5" transform="translate(242.802,224.422)"><circle r="5.0"></circle></g><g id="Node-6" transform="translate(112.879,163.173)"><circle r="5.0"></circle></g><g id="Node-7" transform="translate(85.0383,121.388)"><circle r="5.0"></circle></g><g id="Node-8" transform="translate(187.121,133.971)"><circle r="5.0"></circle></g><g id="Node-9" transform="translate(136.08,81.0488)"><circle r="5.0"></circle></g><g id="Node-10" transform="translate(189.441,56.4773)"><circle r="5.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1975,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(94.3185,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(131.44,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(168.56,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(205.681,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(242.802,224.422)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Both trees now use the same colors, marker sizes, and orientation. You can update the dictionary to change future drawings together.

## Drawing data

A drawing option can use a single value, a value for every node, or a feature stored on the tree. For example, `height` is already available on every node, so it can be used directly in a color-mapping tuple.


```python
# Color nodes by height, using the Spectral map.
tree.draw(
    node_sizes=12,
    node_mask=False,
    node_colors=("height", "Spectral"),
);
```


<div class="toyplot" id="tf0ca81fc558d47739675776d1d16e5a3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9b3ddafc744d43719a6b401accdeae5a"><g class="toyplot-coordinates-Cartesian" id="t8b42b29d49e8434e9fefc1bd3f1866a1"><clipPath id="tf7afc29173ba42d4b47b0e8bc980d60f"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tf7afc29173ba42d4b47b0e8bc980d60f)"><g class="toytree-mark-Toytree" id="tf629938bc1df43d9892c35f1bc6007b3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 203.7 201.5 L 203.7 217.5 L 224.4 217.5" id="6,0" style=""></path><path d="M 203.7 201.5 L 203.7 185.5 L 224.4 185.5" id="6,1" style=""></path><path d="M 130.2 177.5 L 130.2 153.5 L 224.4 153.5" id="7,2" style=""></path><path d="M 218.7 105.5 L 218.7 121.5 L 224.4 121.5" id="8,3" style=""></path><path d="M 218.7 105.5 L 218.7 89.5 L 224.4 89.5" id="8,4" style=""></path><path d="M 199.4 81.5 L 199.4 57.5 L 224.4 57.5" id="9,5" style=""></path><path d="M 130.2 177.5 L 130.2 201.5 L 203.7 201.5" id="7,6" style=""></path><path d="M 57.5 129.5 L 57.5 177.5 L 130.2 177.5" id="10,7" style=""></path><path d="M 199.4 81.5 L 199.4 105.5 L 218.7 105.5" id="9,8" style=""></path><path d="M 57.5 129.5 L 57.5 81.5 L 199.4 81.5" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(36.9%,31.0%,63.5%)" transform="translate(224.43,217.504)"><circle r="6.0"></circle></g><g id="Node-1" style="fill:rgb(36.9%,31.0%,63.5%)" transform="translate(224.43,185.503)"><circle r="6.0"></circle></g><g id="Node-2" style="fill:rgb(36.9%,31.0%,63.5%)" transform="translate(224.43,153.501)"><circle r="6.0"></circle></g><g id="Node-3" style="fill:rgb(36.9%,31.0%,63.5%)" transform="translate(224.43,121.499)"><circle r="6.0"></circle></g><g id="Node-4" style="fill:rgb(36.9%,31.0%,63.5%)" transform="translate(224.43,89.4974)"><circle r="6.0"></circle></g><g id="Node-5" style="fill:rgb(36.9%,31.0%,63.5%)" transform="translate(224.43,57.4957)"><circle r="6.0"></circle></g><g id="Node-6" style="fill:rgb(24.5%,58.8%,71.9%)" transform="translate(203.741,201.503)"><circle r="6.0"></circle></g><g id="Node-7" style="fill:rgb(99.7%,92.2%,61.8%)" transform="translate(130.19,177.502)"><circle r="6.0"></circle></g><g id="Node-8" style="fill:rgb(30.9%,38.7%,67.2%)" transform="translate(218.651,105.498)"><circle r="6.0"></circle></g><g id="Node-9" style="fill:rgb(29.8%,64.7%,69.4%)" transform="translate(199.386,81.497)"><circle r="6.0"></circle></g><g id="Node-10" style="fill:rgb(62.0%,0.4%,25.9%)" transform="translate(57.4714,129.5)"><circle r="6.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.43,217.504)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.43,185.503)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.43,153.501)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.43,121.499)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.43,89.4974)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.43,57.4957)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


`node_mask=False` shows markers at all nodes, including the tips. The tips share a color because this tree has equal root-to-tip distances, while older internal nodes take colors from the other end of the map.

You can also supply colors explicitly. Arrays follow node index order: tips first, then internal nodes, ending with the root.


```python
# Distinguish tips from internal nodes with an explicit color list.
colors = ["darkcyan"] * tree.ntips + ["goldenrod"] * (tree.nnodes - tree.ntips)
tree.draw(node_colors=colors, node_sizes=12, node_mask=False);
```


<div class="toyplot" id="t1e0c7d36d86f403d92e2d595bcf3cfd0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3d137e6685c24a23bd204c75cae1e181"><g class="toyplot-coordinates-Cartesian" id="tb13eaa3d1f3f4156b45083489fa3ef63"><clipPath id="t4c929bf5fbd547a79d1e6a2c921a34b5"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t4c929bf5fbd547a79d1e6a2c921a34b5)"><g class="toytree-mark-Toytree" id="td8c8cb91e2ae4f30a836897d48aad3ea"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 203.7 201.5 L 203.7 217.5 L 224.4 217.5" id="6,0" style=""></path><path d="M 203.7 201.5 L 203.7 185.5 L 224.4 185.5" id="6,1" style=""></path><path d="M 130.2 177.5 L 130.2 153.5 L 224.4 153.5" id="7,2" style=""></path><path d="M 218.7 105.5 L 218.7 121.5 L 224.4 121.5" id="8,3" style=""></path><path d="M 218.7 105.5 L 218.7 89.5 L 224.4 89.5" id="8,4" style=""></path><path d="M 199.4 81.5 L 199.4 57.5 L 224.4 57.5" id="9,5" style=""></path><path d="M 130.2 177.5 L 130.2 201.5 L 203.7 201.5" id="7,6" style=""></path><path d="M 57.5 129.5 L 57.5 177.5 L 130.2 177.5" id="10,7" style=""></path><path d="M 199.4 81.5 L 199.4 105.5 L 218.7 105.5" id="9,8" style=""></path><path d="M 57.5 129.5 L 57.5 81.5 L 199.4 81.5" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(0.0%,54.5%,54.5%)" transform="translate(224.43,217.504)"><circle r="6.0"></circle></g><g id="Node-1" style="fill:rgb(0.0%,54.5%,54.5%)" transform="translate(224.43,185.503)"><circle r="6.0"></circle></g><g id="Node-2" style="fill:rgb(0.0%,54.5%,54.5%)" transform="translate(224.43,153.501)"><circle r="6.0"></circle></g><g id="Node-3" style="fill:rgb(0.0%,54.5%,54.5%)" transform="translate(224.43,121.499)"><circle r="6.0"></circle></g><g id="Node-4" style="fill:rgb(0.0%,54.5%,54.5%)" transform="translate(224.43,89.4974)"><circle r="6.0"></circle></g><g id="Node-5" style="fill:rgb(0.0%,54.5%,54.5%)" transform="translate(224.43,57.4957)"><circle r="6.0"></circle></g><g id="Node-6" style="fill:rgb(85.5%,64.7%,12.5%)" transform="translate(203.741,201.503)"><circle r="6.0"></circle></g><g id="Node-7" style="fill:rgb(85.5%,64.7%,12.5%)" transform="translate(130.19,177.502)"><circle r="6.0"></circle></g><g id="Node-8" style="fill:rgb(85.5%,64.7%,12.5%)" transform="translate(218.651,105.498)"><circle r="6.0"></circle></g><g id="Node-9" style="fill:rgb(85.5%,64.7%,12.5%)" transform="translate(199.386,81.497)"><circle r="6.0"></circle></g><g id="Node-10" style="fill:rgb(85.5%,64.7%,12.5%)" transform="translate(57.4714,129.5)"><circle r="6.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.43,217.504)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.43,185.503)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.43,153.501)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.43,121.499)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.43,89.4974)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.43,57.4957)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Labels, marker shapes, outlines, and hover information can be combined in one drawing. Here labels show node indices, which identify nodes when using queries and annotation methods.


```python
# Add index labels and interactive information to square markers.
tree.draw(
    height=350,
    node_mask=False,
    node_sizes=20,
    node_markers="s",
    node_colors="darkcyan",
    node_style={"fill-opacity": 0.75, "stroke": "white", "stroke-width": 2},

    # Style the labels independently of the markers.
    node_labels="idx",
    node_labels_style={"font-size": 12, "fill": "white"},
    node_hover=["idx", "height"],
);
```


<div class="toyplot" id="tef3a8a667a194aae9fa9946923740e01" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="350.0px" viewBox="0 0 300.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t09e3bcd317f2418fa0e98939055573f7"><g class="toyplot-coordinates-Cartesian" id="tdd97f2681898420e8598fc60111159aa"><clipPath id="tab4708845a2a46388318df1607f9b175"><rect x="35.0" y="35.0" width="230.0" height="280.0"></rect></clipPath><g clip-path="url(#tab4708845a2a46388318df1607f9b175)"><g class="toytree-mark-Toytree" id="t6fce831905ef491cafbfacb3daa9f7da"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.3 265.4 L 204.3 288.0 L 224.5 288.0" id="6,0" style=""></path><path d="M 204.3 265.4 L 204.3 242.8 L 224.5 242.8" id="6,1" style=""></path><path d="M 132.7 231.5 L 132.7 197.6 L 224.5 197.6" id="7,2" style=""></path><path d="M 218.8 129.8 L 218.8 152.4 L 224.5 152.4" id="8,3" style=""></path><path d="M 218.8 129.8 L 218.8 107.2 L 224.5 107.2" id="8,4" style=""></path><path d="M 200.1 95.9 L 200.1 62.0 L 224.5 62.0" id="9,5" style=""></path><path d="M 132.7 231.5 L 132.7 265.4 L 204.3 265.4" id="7,6" style=""></path><path d="M 61.9 163.7 L 61.9 231.5 L 132.7 231.5" id="10,7" style=""></path><path d="M 200.1 95.9 L 200.1 129.8 L 218.8 129.8" id="9,8" style=""></path><path d="M 61.9 163.7 L 61.9 95.9 L 200.1 95.9" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:0.75;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:2"><g id="Node-0" transform="translate(224.471,288.01)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-1" transform="translate(224.471,242.806)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-2" transform="translate(224.471,197.602)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-3" transform="translate(224.471,152.398)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-4" transform="translate(224.471,107.194)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-5" transform="translate(224.471,61.9904)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-6" transform="translate(204.331,265.408)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-7" transform="translate(132.727,231.505)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-8" transform="translate(218.845,129.796)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-9" transform="translate(200.091,95.8933)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g><g id="Node-10" transform="translate(61.9348,163.699)"><rect x="-10.0" y="-10.0" width="20" height="20"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(224.471,288.01)"><title>idx: 0
height: 0</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">0</text></g><g class="toytree-NodeLabel" transform="translate(224.471,242.806)"><title>idx: 1
height: 0</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">1</text></g><g class="toytree-NodeLabel" transform="translate(224.471,197.602)"><title>idx: 2
height: 0</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">2</text></g><g class="toytree-NodeLabel" transform="translate(224.471,152.398)"><title>idx: 3
height: 0</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g><g class="toytree-NodeLabel" transform="translate(224.471,107.194)"><title>idx: 4
height: 0</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">4</text></g><g class="toytree-NodeLabel" transform="translate(224.471,61.9904)"><title>idx: 5
height: 0</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">5</text></g><g class="toytree-NodeLabel" transform="translate(204.331,265.408)"><title>idx: 6
height: 0.123915162285</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g><g class="toytree-NodeLabel" transform="translate(132.727,231.505)"><title>idx: 7
height: 0.564452588368</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">7</text></g><g class="toytree-NodeLabel" transform="translate(218.845,129.796)"><title>idx: 8
height: 0.0346135697369</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">8</text></g><g class="toytree-NodeLabel" transform="translate(200.091,95.8933)"><title>idx: 9
height: 0.15000230316</title><text x="-3.3360000000000003" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">9</text></g><g class="toytree-NodeLabel" transform="translate(61.9348,163.699)"><title>idx: 10
height: 1</title><text x="-6.672000000000001" y="3.066" style="fill:rgb(100.0%,100.0%,100.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">10</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.471,288.01)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.471,242.806)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.471,197.602)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.471,152.398)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.471,107.194)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.471,61.9904)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Hover over a marker in the notebook or HTML page to inspect its index and height. See [Drawing options](drawing-options.md#node-markers) for each marker argument, and [Color mapping](color-mapping.md) for using quantitative or categorical features.

## Adding annotations

The [annotation subpackage](annotate-intro.md) uses the returned axes to add or style elements after drawing a tree. Use it to give different subsets separate labels and markers, add bars or tiles, and finish the axes.

For a series of drawings, you can reuse the same annotation calls and styling dictionaries with each tree and its axes. A small function containing those calls can apply a consistent appearance across figures.

## Node and edge labels

Node labels identify nodes; edge labels describe the branches leading into them. You can show both in one call and style them independently. Here node indices appear in dark cyan and branch lengths appear above the branches. `edge_mask=False` includes terminal branches as well as internal ones.


```python
tree.draw(
    node_labels="idx",
    node_labels_style={"fill": "darkcyan"},
    edge_labels=("dist", "{:.2f}"),
    edge_mask=False,
    edge_labels_style={"baseline-shift": 8},
);
```


<div class="toyplot" id="t7a1c8b9516274d0e817ce71eff09136c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="323.56000000000006px" viewBox="0 0 300.0 323.56000000000006" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t9ae6ea83fc7d466fa11f31ff3f013e98"><g class="toyplot-coordinates-Cartesian" id="t2b35920b284f42f19cb5a0d8a2b5b70e"><clipPath id="tcb715637865b4f8c81ce890a8fcd8e78"><rect x="35.0" y="35.0" width="230.0" height="253.56000000000006"></rect></clipPath><g clip-path="url(#tcb715637865b4f8c81ce890a8fcd8e78)"><g class="toytree-mark-Toytree" id="t81dca6827a2b459e964909433156781e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 203.4 245.4 L 203.4 266.4 L 224.4 266.4" id="6,0" style=""></path><path d="M 203.4 245.4 L 203.4 224.5 L 224.4 224.5" id="6,1" style=""></path><path d="M 128.8 214.1 L 128.8 182.7 L 224.4 182.7" id="7,2" style=""></path><path d="M 218.5 119.9 L 218.5 140.9 L 224.4 140.9" id="8,3" style=""></path><path d="M 218.5 119.9 L 218.5 99.0 L 224.4 99.0" id="8,4" style=""></path><path d="M 199.0 88.6 L 199.0 57.2 L 224.4 57.2" id="9,5" style=""></path><path d="M 128.8 214.1 L 128.8 245.4 L 203.4 245.4" id="7,6" style=""></path><path d="M 55.0 151.3 L 55.0 214.1 L 128.8 214.1" id="10,7" style=""></path><path d="M 199.0 88.6 L 199.0 119.9 L 218.5 119.9" id="9,8" style=""></path><path d="M 55.0 151.3 L 55.0 88.6 L 199.0 88.6" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(203.417,245.445)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g><g class="toytree-NodeLabel" transform="translate(128.78,214.071)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">7</text></g><g class="toytree-NodeLabel" transform="translate(218.546,119.947)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">8</text></g><g class="toytree-NodeLabel" transform="translate(198.997,88.5727)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">9</text></g><g class="toytree-NodeLabel" transform="translate(54.9887,151.322)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">10</text></g></g><g class="toytree-EdgeLabels"><g class="toytree-EdgeLabel" transform="translate(213.913,266.362)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.12</text></g><g class="toytree-EdgeLabel" transform="translate(213.913,224.529)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.12</text></g><g class="toytree-EdgeLabel" transform="translate(176.595,182.696)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.56</text></g><g class="toytree-EdgeLabel" transform="translate(221.478,140.864)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.03</text></g><g class="toytree-EdgeLabel" transform="translate(221.478,99.0309)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.03</text></g><g class="toytree-EdgeLabel" transform="translate(211.704,57.1982)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.15</text></g><g class="toytree-EdgeLabel" transform="translate(166.098,245.445)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.44</text></g><g class="toytree-EdgeLabel" transform="translate(91.8843,214.071)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.44</text></g><g class="toytree-EdgeLabel" transform="translate(208.771,119.947)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.12</text></g><g class="toytree-EdgeLabel" transform="translate(126.993,88.5727)"><text x="-8.757" y="-5.7005" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.85</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.41,266.362)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.41,224.529)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.41,182.696)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.41,140.864)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.41,99.0309)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.41,57.1982)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Edge labels default to internal branches. For support values, use `edge_labels="support"`; equal support on the two sides of a bifurcating root is labeled once unless you supply an explicit mask. See [edge-label options](drawing-options.md#edge_labels) for selection and formatting.

Explicit formatting tuples use Python braces and report invalid syntax or incompatible values. Default labels still display ordinary text. See the [drawing options](drawing-options.md#node_labels) for format examples.



```python
# Draw the tree, then mark a selected set of nodes.
canvas, axes, mark = tree.draw()
mask = tree.get_node_mask(2, 9, 10)

tree.annotate.add_node_markers(
    axes=axes,
    marker="s",
    size=12,
    color="salmon",
    mask=mask,
);
```


<div class="toyplot" id="t32ae44d45648478983379b55f68ba07f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4c04e400a68848bfb78a3b11652cf4c7"><g class="toyplot-coordinates-Cartesian" id="tc6a7586274584870ac39401f2feb950d"><clipPath id="t58f2da19d34a4da6b9cf00dfc5290e04"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t58f2da19d34a4da6b9cf00dfc5290e04)"><g class="toytree-mark-Toytree" id="tf9a39cfa50b64d3787c80b9b626ed58d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 203.7 201.7 L 203.7 217.8 L 224.4 217.8" id="6,0" style=""></path><path d="M 203.7 201.7 L 203.7 185.7 L 224.4 185.7" id="6,1" style=""></path><path d="M 130.2 177.7 L 130.2 153.6 L 224.4 153.6" id="7,2" style=""></path><path d="M 218.7 105.4 L 218.7 121.4 L 224.4 121.4" id="8,3" style=""></path><path d="M 218.7 105.4 L 218.7 89.3 L 224.4 89.3" id="8,4" style=""></path><path d="M 199.4 81.3 L 199.4 57.2 L 224.4 57.2" id="9,5" style=""></path><path d="M 130.2 177.7 L 130.2 201.7 L 203.7 201.7" id="7,6" style=""></path><path d="M 57.5 129.5 L 57.5 177.7 L 130.2 177.7" id="10,7" style=""></path><path d="M 199.4 81.3 L 199.4 105.4 L 218.7 105.4" id="9,8" style=""></path><path d="M 57.5 129.5 L 57.5 81.3 L 199.4 81.3" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.43,217.804)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.43,185.682)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.43,153.561)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.43,121.439)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.43,89.3178)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.43,57.1963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g><g class="toytree-Annotation-Markers" id="t9d43ceab261e4177ac6eb7716e054a42" style="fill:rgb(98.0%,50.2%,44.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill-opacity: 1.000" transform="translate(224.43,153.561)"><rect x="-6.0" y="-6.0" width="12.0" height="12.0"></rect></g><g id="Mark-1" style="fill-opacity: 1.000" transform="translate(199.386,81.2874)"><rect x="-6.0" y="-6.0" width="12.0" height="12.0"></rect></g><g id="Mark-2" style="fill-opacity: 1.000" transform="translate(57.4714,129.47)"><rect x="-6.0" y="-6.0" width="12.0" height="12.0"></rect></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The new markers are added to the existing drawing. The [annotation tutorials](annotate-intro.md) explain these methods and their additional options.

For figure finishing, see [axes styling](anno-axes-styling.md), [tree scale bars](anno-add-axes-scale-bar-to-tree.md), and [scales for annotation data](anno-add-axes-scale-bar-to-mark.md). The [Cartesian axes styling guide](drawing-coordinates.md#cartesian-axes-styling) shows how to customize spines, ticks, and labels directly.

## Saving and next steps

Save the canvas to write the entire figure to a file. The filename suffix selects the format.


```python
# Save the canvas retained above as a vector drawing.
toytree.save(canvas, "/tmp/drawing.svg")
```

Use [Save/export drawings](rendering.md) for SVG, PDF, PNG, and HTML options.

- [Drawing options](drawing-options.md) explains `draw()` arguments, including labels, layouts, sizes, and colors.
- [Annotations](annotate-intro.md) adds separate layers such as tip tiles, node bars, and legends to an existing drawing.
- [Color mapping](color-mapping.md) and [range mapping](range-mapping.md) turn stored features into colors or sizes.

## Draw from the command line

Use `toytree draw -i TREE.nwk -o figure.svg` for a saved graphic, adding
`--open` to open it automatically. The filename chooses the graphic format;
`-f` explicitly overrides it. For terminal output use `toytree view`.

For annotation workflows, `draw --spec` creates a JSON record that can pass
through `toytree annotate` commands and then `toytree render`. Keep the JSON
record to replay the complete figure later. Each annotation method has its
own help screen. The [pipeline cookbook](cli-figures.md#compose-and-replay-a-figure)
shows a complete example with colored tiles and a legend.
