<div class="nb-md-page-hook" aria-hidden="true"></div>

# Tree Styles
There are innumerous ways to style toytree drawings by combining different arguments to the `.draw` function. As a convenience, we also provide a number of pre-built tree styles that represent collections of style arguments that can be set using a single command.


```python
import toytree

```


```python
tree = toytree.rtree.birth_death_conditioned_tree(ntips=10, seed=123, crown_age=1.0)

```

## Builtins

### Simple (``s``)
The ``s`` style is useful for evaluating tree data. It sets `use_edge_lengths=False` to align tips and space and internal edges to make it easy to read the topology regardless of variatio in edge lengths. Nodes are labeled by "idx" number, and ``node_hover=True`` is set to show all node data when a cursor is hovered over a tree node.


```python
tree.draw(tree_style="s");  # simple-style
```


<div class="toyplot" id="ta2e148d349f8499482fd06dcf9b6f424" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="318.5px" viewBox="0 0 300.0 318.5" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t071a476defae48e083cdc30fbfcc76ad"><g class="toyplot-coordinates-Cartesian" id="t0cfcc1b5f6884ced89508f432f5f8b8d"><clipPath id="t81af6d90b2cc4027be254b8e1c20f62a"><rect x="35.0" y="35.0" width="230.0" height="248.5"></rect></clipPath><g clip-path="url(#t81af6d90b2cc4027be254b8e1c20f62a)"><g class="toytree-mark-Toytree" id="t9eb8c5c5ec684f02862d9926170d6227"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 158.5 242.4 L 158.5 259.0 L 224.4 259.0" id="11,0" style=""></path><path d="M 191.4 225.8 L 191.4 236.8 L 224.4 236.8" id="10,1" style=""></path><path d="M 191.4 225.8 L 191.4 214.7 L 224.4 214.7" id="10,2" style=""></path><path d="M 125.5 217.4 L 125.5 192.5 L 224.4 192.5" id="12,3" style=""></path><path d="M 191.4 159.2 L 191.4 170.3 L 224.4 170.3" id="13,4" style=""></path><path d="M 191.4 159.2 L 191.4 148.2 L 224.4 148.2" id="13,5" style=""></path><path d="M 125.5 106.6 L 125.5 126.0 L 224.4 126.0" id="16,6" style=""></path><path d="M 158.5 87.2 L 158.5 103.8 L 224.4 103.8" id="15,7" style=""></path><path d="M 191.4 70.6 L 191.4 81.7 L 224.4 81.7" id="14,8" style=""></path><path d="M 191.4 70.6 L 191.4 59.5 L 224.4 59.5" id="14,9" style=""></path><path d="M 158.5 242.4 L 158.5 225.8 L 191.4 225.8" id="11,10" style=""></path><path d="M 125.5 217.4 L 125.5 242.4 L 158.5 242.4" id="12,11" style=""></path><path d="M 59.5 175.2 L 59.5 217.4 L 125.5 217.4" id="18,12" style=""></path><path d="M 92.5 132.9 L 92.5 159.2 L 191.4 159.2" id="17,13" style=""></path><path d="M 158.5 87.2 L 158.5 70.6 L 191.4 70.6" id="15,14" style=""></path><path d="M 125.5 106.6 L 125.5 87.2 L 158.5 87.2" id="16,15" style=""></path><path d="M 92.5 132.9 L 92.5 106.6 L 125.5 106.6" id="17,16" style=""></path><path d="M 59.5 175.2 L 59.5 132.9 L 92.5 132.9" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(224.447,259.006)"><circle r="8.0"></circle></g><g id="Node-1" transform="translate(224.447,236.838)"><circle r="8.0"></circle></g><g id="Node-2" transform="translate(224.447,214.67)"><circle r="8.0"></circle></g><g id="Node-3" transform="translate(224.447,192.502)"><circle r="8.0"></circle></g><g id="Node-4" transform="translate(224.447,170.334)"><circle r="8.0"></circle></g><g id="Node-5" transform="translate(224.447,148.166)"><circle r="8.0"></circle></g><g id="Node-6" transform="translate(224.447,125.998)"><circle r="8.0"></circle></g><g id="Node-7" transform="translate(224.447,103.83)"><circle r="8.0"></circle></g><g id="Node-8" transform="translate(224.447,81.6622)"><circle r="8.0"></circle></g><g id="Node-9" transform="translate(224.447,59.4943)"><circle r="8.0"></circle></g><g id="Node-10" transform="translate(191.449,225.754)"><circle r="8.0"></circle></g><g id="Node-11" transform="translate(158.451,242.38)"><circle r="8.0"></circle></g><g id="Node-12" transform="translate(125.453,217.441)"><circle r="8.0"></circle></g><g id="Node-13" transform="translate(191.449,159.25)"><circle r="8.0"></circle></g><g id="Node-14" transform="translate(191.449,70.5783)"><circle r="8.0"></circle></g><g id="Node-15" transform="translate(158.451,87.2042)"><circle r="8.0"></circle></g><g id="Node-16" transform="translate(125.453,106.601)"><circle r="8.0"></circle></g><g id="Node-17" transform="translate(92.4553,132.926)"><circle r="8.0"></circle></g><g id="Node-18" transform="translate(59.4574,175.183)"><circle r="8.0"></circle></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(224.447,259.006)"><title>idx: 0
dist: 0.15000230316
support: nan
height: 0
origin_age: nan
name: r2</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0</text></g><g class="toytree-NodeLabel" transform="translate(224.447,236.838)"><title>idx: 1
dist: 0.123915162285
support: nan
height: 0
origin_age: nan
name: r1</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">1</text></g><g class="toytree-NodeLabel" transform="translate(224.447,214.67)"><title>idx: 2
dist: 0.123915162285
support: nan
height: 0
origin_age: nan
name: r0</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">2</text></g><g class="toytree-NodeLabel" transform="translate(224.447,192.502)"><title>idx: 3
dist: 0.720192907961
support: nan
height: 0
origin_age: nan
name: r6</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g><g class="toytree-NodeLabel" transform="translate(224.447,170.334)"><title>idx: 4
dist: 0.192163869308
support: nan
height: 0
origin_age: nan
name: r7</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">4</text></g><g class="toytree-NodeLabel" transform="translate(224.447,148.166)"><title>idx: 5
dist: 0.192163869308
support: nan
height: 0
origin_age: nan
name: r3</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">5</text></g><g class="toytree-NodeLabel" transform="translate(224.447,125.998)"><title>idx: 6
dist: 0.564452588368
support: nan
height: 0
origin_age: nan
name: r4</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g><g class="toytree-NodeLabel" transform="translate(224.447,103.83)"><title>idx: 7
dist: 0.117875993534
support: nan
height: 0
origin_age: nan
name: r8</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">7</text></g><g class="toytree-NodeLabel" transform="translate(224.447,81.6622)"><title>idx: 8
dist: 0.0346135697369
support: nan
height: 0
origin_age: nan
name: r9</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">8</text></g><g class="toytree-NodeLabel" transform="translate(224.447,59.4943)"><title>idx: 9
dist: 0.0346135697369
support: nan
height: 0
origin_age: nan
name: r5</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">9</text></g><g class="toytree-NodeLabel" transform="translate(191.449,225.754)"><title>idx: 10
dist: 0.0260871408744
support: nan
height: 0.123915162285
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">10</text></g><g class="toytree-NodeLabel" transform="translate(158.451,242.38)"><title>idx: 11
dist: 0.570190604801
support: nan
height: 0.15000230316
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">11</text></g><g class="toytree-NodeLabel" transform="translate(125.453,217.441)"><title>idx: 12
dist: 0.279807092039
support: nan
height: 0.720192907961
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">12</text></g><g class="toytree-NodeLabel" transform="translate(191.449,159.25)"><title>idx: 13
dist: 0.68410204045
support: nan
height: 0.192163869308
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">13</text></g><g class="toytree-NodeLabel" transform="translate(191.449,70.5783)"><title>idx: 14
dist: 0.0832624237969
support: nan
height: 0.0346135697369
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">14</text></g><g class="toytree-NodeLabel" transform="translate(158.451,87.2042)"><title>idx: 15
dist: 0.446576594834
support: nan
height: 0.117875993534
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">15</text></g><g class="toytree-NodeLabel" transform="translate(125.453,106.601)"><title>idx: 16
dist: 0.31181332139
support: nan
height: 0.564452588368
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">16</text></g><g class="toytree-NodeLabel" transform="translate(92.4553,132.926)"><title>idx: 17
dist: 0.123734090242
support: nan
height: 0.876265909758
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">17</text></g><g class="toytree-NodeLabel" transform="translate(59.4574,175.183)"><title>idx: 18
dist: 0
support: nan
height: 1
origin_age: None
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">18</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.447,259.006)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.447,236.838)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.447,214.67)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.447,192.502)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.447,170.334)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.447,148.166)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.447,125.998)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.447,103.83)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.447,81.6622)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.447,59.4943)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Coalescent (``c``)
The ``c`` style shows a tree in the typical form for coalescent trees, with downward facing layout, a scale bar, and small node markers. It is useful for evaluating variation in edge lengths and topology.


```python
tree.draw(tree_style="c");  # coalescent-style
```


<div class="toyplot" id="t248b6045f2364b07b9af7f21b16ef8b4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te241fe99c39b469a89cf188fcdf0fe90"><g class="toyplot-coordinates-Cartesian" id="tdf15c83889e04cc98d052c935ea8ec08"><clipPath id="te75551b67fa245ea93d820aa9d3b087a"><rect x="34.965349652427065" y="50.0" width="200.0" height="200.0"></rect></clipPath><g clip-path="url(#te75551b67fa245ea93d820aa9d3b087a)"></g><g class="toyplot-coordinates-Axis" id="te14cc590b46d457cac35691e5c6c57ea" transform="translate(34.965349652427065,250.0)rotate(-90.0)"><line x1="22.293203075840932" y1="0" x2="195.0826709290981" y2="0" style=""></line><g><line x1="22.293203075840932" y1="0" x2="22.293203075840932" y2="5.0" style=""></line><line x1="108.68793700246951" y1="0" x2="108.68793700246951" y2="5.0" style=""></line><line x1="195.0826709290981" y1="0" x2="195.0826709290981" y2="5.0" style=""></line></g><g><g transform="translate(22.293203075840932,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(108.68793700246951,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(195.0826709290981,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t24e8bc3e1f2c491eb6cbb19c63ee3960"><clipPath id="t0daef034d1794e229b74465c7ef2f1b9"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#t0daef034d1794e229b74465c7ef2f1b9)"><g class="toytree-mark-Toytree" id="tfa7db8cfc55c4856b05f3dda2ec97501"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 72.6 201.8 L 57.2 227.7" id="11,0" style=""></path><path d="M 88.1 206.3 L 77.8 227.7" id="10,1" style=""></path><path d="M 88.1 206.3 L 98.4 227.7" id="10,2" style=""></path><path d="M 95.8 103.3 L 119.1 227.7" id="12,3" style=""></path><path d="M 150.0 194.5 L 139.7 227.7" id="13,4" style=""></path><path d="M 150.0 194.5 L 160.3 227.7" id="13,5" style=""></path><path d="M 199.0 130.2 L 180.9 227.7" id="16,6" style=""></path><path d="M 217.0 207.3 L 201.6 227.7" id="15,7" style=""></path><path d="M 232.5 221.7 L 222.2 227.7" id="14,8" style=""></path><path d="M 232.5 221.7 L 242.8 227.7" id="14,9" style=""></path><path d="M 72.6 201.8 L 88.1 206.3" id="11,10" style=""></path><path d="M 95.8 103.3 L 72.6 201.8" id="12,11" style=""></path><path d="M 135.2 54.9 L 95.8 103.3" id="18,12" style=""></path><path d="M 174.5 76.3 L 150.0 194.5" id="17,13" style=""></path><path d="M 217.0 207.3 L 232.5 221.7" id="15,14" style=""></path><path d="M 199.0 130.2 L 217.0 207.3" id="16,15" style=""></path><path d="M 174.5 76.3 L 199.0 130.2" id="17,16" style=""></path><path d="M 135.2 54.9 L 174.5 76.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(57.1653,227.707)"><circle r="3.5"></circle></g><g id="Node-1" transform="translate(77.7953,227.707)"><circle r="3.5"></circle></g><g id="Node-2" transform="translate(98.4252,227.707)"><circle r="3.5"></circle></g><g id="Node-3" transform="translate(119.055,227.707)"><circle r="3.5"></circle></g><g id="Node-4" transform="translate(139.685,227.707)"><circle r="3.5"></circle></g><g id="Node-5" transform="translate(160.315,227.707)"><circle r="3.5"></circle></g><g id="Node-6" transform="translate(180.945,227.707)"><circle r="3.5"></circle></g><g id="Node-7" transform="translate(201.575,227.707)"><circle r="3.5"></circle></g><g id="Node-8" transform="translate(222.205,227.707)"><circle r="3.5"></circle></g><g id="Node-9" transform="translate(242.835,227.707)"><circle r="3.5"></circle></g><g id="Node-10" transform="translate(88.1102,206.296)"><circle r="3.5"></circle></g><g id="Node-11" transform="translate(72.6378,201.788)"><circle r="3.5"></circle></g><g id="Node-12" transform="translate(95.8465,103.265)"><circle r="3.5"></circle></g><g id="Node-13" transform="translate(150,194.503)"><circle r="3.5"></circle></g><g id="Node-14" transform="translate(232.52,221.726)"><circle r="3.5"></circle></g><g id="Node-15" transform="translate(217.047,207.339)"><circle r="3.5"></circle></g><g id="Node-16" transform="translate(198.996,130.175)"><circle r="3.5"></circle></g><g id="Node-17" transform="translate(174.498,76.2973)"><circle r="3.5"></circle></g><g id="Node-18" transform="translate(135.172,54.9173)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.1653,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(77.7953,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(98.4252,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(119.055,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(139.685,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(160.315,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(180.945,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(201.575,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(222.205,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(242.835,227.707)rotate(90)"><text x="12.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te241fe99c39b469a89cf188fcdf0fe90";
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
        })(modules["toyplot.coordinates.Axis"],"te14cc590b46d457cac35691e5c6c57ea",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0284585, "min": -0.12901945559999994}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### R-style (``r``)
The ``r`` style is meant to look similar to the classic trees in the R package ape. Light grey rectangle markers are shown on internal nodes with the 'name' feature shown on node labels. The example below assigns a name to one internal node to demonstrate.


```python
tree.set_node_data("name", {17: "XXX"}).draw(tree_style="r");  # R-style
```


<div class="toyplot" id="tc8ff0f29385e489d9d26a5225471e4cb" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="318.5px" viewBox="0 0 300.0 318.5" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0b8644823a9c414eb1668f6b3fe778b6"><g class="toyplot-coordinates-Cartesian" id="t48eaa8a1447141168e0ad3d458a8669b"><clipPath id="t53cc7a8672684b91857e65f82da73e3a"><rect x="35.0" y="35.0" width="230.0" height="248.5"></rect></clipPath><g clip-path="url(#t53cc7a8672684b91857e65f82da73e3a)"><g class="toytree-mark-Toytree" id="t960be9eaabe04528b0f1367723161f0b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.5 242.4 L 199.5 259.0 L 222.8 259.0" id="11,0" style=""></path><path d="M 203.5 225.8 L 203.5 236.8 L 222.8 236.8" id="10,1" style=""></path><path d="M 203.5 225.8 L 203.5 214.7 L 222.8 214.7" id="10,2" style=""></path><path d="M 110.8 217.4 L 110.8 192.5 L 222.8 192.5" id="12,3" style=""></path><path d="M 192.9 159.2 L 192.9 170.3 L 222.8 170.3" id="13,4" style=""></path><path d="M 192.9 159.2 L 192.9 148.2 L 222.8 148.2" id="13,5" style=""></path><path d="M 135.1 106.6 L 135.1 126.0 L 222.8 126.0" id="16,6" style=""></path><path d="M 204.5 87.2 L 204.5 103.8 L 222.8 103.8" id="15,7" style=""></path><path d="M 217.4 70.6 L 217.4 81.7 L 222.8 81.7" id="14,8" style=""></path><path d="M 217.4 70.6 L 217.4 59.5 L 222.8 59.5" id="14,9" style=""></path><path d="M 199.5 242.4 L 199.5 225.8 L 203.5 225.8" id="11,10" style=""></path><path d="M 110.8 217.4 L 110.8 242.4 L 199.5 242.4" id="12,11" style=""></path><path d="M 67.3 175.2 L 67.3 217.4 L 110.8 217.4" id="18,12" style=""></path><path d="M 86.6 132.9 L 86.6 159.2 L 192.9 159.2" id="17,13" style=""></path><path d="M 204.5 87.2 L 204.5 70.6 L 217.4 70.6" id="15,14" style=""></path><path d="M 135.1 106.6 L 135.1 87.2 L 204.5 87.2" id="16,15" style=""></path><path d="M 86.6 132.9 L 86.6 106.6 L 135.1 106.6" id="17,16" style=""></path><path d="M 67.3 175.2 L 67.3 132.9 L 86.6 132.9" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.533,225.754)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-11" transform="translate(199.478,242.38)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-12" transform="translate(110.842,217.441)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-13" transform="translate(192.924,159.25)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-14" transform="translate(217.415,70.5783)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-15" transform="translate(204.472,87.2042)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-16" transform="translate(135.052,106.601)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-17" transform="translate(86.5801,132.926)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-18" transform="translate(67.3456,175.183)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(203.533,225.754)"></g><g class="toytree-NodeLabel" transform="translate(199.478,242.38)"></g><g class="toytree-NodeLabel" transform="translate(110.842,217.441)"></g><g class="toytree-NodeLabel" transform="translate(192.924,159.25)"></g><g class="toytree-NodeLabel" transform="translate(217.415,70.5783)"></g><g class="toytree-NodeLabel" transform="translate(204.472,87.2042)"></g><g class="toytree-NodeLabel" transform="translate(135.052,106.601)"></g><g class="toytree-NodeLabel" transform="translate(86.5801,132.926)"><text x="-9.004499999999998" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">XXX</text></g><g class="toytree-NodeLabel" transform="translate(67.3456,175.183)"></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(222.796,259.006)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(222.796,236.838)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(222.796,214.67)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(222.796,192.502)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(222.796,170.334)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(222.796,148.166)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(222.796,125.998)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(222.796,103.83)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(222.796,81.6622)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(222.796,59.4943)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Population (``p``)
The ``p`` style is used to represent species or population trees in population genetics. It has a similar style to ``ts='c'``, but shows 'idx' labels on nodes. Its main difference is that looks for a data feature named "Ne", and if present, it scales the edge widths to match the relative variation in Ne values. The example below sets Ne on a few nodes to demonstrate.


```python
tree.set_node_data("Ne", {i: 1000 for i in [0, 1, 2, 10]}, default=500).draw(
    tree_style="p"
);  # population-style
```


<div class="toyplot" id="t851dc9179f9a4078aafc25c4ec79042c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="300.0px" viewBox="0 0 300.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t679e2d9ed013424cadd0d6349e8a1c17"><g class="toyplot-coordinates-Cartesian" id="t2804fa781e8645e6997d34fb9f08e66f"><clipPath id="t194c1fb0a85241318432d752e6c24eb6"><rect x="34.995223393470646" y="50.0" width="200.0" height="200.0"></rect></clipPath><g clip-path="url(#t194c1fb0a85241318432d752e6c24eb6)"></g><g class="toyplot-coordinates-Axis" id="tc9ccd79bc0274645976deecea07c70bf" transform="translate(34.995223393470646,250.0)rotate(-90.0)"><line x1="25.56178908041747" y1="0" x2="191.53517191898283" y2="0" style=""></line><g><line x1="25.56178908041747" y1="0" x2="25.56178908041747" y2="5.0" style=""></line><line x1="108.54848049970013" y1="0" x2="108.54848049970013" y2="5.0" style=""></line><line x1="191.53517191898283" y1="0" x2="191.53517191898283" y2="5.0" style=""></line></g><g><g transform="translate(25.56178908041747,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(108.54848049970013,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(191.53517191898283,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t960359216651447da6a048106460c3bf"><clipPath id="t68efa4171e8c4792a04cbeefebc71ae3"><rect x="35.0" y="35.0" width="230.0" height="230.0"></rect></clipPath><g clip-path="url(#t68efa4171e8c4792a04cbeefebc71ae3)"><g class="toytree-mark-Toytree" id="t4fd7e62ab2594fb49f5e37c693fd7b06"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 73.7 199.5 L 58.5 224.4" id="11,0" style="stroke-width:6.0"></path><path d="M 89.0 203.9 L 78.8 224.4" id="10,1" style="stroke-width:6.0"></path><path d="M 89.0 203.9 L 99.2 224.4" id="10,2" style="stroke-width:6.0"></path><path d="M 96.6 104.9 L 119.5 224.4" id="12,3" style="stroke-width:2.0"></path><path d="M 150.0 192.5 L 139.8 224.4" id="13,4" style="stroke-width:2.0"></path><path d="M 150.0 192.5 L 160.2 224.4" id="13,5" style="stroke-width:2.0"></path><path d="M 198.3 130.8 L 180.5 224.4" id="16,6" style="stroke-width:2.0"></path><path d="M 216.1 204.9 L 200.8 224.4" id="15,7" style="stroke-width:2.0"></path><path d="M 231.3 218.7 L 221.2 224.4" id="14,8" style="stroke-width:2.0"></path><path d="M 231.3 218.7 L 241.5 224.4" id="14,9" style="stroke-width:2.0"></path><path d="M 73.7 199.5 L 89.0 203.9" id="11,10" style="stroke-width:6.0"></path><path d="M 96.6 104.9 L 73.7 199.5" id="12,11" style="stroke-width:2.0"></path><path d="M 135.4 58.5 L 96.6 104.9" id="18,12" style="stroke-width:2.0"></path><path d="M 174.1 79.0 L 150.0 192.5" id="17,13" style="stroke-width:2.0"></path><path d="M 216.1 204.9 L 231.3 218.7" id="15,14" style="stroke-width:2.0"></path><path d="M 198.3 130.8 L 216.1 204.9" id="16,15" style="stroke-width:2.0"></path><path d="M 174.1 79.0 L 198.3 130.8" id="17,16" style="stroke-width:2.0"></path><path d="M 135.4 58.5 L 174.1 79.0" id="18,17" style="stroke-width:2.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-width:1.0"><g id="Node-0" transform="translate(58.4952,224.438)"><circle r="7.5"></circle></g><g id="Node-1" transform="translate(78.8296,224.438)"><circle r="7.5"></circle></g><g id="Node-2" transform="translate(99.164,224.438)"><circle r="7.5"></circle></g><g id="Node-3" transform="translate(119.498,224.438)"><circle r="7.5"></circle></g><g id="Node-4" transform="translate(139.833,224.438)"><circle r="7.5"></circle></g><g id="Node-5" transform="translate(160.167,224.438)"><circle r="7.5"></circle></g><g id="Node-6" transform="translate(180.502,224.438)"><circle r="7.5"></circle></g><g id="Node-7" transform="translate(200.836,224.438)"><circle r="7.5"></circle></g><g id="Node-8" transform="translate(221.17,224.438)"><circle r="7.5"></circle></g><g id="Node-9" transform="translate(241.505,224.438)"><circle r="7.5"></circle></g><g id="Node-10" transform="translate(88.9968,203.872)"><circle r="7.5"></circle></g><g id="Node-11" transform="translate(73.746,199.542)"><circle r="7.5"></circle></g><g id="Node-12" transform="translate(96.6222,104.905)"><circle r="7.5"></circle></g><g id="Node-13" transform="translate(150,192.544)"><circle r="7.5"></circle></g><g id="Node-14" transform="translate(231.338,218.693)"><circle r="7.5"></circle></g><g id="Node-15" transform="translate(216.087,204.874)"><circle r="7.5"></circle></g><g id="Node-16" transform="translate(198.294,130.754)"><circle r="7.5"></circle></g><g id="Node-17" transform="translate(174.147,79.0014)"><circle r="7.5"></circle></g><g id="Node-18" transform="translate(135.385,58.4648)"><circle r="7.5"></circle></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(58.4952,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0</text></g><g class="toytree-NodeLabel" transform="translate(78.8296,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">1</text></g><g class="toytree-NodeLabel" transform="translate(99.164,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">2</text></g><g class="toytree-NodeLabel" transform="translate(119.498,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g><g class="toytree-NodeLabel" transform="translate(139.833,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">4</text></g><g class="toytree-NodeLabel" transform="translate(160.167,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">5</text></g><g class="toytree-NodeLabel" transform="translate(180.502,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g><g class="toytree-NodeLabel" transform="translate(200.836,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">7</text></g><g class="toytree-NodeLabel" transform="translate(221.17,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">8</text></g><g class="toytree-NodeLabel" transform="translate(241.505,224.438)"><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">9</text></g><g class="toytree-NodeLabel" transform="translate(88.9968,203.872)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">10</text></g><g class="toytree-NodeLabel" transform="translate(73.746,199.542)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">11</text></g><g class="toytree-NodeLabel" transform="translate(96.6222,104.905)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">12</text></g><g class="toytree-NodeLabel" transform="translate(150,192.544)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">13</text></g><g class="toytree-NodeLabel" transform="translate(231.338,218.693)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">14</text></g><g class="toytree-NodeLabel" transform="translate(216.087,204.874)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">15</text></g><g class="toytree-NodeLabel" transform="translate(198.294,130.754)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">16</text></g><g class="toytree-NodeLabel" transform="translate(174.147,79.0014)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">17</text></g><g class="toytree-NodeLabel" transform="translate(135.385,58.4648)"><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">18</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(58.4952,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(78.8296,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(99.164,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(119.498,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(139.833,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(160.167,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(180.502,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(200.836,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(221.17,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(241.505,224.438)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t679e2d9ed013424cadd0d6349e8a1c17";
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
        })(modules["toyplot.coordinates.Axis"],"tc9ccd79bc0274645976deecea07c70bf",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.051001117988, "min": -0.15401137606070392}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Dark (``d``)
The ``d`` style provides a 'dark mode' base tree style is easy to read on dark backgrounds.


```python
tree.draw(tree_style="d");  # dark-style
```


<div class="toyplot" id="ta39058c053b74e728dc66286a9d41f33" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t16ad9d13567e4c6f8bbeb22d72611ec2"><g class="toyplot-coordinates-Cartesian" id="t9fe8eebc3e114b37a9f15aee940d95da"><clipPath id="t4935e92388434a4f809554e50a3d4bf0"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t4935e92388434a4f809554e50a3d4bf0)"><g class="toytree-mark-Toytree" id="t778f8f991778455b869003bc79ca2b90"><g class="toytree-Edges" style="stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 204.4 204.5 L 204.4 217.8 L 231.5 217.8" id="11,0" style=""></path><path d="M 209.1 191.1 L 209.1 200.0 L 231.5 200.0" id="10,1" style=""></path><path d="M 209.1 191.1 L 209.1 182.1 L 231.5 182.1" id="10,2" style=""></path><path d="M 101.5 184.4 L 101.5 164.3 L 231.5 164.3" id="12,3" style=""></path><path d="M 196.8 137.5 L 196.8 146.4 L 231.5 146.4" id="13,4" style=""></path><path d="M 196.8 137.5 L 196.8 128.6 L 231.5 128.6" id="13,5" style=""></path><path d="M 129.6 95.1 L 129.6 110.7 L 231.5 110.7" id="16,6" style=""></path><path d="M 210.2 79.5 L 210.2 92.9 L 231.5 92.9" id="15,7" style=""></path><path d="M 225.2 66.1 L 225.2 75.0 L 231.5 75.0" id="14,8" style=""></path><path d="M 225.2 66.1 L 225.2 57.2 L 231.5 57.2" id="14,9" style=""></path><path d="M 204.4 204.5 L 204.4 191.1 L 209.1 191.1" id="11,10" style=""></path><path d="M 101.5 184.4 L 101.5 204.5 L 204.4 204.5" id="12,11" style=""></path><path d="M 51.0 150.3 L 51.0 184.4 L 101.5 184.4" id="18,12" style=""></path><path d="M 73.3 116.3 L 73.3 137.5 L 196.8 137.5" id="17,13" style=""></path><path d="M 210.2 79.5 L 210.2 66.1 L 225.2 66.1" id="15,14" style=""></path><path d="M 129.6 95.1 L 129.6 79.5 L 210.2 79.5" id="16,15" style=""></path><path d="M 73.3 116.3 L 73.3 95.1 L 129.6 95.1" id="17,16" style=""></path><path d="M 51.0 150.3 L 51.0 116.3 L 73.3 116.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:none;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(231.495,217.845)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(231.495,199.99)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(231.495,182.136)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(231.495,164.282)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(231.495,146.427)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(231.495,128.573)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(231.495,110.718)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(231.495,92.864)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(231.495,75.0096)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(231.495,57.1552)"><text x="8.0" y="3.066" style="fill:rgb(90.6%,54.1%,76.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Bootstrap (``b``)
The bootstrap style uses the 'support' feature to map edge widths to thicker values for higher supported edges.


```python
supports = dict(
    zip(
        range(10, 17),
        [
            100,
            50,
            100,
            100,
            100,
            100,
            100,
        ],
    )
)
tree.set_node_data("support", supports).draw(tree_style="b");  # boostrap-style
```


<div class="toyplot" id="ta9547603e9894a798feaf7383e5354a2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t442bab99b3324c4987e2a8e8a5b32daf"><g class="toyplot-coordinates-Cartesian" id="t064409eab63d4919a24ce7fdb92f395c"><clipPath id="tb5abf1c9df9e4422b23511fdccb49fed"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tb5abf1c9df9e4422b23511fdccb49fed)"><g class="toytree-mark-Toytree" id="t801c407dd7ac4db7b612c72d6838c607"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 198.6 204.5 L 198.6 217.8 L 224.7 217.8" id="11,0" style="stroke-width:1.5"></path><path d="M 203.2 191.1 L 203.2 200.0 L 224.7 200.0" id="10,1" style="stroke-width:1.5"></path><path d="M 203.2 191.1 L 203.2 182.1 L 224.7 182.1" id="10,2" style="stroke-width:1.5"></path><path d="M 99.4 184.4 L 99.4 164.3 L 224.7 164.3" id="12,3" style="stroke-width:1.5"></path><path d="M 191.3 137.5 L 191.3 146.4 L 224.7 146.4" id="13,4" style="stroke-width:1.5"></path><path d="M 191.3 137.5 L 191.3 128.6 L 224.7 128.6" id="13,5" style="stroke-width:1.5"></path><path d="M 126.5 95.1 L 126.5 110.7 L 224.7 110.7" id="16,6" style="stroke-width:1.5"></path><path d="M 204.2 79.5 L 204.2 92.9 L 224.7 92.9" id="15,7" style="stroke-width:1.5"></path><path d="M 218.7 66.1 L 218.7 75.0 L 224.7 75.0" id="14,8" style="stroke-width:1.5"></path><path d="M 218.7 66.1 L 218.7 57.2 L 224.7 57.2" id="14,9" style="stroke-width:1.5"></path><path d="M 198.6 204.5 L 198.6 191.1 L 203.2 191.1" id="11,10" style="stroke-width:4.0"></path><path d="M 99.4 184.4 L 99.4 204.5 L 198.6 204.5" id="12,11" style="stroke-width:1.5"></path><path d="M 50.7 150.3 L 50.7 184.4 L 99.4 184.4" id="18,12" style="stroke-width:4.0"></path><path d="M 72.3 116.3 L 72.3 137.5 L 191.3 137.5" id="17,13" style="stroke-width:4.0"></path><path d="M 204.2 79.5 L 204.2 66.1 L 218.7 66.1" id="15,14" style="stroke-width:4.0"></path><path d="M 126.5 95.1 L 126.5 79.5 L 204.2 79.5" id="16,15" style="stroke-width:4.0"></path><path d="M 72.3 116.3 L 72.3 95.1 L 126.5 95.1" id="17,16" style="stroke-width:4.0"></path><path d="M 50.7 150.3 L 50.7 116.3 L 72.3 116.3" id="18,17" style="stroke-width:1.5"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.722,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.722,199.99)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.722,182.136)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.722,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.722,146.427)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.722,128.573)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.722,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.722,92.864)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.722,75.0096)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.722,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Umlaut (``o``)
Just a visually interesting style.


```python
tree.draw(tree_style="o");  # umlaut-style
```


<div class="toyplot" id="tc2cf27a0e6b24728b40f98514f1b7e03" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3a6964033b514c5f85908d13439afff9"><g class="toyplot-coordinates-Cartesian" id="t4ae38ec127df4e1b9960d6682f0e3a45"><clipPath id="t94c25dcba2474ce4bfe5df0bb69e8743"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t94c25dcba2474ce4bfe5df0bb69e8743)"><g class="toytree-mark-Toytree" id="t99a723efd47a4b068308866ee01c7dbc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2;fill:none"><path d="M 199.1 204.4 L 224.4 217.8" id="11,0" style=""></path><path d="M 203.5 191.0 L 224.4 200.0" id="10,1" style=""></path><path d="M 203.5 191.0 L 224.4 182.1" id="10,2" style=""></path><path d="M 102.8 184.3 L 224.4 164.3" id="12,3" style=""></path><path d="M 192.0 137.5 L 224.4 146.4" id="13,4" style=""></path><path d="M 192.0 137.5 L 224.4 128.6" id="13,5" style=""></path><path d="M 129.1 95.1 L 224.4 110.7" id="16,6" style=""></path><path d="M 204.5 79.5 L 224.4 92.9" id="15,7" style=""></path><path d="M 218.6 66.1 L 224.4 75.0" id="14,8" style=""></path><path d="M 218.6 66.1 L 224.4 57.2" id="14,9" style=""></path><path d="M 199.1 204.4 L 203.5 191.0" id="11,10" style=""></path><path d="M 102.8 184.3 L 199.1 204.4" id="12,11" style=""></path><path d="M 55.5 150.3 L 102.8 184.3" id="18,12" style=""></path><path d="M 76.4 116.3 L 192.0 137.5" id="17,13" style=""></path><path d="M 204.5 79.5 L 218.6 66.1" id="15,14" style=""></path><path d="M 129.1 95.1 L 204.5 79.5" id="16,15" style=""></path><path d="M 76.4 116.3 L 129.1 95.1" id="17,16" style=""></path><path d="M 55.5 150.3 L 76.4 116.3" id="18,17" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 224.4 217.8 L 224.4 217.8"></path><path d="M 224.4 200.0 L 224.4 200.0"></path><path d="M 224.4 182.1 L 224.4 182.1"></path><path d="M 224.4 164.3 L 224.4 164.3"></path><path d="M 224.4 146.4 L 224.4 146.4"></path><path d="M 224.4 128.6 L 224.4 128.6"></path><path d="M 224.4 110.7 L 224.4 110.7"></path><path d="M 224.4 92.9 L 224.4 92.9"></path><path d="M 224.4 75.0 L 224.4 75.0"></path><path d="M 224.4 57.2 L 224.4 57.2"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(10.6%,62.0%,46.7%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.481,191.036)"><circle r="4.0"></circle></g><g id="Node-11" transform="translate(199.074,204.42)"><circle r="4.0"></circle></g><g id="Node-12" transform="translate(102.751,184.344)"><circle r="4.0"></circle></g><g id="Node-13" transform="translate(191.951,137.5)"><circle r="4.0"></circle></g><g id="Node-14" transform="translate(218.567,66.1189)"><circle r="4.0"></circle></g><g id="Node-15" transform="translate(204.501,79.5029)"><circle r="4.0"></circle></g><g id="Node-16" transform="translate(129.06,95.1175)"><circle r="4.0"></circle></g><g id="Node-17" transform="translate(76.385,116.309)"><circle r="4.0"></circle></g><g id="Node-18" transform="translate(55.4824,150.326)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.414,217.804)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.414,199.958)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.414,182.113)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.414,164.268)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.414,146.423)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.414,128.577)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.414,110.732)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.414,92.8868)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.414,75.0416)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.414,57.1963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Reusable styles

Collect drawing arguments in a dictionary and pass it to each call with `tree.draw(**mystyle)`. A drawing starts from a fresh default or the selected built-in style; styling choices are not stored on the tree for future drawings.

See [Reusable styles](drawing-basics.md#reusable-styles) for applying the same dictionary to multiple trees.


```python
# define a re-usable style dictionary
mystyle = {
    "layout": "d",
    "edge_type": "p",
    "edge_style": {
        "stroke": "black",
        "stroke-width": 2.5,
    },
    "tip_labels_align": True,
    "tip_labels_colors": "darkcyan",
    "tip_labels_style": {"font-size": "15px"},
    "node_labels": False,
    "node_sizes": 8,
    "node_colors": "goldenrod",
    "node_mask": False,
}

# apply the custom treestyle dict to a drawing
tree.draw(**mystyle);
```


<div class="toyplot" id="t13a82b9fe8384a50929f9c2eeebcf9f2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="307.0px" height="300.0px" viewBox="0 0 307.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8e687ea33cee465f8b2e07eef9fffdf6"><g class="toyplot-coordinates-Cartesian" id="t6a17f80c401e4400bc8e57988f571eda"><clipPath id="t826f2305f1df41628b09040e7cb517ed"><rect x="35.0" y="35.0" width="237.0" height="230.0"></rect></clipPath><g clip-path="url(#t826f2305f1df41628b09040e7cb517ed)"><g class="toytree-mark-Toytree" id="t63cccb9edae54bea8f1aacc76985a43e"><g class="toytree-Edges" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.5;fill:none"><path d="M 74.7 196.8 L 59.0 196.8 L 59.0 221.8" id="11,0" style=""></path><path d="M 90.5 201.2 L 80.0 201.2 L 80.0 221.8" id="10,1" style=""></path><path d="M 90.5 201.2 L 101.0 201.2 L 101.0 221.8" id="10,2" style=""></path><path d="M 98.4 102.0 L 122.0 102.0 L 122.0 221.8" id="12,3" style=""></path><path d="M 153.5 189.8 L 143.0 189.8 L 143.0 221.8" id="13,4" style=""></path><path d="M 153.5 189.8 L 164.0 189.8 L 164.0 221.8" id="13,5" style=""></path><path d="M 203.4 127.9 L 185.0 127.9 L 185.0 221.8" id="16,6" style=""></path><path d="M 221.8 202.2 L 206.0 202.2 L 206.0 221.8" id="15,7" style=""></path><path d="M 237.5 216.0 L 227.0 216.0 L 227.0 221.8" id="14,8" style=""></path><path d="M 237.5 216.0 L 248.0 216.0 L 248.0 221.8" id="14,9" style=""></path><path d="M 74.7 196.8 L 90.5 196.8 L 90.5 201.2" id="11,10" style=""></path><path d="M 98.4 102.0 L 74.7 102.0 L 74.7 196.8" id="12,11" style=""></path><path d="M 138.4 55.5 L 98.4 55.5 L 98.4 102.0" id="18,12" style=""></path><path d="M 178.4 76.1 L 153.5 76.1 L 153.5 189.8" id="17,13" style=""></path><path d="M 221.8 202.2 L 237.5 202.2 L 237.5 216.0" id="15,14" style=""></path><path d="M 203.4 127.9 L 221.8 127.9 L 221.8 202.2" id="16,15" style=""></path><path d="M 178.4 76.1 L 203.4 76.1 L 203.4 127.9" id="17,16" style=""></path><path d="M 138.4 55.5 L 178.4 55.5 L 178.4 76.1" id="18,17" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 59.0 221.8 L 59.0 221.8"></path><path d="M 80.0 221.8 L 80.0 221.8"></path><path d="M 101.0 221.8 L 101.0 221.8"></path><path d="M 122.0 221.8 L 122.0 221.8"></path><path d="M 143.0 221.8 L 143.0 221.8"></path><path d="M 164.0 221.8 L 164.0 221.8"></path><path d="M 185.0 221.8 L 185.0 221.8"></path><path d="M 206.0 221.8 L 206.0 221.8"></path><path d="M 227.0 221.8 L 227.0 221.8"></path><path d="M 248.0 221.8 L 248.0 221.8"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(85.5%,64.7%,12.5%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(58.9946,221.779)"><circle r="4.0"></circle></g><g id="Node-1" transform="translate(79.9958,221.779)"><circle r="4.0"></circle></g><g id="Node-2" transform="translate(100.997,221.779)"><circle r="4.0"></circle></g><g id="Node-3" transform="translate(121.998,221.779)"><circle r="4.0"></circle></g><g id="Node-4" transform="translate(142.999,221.779)"><circle r="4.0"></circle></g><g id="Node-5" transform="translate(164.001,221.779)"><circle r="4.0"></circle></g><g id="Node-6" transform="translate(185.002,221.779)"><circle r="4.0"></circle></g><g id="Node-7" transform="translate(206.003,221.779)"><circle r="4.0"></circle></g><g id="Node-8" transform="translate(227.004,221.779)"><circle r="4.0"></circle></g><g id="Node-9" transform="translate(248.005,221.779)"><circle r="4.0"></circle></g><g id="Node-10" transform="translate(90.4964,201.172)"><circle r="4.0"></circle></g><g id="Node-11" transform="translate(74.7455,196.834)"><circle r="4.0"></circle></g><g id="Node-12" transform="translate(98.3718,102.01)"><circle r="4.0"></circle></g><g id="Node-13" transform="translate(153.5,189.822)"><circle r="4.0"></circle></g><g id="Node-14" transform="translate(237.505,216.023)"><circle r="4.0"></circle></g><g id="Node-15" transform="translate(221.754,202.176)"><circle r="4.0"></circle></g><g id="Node-16" transform="translate(203.378,127.91)"><circle r="4.0"></circle></g><g id="Node-17" transform="translate(178.439,76.055)"><circle r="4.0"></circle></g><g id="Node-18" transform="translate(138.405,55.4779)"><circle r="4.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;font-family:Helvetica;font-size:15px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(58.9946,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(79.9958,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(100.997,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(121.998,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(142.999,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(164.001,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(185.002,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(206.003,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(227.004,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(248.005,221.779)rotate(90)"><text x="15.0" y="3.8324999999999996" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:15.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Viewing style settings

You can inspect a built-in style object to see its starting settings. This object describes a drawing preset; it is not a persistent attribute of a tree.


```python
from toytree.core.style_types import TreeStyleU

```


```python
TreeStyleU()

```




    <toytree.core.style_types.TreeStyleU at 0x77acd208cbc0>
