<div class="nb-md-page-hook" aria-hidden="true"></div>

# Range-mapping
Range mapping is a convenient method and syntax that allows for transforming/projecting raw data values, which may be composed of very small or very large values, into a range of values that is more appropriate for visualization, such as pixel size units. This is especially useful when wanting to visualize a range of data values on a tree as a distribution of node sizes or edge widths. (See [Color-Mapping](color-mapping.md) for a similar implementation to project discrete or continuous data values to a color map.)


```python
import numpy as np

import toytree
```

<div class="admonition tip">
  <p class="admonition-title">Take Home</p>
  <p>
      Range mapping allows you to easily project data values into an appropriate range of pixel sizes to enter as arguments to drawing functions. This is done by entering the data feature to be range-mapped as a tuple in the format: <b>(feature, min_value, max_value, nan_value)</b>.
  </p>
</div>


```python
# example: map node sizes to node idx values in range (12-25) px
tree = toytree.rtree.birth_death_conditioned_tree(10, seed=123, crown_age=1.0)
tree.draw(ts="s", node_sizes=("idx", 12, 25));
```


<div class="toyplot" id="te437d913332743e19d8a9a582f0da306" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="309.875px" viewBox="0 0 300.0 309.875" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="teef8806ce50a44a29e53f7013a7c9555"><g class="toyplot-coordinates-Cartesian" id="t9045b202aeeb43acafc4a082bf8ae44b"><clipPath id="t5afe5cf677674b8585306380e736f8a0"><rect x="35.0" y="35.0" width="230.0" height="239.875"></rect></clipPath><g clip-path="url(#t5afe5cf677674b8585306380e736f8a0)"><g class="toytree-mark-Toytree" id="tdc718cec6a0f4221bf13ac30363870ae"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 160.3 236.4 L 160.3 252.4 L 224.5 252.4" id="11,0" style=""></path><path d="M 192.4 220.4 L 192.4 231.1 L 224.5 231.1" id="10,1" style=""></path><path d="M 192.4 220.4 L 192.4 209.8 L 224.5 209.8" id="10,2" style=""></path><path d="M 128.1 212.5 L 128.1 188.5 L 224.5 188.5" id="12,3" style=""></path><path d="M 192.4 156.6 L 192.4 167.2 L 224.5 167.2" id="13,4" style=""></path><path d="M 192.4 156.6 L 192.4 145.9 L 224.5 145.9" id="13,5" style=""></path><path d="M 128.1 106.0 L 128.1 124.6 L 224.5 124.6" id="16,6" style=""></path><path d="M 160.3 87.4 L 160.3 103.3 L 224.5 103.3" id="15,7" style=""></path><path d="M 192.4 71.4 L 192.4 82.0 L 224.5 82.0" id="14,8" style=""></path><path d="M 192.4 71.4 L 192.4 60.7 L 224.5 60.7" id="14,9" style=""></path><path d="M 160.3 236.4 L 160.3 220.4 L 192.4 220.4" id="11,10" style=""></path><path d="M 128.1 212.5 L 128.1 236.4 L 160.3 236.4" id="12,11" style=""></path><path d="M 63.9 171.9 L 63.9 212.5 L 128.1 212.5" id="18,12" style=""></path><path d="M 96.0 131.3 L 96.0 156.6 L 192.4 156.6" id="17,13" style=""></path><path d="M 160.3 87.4 L 160.3 71.4 L 192.4 71.4" id="15,14" style=""></path><path d="M 128.1 106.0 L 128.1 87.4 L 160.3 87.4" id="16,15" style=""></path><path d="M 96.0 131.3 L 96.0 106.0 L 128.1 106.0" id="17,16" style=""></path><path d="M 63.9 171.9 L 63.9 131.3 L 96.0 131.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" transform="translate(224.493,252.38)"><circle r="6.0"></circle></g><g id="Node-1" transform="translate(224.493,231.087)"><circle r="6.361111111111111"></circle></g><g id="Node-2" transform="translate(224.493,209.794)"><circle r="6.722222222222222"></circle></g><g id="Node-3" transform="translate(224.493,188.501)"><circle r="7.083333333333333"></circle></g><g id="Node-4" transform="translate(224.493,167.208)"><circle r="7.444444444444445"></circle></g><g id="Node-5" transform="translate(224.493,145.915)"><circle r="7.805555555555555"></circle></g><g id="Node-6" transform="translate(224.493,124.622)"><circle r="8.166666666666666"></circle></g><g id="Node-7" transform="translate(224.493,103.329)"><circle r="8.527777777777779"></circle></g><g id="Node-8" transform="translate(224.493,82.0364)"><circle r="8.88888888888889"></circle></g><g id="Node-9" transform="translate(224.493,60.7435)"><circle r="9.25"></circle></g><g id="Node-10" transform="translate(192.377,220.44)"><circle r="9.61111111111111"></circle></g><g id="Node-11" transform="translate(160.261,236.41)"><circle r="9.972222222222221"></circle></g><g id="Node-12" transform="translate(128.144,212.455)"><circle r="10.333333333333332"></circle></g><g id="Node-13" transform="translate(192.377,156.562)"><circle r="10.694444444444445"></circle></g><g id="Node-14" transform="translate(192.377,71.39)"><circle r="11.055555555555555"></circle></g><g id="Node-15" transform="translate(160.261,87.3597)"><circle r="11.416666666666668"></circle></g><g id="Node-16" transform="translate(128.144,105.991)"><circle r="11.777777777777779"></circle></g><g id="Node-17" transform="translate(96.0284,131.276)"><circle r="12.13888888888889"></circle></g><g id="Node-18" transform="translate(63.9123,171.866)"><circle r="12.5"></circle></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(224.493,252.38)"><title>idx: 0
dist: 0.15000230316
support: nan
height: 0
origin_age: nan
name: r2</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0</text></g><g class="toytree-NodeLabel" transform="translate(224.493,231.087)"><title>idx: 1
dist: 0.123915162285
support: nan
height: 0
origin_age: nan
name: r1</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">1</text></g><g class="toytree-NodeLabel" transform="translate(224.493,209.794)"><title>idx: 2
dist: 0.123915162285
support: nan
height: 0
origin_age: nan
name: r0</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">2</text></g><g class="toytree-NodeLabel" transform="translate(224.493,188.501)"><title>idx: 3
dist: 0.720192907961
support: nan
height: 0
origin_age: nan
name: r6</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g><g class="toytree-NodeLabel" transform="translate(224.493,167.208)"><title>idx: 4
dist: 0.192163869308
support: nan
height: 0
origin_age: nan
name: r7</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">4</text></g><g class="toytree-NodeLabel" transform="translate(224.493,145.915)"><title>idx: 5
dist: 0.192163869308
support: nan
height: 0
origin_age: nan
name: r3</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">5</text></g><g class="toytree-NodeLabel" transform="translate(224.493,124.622)"><title>idx: 6
dist: 0.564452588368
support: nan
height: 0
origin_age: nan
name: r4</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g><g class="toytree-NodeLabel" transform="translate(224.493,103.329)"><title>idx: 7
dist: 0.117875993534
support: nan
height: 0
origin_age: nan
name: r8</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">7</text></g><g class="toytree-NodeLabel" transform="translate(224.493,82.0364)"><title>idx: 8
dist: 0.0346135697369
support: nan
height: 0
origin_age: nan
name: r9</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">8</text></g><g class="toytree-NodeLabel" transform="translate(224.493,60.7435)"><title>idx: 9
dist: 0.0346135697369
support: nan
height: 0
origin_age: nan
name: r5</title><text x="-2.5020000000000002" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">9</text></g><g class="toytree-NodeLabel" transform="translate(192.377,220.44)"><title>idx: 10
dist: 0.0260871408744
support: nan
height: 0.123915162285
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">10</text></g><g class="toytree-NodeLabel" transform="translate(160.261,236.41)"><title>idx: 11
dist: 0.570190604801
support: nan
height: 0.15000230316
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">11</text></g><g class="toytree-NodeLabel" transform="translate(128.144,212.455)"><title>idx: 12
dist: 0.279807092039
support: nan
height: 0.720192907961
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">12</text></g><g class="toytree-NodeLabel" transform="translate(192.377,156.562)"><title>idx: 13
dist: 0.68410204045
support: nan
height: 0.192163869308
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">13</text></g><g class="toytree-NodeLabel" transform="translate(192.377,71.39)"><title>idx: 14
dist: 0.0832624237969
support: nan
height: 0.0346135697369
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">14</text></g><g class="toytree-NodeLabel" transform="translate(160.261,87.3597)"><title>idx: 15
dist: 0.446576594834
support: nan
height: 0.117875993534
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">15</text></g><g class="toytree-NodeLabel" transform="translate(128.144,105.991)"><title>idx: 16
dist: 0.31181332139
support: nan
height: 0.564452588368
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">16</text></g><g class="toytree-NodeLabel" transform="translate(96.0284,131.276)"><title>idx: 17
dist: 0.123734090242
support: nan
height: 0.876265909758
origin_age: nan
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">17</text></g><g class="toytree-NodeLabel" transform="translate(63.9123,171.866)"><title>idx: 18
dist: 0
support: nan
height: 1
origin_age: None
name: </title><text x="-5.0040000000000004" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">18</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.493,252.38)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.493,231.087)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.493,209.794)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.493,188.501)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.493,167.208)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.493,145.915)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.493,124.622)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.493,103.329)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.493,82.0364)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.493,60.7435)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Example Data
To demonstrate range-mapping we will use a 10 tip birth-death tree with three data features assigned to Nodes of the tree. The first feature "X" contains small float values randomly drawn from the interval (0-1). The second feature contains large float values randomly drawn from the interval (100-1000). And the third feature contains the same data as feature "X", but with missing values for many nodes.


```python
tree = toytree.rtree.birth_death_conditioned_tree(10, seed=123, crown_age=1.0)
rng = np.random.default_rng(seed=123)
tree.set_node_data("X", rng.uniform(0, 1, tree.nnodes), inplace=True)
tree.set_node_data("Y", rng.uniform(1e2, 1e3, tree.nnodes), inplace=True)
tree.set_node_data("Z", {i: i.X for i in tree[12:]}, inplace=True);
```


```python
tree.get_node_data(["X", "Y", "Z"])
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
      <th>X</th>
      <th>Y</th>
      <th>Z</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0.682352</td>
      <td>566.348533</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0.053821</td>
      <td>308.400062</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0.220360</td>
      <td>249.313594</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0.184372</td>
      <td>548.010072</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0.175906</td>
      <td>624.452177</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>5</th>
      <td>0.812095</td>
      <td>265.904189</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>6</th>
      <td>0.923345</td>
      <td>113.405425</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>7</th>
      <td>0.276574</td>
      <td>524.019906</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>8</th>
      <td>0.819755</td>
      <td>755.418995</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>9</th>
      <td>0.889893</td>
      <td>926.740443</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>10</th>
      <td>0.512970</td>
      <td>662.980605</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>11</th>
      <td>0.244965</td>
      <td>925.410315</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>12</th>
      <td>0.824242</td>
      <td>878.221226</td>
      <td>0.824242</td>
    </tr>
    <tr>
      <th>13</th>
      <td>0.213763</td>
      <td>296.328586</td>
      <td>0.213763</td>
    </tr>
    <tr>
      <th>14</th>
      <td>0.741467</td>
      <td>879.514688</td>
      <td>0.741467</td>
    </tr>
    <tr>
      <th>15</th>
      <td>0.629940</td>
      <td>757.676743</td>
      <td>0.629940</td>
    </tr>
    <tr>
      <th>16</th>
      <td>0.927407</td>
      <td>350.078761</td>
      <td>0.927407</td>
    </tr>
    <tr>
      <th>17</th>
      <td>0.231908</td>
      <td>817.339198</td>
      <td>0.231908</td>
    </tr>
    <tr>
      <th>18</th>
      <td>0.799125</td>
      <td>878.699542</td>
      <td>0.799125</td>
    </tr>
  </tbody>
</table>
</div>



## Visualizing Raw Data
As we can see in the examples below, the features "X", "Y" and "Z" do not serve well as arguments to the draw function to designate size of node markers. Either the markers are too small to see or too large such that they obscure the entire plot. One solution to this problem would be to call `get_node_data` on the feature to extract the data and then either multiply or divide the values by a constant to transform them into a more reasonable pixel size range. While this can be done, *range-mapping* provides a more convenient solution, explained below.


```python
# raw "X" data values are too small to use for node_sizes
tree.draw(node_sizes="X");
```


<div class="toyplot" id="t9c0433c3354f44ada7a1f880c0b0f6ce" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t633ef7aa871f43dd8712a3eecde21361"><g class="toyplot-coordinates-Cartesian" id="tdffd7e5cf9c24f32a26078a7bbe12cb4"><clipPath id="t4160b230af8146d4ba82d048b2e42212"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t4160b230af8146d4ba82d048b2e42212)"><g class="toytree-mark-Toytree" id="t6070656edd254785aa0991b59060919b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 198.8 204.5 L 198.8 217.8 L 224.8 217.8" id="11,0" style=""></path><path d="M 203.3 191.1 L 203.3 200.0 L 224.8 200.0" id="10,1" style=""></path><path d="M 203.3 191.1 L 203.3 182.1 L 224.8 182.1" id="10,2" style=""></path><path d="M 100.2 184.4 L 100.2 164.3 L 224.8 164.3" id="12,3" style=""></path><path d="M 191.5 137.5 L 191.5 146.4 L 224.8 146.4" id="13,4" style=""></path><path d="M 191.5 137.5 L 191.5 128.6 L 224.8 128.6" id="13,5" style=""></path><path d="M 127.2 95.1 L 127.2 110.7 L 224.8 110.7" id="16,6" style=""></path><path d="M 204.4 79.5 L 204.4 92.9 L 224.8 92.9" id="15,7" style=""></path><path d="M 218.8 66.1 L 218.8 75.0 L 224.8 75.0" id="14,8" style=""></path><path d="M 218.8 66.1 L 218.8 57.2 L 224.8 57.2" id="14,9" style=""></path><path d="M 198.8 204.5 L 198.8 191.1 L 203.3 191.1" id="11,10" style=""></path><path d="M 100.2 184.4 L 100.2 204.5 L 198.8 204.5" id="12,11" style=""></path><path d="M 51.9 150.3 L 51.9 184.4 L 100.2 184.4" id="18,12" style=""></path><path d="M 73.3 116.3 L 73.3 137.5 L 191.5 137.5" id="17,13" style=""></path><path d="M 204.4 79.5 L 204.4 66.1 L 218.8 66.1" id="15,14" style=""></path><path d="M 127.2 95.1 L 127.2 79.5 L 204.4 79.5" id="16,15" style=""></path><path d="M 73.3 116.3 L 73.3 95.1 L 127.2 95.1" id="17,16" style=""></path><path d="M 51.9 150.3 L 51.9 116.3 L 73.3 116.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.33,191.063)"><circle r="0.25648522761476594"></circle></g><g id="Node-11" transform="translate(198.82,204.454)"><circle r="0.12248230053439824"></circle></g><g id="Node-12" transform="translate(100.243,184.368)"><circle r="0.41212079804870566"></circle></g><g id="Node-13" transform="translate(191.531,137.5)"><circle r="0.10688148168754774"></circle></g><g id="Node-14" transform="translate(218.769,66.0824)"><circle r="0.37073352611735483"></circle></g><g id="Node-15" transform="translate(204.375,79.4732)"><circle r="0.3149701022948404"></circle></g><g id="Node-16" transform="translate(127.168,95.0958)"><circle r="0.4637036292625835"></circle></g><g id="Node-17" transform="translate(73.2602,116.298)"><circle r="0.11595409430320941"></circle></g><g id="Node-18" transform="translate(51.8684,150.333)"><circle r="0.39956256431004145"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.754,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.754,199.99)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.754,182.136)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.754,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.754,146.427)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.754,128.573)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.754,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.754,92.864)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.754,75.0096)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.754,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# raw "Y" data values are too large to use for node_sizes
tree.draw(node_sizes="Y", height=350, width=350);
```


<div class="toyplot" id="t5a04aff37a8a4d3db5fc4543f203b4db" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="350.0px" height="350.0px" viewBox="0 0 350.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t05c72fe16bac48f38ff86ffd028fbea1"><g class="toyplot-coordinates-Cartesian" id="t38e9eaa2d6814d76ad4f83c4848ad8fc"><clipPath id="tade43ecfb3e045bf93636a76309b2b94"><rect x="35.0" y="35.0" width="280.0" height="280.0"></rect></clipPath><g clip-path="url(#tade43ecfb3e045bf93636a76309b2b94)"><g class="toytree-mark-Toytree" id="td2148a58546d46e3a75306fc726c0675"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 175.0 175.1 L 175.0 175.1 L 175.0 175.1" id="11,0" style=""></path><path d="M 175.0 175.1 L 175.0 175.1 L 175.0 175.1" id="10,1" style=""></path><path d="M 175.0 175.1 L 175.0 175.1 L 175.0 175.1" id="10,2" style=""></path><path d="M 174.9 175.1 L 174.9 175.0 L 175.0 175.0" id="12,3" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="13,4" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="13,5" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="16,6" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="15,7" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="14,8" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="14,9" style=""></path><path d="M 175.0 175.1 L 175.0 175.1 L 175.0 175.1" id="11,10" style=""></path><path d="M 174.9 175.1 L 174.9 175.1 L 175.0 175.1" id="12,11" style=""></path><path d="M 174.9 175.0 L 174.9 175.1 L 174.9 175.1" id="18,12" style=""></path><path d="M 174.9 175.0 L 174.9 175.0 L 175.0 175.0" id="17,13" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="15,14" style=""></path><path d="M 175.0 175.0 L 175.0 175.0 L 175.0 175.0" id="16,15" style=""></path><path d="M 174.9 175.0 L 174.9 175.0 L 175.0 175.0" id="17,16" style=""></path><path d="M 174.9 175.0 L 174.9 175.0 L 174.9 175.0" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(174.991,175.059)"><circle r="331.4903025809588"></circle></g><g id="Node-11" transform="translate(174.989,175.065)"><circle r="462.70515764642107"></circle></g><g id="Node-12" transform="translate(174.947,175.056)"><circle r="439.1106129921987"></circle></g><g id="Node-13" transform="translate(174.986,175.035)"><circle r="148.16429296249459"></circle></g><g id="Node-14" transform="translate(174.997,175.004)"><circle r="439.7573438322093"></circle></g><g id="Node-15" transform="translate(174.991,175.01)"><circle r="378.8383713670642"></circle></g><g id="Node-16" transform="translate(174.958,175.017)"><circle r="175.0393806345175"></circle></g><g id="Node-17" transform="translate(174.936,175.026)"><circle r="408.66959893255904"></circle></g><g id="Node-18" transform="translate(174.926,175.041)"><circle r="439.3497707796814"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(175,175.071)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(175,175.063)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(175,175.055)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(175,175.047)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(175,175.039)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(175,175.032)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(175,175.024)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(175,175.016)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(175,175.008)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(175,175)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Using Range Mapping
Range mapping allows you to project a set of values into a new range while still preserving the relative differences among values. For example, the data in feature "X" ranges from about 0.05 to 0.95, all of which is too small for visualization. Using range mapping we can project these values so that the smallest value is 5, the largest value is 15, and all intermediate values are projected to the appropriate relative position between these min and max values.

### Tuple syntax
**Range mapping is designated by using the tuple syntax `(feature name, min_value, max_value, nan_value)`.** The feature name is the only required argument. Node sizes default to `(5, 20, 0)` for the two endpoints and missing replacement; edge widths default to `(2, 5, 0)`. These defaults depend on the drawing option, not the name of your feature. Extra tuple arguments are rejected.


```python
# project "X" values to pixel range using auto args for min,max,nan
tree.draw(node_sizes=("X",));
```


<div class="toyplot" id="t1117755ab2fa4cb79b2f006cbf0b99ff" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="304.98738750952964px" viewBox="0 0 300.0 304.98738750952964" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t50c142ac17a742ae9b18f23f02b51366"><g class="toyplot-coordinates-Cartesian" id="t2d300757ebd54c17afa31ed7e65968a6"><clipPath id="t001bd12c354b4aa2903e499eab046979"><rect x="35.0" y="35.0" width="230.0" height="234.98738750952964"></rect></clipPath><g clip-path="url(#t001bd12c354b4aa2903e499eab046979)"><g class="toytree-mark-Toytree" id="tb0c5f5c155cd41069189974e4840c018"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.8 230.2 L 199.8 245.6 L 224.5 245.6" id="11,0" style=""></path><path d="M 204.1 214.9 L 204.1 225.1 L 224.5 225.1" id="10,1" style=""></path><path d="M 204.1 214.9 L 204.1 204.6 L 224.5 204.6" id="10,2" style=""></path><path d="M 106.3 207.2 L 106.3 184.1 L 224.5 184.1" id="12,3" style=""></path><path d="M 192.9 153.4 L 192.9 163.6 L 224.5 163.6" id="13,4" style=""></path><path d="M 192.9 153.4 L 192.9 143.1 L 224.5 143.1" id="13,5" style=""></path><path d="M 131.8 104.7 L 131.8 122.6 L 224.5 122.6" id="16,6" style=""></path><path d="M 205.1 86.8 L 205.1 102.2 L 224.5 102.2" id="15,7" style=""></path><path d="M 218.8 71.4 L 218.8 81.7 L 224.5 81.7" id="14,8" style=""></path><path d="M 218.8 71.4 L 218.8 61.2 L 224.5 61.2" id="14,9" style=""></path><path d="M 199.8 230.2 L 199.8 214.9 L 204.1 214.9" id="11,10" style=""></path><path d="M 106.3 207.2 L 106.3 230.2 L 199.8 230.2" id="12,11" style=""></path><path d="M 60.3 168.1 L 60.3 207.2 L 106.3 207.2" id="18,12" style=""></path><path d="M 80.7 129.0 L 80.7 153.4 L 192.9 153.4" id="17,13" style=""></path><path d="M 205.1 86.8 L 205.1 71.4 L 218.8 71.4" id="15,14" style=""></path><path d="M 131.8 104.7 L 131.8 86.8 L 205.1 86.8" id="16,15" style=""></path><path d="M 80.7 129.0 L 80.7 104.7 L 131.8 104.7" id="17,16" style=""></path><path d="M 60.3 168.1 L 60.3 129.0 L 80.7 129.0" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(204.12,214.861)"><circle r="6.441935686048529"></circle></g><g id="Node-11" transform="translate(199.839,230.23)"><circle r="4.141025009109528"></circle></g><g id="Node-12" transform="translate(106.267,207.176)"><circle r="9.114291831733112"></circle></g><g id="Node-13" transform="translate(192.92,153.384)"><circle r="3.8731495870138533"></circle></g><g id="Node-14" transform="translate(218.775,71.414)"><circle r="8.403647534992414"></circle></g><g id="Node-15" transform="translate(205.111,86.7833)"><circle r="7.446156082742668"></circle></g><g id="Node-16" transform="translate(131.825,104.714)"><circle r="10.0"></circle></g><g id="Node-17" transform="translate(80.6542,129.049)"><circle r="4.0289317903577215"></circle></g><g id="Node-18" transform="translate(60.3486,168.113)"><circle r="8.898659421886883"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.456,245.6)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.456,225.107)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.456,204.615)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.456,184.122)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.456,163.63)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.456,143.138)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.456,122.645)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.456,102.153)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.456,81.6602)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.456,61.1678)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# project very small "X" values to pixel range 5-15
tree.draw(node_sizes=("X", 5, 15));
```


<div class="toyplot" id="t13ebad4068474adaa76d2fa80baf9c59" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="279.59159167301976px" viewBox="0 0 300.0 279.59159167301976" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te01546afb1664f4f8362b2b207ffea92"><g class="toyplot-coordinates-Cartesian" id="t5a554cb4c1cb4d06b6a878118d15309b"><clipPath id="tebd10a3caa8b46c49b439c70cc09b5d8"><rect x="35.0" y="35.0" width="230.0" height="209.59159167301976"></rect></clipPath><g clip-path="url(#tebd10a3caa8b46c49b439c70cc09b5d8)"><g class="toytree-mark-Toytree" id="t0b9b2542fece4aebb068d00137b7523e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.5 208.4 L 199.5 222.0 L 224.4 222.0" id="11,0" style=""></path><path d="M 203.8 194.8 L 203.8 203.9 L 224.4 203.9" id="10,1" style=""></path><path d="M 203.8 194.8 L 203.8 185.7 L 224.4 185.7" id="10,2" style=""></path><path d="M 104.7 188.0 L 104.7 167.6 L 224.4 167.6" id="12,3" style=""></path><path d="M 192.5 140.4 L 192.5 149.5 L 224.4 149.5" id="13,4" style=""></path><path d="M 192.5 140.4 L 192.5 131.3 L 224.4 131.3" id="13,5" style=""></path><path d="M 130.6 97.3 L 130.6 113.2 L 224.4 113.2" id="16,6" style=""></path><path d="M 204.8 81.4 L 204.8 95.1 L 224.4 95.1" id="15,7" style=""></path><path d="M 218.7 67.8 L 218.7 76.9 L 224.4 76.9" id="14,8" style=""></path><path d="M 218.7 67.8 L 218.7 58.8 L 224.4 58.8" id="14,9" style=""></path><path d="M 199.5 208.4 L 199.5 194.8 L 203.8 194.8" id="11,10" style=""></path><path d="M 104.7 188.0 L 104.7 208.4 L 199.5 208.4" id="12,11" style=""></path><path d="M 58.2 153.4 L 58.2 188.0 L 104.7 188.0" id="18,12" style=""></path><path d="M 78.8 118.9 L 78.8 140.4 L 192.5 140.4" id="17,13" style=""></path><path d="M 204.8 81.4 L 204.8 67.8 L 218.7 67.8" id="15,14" style=""></path><path d="M 130.6 97.3 L 130.6 81.4 L 204.8 81.4" id="16,15" style=""></path><path d="M 78.8 118.9 L 78.8 97.3 L 130.6 97.3" id="17,16" style=""></path><path d="M 58.2 153.4 L 58.2 118.9 L 78.8 118.9" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.841,194.796)"><circle r="5.127957124032353"></circle></g><g id="Node-11" transform="translate(199.505,208.398)"><circle r="3.5940166727396856"></circle></g><g id="Node-12" transform="translate(104.737,187.995)"><circle r="6.909527887822074"></circle></g><g id="Node-13" transform="translate(192.498,140.389)"><circle r="3.415433058009236"></circle></g><g id="Node-14" transform="translate(218.683,67.847)"><circle r="6.435765023328276"></circle></g><g id="Node-15" transform="translate(204.845,81.4487)"><circle r="5.797437388495112"></circle></g><g id="Node-16" transform="translate(130.622,97.3173)"><circle r="7.5"></circle></g><g id="Node-17" transform="translate(78.7973,118.853)"><circle r="3.519287860238481"></circle></g><g id="Node-18" transform="translate(58.2322,153.424)"><circle r="6.76577294792459"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.436,221.999)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.436,203.864)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.436,185.728)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.436,167.593)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.436,149.457)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.436,131.322)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.436,113.186)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.436,95.0504)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.436,76.9148)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.436,58.7792)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# project very large "Y" values to pixel range 5-15
tree.draw(node_sizes=("Y", 5, 15));
```


<div class="toyplot" id="t635153ea23e84bbcbdd23b09838d985d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t04783a4252c04679a17cd38b43f0e2d5"><g class="toyplot-coordinates-Cartesian" id="t101137284f274361a4b3c3c287465587"><clipPath id="tcbfd9365428c48bdb5b765fdfc1fd465"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tcbfd9365428c48bdb5b765fdfc1fd465)"><g class="toytree-mark-Toytree" id="tae7d460c6f54467582e605efea635026"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.6 204.6 L 199.6 217.8 L 224.4 217.8" id="11,0" style=""></path><path d="M 203.9 191.3 L 203.9 200.2 L 224.4 200.2" id="10,1" style=""></path><path d="M 203.9 191.3 L 203.9 182.5 L 224.4 182.5" id="10,2" style=""></path><path d="M 105.1 184.7 L 105.1 164.9 L 224.4 164.9" id="12,3" style=""></path><path d="M 192.6 138.4 L 192.6 147.2 L 224.4 147.2" id="13,4" style=""></path><path d="M 192.6 138.4 L 192.6 129.6 L 224.4 129.6" id="13,5" style=""></path><path d="M 130.9 96.5 L 130.9 111.9 L 224.4 111.9" id="16,6" style=""></path><path d="M 204.9 81.1 L 204.9 94.3 L 224.4 94.3" id="15,7" style=""></path><path d="M 218.7 67.8 L 218.7 76.6 L 224.4 76.6" id="14,8" style=""></path><path d="M 218.7 67.8 L 218.7 59.0 L 224.4 59.0" id="14,9" style=""></path><path d="M 199.6 204.6 L 199.6 191.3 L 203.9 191.3" id="11,10" style=""></path><path d="M 105.1 184.7 L 105.1 204.6 L 199.6 204.6" id="12,11" style=""></path><path d="M 58.7 151.1 L 58.7 184.7 L 105.1 184.7" id="18,12" style=""></path><path d="M 79.2 117.4 L 79.2 138.4 L 192.6 138.4" id="17,13" style=""></path><path d="M 204.9 81.1 L 204.9 67.8 L 218.7 67.8" id="15,14" style=""></path><path d="M 130.9 96.5 L 130.9 81.1 L 204.9 81.1" id="16,15" style=""></path><path d="M 79.2 117.4 L 79.2 96.5 L 130.9 96.5" id="17,16" style=""></path><path d="M 58.7 151.1 L 58.7 117.4 L 79.2 117.4" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.898,191.337)"><circle r="5.87852894714209"></circle></g><g id="Node-11" transform="translate(199.574,204.571)"><circle r="7.491823004821459"></circle></g><g id="Node-12" transform="translate(105.052,184.719)"><circle r="7.201726745024372"></circle></g><g id="Node-13" transform="translate(192.585,138.399)"><circle r="3.6245252995521358"></circle></g><g id="Node-14" transform="translate(218.702,67.8164)"><circle r="7.209678337247574"></circle></g><g id="Node-15" transform="translate(204.899,81.0507)"><circle r="6.460676128397667"></circle></g><g id="Node-16" transform="translate(130.87,96.4907)"><circle r="3.9549560211290173"></circle></g><g id="Node-17" transform="translate(79.1797,117.445)"><circle r="6.827452757009448"></circle></g><g id="Node-18" transform="translate(58.668,151.082)"><circle r="7.204667203535728"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.44,217.805)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.44,200.159)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.44,182.514)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.44,164.868)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.44,147.222)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.44,129.576)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.44,111.931)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.44,94.285)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.44,76.6393)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.44,58.9935)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# project very small "Z" values to pixel range 5-15, with NaN values set to 0
tree.draw(node_sizes=("Z", 5, 15, 0));
```


<div class="toyplot" id="td4dea5e8aacb479fa1ead35246ab620a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7a1ea449f8604b28a1db0d366c914269"><g class="toyplot-coordinates-Cartesian" id="td020cb23d8b74c4c96d716bbd8b87091"><clipPath id="t50fa8292c2e14954a0b812da878ff712"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t50fa8292c2e14954a0b812da878ff712)"><g class="toytree-mark-Toytree" id="tf950678fed664781a83de6fa3d40cc60"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.5 204.4 L 199.5 217.8 L 224.4 217.8" id="11,0" style=""></path><path d="M 203.8 191.0 L 203.8 200.0 L 224.4 200.0" id="10,1" style=""></path><path d="M 203.8 191.0 L 203.8 182.1 L 224.4 182.1" id="10,2" style=""></path><path d="M 104.6 184.3 L 104.6 164.3 L 224.4 164.3" id="12,3" style=""></path><path d="M 192.5 137.5 L 192.5 146.4 L 224.4 146.4" id="13,4" style=""></path><path d="M 192.5 137.5 L 192.5 128.6 L 224.4 128.6" id="13,5" style=""></path><path d="M 130.5 95.1 L 130.5 110.7 L 224.4 110.7" id="16,6" style=""></path><path d="M 204.8 79.5 L 204.8 92.9 L 224.4 92.9" id="15,7" style=""></path><path d="M 218.7 66.1 L 218.7 75.0 L 224.4 75.0" id="14,8" style=""></path><path d="M 218.7 66.1 L 218.7 57.2 L 224.4 57.2" id="14,9" style=""></path><path d="M 199.5 204.4 L 199.5 191.0 L 203.8 191.0" id="11,10" style=""></path><path d="M 104.6 184.3 L 104.6 204.4 L 199.5 204.4" id="12,11" style=""></path><path d="M 58.1 150.3 L 58.1 184.3 L 104.6 184.3" id="18,12" style=""></path><path d="M 78.7 116.3 L 78.7 137.5 L 192.5 137.5" id="17,13" style=""></path><path d="M 204.8 79.5 L 204.8 66.1 L 218.7 66.1" id="15,14" style=""></path><path d="M 130.5 95.1 L 130.5 79.5 L 204.8 79.5" id="16,15" style=""></path><path d="M 78.7 116.3 L 78.7 95.1 L 130.5 95.1" id="17,16" style=""></path><path d="M 58.1 150.3 L 58.1 116.3 L 78.7 116.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.82,191.036)"><circle r="0.0"></circle></g><g id="Node-11" transform="translate(199.479,204.42)"><circle r="0.0"></circle></g><g id="Node-12" transform="translate(104.619,184.344)"><circle r="6.777191290332804"></circle></g><g id="Node-13" transform="translate(192.465,137.5)"><circle r="2.5"></circle></g><g id="Node-14" transform="translate(218.676,66.1189)"><circle r="6.1972487025111285"></circle></g><g id="Node-15" transform="translate(204.824,79.5029)"><circle r="5.415859091447427"></circle></g><g id="Node-16" transform="translate(130.529,95.1175)"><circle r="7.5"></circle></g><g id="Node-17" transform="translate(78.6539,116.309)"><circle r="2.6271307383428857"></circle></g><g id="Node-18" transform="translate(58.0688,150.326)"><circle r="6.601217996298087"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.435,217.804)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.435,199.958)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.435,182.113)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.435,164.268)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.435,146.423)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.435,128.577)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.435,110.732)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.435,92.8868)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.435,75.0416)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.435,57.1963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Missing Data Values
Missing attributes, `None`, `np.nan`, and pandas missing sentinels are treated as missing observations. Their default display value is zero; the stored data is unchanged.

`nan_value` is a replacement in the **output range**. For node sizes, zero hides a missing observation's marker and ten gives it a 10px marker; neither estimates a missing trait value. Pass `nan_value=None` to the mapping helper, or use `(feature, min_value, max_value, None)`, if missing observations should raise an error. All-missing input follows the same rule. An empty sequence returns an empty array, even with `nan_value=None`.


```python
tree.draw(node_sizes=("Z", 5, 15, 10));
```


<div class="toyplot" id="tff337275a8e94e6aab677fccf9327317" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb0012f8a360f4a67b8822ceb1d2d842f"><g class="toyplot-coordinates-Cartesian" id="tdfaf483b12b845afac9df4b77552c365"><clipPath id="t25995901d99447f2b9e7c864b9d8c7ce"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t25995901d99447f2b9e7c864b9d8c7ce)"><g class="toytree-mark-Toytree" id="t4206b2e1187443c7bbf7301745b4aa61"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 199.5 204.4 L 199.5 217.8 L 224.4 217.8" id="11,0" style=""></path><path d="M 203.8 191.0 L 203.8 200.0 L 224.4 200.0" id="10,1" style=""></path><path d="M 203.8 191.0 L 203.8 182.1 L 224.4 182.1" id="10,2" style=""></path><path d="M 104.6 184.3 L 104.6 164.3 L 224.4 164.3" id="12,3" style=""></path><path d="M 192.5 137.5 L 192.5 146.4 L 224.4 146.4" id="13,4" style=""></path><path d="M 192.5 137.5 L 192.5 128.6 L 224.4 128.6" id="13,5" style=""></path><path d="M 130.5 95.1 L 130.5 110.7 L 224.4 110.7" id="16,6" style=""></path><path d="M 204.8 79.5 L 204.8 92.9 L 224.4 92.9" id="15,7" style=""></path><path d="M 218.7 66.1 L 218.7 75.0 L 224.4 75.0" id="14,8" style=""></path><path d="M 218.7 66.1 L 218.7 57.2 L 224.4 57.2" id="14,9" style=""></path><path d="M 199.5 204.4 L 199.5 191.0 L 203.8 191.0" id="11,10" style=""></path><path d="M 104.6 184.3 L 104.6 204.4 L 199.5 204.4" id="12,11" style=""></path><path d="M 58.1 150.3 L 58.1 184.3 L 104.6 184.3" id="18,12" style=""></path><path d="M 78.7 116.3 L 78.7 137.5 L 192.5 137.5" id="17,13" style=""></path><path d="M 204.8 79.5 L 204.8 66.1 L 218.7 66.1" id="15,14" style=""></path><path d="M 130.5 95.1 L 130.5 79.5 L 204.8 79.5" id="16,15" style=""></path><path d="M 78.7 116.3 L 78.7 95.1 L 130.5 95.1" id="17,16" style=""></path><path d="M 58.1 150.3 L 58.1 116.3 L 78.7 116.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-10" transform="translate(203.82,191.036)"><circle r="5.0"></circle></g><g id="Node-11" transform="translate(199.479,204.42)"><circle r="5.0"></circle></g><g id="Node-12" transform="translate(104.619,184.344)"><circle r="6.777191290332804"></circle></g><g id="Node-13" transform="translate(192.465,137.5)"><circle r="2.5"></circle></g><g id="Node-14" transform="translate(218.676,66.1189)"><circle r="6.1972487025111285"></circle></g><g id="Node-15" transform="translate(204.824,79.5029)"><circle r="5.415859091447427"></circle></g><g id="Node-16" transform="translate(130.529,95.1175)"><circle r="7.5"></circle></g><g id="Node-17" transform="translate(78.6539,116.309)"><circle r="2.6271307383428857"></circle></g><g id="Node-18" transform="translate(58.0688,150.326)"><circle r="6.601217996298087"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.435,217.804)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.435,199.958)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.435,182.113)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.435,164.268)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.435,146.423)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.435,128.577)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.435,110.732)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.435,92.8868)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.435,75.0416)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.435,57.1963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### Measurements and interpretation
Integer-valued measurements, such as counts, can be mapped just like floating-point measurements. Inputs must already contain real numeric values: strings such as `"12"`, Booleans, complex numbers, and infinities are rejected rather than silently converted. Output endpoints and missing replacements must be finite.

A feature declared `type="categorical"` is rejected even when its labels are integers: category codes do not establish a measurement scale. Features declared `type="probabilities"` contain ordered probability vectors, not scalar measurements. Use [Color mapping](color-mapping.md) for categories and [pie markers](anno-add-node-pie-markers.md) for complete probability vectors. To visualize a particular probability as a size, first explicitly extract that component into a plain numeric sequence, then call `get_range_mapped_values()`.

The same interpretation checks apply to metadata-bearing pandas Series. Range mapping never changes the feature's metadata or state order.

## Get Range Mapped Data
When you use the tuple format to instruct `toytree` to perform range mapping on a data feature, it projects the data into its new value range. You can also call `tree.get_range_mapped_feature()` directly to obtain the mapped values for use elsewhere. The equivalent module-level function is `toytree.data.get_range_mapped_feature(tree, ...)`, replacing the removed `toytree.style` namespace.


```python
tree.get_range_mapped_feature(
    "X", min_value=2, max_value=15, nan_value=0,
)
```




    array([11.35328489,  2.        ,  4.47829579,  3.94275072,  3.81676794,
           13.2840094 , 14.93954874,  5.31483464, 13.39800011, 14.44173875,
            8.83268852,  4.84444335, 13.46477251,  4.38012595, 12.23298906,
           10.57333721, 15.        ,  4.65014844, 13.09100966])



The result is in node index order. Set `tips_only=True` to extract and map only tip values. The helper defaults to an output range of 5–15, whereas the drawing shortcut `node_sizes=("X",)` defaults to 5–20. Supply explicit bounds when you want identical results from both forms.

For numeric values that are not stored as a tree feature, use `toytree.data.get_range_mapped_values()`. A list or array is interpreted in positional order; a pandas Series uses nonnegative integer node indices to place values in the output.


```python
# Map an independent sequence to the output range 2–15.
toytree.data.get_range_mapped_values(
    [0, 0.5, 1], min_value=2, max_value=15,
)
```




    array([ 2. ,  8.5, 15. ])



## Constant data and inverse ranges
When all observed values are equal, there is no variation to encode. They receive the midpoint of the output range; this also applies when only one value is observed. Missing observations still receive their separate replacement.

Reversing the endpoints makes smaller measurements appear larger. Equal endpoints give all observed measurements the same display size.


```python
constant_sizes = toytree.data.get_range_mapped_values(
    [4, 4, None], min_value=5, max_value=15,
)
inverse_sizes = toytree.data.get_range_mapped_values(
    [0, 0.5, 1], min_value=15, max_value=5,
)
```


```python
constant_sizes, inverse_sizes
```




    (array([10., 10.,  0.]), array([15., 10.,  5.]))



## Indexed Series
A Series uses its labels as node indices, not as row positions. Labels must be unique, nonnegative integers; fractional indices and numeric strings are rejected. The result extends through the largest index, and gaps use `nan_value`. Keep Series indices compact when you want a small output array.


```python
import pandas as pd
```


```python
observations = pd.Series([30, 10], index=[3, 0], dtype="Int64")
sparse_sizes = toytree.data.get_range_mapped_values(
    observations, min_value=5, max_value=15, nan_value=0,
)
```


```python
sparse_sizes
```




    array([ 5.,  0.,  0., 15.])



## Reuse mapped values in annotations
Explicitly mapped values can be passed to annotation methods. Here only tip observations define the size range. Hiding some markers afterward would not change the mapping of the others.


```python
tip_sizes = tree.get_range_mapped_feature(
    "X", min_value=5, max_value=18, tips_only=True,
)
```


```python
canvas, axes, mark = tree.draw(
    width=500, height=350, tip_labels_align=True,
    edge_widths=2, tip_labels_style={"font-size": 12},
)

tree.annotate.add_tip_markers(
    axes, size=tip_sizes, color="#4C78A8", align=True,
    style={"stroke": "white", "stroke-width": 1},
)
canvas
```




<div class="toyplot" id="t5af1e3dabe524c16bec5c4b85a0c7d45" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="350.0px" viewBox="0 0 500.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc35cee01b78244aeae024aeef6ef228e"><g class="toyplot-coordinates-Cartesian" id="t5e57d98a59734876a5f5c3f0e3317efe"><clipPath id="t47597f2f8f364906ba3718642aaf5571"><rect x="35.0" y="35.0" width="430.0" height="280.0"></rect></clipPath><g clip-path="url(#t47597f2f8f364906ba3718642aaf5571)"><g class="toytree-mark-Toytree" id="t757eddfe9e3e4332977feada4b4e529b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 368.4 272.5 L 368.4 291.8 L 424.4 291.8" id="11,0" style="stroke-width:2"></path><path d="M 378.2 253.2 L 378.2 266.0 L 424.4 266.0" id="10,1" style="stroke-width:2"></path><path d="M 378.2 253.2 L 378.2 240.3 L 424.4 240.3" id="10,2" style="stroke-width:2"></path><path d="M 155.5 243.5 L 155.5 214.5 L 424.4 214.5" id="12,3" style="stroke-width:2"></path><path d="M 352.7 175.8 L 352.7 188.7 L 424.4 188.7" id="13,4" style="stroke-width:2"></path><path d="M 352.7 175.8 L 352.7 162.9 L 424.4 162.9" id="13,5" style="stroke-width:2"></path><path d="M 213.6 114.5 L 213.6 137.1 L 424.4 137.1" id="16,6" style="stroke-width:2"></path><path d="M 380.4 91.9 L 380.4 111.3 L 424.4 111.3" id="15,7" style="stroke-width:2"></path><path d="M 411.5 72.6 L 411.5 85.5 L 424.4 85.5" id="14,8" style="stroke-width:2"></path><path d="M 411.5 72.6 L 411.5 59.7 L 424.4 59.7" id="14,9" style="stroke-width:2"></path><path d="M 368.4 272.5 L 368.4 253.2 L 378.2 253.2" id="11,10" style="stroke-width:2"></path><path d="M 155.5 243.5 L 155.5 272.5 L 368.4 272.5" id="12,11" style="stroke-width:2"></path><path d="M 51.0 194.3 L 51.0 243.5 L 155.5 243.5" id="18,12" style="stroke-width:2"></path><path d="M 97.2 145.1 L 97.2 175.8 L 352.7 175.8" id="17,13" style="stroke-width:2"></path><path d="M 380.4 91.9 L 380.4 72.6 L 411.5 72.6" id="15,14" style="stroke-width:2"></path><path d="M 213.6 114.5 L 213.6 91.9 L 380.4 91.9" id="16,15" style="stroke-width:2"></path><path d="M 97.2 145.1 L 97.2 114.5 L 213.6 114.5" id="17,16" style="stroke-width:2"></path><path d="M 51.0 194.3 L 51.0 145.1 L 97.2 145.1" id="18,17" style="stroke-width:2"></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 424.4 291.8 L 424.4 291.8"></path><path d="M 424.4 266.0 L 424.4 266.0"></path><path d="M 424.4 240.3 L 424.4 240.3"></path><path d="M 424.4 214.5 L 424.4 214.5"></path><path d="M 424.4 188.7 L 424.4 188.7"></path><path d="M 424.4 162.9 L 424.4 162.9"></path><path d="M 424.4 137.1 L 424.4 137.1"></path><path d="M 424.4 111.3 L 424.4 111.3"></path><path d="M 424.4 85.5 L 424.4 85.5"></path><path d="M 424.4 59.7 L 424.4 59.7"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(424.439,291.841)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(424.439,266.048)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(424.439,240.255)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(424.439,214.462)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(424.439,188.669)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(424.439,162.875)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(424.439,137.082)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(424.439,111.289)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(424.439,85.4963)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(424.439,59.7033)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g><g class="toytree-Annotation-Markers" id="td4bd45e0bd1c434e946fa3d530beca88" style="fill:rgb(29.8%,47.1%,65.9%);fill-opacity:1.0;stroke:rgb(100.0%,100.0%,100.0%);stroke-opacity:1.0;stroke-width:1"><g id="Mark-0" style="fill-opacity: 1.000" transform="translate(424.439,291.841)"><circle r="7.198490882954828"></circle></g><g id="Mark-1" style="fill-opacity: 1.000" transform="translate(424.439,266.048)"><circle r="2.5"></circle></g><g id="Mark-2" style="fill-opacity: 1.000" transform="translate(424.439,240.255)"><circle r="3.7449369731845232"></circle></g><g id="Mark-3" style="fill-opacity: 1.000" transform="translate(424.439,214.462)"><circle r="3.4759134510395"></circle></g><g id="Mark-4" style="fill-opacity: 1.000" transform="translate(424.439,188.669)"><circle r="3.4126277754245353"></circle></g><g id="Mark-5" style="fill-opacity: 1.000" transform="translate(424.439,162.875)"><circle r="8.168363137543377"></circle></g><g id="Mark-6" style="fill-opacity: 1.000" transform="translate(424.439,137.082)"><circle r="9.0"></circle></g><g id="Mark-7" style="fill-opacity: 1.000" transform="translate(424.439,111.289)"><circle r="4.1651604763764185"></circle></g><g id="Mark-8" style="fill-opacity: 1.000" transform="translate(424.439,85.4963)"><circle r="8.225624763768305"></circle></g><g id="Mark-9" style="fill-opacity: 1.000" transform="translate(424.439,59.7033)"><circle r="8.749932161563844"></circle></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



## Validation
Tests compare the mapping with independent exact-arithmetic references, including very large integers, adjacent floats, subnormal values, and extreme finite ranges. They also cover missing values, metadata, sparse Series placement, annotations, and figure replay. Outputs are floating-point plotting coordinates; preserve the original feature for analysis.

See the [range-mapping validation record](https://github.com/eaton-lab/toytree/blob/master/validation/range_mapping/README.md) for reproducible checks.
