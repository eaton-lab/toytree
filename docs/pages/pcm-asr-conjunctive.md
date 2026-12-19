<div class="nb-md-page-hook" aria-hidden="true"></div>

# Conjunctive ancestral labels

Some branch-group analyses need a conservative assignment of categories to
homogeneous clades. The conjunctive rule assigns an ancestor a state only when
**every descendant tip has the same known state**. Mixed clades remain
unassigned. This is the labeling rule described for HyPhy selection analyses
in [section 2.2.2 of the reference below](#references).

This rule uses the current rooting and ignores branch lengths. It does not fit
an evolutionary model or estimate uncertainty. A homogeneous group of living
species does not prove that its ancestor had the same state; use
[CTMC reconstruction](pcm-asr-discrete-ctmc.md) when the question requires a
model of transitions and probabilities.

## Observed categories

The two forest tips form one clade. Three grassland tips occur on both sides of
the root, but only two form an entirely grassland clade. Declare state order
once so the annotations and returned metadata use the same labels.


```python
import toytree
```


```python
tree = toytree.tree("(((a:1,b:1):1,c:2):1,(d:1,e:1):2);")
state_labels = ("forest", "grassland")
state_colors = ["#66c2a5", "#fc8d62"]
tree = tree.set_node_data(
    "habitat", {"a": "forest", "b": "forest", "c": "grassland",
                "d": "grassland", "e": "grassland"},
    metadata={"type": "categorical", "state_labels": state_labels},
)
```


```python
canvas, axes, mark = tree.draw(width=650, height=330)
tiles = tree.annotate.add_tip_tiles(
    axes, color=("habitat", state_colors), offset=30, depth=20,
    label="Observed habitat", label_angle=0,
)
legend = tree.annotate.add_legend(
    axes, dict(zip(state_labels, state_colors)), side="height+", label="Habitat",
)
```


<div class="toyplot" id="te9cfa4bad40840cf8fcac9f1f8010082" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="330.0px" viewBox="0 0 650.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te162ede4f79b4532ab169f672538ddd6"><g class="toyplot-coordinates-Cartesian" id="t00b1d469beda4d2cb63c9809df09b9fa"><clipPath id="td67131234daa410eb334a1d6139c8d34"><rect x="35.0" y="35.0" width="580.0" height="260.0"></rect></clipPath><g clip-path="url(#td67131234daa410eb334a1d6139c8d34)"><g class="toytree-Annotation-TipTiles" id="t112c0ef94256484a87146982df0ea476" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 544.31111 250.29759 L 564.31111 250.29759 L 564.31111 280 L 544.31111 280 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 544.31111 220.59517 L 564.31111 220.59517 L 564.31111 250.29759 L 544.31111 250.29759 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 544.31111 190.89276 L 564.31111 190.89276 L 564.31111 220.59517 L 544.31111 220.59517 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 544.31111 161.19035 L 564.31111 161.19035 L 564.31111 190.89276 L 544.31111 190.89276 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 544.31111 131.48793 L 564.31111 131.48793 L 564.31111 161.19035 L 544.31111 161.19035 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><g class="toytree-Annotation-TileLabel" transform="translate(554.311,116.288)"><text x="-45.69" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:12.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Observed habitat</text></g></g><g class="toytree-mark-Toytree" id="tc18b6d3f12e84ddbbd7221a05aa0999c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 359.9 250.3 L 359.9 265.1 L 514.3 265.1" id="5,0" style=""></path><path d="M 359.9 250.3 L 359.9 235.4 L 514.3 235.4" id="5,1" style=""></path><path d="M 205.4 228.0 L 205.4 205.7 L 514.3 205.7" id="6,2" style=""></path><path d="M 359.9 161.2 L 359.9 176.0 L 514.3 176.0" id="7,3" style=""></path><path d="M 359.9 161.2 L 359.9 146.3 L 514.3 146.3" id="7,4" style=""></path><path d="M 205.4 228.0 L 205.4 250.3 L 359.9 250.3" id="6,5" style=""></path><path d="M 51.0 194.6 L 51.0 228.0 L 205.4 228.0" id="8,6" style=""></path><path d="M 51.0 194.6 L 51.0 161.2 L 359.9 161.2" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(514.311,265.149)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(514.311,235.446)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(514.311,205.744)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(514.311,176.042)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(514.311,146.339)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g><g id="tdae9e0a5e19a475db6ccdb09f9389cff" class="toytree-Annotation-Legend" transform="translate(247.8955469530547,72.13914001657622)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">forest</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">grassland</text></g><g transform="translate(34.760000000000005,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Propagate unanimous labels

The method returns a node-indexed table and `model_fit=None`. It preserves tip
observations and recalculates all internal labels from those observations;
pre-existing internal observations are ignored. `inplace=True` also writes
`habitat_anc` and its categorical metadata to this tree. Without that option,
the input tree is unchanged.


```python
result = tree.pcm.infer_ancestral_states_discrete_conjunctive(
    "habitat", inplace=True,
)
```


```python
result["data"]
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
      <th>habitat_anc</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>forest</td>
    </tr>
    <tr>
      <th>1</th>
      <td>forest</td>
    </tr>
    <tr>
      <th>2</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>3</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>4</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>5</th>
      <td>forest</td>
    </tr>
    <tr>
      <th>6</th>
      <td>None</td>
    </tr>
    <tr>
      <th>7</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>8</th>
      <td>None</td>
    </tr>
  </tbody>
</table>
</div>




```python
canvas, axes, mark = tree.draw(
    width=720, height=360, node_sizes=7, node_colors="#dddddd",
)
markers = tree.annotate.add_node_markers(
    axes, color=("habitat_anc", state_colors), mask=False, size=12,
)
labels = tree.annotate.add_node_labels(
    axes, labels="habitat_anc", mask=[not node.is_leaf() and node.habitat_anc is not None for node in tree],
    font_size=12, yshift=12,
)
tiles = tree.annotate.add_tip_tiles(
    axes, color=("habitat", state_colors), offset=30, depth=20,
    label="Observed habitat", label_angle=0,
)
legend = tree.annotate.add_legend(
    axes, dict(zip(state_labels, state_colors)), side="height+", label="Habitat",
)
```


<div class="toyplot" id="td117e903f8c2437caae397fdb73ff14a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="360.0px" viewBox="0 0 720.0 360.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td795ee9c68474b90a15190e4f9e87f58"><g class="toyplot-coordinates-Cartesian" id="t5c01d20a906e4d658672f40e5669c50e"><clipPath id="t3e49628b6d154bdaa005f189f1aa21e6"><rect x="35.0" y="35.0" width="650.0" height="290.0"></rect></clipPath><g clip-path="url(#t3e49628b6d154bdaa005f189f1aa21e6)"><g class="toytree-Annotation-TipTiles" id="t01e56f380f25463c9a9ecc3b3c610d60" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 614.31559 273.61116 L 634.31559 273.61116 L 634.31559 310 L 614.31559 310 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 614.31559 237.22232 L 634.31559 237.22232 L 634.31559 273.61116 L 614.31559 273.61116 Z" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 614.31559 200.83348 L 634.31559 200.83348 L 634.31559 237.22232 L 614.31559 237.22232 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 614.31559 164.44464 L 634.31559 164.44464 L 634.31559 200.83348 L 614.31559 200.83348 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 614.31559 128.05581 L 634.31559 128.05581 L 634.31559 164.44464 L 614.31559 164.44464 Z" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><g class="toytree-Annotation-TileLabel" transform="translate(624.316,112.856)"><text x="-45.69" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:helvetica;font-size:12.0px;font-weight:normal;vertical-align:baseline;white-space:pre">Observed habitat</text></g></g><g class="toytree-mark-Toytree" id="te9135c74aa5848879bc198045180c238"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 408.7 273.6 L 408.7 291.8 L 584.3 291.8" id="5,0" style=""></path><path d="M 408.7 273.6 L 408.7 255.4 L 584.3 255.4" id="5,1" style=""></path><path d="M 233.1 246.3 L 233.1 219.0 L 584.3 219.0" id="6,2" style=""></path><path d="M 408.7 164.4 L 408.7 182.6 L 584.3 182.6" id="7,3" style=""></path><path d="M 408.7 164.4 L 408.7 146.3 L 584.3 146.3" id="7,4" style=""></path><path d="M 233.1 246.3 L 233.1 273.6 L 408.7 273.6" id="6,5" style=""></path><path d="M 57.5 205.4 L 57.5 246.3 L 233.1 246.3" id="8,6" style=""></path><path d="M 57.5 205.4 L 57.5 164.4 L 408.7 164.4" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(86.7%,86.7%,86.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(408.71,273.611)"><circle r="3.5"></circle></g><g id="Node-6" transform="translate(233.105,246.32)"><circle r="3.5"></circle></g><g id="Node-7" transform="translate(408.71,164.445)"><circle r="3.5"></circle></g><g id="Node-8" transform="translate(57.4995,205.382)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(584.316,291.806)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(584.316,255.417)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(584.316,219.028)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(584.316,182.639)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(584.316,146.25)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g><g class="toytree-Annotation-Markers" id="te70f142b1833440ab341ea926b1339a5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(584.316,291.806)"><circle r="6.0"></circle></g><g id="Mark-1" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(584.316,255.417)"><circle r="6.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(584.316,219.028)"><circle r="6.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(584.316,182.639)"><circle r="6.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(584.316,146.25)"><circle r="6.0"></circle></g><g id="Mark-5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(408.71,273.611)"><circle r="6.0"></circle></g><g id="Mark-6" style="fill:none" transform="translate(233.105,246.32)"><circle r="6.0"></circle></g><g id="Mark-7" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(408.71,164.445)"><circle r="6.0"></circle></g><g id="Mark-8" style="fill:none" transform="translate(57.4995,205.382)"><circle r="6.0"></circle></g></g><g class="toyplot-mark-Text" id="t1079bd9f37d64bf8907d9a50eed2216c"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(408.7102275696404,273.6111611680527)"><text x="-15.006" y="15.065999999999999" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">forest</text></g><g class="toyplot-Datum" transform="translate(408.7102275696404,164.44464467221073)"><text x="-26.01" y="15.065999999999999" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">grassland</text></g></g></g><g id="t2ecaa2d471d94d78821381680a64f587" class="toytree-Annotation-Legend" transform="translate(286.1475484531686,72.0502252562371)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">forest</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">grassland</text></g><g transform="translate(34.760000000000005,-15.2)"><text x="-20.334" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Habitat</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The forest pair and grassland pair receive labels. The larger left-hand clade
and root remain unassigned because their tips span both habitats. Gray nodes
have no assignment; they are not a third state.

## Missing observations and identities

A missing tip prevents assignment to every ancestor above it, even when all
other tips in that clade agree. Missing observations remain `None`, not a
background state or an inferred probability. The example below removes one
forest observation, so the formerly unanimous forest pair becomes unassigned.

Use `unlabeled_state="undetermined"` in Python or
`--unlabeled-state undetermined` in the CLI to replace unassigned outputs,
including missing tips. Replacement happens after the conjunctive calculation.
The output metadata append this label to the state order when needed and record
it in `notes["unlabeled_state"]`. For integer states, choose an integer marker
such as `-1`. Choosing an existing state deliberately merges unassigned outputs
with that category; the original observations remain unchanged.

Single-tip trees and multifurcations follow the same rule. States can be strings
or integers (not Booleans), and declared unused states are retained. A pandas
Series can supply observations instead of a feature name; its index must identify
nodes unambiguously. Use numeric node indices when names repeat.


```python
incomplete = tree.set_node_data("habitat", {"a": None})
missing_result = incomplete.pcm.infer_ancestral_states_discrete_conjunctive("habitat")
```


```python
missing_result["data"]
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
      <th>habitat_anc</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>None</td>
    </tr>
    <tr>
      <th>1</th>
      <td>forest</td>
    </tr>
    <tr>
      <th>2</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>3</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>4</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>5</th>
      <td>None</td>
    </tr>
    <tr>
      <th>6</th>
      <td>None</td>
    </tr>
    <tr>
      <th>7</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>8</th>
      <td>None</td>
    </tr>
  </tbody>
</table>
</div>




```python
marked_result = incomplete.pcm.infer_ancestral_states_discrete_conjunctive(
    "habitat", unlabeled_state="undetermined",
)
```


```python
marked_result["data"]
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
      <th>habitat_anc</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>undetermined</td>
    </tr>
    <tr>
      <th>1</th>
      <td>forest</td>
    </tr>
    <tr>
      <th>2</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>3</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>4</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>5</th>
      <td>undetermined</td>
    </tr>
    <tr>
      <th>6</th>
      <td>undetermined</td>
    </tr>
    <tr>
      <th>7</th>
      <td>grassland</td>
    </tr>
    <tr>
      <th>8</th>
      <td>undetermined</td>
    </tr>
  </tbody>
</table>
</div>



## Command-line workflow

Import categorical tip states with [load-data](cli-data.md#load-values-and-declare-interpretation), then
apply the rule. The output tree retains the original features and adds
`habitat_anc` with its state metadata:

```bash
toytree load-data -i tree.nwk --table traits.tsv --column-dtype habitat=str \
  | toytree set-data -f habitat --type categorical \
      --state-labels forest grassland \
  | toytree anc-state conjunctive --feature habitat \
      --unlabeled-state undetermined --results-dir results/conjunctive \
  | toytree draw --node-labels habitat_anc -o labels.svg
```

The optional bundle contains `tree.nwk`, `nodes.tsv`, and typed `results.json`.
It has no posterior table or model-fit diagnostics. Use `--prefix` to retain
several labelings, or `--overwrite-features` to replace an existing CLI output
feature deliberately. `get-data -f habitat_anc` inspects labels without drawing.

### Export branch groups for HyPhy

`io --write-single-feature` writes a feature as HyPhy-style `{group}` tags after
node labels. Leave `--unlabeled-state` unset to retain null assignments; the
exporter automatically leaves those branches untagged. Use `-x` to omit ToyTree
metadata comments:

```bash
toytree anc-state conjunctive -i TREE.nwk --feature habitat \
  | toytree io -x --write-single-feature habitat_anc -o HYPHY.nwk
```

For example, a forest tip is written as `a{forest}:1`, while a missing tip is
written as `a:1`. Branch lengths remain. The conjunctive default is `None`/null,
not an empty string. The exporter skips nulls, NaNs, absent feature values, and
empty strings; it emits neither `{}` nor an artificial group label. A feature
absent from the entire tree still raises an error, helping catch misspelled names.

HyPhy's reader assigns untagged branches an empty group value. Select the intended
foreground/reference groups in the downstream HyPhy method; an unclassified
branch is not necessarily excluded from an analysis. To make an explicit group,
use `--unlabeled-state Unassigned` (or an integer such as `-1` for integer states).
That literal group remains tagged.

Each node's tag identifies its incoming branch; the root has no ordinary
incoming branch. HyPhy analyses may unroot the input and suppress a root-adjacent
branch, so inspect the branch groups retained by the chosen analysis.
The example's tags were checked with HyPhy 2.5.93's
[`trees.LoadAnnotatedTopology`](https://hyphy.org/hbl-reference/libv3/#treesloadannotatedtopology)
reader, both with its default unrooting and with rooted-tree acceptance enabled.

## Validation

Tests compare the implementation with independent enumeration of every node's
descendant tips on bifurcating, multifurcating, ladder-like, and single-tip trees.
They also check missing states, duplicate names, large integer and text labels,
metadata order, public API/CLI agreement, and portable Newick/JSON round trips.
Run `pytest tests/pcm/test_ancestral_conjunctive.py tests/cli/test_anc_state_cli.py`
to reproduce these checks. They verify the labeling rule, not evolutionary
accuracy or calibration.

## References

- [Molecular modeling and phylogenetic analyses highlight the role of amino
  acid 347 of the N1 subtype neuraminidase in influenza virus host range and
  interspecies adaptation](https://doi.org/10.3389/fmicb.2023.1309156).
  *Frontiers in Microbiology*. Section 2.2.2 defines conjunctive branch labeling
  and leaves mixed internal nodes unlabeled.
