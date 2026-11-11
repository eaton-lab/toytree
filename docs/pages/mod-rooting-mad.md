<div class="nb-md-page-hook" aria-hidden="true"></div>

# MAD rooting

Minimal ancestor deviation (MAD) rooting uses branch lengths to compare possible ancestral starting points. It considers deviations across pairs of tips, allowing you to examine how well different root placements accommodate the observed distance pattern. [Tria, Landan, and Dagan (2017)](#references) introduced the method to address rate heterogeneity in rooting.

Use MAD with additive branch lengths and tips sampled at the same time. It does not guarantee the biological root, and its diagnostics should be interpreted alongside outgroup evidence and the quality of the inferred tree.

## Infer a root

Start with the same clocklike tree used in the [midpoint tutorial](mod-rooting-midpoint.md), then lengthen the branch to `a`. The first call needs only a tree.


```python
import toytree
```


```python
clock = toytree.tree("((a:1,b:1):2,(c:2,d:2):1);")
variable = clock.set_node_data("dist", {"a": 8}).unroot()

# Find the edge and position with the smallest ancestor deviation.
mad = variable.mod.root_on_minimal_ancestor_deviation()
mad.draw(scale_bar=True);
```


<div class="toyplot" id="tca03417aedfe49b6a19815d85155e13c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t97c14b376ae047a696887768c6dc3c9b"><g class="toyplot-coordinates-Cartesian" id="t01d62c63467c49f7bd24f6bb6e5892d4"><clipPath id="t8cd2bfd52e334e9187f8445ee0c4b3f9"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t8cd2bfd52e334e9187f8445ee0c4b3f9)"></g><g class="toyplot-coordinates-Axis" id="t06c67d91b9574620b9ac8c02689b6954" transform="translate(50.0,240.04476420858973)"><line x1="0.988589620041123" y1="0" x2="178.57528575446858" y2="0" style=""></line><g><line x1="1.4879295971212498" y1="0" x2="1.4879295971212498" y2="-5.0" style=""></line><line x1="60.51704831623703" y1="0" x2="60.51704831623703" y2="-5.0" style=""></line><line x1="119.54616703535281" y1="0" x2="119.54616703535281" y2="-5.0" style=""></line><line x1="178.57528575446858" y1="0" x2="178.57528575446858" y2="-5.0" style=""></line></g><g><g transform="translate(1.4879295971212498,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g><g transform="translate(60.51704831623703,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(119.54616703535281,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(178.57528575446858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td741f81ac4d648778541c4277a28e8e5"><clipPath id="t0bef44a0a9eb4872b87fd256e57e129b"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t0bef44a0a9eb4872b87fd256e57e129b)"><g class="toytree-mark-Toytree" id="td80bd4d0afa84b0c98041035ac02ebae"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 171.0 L 51.0 217.8 L 180.4 217.8" id="6,0" style=""></path><path d="M 110.5 124.1 L 110.5 164.3 L 134.1 164.3" id="5,1" style=""></path><path d="M 181.4 83.9 L 181.4 110.7 L 228.6 110.7" id="4,2" style=""></path><path d="M 181.4 83.9 L 181.4 57.2 L 228.6 57.2" id="4,3" style=""></path><path d="M 110.5 124.1 L 110.5 83.9 L 181.4 83.9" id="5,4" style=""></path><path d="M 51.0 171.0 L 51.0 124.1 L 110.5 124.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(180.353,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(134.129,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(228.575,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(228.575,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t97c14b376ae047a696887768c6dc3c9b";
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
        })(modules["toyplot.coordinates.Axis"],"t06c67d91b9574620b9ac8c02689b6954",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.9073790491214505, "min": -7.563016763141993}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


This is the preferred placement under the MAD criterion for these branch lengths. To understand how clearly it is preferred, inspect the diagnostics and competing edges rather than judging only the drawing.

## Diagnostics

Set `return_stats=True` to return a rooted tree and a dictionary. Compare the rate-variable tree with the clocklike starting tree.


```python
import pandas as pd
```


```python
# Keep the fitted trees and inspect the diagnostics separately.
clock_root, clock_stats = clock.unroot().mod.root_on_minimal_ancestor_deviation(
    return_stats=True,
)
mad, stats = variable.mod.root_on_minimal_ancestor_deviation(return_stats=True)

# Compare the two branch-length patterns.
pd.DataFrame({"Clocklike": clock_stats, "Long branch to a": stats}).round(4)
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
      <th>Clocklike</th>
      <th>Long branch to a</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>minimal_ancestor_deviation</th>
      <td>0.0</td>
      <td>0.4053</td>
    </tr>
    <tr>
      <th>root_ambiguity_index</th>
      <td>0.0</td>
      <td>0.9540</td>
    </tr>
    <tr>
      <th>root_clock_coefficient_of_variation</th>
      <td>0.0</td>
      <td>31.9212</td>
    </tr>
  </tbody>
</table>
</div>



The clocklike example has essentially zero minimum deviation and root-to-tip variation. The long branch introduces unequal distances and changes the diagnostic values.

- `minimal_ancestor_deviation` is the best score across candidate edges; lower means smaller deviations under this criterion.
- `root_ambiguity_index` is the best score divided by the second-best score. Values near one indicate similarly good candidates. This is a score ratio, not a confidence level.
- `root_clock_coefficient_of_variation` describes root-to-tip distance variation for the returned tree, expressed as a percentage using the sample standard deviation. It is not a direct estimate of branch-rate variation.

A small score or a well-separated optimum does not establish a calibrated probability of a correct root.

## Candidate edges

The returned tree stores `MAD` on branches, so alternative placements can be inspected and annotated. Label the scores to see where the best placement sits among its competitors.


```python
# Label the score associated with each candidate branch.
canvas, axes, mark = mad.draw(width=560)
mad.annotate.add_edge_labels(
    axes, labels=[f"{n.MAD:.3f}" for n in mad[:-1]],
    mask=False, font_size=11, yshift=-8,
);
```


<div class="toyplot" id="t5d108403ab7e45e5b129e4675d8b4332" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="275.0px" viewBox="0 0 560.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t20a83aa68d5d407bbd2ac107d273a5c4"><g class="toyplot-coordinates-Cartesian" id="t3f1323023ee4484884df079cebc59c1e"><clipPath id="t17551999be2742a5926912bdabaf495b"><rect x="35.0" y="35.0" width="490.0" height="205.0"></rect></clipPath><g clip-path="url(#t17551999be2742a5926912bdabaf495b)"><g class="toytree-mark-Toytree" id="t05f4588880c140ae83fee5f5c86e6912"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 171.0 L 51.0 217.8 L 369.6 217.8" id="6,0" style=""></path><path d="M 197.6 124.1 L 197.6 164.3 L 255.8 164.3" id="5,1" style=""></path><path d="M 372.1 83.9 L 372.1 110.7 L 488.4 110.7" id="4,2" style=""></path><path d="M 372.1 83.9 L 372.1 57.2 L 488.4 57.2" id="4,3" style=""></path><path d="M 197.6 124.1 L 197.6 83.9 L 372.1 83.9" id="5,4" style=""></path><path d="M 51.0 171.0 L 51.0 124.1 L 197.6 124.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(369.612,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(255.764,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(488.378,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(488.378,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toyplot-mark-Text" id="t54c07261237a468e8befb440fd839042"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(210.30463843548472,217.84476420858974)"><text x="-13.761000000000001" y="-5.189500000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.405</text></g><g class="toyplot-Datum" transform="translate(226.68773511983446,164.28158806952993)"><text x="-13.761000000000001" y="-5.189500000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.516</text></g><g class="toyplot-Datum" transform="translate(430.22465210449104,110.71841193047013)"><text x="-13.761000000000001" y="-5.189500000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.546</text></g><g class="toyplot-Datum" transform="translate(430.22465210449104,57.155235791410306)"><text x="-13.761000000000001" y="-5.189500000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.546</text></g><g class="toyplot-Datum" transform="translate(284.84113997259345,83.9368238609402)"><text x="-13.761000000000001" y="-5.189500000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.425</text></g><g class="toyplot-Datum" transform="translate(124.30436147045278,124.10920596523506)"><text x="-13.761000000000001" y="-5.189500000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:11.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.405</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Lower labels indicate better candidate edges. The two branches adjacent to the inserted root repeat the score of the same underlying unrooted split; they are not two independent candidates. See [rooting and branch data](mod-rooting-data.md) for this representation.

`MAD_root_prob` is also stored for compatibility. ToyTree calculates it by normalizing `1 - MAD` across the unrooted candidate edges. It is a descriptive score-derived weight, **not a posterior root probability**. Do not sum the two basal copies as separate evidence or interpret this field as a calibrated confidence measure.

## A selected edge

You can choose an edge with a node query while allowing MAD to optimize the position along that edge. This is useful when external information identifies the root split but not the position within it.


```python
# Constrain the split to a,b versus c,d and optimize its root position.
selected, selected_stats = variable.mod.root_on_minimal_ancestor_deviation(
    "a", "b", return_stats=True,
)
selected.draw(scale_bar=True);
```


<div class="toyplot" id="tdc04d4434c1b4627b6513609604b0c3a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t252a5713847f4ae9b3bb75c17fc242a4"><g class="toyplot-coordinates-Cartesian" id="td266be0b8592447194c56c17c867890a"><clipPath id="t41f0230cfeb54041acb30b0d40a5d9bc"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t41f0230cfeb54041acb30b0d40a5d9bc)"></g><g class="toyplot-coordinates-Axis" id="t79313ebdcd9745caa503908afd06a675" transform="translate(50.0,240.04476420858973)"><line x1="0.9885896200411184" y1="0" x2="178.57528575446858" y2="0" style=""></line><g><line x1="8.280351051756165" y1="0" x2="8.280351051756165" y2="-5.0" style=""></line><line x1="65.04532928599365" y1="0" x2="65.04532928599365" y2="-5.0" style=""></line><line x1="121.81030752023112" y1="0" x2="121.81030752023112" y2="-5.0" style=""></line><line x1="178.57528575446858" y1="0" x2="178.57528575446858" y2="-5.0" style=""></line></g><g><g transform="translate(8.280351051756165,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g><g transform="translate(65.04532928599365,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(121.81030752023112,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(178.57528575446858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2604c814ef4d4556b3bff3ec7e791573"><clipPath id="t224676dd721442658e3353e47e1760d8"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t224676dd721442658e3353e47e1760d8)"><g class="toytree-mark-Toytree" id="tc050963c63314ec7b3ae2c87206de935"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 81.5 191.1 L 81.5 217.8 L 119.4 217.8" id="4,0" style=""></path><path d="M 81.5 191.1 L 81.5 164.3 L 119.4 164.3" id="4,1" style=""></path><path d="M 77.2 83.9 L 77.2 110.7 L 228.6 110.7" id="5,2" style=""></path><path d="M 77.2 83.9 L 77.2 57.2 L 96.1 57.2" id="5,3" style=""></path><path d="M 51.0 137.5 L 51.0 191.1 L 81.5 191.1" id="6,4" style=""></path><path d="M 51.0 137.5 L 51.0 83.9 L 77.2 83.9" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(119.383,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(119.383,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(228.575,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(96.1237,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t252a5713847f4ae9b3bb75c17fc242a4";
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
        })(modules["toyplot.coordinates.Axis"],"t79313ebdcd9745caa503908afd06a675",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.1322851648312202, "min": -9.437612308292682}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The root now separates `a, b` from `c, d`. The reported minimum deviation and ambiguity index still summarize the unrestricted search; they do not become scores for this constrained choice. Read the selected branch's `MAD` feature for its edge score. The root-to-tip coefficient of variation describes the returned, constrained rooting.

### Retaining scores safely

Python saves MAD scores by default. Use `store_scores=False` to infer the root
without creating or changing score fields. The CLI makes this opt-in with
`--store-scores`. Existing score values or metadata declarations now raise an
error when saving; choose a prefix for a second analysis or explicitly request
`overwrite_features=True` to replace that score pair and its metadata.
The names ending in `_root_prob` describe weights, not posterior probabilities.


```python
# Keep a separately named set of candidate scores on the returned tree.
comparison = mad.mod.root_on_minimal_ancestor_deviation(prefix="comparison")

comparison.draw(
    width=560,
    edge_colors="comparison_MAD",
    edge_labels=("comparison_MAD", "{:.2f}"),
);
```


<div class="toyplot" id="tad92239ea5164e22b6cfbff8cfa8fbd4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="275.0px" viewBox="0 0 560.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tec10e11f4cbe4e01afb3cbc6966bdee2"><g class="toyplot-coordinates-Cartesian" id="t8c8399f601b549cd80e2a68a4c5dd1b9"><clipPath id="te15d3af2edad4273800ccda0f358139a"><rect x="35.0" y="35.0" width="490.0" height="205.0"></rect></clipPath><g clip-path="url(#te15d3af2edad4273800ccda0f358139a)"><g class="toytree-mark-Toytree" id="t05067720aa024e19be8927c9fe947c0f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 171.0 L 51.0 217.8 L 369.6 217.8" id="6,0" style="stroke:rgb(36.9%,31.0%,63.5%);stroke-opacity:1.0"></path><path d="M 197.6 124.1 L 197.6 164.3 L 255.8 164.3" id="5,1" style="stroke:rgb(95.9%,44.6%,27.2%);stroke-opacity:1.0"></path><path d="M 372.1 83.9 L 372.1 110.7 L 488.4 110.7" id="4,2" style="stroke:rgb(62.0%,0.4%,25.9%);stroke-opacity:1.0"></path><path d="M 372.1 83.9 L 372.1 57.2 L 488.4 57.2" id="4,3" style="stroke:rgb(62.0%,0.4%,25.9%);stroke-opacity:1.0"></path><path d="M 197.6 124.1 L 197.6 83.9 L 372.1 83.9" id="5,4" style="stroke:rgb(27.7%,62.3%,70.4%);stroke-opacity:1.0"></path><path d="M 51.0 171.0 L 51.0 124.1 L 197.6 124.1" id="6,5" style="stroke:rgb(36.9%,31.0%,63.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-EdgeLabels"><g class="toytree-EdgeLabel" transform="translate(284.841,83.9368)"><text x="-8.757" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.42</text></g><g class="toytree-EdgeLabel" transform="translate(124.304,124.109)"><text x="-8.757" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">0.41</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(369.612,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(255.764,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(488.378,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(488.378,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Command-line scores and figures

Use `--stats` for a stderr summary and `--store-scores` to retain MAD edge
scores. They are independent; both are omitted by default. Newick output
preserves saved scores and their edge ownership for downstream commands.

```bash
toytree root mad -i TREE.nwk --stats --store-scores \
    | toytree draw --edge-colors MAD --edge-colormap Blues -o rooted.svg
```

Add `--nodes a b` to optimize placement on a selected outgroup edge, or
`--min-dist` to change the scoring regularization floor. Reported minimum
deviation and ambiguity still describe the unrestricted search. The saved
weights are descriptive, not posterior probabilities.

## Inputs and validation

MAD currently requires binary internal branching and an unrooted top-level degree of three (or a binary rooted representation). Do not resolve an unsupported polytomy arbitrarily just to obtain a score. Lengths must be finite and non-negative; all-zero trees are rejected. `min_dist` must be positive and finite and regularizes zero pairwise distances for scoring without lengthening the returned branches. Results involving zero distances can depend on this choice.

Tests compare candidate scores with an independent calculation of paired-tip deviations after rooting each candidate edge and numerically optimizing its position. Other checks cover known clock roots, alternative starting rootings, zero-length branches, and preservation of distances. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rooting).

## References

- Tria, F. D. K., Landan, G., and Dagan, T. (2017). [Phylogenetic rooting using minimal ancestor deviation](https://doi.org/10.1038/s41559-017-0193). *Nature Ecology & Evolution*, 1, 0193.
