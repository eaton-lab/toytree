<div class="nb-md-page-hook" aria-hidden="true"></div>

# Distance matrices

Use a matrix when many pairwise measurements are needed. A single-pair call is simpler when only one distance matters. Matrix rows and columns follow the current node indices, not alphabetical order.


```python
import toytree
```


```python
# Create a small tree with named tips and internal nodes.
tree = toytree.tree("(((a:1,b:2)AB:2,c:3)ABC:1,(d:2,e:2)DE:2)R;")
tree.draw(layout="r", ts="r", width=500, height=300,
          tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="tf211effad22a4ce19df96d32b23a8582" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="300.0px" viewBox="0 0 500.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3f9ab3f4c6614379b80fd3b505d5ca71"><g class="toyplot-coordinates-Cartesian" id="td0d691f4cc3b474caa9d4089031a6daf"><clipPath id="t9dee324ee72445ffaf06138dbe5344de"><rect x="50.0" y="65.07765902040262" width="400.0" height="200.0"></rect></clipPath><g clip-path="url(#t9dee324ee72445ffaf06138dbe5344de)"></g><g class="toyplot-coordinates-Axis" id="ta2668d6e474d4f8da0928d207b71924b" transform="translate(50.0,265.0776590204026)"><line x1="17.340218371840646" y1="0" x2="377.4240265494847" y2="0" style=""></line><g><line x1="17.340218371840646" y1="0" x2="17.340218371840646" y2="-5.0" style=""></line><line x1="89.35698000736947" y1="0" x2="89.35698000736947" y2="-5.0" style=""></line><line x1="161.3737416428983" y1="0" x2="161.3737416428983" y2="-5.0" style=""></line><line x1="233.3905032784271" y1="0" x2="233.3905032784271" y2="-5.0" style=""></line><line x1="305.4072649139559" y1="0" x2="305.4072649139559" y2="-5.0" style=""></line><line x1="377.4240265494847" y1="0" x2="377.4240265494847" y2="-5.0" style=""></line></g><g><g transform="translate(17.340218371840646,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(89.35698000736947,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(161.3737416428983,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(233.3905032784271,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(305.4072649139559,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(377.4240265494847,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfae3a29ec1c346b0b5891b43ca1cab26"><clipPath id="teda50bd57bc44b26b1f5a98e0ee8f304"><rect x="35.0" y="35.0" width="430.0" height="230.0"></rect></clipPath><g clip-path="url(#teda50bd57bc44b26b1f5a98e0ee8f304)"><g class="toytree-mark-Toytree" id="t55af699b346e42dba00f7da1213f15f4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 283.4 217.9 L 283.4 240.6 L 355.4 240.6" id="5,0" style=""></path><path d="M 283.4 217.9 L 283.4 195.3 L 427.4 195.3" id="5,1" style=""></path><path d="M 139.4 184.0 L 139.4 150.0 L 355.4 150.0" id="6,2" style=""></path><path d="M 211.4 82.1 L 211.4 104.7 L 355.4 104.7" id="7,3" style=""></path><path d="M 211.4 82.1 L 211.4 59.4 L 355.4 59.4" id="7,4" style=""></path><path d="M 139.4 184.0 L 139.4 217.9 L 283.4 217.9" id="6,5" style=""></path><path d="M 67.3 133.0 L 67.3 184.0 L 139.4 184.0" id="8,6" style=""></path><path d="M 67.3 133.0 L 67.3 82.1 L 211.4 82.1" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(283.391,217.933)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(139.357,183.967)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(211.374,82.0668)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(67.3402,133.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(283.391,217.933)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(139.357,183.967)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(211.374,82.0668)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(67.3402,133.017)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(355.407,240.578)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.424,195.289)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(355.407,150)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(355.407,104.711)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(355.407,59.4223)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t3f9ab3f4c6614379b80fd3b505d5ca71";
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
        })(modules["toyplot.coordinates.Axis"],"ta2668d6e474d4f8da0928d207b71924b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3134822079999996, "min": -5.2407803125}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## get_tip_distance_matrix

A labeled table is convenient for selecting named tips.


```python
# Return a DataFrame rather than the default NumPy array.
tips = tree.distance.get_tip_distance_matrix(df=True)
tips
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
      <th>a</th>
      <th>b</th>
      <th>c</th>
      <th>d</th>
      <th>e</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>0.0</td>
      <td>3.0</td>
      <td>6.0</td>
      <td>8.0</td>
      <td>8.0</td>
    </tr>
    <tr>
      <th>b</th>
      <td>3.0</td>
      <td>0.0</td>
      <td>7.0</td>
      <td>9.0</td>
      <td>9.0</td>
    </tr>
    <tr>
      <th>c</th>
      <td>6.0</td>
      <td>7.0</td>
      <td>0.0</td>
      <td>8.0</td>
      <td>8.0</td>
    </tr>
    <tr>
      <th>d</th>
      <td>8.0</td>
      <td>9.0</td>
      <td>8.0</td>
      <td>0.0</td>
      <td>4.0</td>
    </tr>
    <tr>
      <th>e</th>
      <td>8.0</td>
      <td>9.0</td>
      <td>8.0</td>
      <td>4.0</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



The diagonal is zero and the matrix is symmetric. `a` and `b` are three units apart; `a` and `e` are eight. Distinct tips joined by zero-length paths can also have distance zero.

## get_node_distance_matrix

Include internal nodes as well as tips. DataFrame tip labels use names; internal labels use string versions of their indices, even when internal nodes have names.


```python
# Select a small portion by position to avoid an oversized table.
all_nodes = tree.distance.get_node_distance_matrix(df=True)
all_nodes.iloc[:3, -3:]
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
      <th>6</th>
      <th>7</th>
      <th>8</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>3.0</td>
      <td>6.0</td>
      <td>4.0</td>
    </tr>
    <tr>
      <th>b</th>
      <td>4.0</td>
      <td>7.0</td>
      <td>5.0</td>
    </tr>
    <tr>
      <th>c</th>
      <td>3.0</td>
      <td>6.0</td>
      <td>4.0</td>
    </tr>
  </tbody>
</table>
</div>



These columns are the last three internal nodes in index order. Resolve names again after topology edits: indices can change. Duplicate tip names, or a tip name equal to an internal index label, can make the default DataFrame labels ambiguous. Use `labels="idx"` with `df=True` for unique integer labels on both axes; the returned order stays the same.


```python
# Use unique integer indices when names are duplicated or ambiguous.
indexed = tree.distance.get_node_distance_matrix(df=True, labels="idx")
indexed.iloc[:3, -3:]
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
      <th>6</th>
      <th>7</th>
      <th>8</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>3.0</td>
      <td>6.0</td>
      <td>4.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>4.0</td>
      <td>7.0</td>
      <td>5.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>3.0</td>
      <td>6.0</td>
      <td>4.0</td>
    </tr>
  </tbody>
</table>
</div>



The labels are current node indices, not permanent identifiers across topology edits. `labels` applies only to DataFrames and accepts `None` (the existing name/index labels) or `"idx"`.

## get_internal_node_distance_matrix

Restrict the output to internal nodes, including the root.


```python
# Compare the internal nodes using edge counts.
tree.distance.get_internal_node_distance_matrix(topology_only=True, df=True)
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
      <th>5</th>
      <th>6</th>
      <th>7</th>
      <th>8</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>5</th>
      <td>0</td>
      <td>1</td>
      <td>3</td>
      <td>2</td>
    </tr>
    <tr>
      <th>6</th>
      <td>1</td>
      <td>0</td>
      <td>2</td>
      <td>1</td>
    </tr>
    <tr>
      <th>7</th>
      <td>3</td>
      <td>2</td>
      <td>0</td>
      <td>1</td>
    </tr>
    <tr>
      <th>8</th>
      <td>2</td>
      <td>1</td>
      <td>1</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



This table counts edges and therefore differs from a table in branch-length units. The tip and internal methods return the corresponding blocks of the all-node matrix. A one-tip tree has an empty internal block.

Only lengths on paths connecting the requested nodes are checked. Internal-only matrices ignore terminal edges; tip-only matrices ignore any unary trunk above the tips' common ancestor. Root stems never contribute. Invalid lengths on connecting edges, or overflowing distances, raise an error. `topology_only=True` counts edges without inspecting lengths.

Each method computes its requested block directly. Storage grows quadratically with the number of requested nodes, plus tree traversal storage; tip/internal methods do not allocate the full all-node matrix first. For a few measurements use [single paths](distance-node.md); for distances from one ancestor use [descendant distances](distance-descendants.md).

## Validation

An independent graph traversal checks ordered paths, distances, descendants, farthest-node ties, and matrix blocks. Exact rational path sums check numerical behavior, including extreme finite lengths and overflow. Tests also verify strict selectors and switches, metadata preservation, and failure before any descendant result is yielded. See the [node-distance validation record](https://github.com/eaton-lab/toytree/blob/master/validation/node_distance/README.md) for reproducible tests, benchmarks, and their limits.
