<div class="nb-md-page-hook" aria-hidden="true"></div>

# Node distances

Measure the length of the unique path connecting two nodes. Start with two names and a branch-length sum; then inspect the path itself.


```python
import toytree
```


```python
# Create a small tree with named tips and internal nodes.
tree = toytree.tree("(((a:1,b:2)AB:2,c:3)ABC:1,(d:2,e:2)DE:2)R;")
tree.draw(layout="r", ts="r", width=500, height=300,
          tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="t24ae0625e01449b3b8550355f8275ac7" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="300.0px" viewBox="0 0 500.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6b4e642fc5194407b31e12feab49c940"><g class="toyplot-coordinates-Cartesian" id="t9ce50d6fa4714b1fb8e0af1c91d1722c"><clipPath id="t513cc8c0661b4e1c9c2c77c9e6d05862"><rect x="50.0" y="65.07765902040262" width="400.0" height="200.0"></rect></clipPath><g clip-path="url(#t513cc8c0661b4e1c9c2c77c9e6d05862)"></g><g class="toyplot-coordinates-Axis" id="td940858b331e4289b20abd341aa0b143" transform="translate(50.0,265.0776590204026)"><line x1="17.340218371840646" y1="0" x2="377.4240265494847" y2="0" style=""></line><g><line x1="17.340218371840646" y1="0" x2="17.340218371840646" y2="-5.0" style=""></line><line x1="89.35698000736947" y1="0" x2="89.35698000736947" y2="-5.0" style=""></line><line x1="161.3737416428983" y1="0" x2="161.3737416428983" y2="-5.0" style=""></line><line x1="233.3905032784271" y1="0" x2="233.3905032784271" y2="-5.0" style=""></line><line x1="305.4072649139559" y1="0" x2="305.4072649139559" y2="-5.0" style=""></line><line x1="377.4240265494847" y1="0" x2="377.4240265494847" y2="-5.0" style=""></line></g><g><g transform="translate(17.340218371840646,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(89.35698000736947,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(161.3737416428983,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(233.3905032784271,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(305.4072649139559,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(377.4240265494847,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t61d2f21c2d0b4e8d9c4509d0a14cd15d"><clipPath id="t0b7c81a1b83f46e099fb767f90965e24"><rect x="35.0" y="35.0" width="430.0" height="230.0"></rect></clipPath><g clip-path="url(#t0b7c81a1b83f46e099fb767f90965e24)"><g class="toytree-mark-Toytree" id="t6d2f574637844e47956b744f43e90714"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 283.4 217.9 L 283.4 240.6 L 355.4 240.6" id="5,0" style=""></path><path d="M 283.4 217.9 L 283.4 195.3 L 427.4 195.3" id="5,1" style=""></path><path d="M 139.4 184.0 L 139.4 150.0 L 355.4 150.0" id="6,2" style=""></path><path d="M 211.4 82.1 L 211.4 104.7 L 355.4 104.7" id="7,3" style=""></path><path d="M 211.4 82.1 L 211.4 59.4 L 355.4 59.4" id="7,4" style=""></path><path d="M 139.4 184.0 L 139.4 217.9 L 283.4 217.9" id="6,5" style=""></path><path d="M 67.3 133.0 L 67.3 184.0 L 139.4 184.0" id="8,6" style=""></path><path d="M 67.3 133.0 L 67.3 82.1 L 211.4 82.1" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(283.391,217.933)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(139.357,183.967)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(211.374,82.0668)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(67.3402,133.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(283.391,217.933)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(139.357,183.967)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(211.374,82.0668)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(67.3402,133.017)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(355.407,240.578)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.424,195.289)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(355.407,150)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(355.407,104.711)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(355.407,59.4223)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6b4e642fc5194407b31e12feab49c940";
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
        })(modules["toyplot.coordinates.Axis"],"td940858b331e4289b20abd341aa0b143",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3134822079999996, "min": -5.2407803125}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## get_node_distance

Tips `a` and `c` connect through `AB` and `ABC`. Compare the branch-length sum with the number of edges.


```python
# Sum the branch lengths between a and c.
tree.distance.get_node_distance("a", "c")
```




    6.0




```python
# Count edges along the same path instead.
tree.distance.get_node_distance("a", "c", topology_only=True)
```




    3



The length is `1 + 2 + 3 = 6`; the path crosses three edges. `topology_only=True` counts edges, not intervening nodes, and does not change the tree's lengths. Measuring a node against itself returns zero.

## get_node_path

Return the ordered tuple of Node objects, including both endpoints. Reversing the endpoints reverses the path.


```python
# Inspect the nodes in the connecting path.
path = tree.distance.get_node_path("a", "c")

# Show the names of the nodes along the path.
print([node.name for node in path])
```

    ['a', 'AB', 'ABC', 'c']



```python
# Highlight the connecting edges with an annotation overlay.
selected = set(path)
mask = [node in selected and node.up in selected for node in tree]
canvas, axes, mark = tree.draw(
    layout="r", ts="r", width=500, height=300,
    edge_colors="#bbbbbb", edge_widths=3,
    tip_labels_style={"font-size": 14}, scale_bar=True,
)
tree.annotate.add_edges(axes, mask=mask, color="darkcyan", width=3);
```


<div class="toyplot" id="t95e06b87518044acae9aa7576ea990ed" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="300.0px" viewBox="0 0 500.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb2d8807bb0e84f0fba612cab35ca3cd3"><g class="toyplot-coordinates-Cartesian" id="t3cee605d0bfa44db9deddf332f0921fd"><clipPath id="te5427d0398724a168ccfabada2cb303b"><rect x="50.0" y="65.07765902040262" width="400.0" height="200.0"></rect></clipPath><g clip-path="url(#te5427d0398724a168ccfabada2cb303b)"></g><g class="toyplot-coordinates-Axis" id="t12ba7082b023428a9ffb659536b41fb4" transform="translate(50.0,265.0776590204026)"><line x1="17.340218371840646" y1="0" x2="377.4240265494847" y2="0" style=""></line><g><line x1="17.340218371840646" y1="0" x2="17.340218371840646" y2="-5.0" style=""></line><line x1="89.35698000736947" y1="0" x2="89.35698000736947" y2="-5.0" style=""></line><line x1="161.3737416428983" y1="0" x2="161.3737416428983" y2="-5.0" style=""></line><line x1="233.3905032784271" y1="0" x2="233.3905032784271" y2="-5.0" style=""></line><line x1="305.4072649139559" y1="0" x2="305.4072649139559" y2="-5.0" style=""></line><line x1="377.4240265494847" y1="0" x2="377.4240265494847" y2="-5.0" style=""></line></g><g><g transform="translate(17.340218371840646,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(89.35698000736947,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(161.3737416428983,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(233.3905032784271,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(305.4072649139559,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(377.4240265494847,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t00682bbc2883475a898d28d03adad33b"><clipPath id="t24a089e028704831b32e601dadaa3d65"><rect x="35.0" y="35.0" width="430.0" height="230.0"></rect></clipPath><g clip-path="url(#t24a089e028704831b32e601dadaa3d65)"><g class="toytree-mark-Toytree" id="tef74137db469425faa04761f5c311591"><g class="toytree-Edges" style="stroke:rgb(73.3%,73.3%,73.3%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 283.4 217.9 L 283.4 240.6 L 355.4 240.6" id="5,0" style="stroke-width:3"></path><path d="M 283.4 217.9 L 283.4 195.3 L 427.4 195.3" id="5,1" style="stroke-width:3"></path><path d="M 139.4 184.0 L 139.4 150.0 L 355.4 150.0" id="6,2" style="stroke-width:3"></path><path d="M 211.4 82.1 L 211.4 104.7 L 355.4 104.7" id="7,3" style="stroke-width:3"></path><path d="M 211.4 82.1 L 211.4 59.4 L 355.4 59.4" id="7,4" style="stroke-width:3"></path><path d="M 139.4 184.0 L 139.4 217.9 L 283.4 217.9" id="6,5" style="stroke-width:3"></path><path d="M 67.3 133.0 L 67.3 184.0 L 139.4 184.0" id="8,6" style="stroke-width:3"></path><path d="M 67.3 133.0 L 67.3 82.1 L 211.4 82.1" id="8,7" style="stroke-width:3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(283.391,217.933)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(139.357,183.967)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(211.374,82.0668)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(67.3402,133.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(283.391,217.933)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(139.357,183.967)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(211.374,82.0668)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(67.3402,133.017)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(355.407,240.578)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.424,195.289)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(355.407,150)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(355.407,104.711)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(355.407,59.4223)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g><g class="toytree-Annotation-Lines" id="t1198fad4356448d39ac246123553e594" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0;opacity:1.0;stroke-linecap:round"><path id="Line-0" d="M 283.3905 217.93324 L 283.3905 240.57766 L 355.40726 240.57766" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:3.0"></path><path id="Line-1" d="M 139.35698 183.96662 L 139.35698 150 L 355.40726 150" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:3.0"></path><path id="Line-2" d="M 139.35698 183.96662 L 139.35698 217.93324 L 283.3905 217.93324" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:3.0"></path></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tb2d8807bb0e84f0fba612cab35ca3cd3";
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
        })(modules["toyplot.coordinates.Axis"],"t12ba7082b023428a9ffb659536b41fb4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3134822079999996, "min": -5.2407803125}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The highlighted path is `a → AB → ABC → c`. An edge belongs to its child node. Do not sum `dist` over every Node in the tuple: the common ancestor's incoming branch lies outside the path.

## iter_node_path

Use the iterator when consuming one path a node at a time. It yields the same Node objects in the same order.


```python
# Collect names from the iterator rather than storing a tuple of Nodes.
[node.name for node in tree.distance.iter_node_path("a", "c")]
```




    ['a', 'AB', 'ABC', 'c']



## Select an internal endpoint

An internal node can be selected by its name, if named, or its index. It is often easier to identify it through two descendants. Endpoint queries themselves must select exactly one node.


```python
# Select the common ancestor explicitly, then measure from it.
ancestor = tree.get_mrca_node("a", "b")
tree.distance.get_node_distance(ancestor, "c")
```




    5.0



The result is 5: two units from `AB` to `ABC`, then three to `c`. Missing or ambiguous queries and Nodes from another tree are rejected. Integer indices, including negative indices, select positions; strings select names. For example, `"1"` selects a node named `1`, whereas `1` selects node index 1. Regex selectors begin with `~` and must match exactly one node. Booleans are not node indices.

## Roots, stems, and lengths

Weighted paths require finite, nonnegative lengths on the connecting edges; zero-length edges are valid. Unrelated edges are not inspected. The stored root stem does not connect two existing nodes, so it contributes nothing to these distances. Rerooting preserves named tip-to-tip length sums. Edge counts can change when a binary root is inserted into or removed from an edge; they describe the current node representation.

Switches such as `topology_only` require Boolean values. If a path sum exceeds the floating-point range, the calculation raises an error rather than returning infinity. Rescale branch lengths to smaller numerical values before retrying; the distance units change accordingly.

## Validation

An independent graph traversal checks ordered paths, distances, descendants, farthest-node ties, and matrix blocks. Exact rational path sums check numerical behavior, including extreme finite lengths and overflow. Tests also verify strict selectors and switches, metadata preservation, and failure before any descendant result is yielded. See the [node-distance validation record](https://github.com/eaton-lab/toytree/blob/master/validation/node_distance/README.md) for reproducible tests, benchmarks, and their limits.
