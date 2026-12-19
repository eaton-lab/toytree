<div class="nb-md-page-hook" aria-hidden="true"></div>

# Descendants and farthest nodes

When the question concerns one ancestor or one starting node, use a targeted traversal rather than an all-pairs matrix.


```python
import toytree
```


```python
# Create a small tree with named tips and internal nodes.
tree = toytree.tree("(((a:1,b:2)AB:2,c:3)ABC:1,(d:2,e:2)DE:2)R;")

# Draw the tree with node names and branch lengths.
tree.draw(layout="r", ts="r", width=500, height=300,
          tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="t5a88e76bb97d4b43885efb35e1cab911" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="300.0px" viewBox="0 0 500.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc9ec9ea18ca648feb850b20392284cd1"><g class="toyplot-coordinates-Cartesian" id="tbea272f624734d0bb578ecdaa89bc7e7"><clipPath id="t83b06f05a47c47a1bc6bb83e6a44ce47"><rect x="50.0" y="65.07765902040262" width="400.0" height="200.0"></rect></clipPath><g clip-path="url(#t83b06f05a47c47a1bc6bb83e6a44ce47)"></g><g class="toyplot-coordinates-Axis" id="t1b08927d8137470e83466b48a60dec1c" transform="translate(50.0,265.0776590204026)"><line x1="17.340218371840646" y1="0" x2="377.4240265494847" y2="0" style=""></line><g><line x1="17.340218371840646" y1="0" x2="17.340218371840646" y2="-5.0" style=""></line><line x1="89.35698000736947" y1="0" x2="89.35698000736947" y2="-5.0" style=""></line><line x1="161.3737416428983" y1="0" x2="161.3737416428983" y2="-5.0" style=""></line><line x1="233.3905032784271" y1="0" x2="233.3905032784271" y2="-5.0" style=""></line><line x1="305.4072649139559" y1="0" x2="305.4072649139559" y2="-5.0" style=""></line><line x1="377.4240265494847" y1="0" x2="377.4240265494847" y2="-5.0" style=""></line></g><g><g transform="translate(17.340218371840646,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(89.35698000736947,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(161.3737416428983,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(233.3905032784271,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(305.4072649139559,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(377.4240265494847,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t203f98fba9ae40838843486644d0a5c0"><clipPath id="t208d15d77dad49d09084af4a72e147e4"><rect x="35.0" y="35.0" width="430.0" height="230.0"></rect></clipPath><g clip-path="url(#t208d15d77dad49d09084af4a72e147e4)"><g class="toytree-mark-Toytree" id="t0357598dfe8e4b71ae9048dc64663b05"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 283.4 217.9 L 283.4 240.6 L 355.4 240.6" id="5,0" style=""></path><path d="M 283.4 217.9 L 283.4 195.3 L 427.4 195.3" id="5,1" style=""></path><path d="M 139.4 184.0 L 139.4 150.0 L 355.4 150.0" id="6,2" style=""></path><path d="M 211.4 82.1 L 211.4 104.7 L 355.4 104.7" id="7,3" style=""></path><path d="M 211.4 82.1 L 211.4 59.4 L 355.4 59.4" id="7,4" style=""></path><path d="M 139.4 184.0 L 139.4 217.9 L 283.4 217.9" id="6,5" style=""></path><path d="M 67.3 133.0 L 67.3 184.0 L 139.4 184.0" id="8,6" style=""></path><path d="M 67.3 133.0 L 67.3 82.1 L 211.4 82.1" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(283.391,217.933)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(139.357,183.967)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(211.374,82.0668)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(67.3402,133.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(283.391,217.933)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(139.357,183.967)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(211.374,82.0668)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(67.3402,133.017)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(355.407,240.578)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.424,195.289)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(355.407,150)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(355.407,104.711)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(355.407,59.4223)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc9ec9ea18ca648feb850b20392284cd1";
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
        })(modules["toyplot.coordinates.Axis"],"t1b08927d8137470e83466b48a60dec1c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3134822079999996, "min": -5.2407803125}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## get_descendant_dists

Return a dictionary mapping Nodes to their distance from the selected ancestor. The starting node is included at distance zero; omitting it selects the root.


```python
# Select the common ancestor of a and c.
ancestor = tree.get_mrca_node("a", "c")

# Get the dictionary of descendant Nodes and their distances.
distances = tree.distance.get_descendant_dists(ancestor)

# Show the returned dictionary.
distances
```




    {<Node(idx=6, name='ABC')>: 0.0,
     <Node(idx=5, name='AB')>: 2.0,
     <Node(idx=0, name='a')>: 3.0,
     <Node(idx=1, name='b')>: 4.0,
     <Node(idx=2, name='c')>: 3.0}



`a` and `c` are both three units from `ABC`; `b` is four. These are distances from the ancestor, not pairwise distances among its descendants. Use `topology_only=True` for edge counts.

## iter_descendant_dists

The iterator yields the same `(Node, distance)` pairs in preorder, beginning with the selected node. On first iteration it validates and prepares the entire requested subtree before yielding any result. An invalid later edge or an overflowing sum therefore cannot leave a loop with partial results. Preparation takes linear time and storage in that subtree. Only descendant edges are included; the starting node's incoming edge is outside the calculation.


```python
# Get an iterator over descendant Nodes and their distances.
pairs = tree.distance.iter_descendant_dists(ancestor)

# Unpack the iterator to show each (Node, distance) pair.
print(*pairs, sep="\n")
```

    (<Node(idx=6, name='ABC')>, 0.0)
    (<Node(idx=5, name='AB')>, 2.0)
    (<Node(idx=0, name='a')>, 3.0)
    (<Node(idx=1, name='b')>, 4.0)
    (<Node(idx=2, name='c')>, 3.0)


## get_farthest_node

Search across the whole tree by default, or only below the selected node with `descendants_only=True`. The result is a Node, not necessarily a tip when zero-length paths tie.


```python
# Find the farthest node from a anywhere in the tree.
farthest = tree.distance.get_farthest_node("a")

# Show the returned Node.
print(farthest)

# Restrict the search to descendants of ABC.
below = tree.distance.get_farthest_node(ancestor, descendants_only=True)

# Show the returned Node.
print(below)
```

    <Node(idx=3, name='d')>
    <Node(idx=1, name='b')>


From `a`, tips `d` and `e` tie at eight units; `d` wins because its index is smaller. Below `ABC`, `b` is the farthest at four units. Ties always select the lowest current index, so reordering branches can change the returned Node while leaving the distance unchanged.

## get_farthest_node_distance

Request the numerical distance when the Node itself is not needed.


```python
# Measure the distance to the farthest node from a.
distance = tree.distance.get_farthest_node_distance("a")

# Show the returned distance.
print(distance)

# Measure the farthest distance below ABC instead.
distance_below = tree.distance.get_farthest_node_distance(
    ancestor, descendants_only=True,
)

# Show the returned distance.
print(distance_below)
```

    8.0
    4.0


Omitting the starting node, or passing `None`, selects the root in both farthest-node methods. A tip searched with `descendants_only=True` includes only itself, so the result is zero. Whole-tree farthest searches take linear time and storage without allocating a distance matrix. The switches `topology_only` and `descendants_only` require Boolean values; invalid lengths or overflowing sums in the search domain raise an error.


```python
# Find the farthest node from the root using the shared default.
tree.distance.get_farthest_node()
```




    <Node(idx=1, name='b')>



## Validation

An independent graph traversal checks ordered paths, distances, descendants, farthest-node ties, and matrix blocks. Exact rational path sums check numerical behavior, including extreme finite lengths and overflow. Tests also verify strict selectors and switches, metadata preservation, and failure before any descendant result is yielded. See the [node-distance validation record](https://github.com/eaton-lab/toytree/blob/master/validation/node_distance/README.md) for reproducible tests, benchmarks, and their limits.
