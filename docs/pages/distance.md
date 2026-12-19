<div class="nb-md-page-hook" aria-hidden="true"></div>

# Distances

A distance can measure separation **within one tree**, or disagreement **between trees**. Start by choosing which question you want to answer. These methods measure the supplied trees; they do not estimate uncertainty in their branches or relationships.


```python
import toytree
import pandas as pd
```


```python
# Create a small tree with named tips and internal nodes.
tree = toytree.tree("(((a:1,b:2)AB:2,c:3)ABC:1,(d:2,e:2)DE:2)R;")
tree.draw(layout="r", ts="r", width=500, height=300,
          tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="te67c531a91544ce4ac5ec4410cdb7101" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="300.0px" viewBox="0 0 500.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t26a668ff69714492a7b715247de8ca3e"><g class="toyplot-coordinates-Cartesian" id="t56a26dd0b07f49689198a2d084b158ab"><clipPath id="te217eeeb9ade4c2389c29fe77237d480"><rect x="50.0" y="65.07765902040262" width="400.0" height="200.0"></rect></clipPath><g clip-path="url(#te217eeeb9ade4c2389c29fe77237d480)"></g><g class="toyplot-coordinates-Axis" id="t26ee30b48e454c36872307722da07427" transform="translate(50.0,265.0776590204026)"><line x1="17.340218371840646" y1="0" x2="377.4240265494847" y2="0" style=""></line><g><line x1="17.340218371840646" y1="0" x2="17.340218371840646" y2="-5.0" style=""></line><line x1="89.35698000736947" y1="0" x2="89.35698000736947" y2="-5.0" style=""></line><line x1="161.3737416428983" y1="0" x2="161.3737416428983" y2="-5.0" style=""></line><line x1="233.3905032784271" y1="0" x2="233.3905032784271" y2="-5.0" style=""></line><line x1="305.4072649139559" y1="0" x2="305.4072649139559" y2="-5.0" style=""></line><line x1="377.4240265494847" y1="0" x2="377.4240265494847" y2="-5.0" style=""></line></g><g><g transform="translate(17.340218371840646,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(89.35698000736947,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(161.3737416428983,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(233.3905032784271,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(305.4072649139559,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(377.4240265494847,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t68f07919ce7d49b8bb8fc5d5d80a3ab1"><clipPath id="t639c57500f414e4ca18da6453ec75365"><rect x="35.0" y="35.0" width="430.0" height="230.0"></rect></clipPath><g clip-path="url(#t639c57500f414e4ca18da6453ec75365)"><g class="toytree-mark-Toytree" id="tc08c36a9bd834944a35af206a6aab2a1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 283.4 217.9 L 283.4 240.6 L 355.4 240.6" id="5,0" style=""></path><path d="M 283.4 217.9 L 283.4 195.3 L 427.4 195.3" id="5,1" style=""></path><path d="M 139.4 184.0 L 139.4 150.0 L 355.4 150.0" id="6,2" style=""></path><path d="M 211.4 82.1 L 211.4 104.7 L 355.4 104.7" id="7,3" style=""></path><path d="M 211.4 82.1 L 211.4 59.4 L 355.4 59.4" id="7,4" style=""></path><path d="M 139.4 184.0 L 139.4 217.9 L 283.4 217.9" id="6,5" style=""></path><path d="M 67.3 133.0 L 67.3 184.0 L 139.4 184.0" id="8,6" style=""></path><path d="M 67.3 133.0 L 67.3 82.1 L 211.4 82.1" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(283.391,217.933)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(139.357,183.967)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(211.374,82.0668)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(67.3402,133.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(283.391,217.933)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(139.357,183.967)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(211.374,82.0668)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(67.3402,133.017)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(355.407,240.578)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.424,195.289)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(355.407,150)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(355.407,104.711)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(355.407,59.4223)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t26a668ff69714492a7b715247de8ca3e";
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
        })(modules["toyplot.coordinates.Axis"],"t26ee30b48e454c36872307722da07427",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3134822079999996, "min": -5.2407803125}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Measure one path

How far apart are tips `a` and `b`? Their connecting path has two edges, with lengths 1 and 2.


```python
# Sum lengths along the path between two named tips.
tree.distance.get_node_distance("a", "b")
```




    3.0



The result is 3 in the same units as the input branches. On a time tree that could be elapsed time along the path; on a molecular tree it could be substitutions per site. It is not generally the age of the common ancestor.

## Choose a measurement

| Question | Tutorial |
|---|---|
| How far apart are two nodes, and what connects them? | [Node distances](distance-node.md) |
| What are all pairwise distances within a tree? | [Distance matrices](distance-matrices.md) |
| How far away are descendants or the most distant node? | [Descendants and farthest nodes](distance-descendants.md) |
| How do two trees differ? | [Compare trees](distance-tree.md) |
| Which internal splits differ? | [Robinson–Foulds distances](distance-rf.md) |
| How similar are nonidentical splits? | [Generalized split distances](distance-generalized.md) |
| How do four-tip relationships agree? | [Quartet comparisons](distance-quartets.md) |
| Do topologies or branch lengths differ? | [Branch-score distance](distance-branch-score.md) |

## Calls and inputs

`tree.distance.get_node_distance("a", "b")` and `toytree.distance.get_node_distance(tree, "a", "b")` are equivalent. The methods read their inputs without modifying them.

A node endpoint can be a name, an index, or a Node from this tree. A regular-expression query must resolve to exactly one node for each endpoint; it does not select their MRCA. To measure from a shared ancestor, select it explicitly with `get_mrca_node`. See [node queries](core-query.md).

Between-tree methods require the same set of unique, nonempty tip names. If you need to compare an intersection, prune copies explicitly and explain which taxa were excluded. Internal names do not establish correspondence between trees.

## Validation

We developed a test suite that checks these measurements against an independent traversal of the tree as a graph, including small trees, zero lengths, unary nodes, ambiguous selections, and unchanged inputs. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/distance/README.md) for reproducible checks and their limits.
