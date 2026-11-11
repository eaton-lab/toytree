<div class="nb-md-page-hook" aria-hidden="true"></div>

# Midpoint rooting

Midpoint rooting places the root halfway along the longest path between any two tips. It is a simple way to propose a root when you have meaningful branch lengths but no justified outgroup. It is most useful when contemporary tips have evolved at roughly similar rates: in a strict clock tree, the midpoint recovers the time root.

The method balances the most distant tips, not the average distance to every tip. Its use in distance-based phylogenetics is associated with [Farris (1972)](#references).

## A clocklike tree

This small tree has a known root and equal root-to-tip distances of three. Remove the root before estimating its location.


```python
import toytree
```


```python
clock = toytree.tree("((a:1,b:1):2,(c:2,d:2):1);")

# Infer the root from the unrooted branch lengths.
unrooted = clock.unroot()
midpoint = unrooted.mod.root_on_midpoint()
toytree.mtree([clock, midpoint]).draw(
    shape=(1, 2), layout="d",
    tip_labels_style={"font-size": 12},
    width=560, scale_bar=True, shared_axes=True,
    label=["Known clock root", "Midpoint root"],
);
```


<div class="toyplot" id="t32a45b5cce58476e87a091712e71c1e6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="250.0px" viewBox="0 0 560.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tedc1e2853ef744d8a01716798c4687af"><g class="toyplot-coordinates-Cartesian" id="t34cd8c2688b44b7092c8d06f41c39d30"><clipPath id="tee349fc225914dc981952d5ce58729d7"><rect x="35.00000000000001" y="50.0" width="220.0" height="150.0"></rect></clipPath><g clip-path="url(#tee349fc225914dc981952d5ce58729d7)"></g><g class="toyplot-coordinates-Axis" id="t613ddaae39804932a65cd49ecf19beec" transform="translate(35.00000000000001,200.0)rotate(-90.0)"><line x1="0" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="50.0" y1="0" x2="50.0" y2="5.0" style=""></line><line x1="100.0" y1="0" x2="100.0" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(50.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(100.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3682d0d4a0c04bbf9d63310b453000fb"><clipPath id="te3fc318b442a4b638bd0618cdd43c9f7"><rect x="40.0" y="40.0" width="240.0" height="170.0"></rect></clipPath><g clip-path="url(#te3fc318b442a4b638bd0618cdd43c9f7)"><g class="toytree-mark-Toytree" id="t0a0bfbd1b61e48eeb75b5d8e85ea548c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 91.5 150.0 L 57.2 150.0 L 57.2 200.0" id="4,0" style=""></path><path d="M 91.5 150.0 L 125.7 150.0 L 125.7 200.0" id="4,1" style=""></path><path d="M 228.5 100.0 L 194.3 100.0 L 194.3 200.0" id="5,2" style=""></path><path d="M 228.5 100.0 L 262.8 100.0 L 262.8 200.0" id="5,3" style=""></path><path d="M 160.0 50.0 L 91.5 50.0 L 91.5 150.0" id="6,4" style=""></path><path d="M 160.0 50.0 L 228.5 50.0 L 228.5 100.0" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.2,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(125.733,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(194.267,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.8,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(160.0,42.0)"><text x="-58.73" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Known clock root</text></g></g><g class="toyplot-coordinates-Cartesian" id="t51675d7cd6cd49faa878361c62bbc42c"><clipPath id="t11ac14af7e1e4679b16d4c16a7510530"><rect x="315.0" y="50.0" width="220.0" height="150.0"></rect></clipPath><g clip-path="url(#t11ac14af7e1e4679b16d4c16a7510530)"></g><g class="toyplot-coordinates-Axis" id="t570397dee91e43949744549a70a5a3b7" transform="translate(315.0,200.0)rotate(-90.0)"><line x1="0" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="50.0" y1="0" x2="50.0" y2="5.0" style=""></line><line x1="100.0" y1="0" x2="100.0" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(50.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(100.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb4c11a36be3e4d82a460bcb6c4ff2f14"><clipPath id="t0f4c52289fea46e1812a650663686811"><rect x="320.0" y="40.0" width="240.0" height="170.0"></rect></clipPath><g clip-path="url(#t0f4c52289fea46e1812a650663686811)"><g class="toytree-mark-Toytree" id="t09bb3e46e1884f7e8510eaf17d0f5db8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 371.5 100.0 L 337.2 100.0 L 337.2 200.0" id="4,0" style=""></path><path d="M 371.5 100.0 L 405.7 100.0 L 405.7 200.0" id="4,1" style=""></path><path d="M 508.5 150.0 L 474.3 150.0 L 474.3 200.0" id="5,2" style=""></path><path d="M 508.5 150.0 L 542.8 150.0 L 542.8 200.0" id="5,3" style=""></path><path d="M 440.0 50.0 L 371.5 50.0 L 371.5 100.0" id="6,4" style=""></path><path d="M 440.0 50.0 L 508.5 50.0 L 508.5 150.0" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(337.2,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(405.733,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(474.267,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(542.8,200)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g></g></g></g><g transform="translate(440.0,42.0)"><text x="-44.716" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Midpoint root</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tedc1e2853ef744d8a01716798c4687af";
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
        })(modules["toyplot.coordinates.Axis"],"t613ddaae39804932a65cd49ecf19beec",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t570397dee91e43949744549a70a5a3b7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Both trees separate `a, b` from `c, d`, with the same root position. Equal root-to-tip distances are expected here because the example was constructed under a clock; this success does not establish accuracy under other rate patterns.

## Unequal rates

A long terminal branch can reflect a faster evolutionary rate rather than an older sample. Increase the branch leading to `a` while keeping the original topology. This isolates how a rate difference can change the midpoint.


```python
# Lengthen one lineage without changing the relationships.
variable = clock.set_node_data("dist", {"a": 8}).unroot()
shifted = variable.mod.root_on_midpoint()
shifted.draw(scale_bar=True);
```


<div class="toyplot" id="te61a7088cfbd40b7a65a445b914d263a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t87248a40b0774addaf6a2e4f6290db20"><g class="toyplot-coordinates-Cartesian" id="tcbf3c3b390854c48a02b267d3f62f623"><clipPath id="t6990b0dfcd5f4bc08047a6e367e32c2e"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t6990b0dfcd5f4bc08047a6e367e32c2e)"></g><g class="toyplot-coordinates-Axis" id="t41aadae00b134edcb45463ce8a225fd2" transform="translate(50.0,240.04476420858973)"><line x1="0.9885896200411338" y1="0" x2="178.5752857544686" y2="0" style=""></line><g><line x1="14.649104707304787" y1="0" x2="14.649104707304787" y2="-5.0" style=""></line><line x1="69.29116505635939" y1="0" x2="69.29116505635939" y2="-5.0" style=""></line><line x1="123.933225405414" y1="0" x2="123.933225405414" y2="-5.0" style=""></line><line x1="178.5752857544686" y1="0" x2="178.5752857544686" y2="-5.0" style=""></line></g><g><g transform="translate(14.649104707304787,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(69.29116505635939,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(123.933225405414,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(178.5752857544686,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta253d02a68554d81bc79b78811552396"><clipPath id="t6474bcbae5f24bc0aa4d3d14c1c28b37"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t6474bcbae5f24bc0aa4d3d14c1c28b37)"><g class="toytree-mark-Toytree" id="t68ff80a577ee4884a6b0609ff0af1ccf"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 171.0 L 51.0 217.8 L 228.6 217.8" id="6,0" style=""></path><path d="M 92.0 124.1 L 92.0 164.3 L 119.3 164.3" id="5,1" style=""></path><path d="M 173.9 83.9 L 173.9 110.7 L 228.6 110.7" id="4,2" style=""></path><path d="M 173.9 83.9 L 173.9 57.2 L 228.6 57.2" id="4,3" style=""></path><path d="M 92.0 124.1 L 92.0 83.9 L 173.9 83.9" id="5,4" style=""></path><path d="M 51.0 171.0 L 51.0 124.1 L 92.0 124.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(228.575,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(119.291,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(228.575,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(228.575,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t87248a40b0774addaf6a2e4f6290db20";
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
        })(modules["toyplot.coordinates.Axis"],"t41aadae00b134edcb45463ce8a225fd2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.7841839824000003, "min": -6.5361842}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The root moves onto the branch leading to `a`. The longest tip-to-tip path has changed, so its midpoint no longer matches the known root split. This is a consequence of the criterion, not a change in the unrooted relationships. [Branch-rate simulation](rtree-branch-rates.md) provides richer examples of clock variation, while [MAD rooting](mod-rooting-mad.md) evaluates deviations across all tip pairs.

## Balanced midpoint

`root_on_balanced_midpoint()` minimizes the largest distance from the root to a tip—the tree-center objective. On a tree with non-negative branch lengths, a diameter midpoint solves that objective too. ToyTree therefore uses the same verified implementation for both names.


```python
# The compatibility method finds the same center.
balanced = variable.mod.root_on_balanced_midpoint()
print(balanced.get_topology_id() == shifted.get_topology_id())
```

    True


The result is `True`; the root positions also agree. Balanced midpoint is not a separate safeguard against an unusually long branch. Its retained `tolerance` argument must be positive and finite, but the shared algorithm locates the center directly rather than iterating.

## Command-line midpoint rooting

```bash
toytree root midpoint -i TREE.nwk -o ROOTED.nwk
```

The command uses the same midpoint algorithm and input requirements as Python.
Stored edge ownership is honored automatically; add `--edge-features` for
previously unregistered branch annotations. Balanced midpoint is not exposed
as a separate CLI method because it delegates to the same algorithm.

## Inputs and validation

Use finite, non-negative lengths with at least one positive edge. Zero-length edges are allowed, but an all-zero tree contains no branch-length rooting information. Like `root()`, both methods return copies unless `inplace=True` and accept `edge_features` for additional branch data.

Tests compare the largest resulting root-to-tip distance with half the original tip-distance diameter, using independently calculated distances. They include zero-length branches and different starting rootings, and verify preservation of tip-to-tip distances. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rooting).

## References

- Farris, J. S. (1972). [Estimating phylogenetic trees from distance matrices](https://doi.org/10.1086/282802). *The American Naturalist*, 106, 645–668.
