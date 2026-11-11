<div class="nb-md-page-hook" aria-hidden="true"></div>

# Perturb branch lengths

Randomly change branch lengths to test an algorithm or explore how sensitive a result is to the supplied tree. `edges_slider` changes the relative placement of internal nodes, whereas `edges_multiplier` makes the entire tree taller or shorter by one common factor. Both retain the topology.

These perturbations are choices you impose, not estimates of phylogenetic uncertainty. Each example returns a modified copy; see [Modify trees](mod.md#copies-and-in-place-edits) for editing in place.


```python
import toytree
```


```python
# Create a tree with named internal nodes and a root height of 3.
tree = toytree.tree("((a:1,b:1)AB:2,(c:1,d:1)CD:2,e:3)R;")

# Show the node names and branch-length scale.
tree.draw(ts="r", tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="t26ed38b6fee946b3be9816aead9f572b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4cca305e6c344ff391c2d803f03b889b"><g class="toyplot-coordinates-Cartesian" id="t33c708e141c24652a92874acdb46bdbd"><clipPath id="tad53fde4a7be45f0964a27383ae5cd2a"><rect x="50.0" y="65.0108396974756" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tad53fde4a7be45f0964a27383ae5cd2a)"></g><g class="toyplot-coordinates-Axis" id="t6a901cde61674aa68f57cbcf7e82cc17" transform="translate(50.0,240.0108396974756)"><line x1="17.38561221287033" y1="0" x2="177.36492636239788" y2="0" style=""></line><g><line x1="17.38561221287033" y1="0" x2="17.38561221287033" y2="-5.0" style=""></line><line x1="70.71205026271285" y1="0" x2="70.71205026271285" y2="-5.0" style=""></line><line x1="124.03848831255534" y1="0" x2="124.03848831255534" y2="-5.0" style=""></line><line x1="177.36492636239788" y1="0" x2="177.36492636239788" y2="-5.0" style=""></line></g><g><g transform="translate(17.38561221287033,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(70.71205026271285,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(124.03848831255534,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(177.36492636239788,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t078ec8c456354a5c996bcc5ef1e2f346"><clipPath id="t117daf7a8c4d4990a6a11b7065e27cc2"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t117daf7a8c4d4990a6a11b7065e27cc2)"><g class="toytree-mark-Toytree" id="t58c201ce07364a28894fb9500daacf43"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 174.0 196.0 L 174.0 215.5 L 227.4 215.5" id="5,0" style=""></path><path d="M 174.0 196.0 L 174.0 176.5 L 227.4 176.5" id="5,1" style=""></path><path d="M 174.0 118.0 L 174.0 137.5 L 227.4 137.5" id="6,2" style=""></path><path d="M 174.0 118.0 L 174.0 98.5 L 227.4 98.5" id="6,3" style=""></path><path d="M 67.4 124.5 L 67.4 59.5 L 227.4 59.5" id="7,4" style=""></path><path d="M 67.4 124.5 L 67.4 196.0 L 174.0 196.0" id="7,5" style=""></path><path d="M 67.4 124.5 L 67.4 118.0 L 174.0 118.0" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(174.038,196.008)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(174.038,117.997)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(67.3856,124.498)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(174.038,196.008)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(174.038,117.997)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(67.3856,124.498)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(227.365,215.511)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(227.365,176.505)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(227.365,137.5)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(227.365,98.4946)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(227.365,59.4892)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t4cca305e6c344ff391c2d803f03b889b";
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
        })(modules["toyplot.coordinates.Axis"],"t6a901cde61674aa68f57cbcf7e82cc17",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4244625080048636, "min": -3.326022379305}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The root is at height 3, and both named internal nodes are at height 1. We use downward-facing trees with `shared_axes=True` below so that differences in height remain visible on a common numerical scale.

## edges_slider

Move internal nodes when you want to alter the lengths of individual branches while keeping root and tip heights fixed. `prop` controls how far a node can move toward its parent or its nearest child: smaller values restrict the change, while values close to 1 allow nearly the full available interval. It must be greater than 0 and less than 1.

For `AB` in this tree, `prop=0.5` allows a new height between 0.5 and 2: halfway down toward its children or halfway up toward its parent. A random height is drawn within that interval.


```python
# Return a copy with randomly shifted internal heights.
shifted = tree.mod.edges_slider(prop=0.5, seed=12)

# Compare the two trees on the same height scale.
toytree.mtree([tree, shifted]).draw(
    shape=(1, 2), layout="d", ts="r",
    tip_labels_style={"font-size": 14},
    label=['Original', 'Internal nodes shifted'],
    scale_bar=True, shared_axes=True,
);
```


<div class="toyplot" id="t985bd499b44c420f904ce49e9ab4dd0d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="452.5px" height="250.0px" viewBox="0 0 452.5 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t36a1c1c71564455db74c1ffeb0a98f5c"><g class="toyplot-coordinates-Cartesian" id="t7bdbd4be78eb4b18befb302f902033b7"><clipPath id="t54155058797e42eea1624c670ff6b9d6"><rect x="34.999999999956685" y="50.0" width="166.25" height="150.0"></rect></clipPath><g clip-path="url(#t54155058797e42eea1624c670ff6b9d6)"></g><g class="toyplot-coordinates-Axis" id="t33248a97094843f79a30c61c5f22fa93" transform="translate(34.999999999956685,200.0)rotate(-90.0)"><line x1="17.784000000000002" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="17.784000000000002" y1="0" x2="17.784000000000002" y2="5.0" style=""></line><line x1="61.85600000000001" y1="0" x2="61.85600000000001" y2="5.0" style=""></line><line x1="105.928" y1="0" x2="105.928" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(17.784000000000002,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.85600000000001,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(105.928,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t05cd085fa73149e88221dec7eb91d858"><clipPath id="t16d900cce98a4116a964c22fc5881f81"><rect x="40.0" y="40.0" width="186.25" height="170.0"></rect></clipPath><g clip-path="url(#t16d900cce98a4116a964c22fc5881f81)"><g class="toytree-mark-Toytree" id="t0ba0661859d64f6f84b49ab1d5d2c34d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 83.9 138.1 L 67.5 138.1 L 67.5 182.2" id="5,0" style=""></path><path d="M 83.9 138.1 L 100.3 138.1 L 100.3 182.2" id="5,1" style=""></path><path d="M 149.5 138.1 L 133.1 138.1 L 133.1 182.2" id="6,2" style=""></path><path d="M 149.5 138.1 L 165.9 138.1 L 165.9 182.2" id="6,3" style=""></path><path d="M 144.1 50.0 L 198.8 50.0 L 198.8 182.2" id="7,4" style=""></path><path d="M 144.1 50.0 L 83.9 50.0 L 83.9 138.1" id="7,5" style=""></path><path d="M 144.1 50.0 L 149.5 50.0 L 149.5 138.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(83.9062,138.144)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(149.531,138.144)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(144.063,50)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(83.9062,138.144)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(149.531,138.144)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(144.063,50)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(67.5,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(100.312,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(133.125,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(165.938,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(198.75,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(133.125,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t9933de1e47c840a2844aec55c7b6c4d7"><clipPath id="t1fd44e7cce0a497c801eaa74b9094128"><rect x="261.2499999999567" y="50.0" width="166.25" height="150.0"></rect></clipPath><g clip-path="url(#t1fd44e7cce0a497c801eaa74b9094128)"></g><g class="toyplot-coordinates-Axis" id="ta2cebf72a1a54be6861e21424ecff578" transform="translate(261.2499999999567,200.0)rotate(-90.0)"><line x1="17.784000000000002" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="17.784000000000002" y1="0" x2="17.784000000000002" y2="5.0" style=""></line><line x1="61.85600000000001" y1="0" x2="61.85600000000001" y2="5.0" style=""></line><line x1="105.928" y1="0" x2="105.928" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(17.784000000000002,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.85600000000001,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(105.928,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t9ac97e741ba84738acd5c198ebdf9c9a"><clipPath id="td307f2f7d8f141bd8fa60c6c979494a8"><rect x="266.25" y="40.0" width="186.25" height="170.0"></rect></clipPath><g clip-path="url(#td307f2f7d8f141bd8fa60c6c979494a8)"><g class="toytree-mark-Toytree" id="t844b9ee83d484e118d9063bdb6660763"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 310.2 97.6 L 293.7 97.6 L 293.7 182.2" id="5,0" style=""></path><path d="M 310.2 97.6 L 326.6 97.6 L 326.6 182.2" id="5,1" style=""></path><path d="M 375.8 147.7 L 359.4 147.7 L 359.4 182.2" id="6,2" style=""></path><path d="M 375.8 147.7 L 392.2 147.7 L 392.2 182.2" id="6,3" style=""></path><path d="M 370.3 50.0 L 425.0 50.0 L 425.0 182.2" id="7,4" style=""></path><path d="M 370.3 50.0 L 310.2 50.0 L 310.2 97.6" id="7,5" style=""></path><path d="M 370.3 50.0 L 375.8 50.0 L 375.8 147.7" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(310.156,97.5921)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(375.781,147.664)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(370.313,50)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(310.156,97.5921)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(375.781,147.664)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(370.313,50)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(293.75,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(326.562,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(359.375,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(392.188,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(425,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(359.375,42.0)"><text x="-72.73700000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Internal nodes shifted</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t36a1c1c71564455db74c1ffeb0a98f5c";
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
        })(modules["toyplot.coordinates.Axis"],"t33248a97094843f79a30c61c5f22fa93",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.40352151025594485}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta2cebf72a1a54be6861e21424ecff578",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.40352151025594485}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


With this seed, `AB` rises from height 1 to about 1.92, while `CD` falls to about 0.78. The branches below `AB` lengthen and its incoming branch shortens; the reverse happens at `CD`. Root-to-tip distances remain 3, but the distance between `a` and `b` increases from 2 to about 3.84.

The method visits all internal nodes except the root; it does not take a node-selection query. For a chosen node and a specified height, use [edges_set_node_heights](mod-edges.md#edges_set_node_heights). When internal nodes are nested, each move uses the current neighboring bounds. The seed controls both the choice of traversal order and the sampled heights.

### Limit the displacement

Use a smaller `prop` for a gentler perturbation. Repeating the seed on the same input makes the contrast reproducible.


```python
# Repeat the perturbation with a narrower range of allowed heights.
gentle = tree.mod.edges_slider(prop=0.2, seed=12)

# Compare the two trees on the same height scale.
toytree.mtree([tree, gentle]).draw(
    shape=(1, 2), layout="d", ts="r",
    tip_labels_style={"font-size": 14},
    label=['Original', 'Smaller shifts'],
    scale_bar=True, shared_axes=True,
);
```


<div class="toyplot" id="t93691069478b46f4b3f6db4d8258b3b5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="452.5px" height="250.0px" viewBox="0 0 452.5 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t97a74d9a3335416d86427fa5985622ca"><g class="toyplot-coordinates-Cartesian" id="tb58b4385820a407f80ebb422f88fcc29"><clipPath id="t61dd25f9d9464c7784128649698fcd4d"><rect x="34.999999999956685" y="50.0" width="166.25" height="150.0"></rect></clipPath><g clip-path="url(#t61dd25f9d9464c7784128649698fcd4d)"></g><g class="toyplot-coordinates-Axis" id="tcdadd0cac66046228441add1a72bb371" transform="translate(34.999999999956685,200.0)rotate(-90.0)"><line x1="17.784000000000002" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="17.784000000000002" y1="0" x2="17.784000000000002" y2="5.0" style=""></line><line x1="61.85600000000001" y1="0" x2="61.85600000000001" y2="5.0" style=""></line><line x1="105.928" y1="0" x2="105.928" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(17.784000000000002,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.85600000000001,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(105.928,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td8a8ddd5433e4f40950e5f44c4a09f59"><clipPath id="t0c1e9cc8f17549208e0258f9f0de6686"><rect x="40.0" y="40.0" width="186.25" height="170.0"></rect></clipPath><g clip-path="url(#t0c1e9cc8f17549208e0258f9f0de6686)"><g class="toytree-mark-Toytree" id="tcba943f0add34d28b2ff5358698b3323"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 83.9 138.1 L 67.5 138.1 L 67.5 182.2" id="5,0" style=""></path><path d="M 83.9 138.1 L 100.3 138.1 L 100.3 182.2" id="5,1" style=""></path><path d="M 149.5 138.1 L 133.1 138.1 L 133.1 182.2" id="6,2" style=""></path><path d="M 149.5 138.1 L 165.9 138.1 L 165.9 182.2" id="6,3" style=""></path><path d="M 144.1 50.0 L 198.8 50.0 L 198.8 182.2" id="7,4" style=""></path><path d="M 144.1 50.0 L 83.9 50.0 L 83.9 138.1" id="7,5" style=""></path><path d="M 144.1 50.0 L 149.5 50.0 L 149.5 138.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(83.9062,138.144)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(149.531,138.144)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(144.063,50)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(83.9062,138.144)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(149.531,138.144)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(144.063,50)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(67.5,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(100.312,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(133.125,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(165.938,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(198.75,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(133.125,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t33553e94de2f4a4cb97fc1a077f439c7"><clipPath id="t28c3df8133764ac18a1fc62cb45d34e4"><rect x="261.2499999999567" y="50.0" width="166.25" height="150.0"></rect></clipPath><g clip-path="url(#t28c3df8133764ac18a1fc62cb45d34e4)"></g><g class="toyplot-coordinates-Axis" id="tb913727c7f8445b18d47c7b1ae8450d2" transform="translate(261.2499999999567,200.0)rotate(-90.0)"><line x1="17.784000000000002" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="17.784000000000002" y1="0" x2="17.784000000000002" y2="5.0" style=""></line><line x1="61.85600000000001" y1="0" x2="61.85600000000001" y2="5.0" style=""></line><line x1="105.928" y1="0" x2="105.928" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(17.784000000000002,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.85600000000001,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(105.928,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t6dc8a3939573495d89ec34f2f574d40c"><clipPath id="t72cafbea1d284594913abd6f59c7541b"><rect x="266.25" y="40.0" width="186.25" height="170.0"></rect></clipPath><g clip-path="url(#t72cafbea1d284594913abd6f59c7541b)"><g class="toytree-mark-Toytree" id="te8a36fe639a34c07ae6a040bc442f56e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 310.2 121.9 L 293.7 121.9 L 293.7 182.2" id="5,0" style=""></path><path d="M 310.2 121.9 L 326.6 121.9 L 326.6 182.2" id="5,1" style=""></path><path d="M 375.8 142.0 L 359.4 142.0 L 359.4 182.2" id="6,2" style=""></path><path d="M 375.8 142.0 L 392.2 142.0 L 392.2 182.2" id="6,3" style=""></path><path d="M 370.3 50.0 L 425.0 50.0 L 425.0 182.2" id="7,4" style=""></path><path d="M 370.3 50.0 L 310.2 50.0 L 310.2 121.9" id="7,5" style=""></path><path d="M 370.3 50.0 L 375.8 50.0 L 375.8 142.0" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(310.156,121.923)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(375.781,141.952)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(370.313,50)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(310.156,121.923)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(375.781,141.952)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(370.313,50)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(293.75,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(326.562,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(359.375,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(392.188,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(425,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(359.375,42.0)"><text x="-45.906" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Smaller shifts</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t97a74d9a3335416d86427fa5985622ca";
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
        })(modules["toyplot.coordinates.Axis"],"tcdadd0cac66046228441add1a72bb371",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.40352151025594485}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb913727c7f8445b18d47c7b1ae8450d2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.40352151025594485}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Now `AB` is at about 1.37 and `CD` at about 0.91, both closer to their original height of 1. The tips still align, and the root remains fixed. Sliding preserves an already ultrametric tree, but it does not align tips that began at different heights.

## edges_multiplier

Change the overall scale when you want to preserve every relative branch length. Unlike independent changes to branches, this method draws **one multiplier** and applies it to all distances and heights, including a stored root stem.

`alpha` controls the spread of that multiplier. Larger positive values concentrate draws near 1; smaller values allow larger changes. The multiplier follows a dimensionless Gamma distribution with mean 1 and variance `1 / alpha`.


```python
# Return a copy rescaled by one random multiplier.
rescaled = tree.mod.edges_multiplier(alpha=3, seed=4)

# Compare the two trees on the same height scale.
toytree.mtree([tree, rescaled]).draw(
    shape=(1, 2), layout="d", ts="r",
    tip_labels_style={"font-size": 14},
    label=['Original', 'One random scale'],
    scale_bar=True, shared_axes=True,
);
```


<div class="toyplot" id="t4cb719ddef8d4575ab33163b62ef2c41" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="452.5px" height="250.0px" viewBox="0 0 452.5 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td4b1c12c9a7d4d2caceba4e18d06916a"><g class="toyplot-coordinates-Cartesian" id="t323591e96b5a40c787d93e3d37196636"><clipPath id="ta7b4a646a6064da2beb7ce3bc19f4c65"><rect x="34.999999999956685" y="50.0" width="166.25" height="150.0"></rect></clipPath><g clip-path="url(#ta7b4a646a6064da2beb7ce3bc19f4c65)"></g><g class="toyplot-coordinates-Axis" id="t57534906bf8e485eabcb637c3c48f5b0" transform="translate(34.999999999956685,200.0)rotate(-90.0)"><line x1="17.784000000000002" y1="0" x2="150.0" y2="0" style=""></line><g><line x1="17.784000000000002" y1="0" x2="17.784000000000002" y2="5.0" style=""></line><line x1="61.85600000000001" y1="0" x2="61.85600000000001" y2="5.0" style=""></line><line x1="105.928" y1="0" x2="105.928" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(17.784000000000002,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.85600000000001,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(105.928,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tbd085f77d6a64fd99ca2215bdae59285"><clipPath id="t6b13e6a3c9e147fb9ca537e4c652b4a6"><rect x="40.0" y="40.0" width="186.25" height="170.0"></rect></clipPath><g clip-path="url(#t6b13e6a3c9e147fb9ca537e4c652b4a6)"><g class="toytree-mark-Toytree" id="t9048c122e5454abaa58803d9d6a76def"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 83.9 138.1 L 67.5 138.1 L 67.5 182.2" id="5,0" style=""></path><path d="M 83.9 138.1 L 100.3 138.1 L 100.3 182.2" id="5,1" style=""></path><path d="M 149.5 138.1 L 133.1 138.1 L 133.1 182.2" id="6,2" style=""></path><path d="M 149.5 138.1 L 165.9 138.1 L 165.9 182.2" id="6,3" style=""></path><path d="M 144.1 50.0 L 198.8 50.0 L 198.8 182.2" id="7,4" style=""></path><path d="M 144.1 50.0 L 83.9 50.0 L 83.9 138.1" id="7,5" style=""></path><path d="M 144.1 50.0 L 149.5 50.0 L 149.5 138.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(83.9062,138.144)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(149.531,138.144)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(144.063,50)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(83.9062,138.144)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(149.531,138.144)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(144.063,50)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(67.5,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(100.312,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(133.125,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(165.938,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(198.75,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(133.125,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="ted34a910a6804f9faa606071dff120ab"><clipPath id="te17565b37c4f4bd4b1c9d1f616d70b36"><rect x="261.1208338138623" y="50.0" width="166.25" height="150.0"></rect></clipPath><g clip-path="url(#te17565b37c4f4bd4b1c9d1f616d70b36)"></g><g class="toyplot-coordinates-Axis" id="t7fb0be5972d24c00a247b22329da54b2" transform="translate(261.1208338138623,200.0)rotate(-90.0)"><line x1="17.784000000000002" y1="0" x2="94.36467447909632" y2="0" style=""></line><g><line x1="17.784000000000002" y1="0" x2="17.784000000000002" y2="5.0" style=""></line><line x1="61.85600000000001" y1="0" x2="61.85600000000001" y2="5.0" style=""></line><line x1="105.928" y1="0" x2="105.928" y2="5.0" style=""></line><line x1="150.0" y1="0" x2="150.0" y2="5.0" style=""></line></g><g><g transform="translate(17.784000000000002,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.85600000000001,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(105.928,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(150.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t87aa760dd7ad41e09a2d2a2d830e9db7"><clipPath id="t1a13ee35534c420388954533a2e1c32d"><rect x="266.25" y="40.0" width="186.25" height="170.0"></rect></clipPath><g clip-path="url(#t1a13ee35534c420388954533a2e1c32d)"><g class="toytree-mark-Toytree" id="t793fe88fcfff4015952cfa2ed6c44a88"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 310.1 156.7 L 293.6 156.7 L 293.6 182.2" id="5,0" style=""></path><path d="M 310.1 156.7 L 326.5 156.7 L 326.5 182.2" id="5,1" style=""></path><path d="M 375.8 156.7 L 359.4 156.7 L 359.4 182.2" id="6,2" style=""></path><path d="M 375.8 156.7 L 392.3 156.7 L 392.3 182.2" id="6,3" style=""></path><path d="M 370.3 105.6 L 425.1 105.6 L 425.1 182.2" id="7,4" style=""></path><path d="M 370.3 105.6 L 310.1 105.6 L 310.1 156.7" id="7,5" style=""></path><path d="M 370.3 105.6 L 375.8 105.6 L 375.8 156.7" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(310.059,156.689)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(375.814,156.689)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(370.334,105.635)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(310.059,156.689)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(375.814,156.689)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(370.334,105.635)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(293.621,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(326.498,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(359.375,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(392.252,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(425.129,182.216)rotate(90)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(359.375,42.0)"><text x="-60.69" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">One random scale</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "td4b1c12c9a7d4d2caceba4e18d06916a";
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
        })(modules["toyplot.coordinates.Axis"],"t57534906bf8e485eabcb637c3c48f5b0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.40352151025594485}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7fb0be5972d24c00a247b22329da54b2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.40352151025594485}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 150.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


This realization draws a multiplier of about 0.58: the root height decreases from 3 to about 1.74, and both internal heights decrease from 1 to about 0.58. Every branch and tip-to-tip distance changes by the same factor. The shape and relative lengths are unchanged.

Mean one describes repeated draws, not any single result. Across many independent perturbations, the expected height equals the starting height; an individual tree can be shorter or taller. The same seed and `alpha` produce the same multiplier regardless of the original tree's scale.

## Reproducible comparisons

Repeat `seed` to reproduce a perturbation; vary it to explore alternative lengths. To assess sensitivity, repeat the analysis of interest on those alternative trees and compare its results. The range you see depends on the chosen perturbation and should not be interpreted as a confidence or credible interval.

Use [deterministic length edits](mod-edges.md) when you already know the target scale or node heights. [Branch-rate simulation](rtree-branch-rates.md) instead assigns evolutionary rates to a time tree, producing distances under constant or variable-rate models.

## Validation

We developed a test suite to check that sliding keeps root and tip heights fixed while maintaining nonnegative, consistent branch lengths. For the multiplier, tests verify the specified Gamma draw, independence from the input scale, and mean-one behavior across a large seeded sample. See the [test summary](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/mod) for details. These checks validate the transformations, not a biological model of uncertainty.
