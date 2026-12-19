<div class="nb-md-page-hook" aria-hidden="true"></div>

# Collapse and simplify

Simplify a tree when you want to remove a branching distinction, eliminate nodes with only one child, or represent a group of samples by one tip. `collapse_nodes` keeps the tips while removing internal branches. `remove_nodes` deletes whichever nodes you select. `remove_unary_nodes` joins branches interrupted by a node with one child, and `merge_nodes` keeps a representative of a group.

These methods return a modified copy by default. Use `inplace=True` to update the input tree; see [Modify trees](mod.md#copies-and-in-place-edits) for that workflow.


```python
import toytree
```


```python
# Create a tree with named tips and internal nodes.
tree = toytree.tree("((a:1,b:1)AB:2,(c:1,d:1)CD:2,e:3)R;")

# Draw the starting tree with its internal node names.
tree.draw(ts="r", tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="tc0ac4b3e8a2042e19c8723ac577c189e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tef75402101794fd2abea156bba82d9c2"><g class="toyplot-coordinates-Cartesian" id="tcf8101abb9ef47fba54085e177544a84"><clipPath id="t14f5d17ba10e4db685e40360a0032283"><rect x="50.0" y="65.0108396974756" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t14f5d17ba10e4db685e40360a0032283)"></g><g class="toyplot-coordinates-Axis" id="t3431721f4e7f47e08475b735641f333f" transform="translate(50.0,240.0108396974756)"><line x1="17.38561221287033" y1="0" x2="177.36492636239788" y2="0" style=""></line><g><line x1="17.38561221287033" y1="0" x2="17.38561221287033" y2="-5.0" style=""></line><line x1="70.71205026271285" y1="0" x2="70.71205026271285" y2="-5.0" style=""></line><line x1="124.03848831255534" y1="0" x2="124.03848831255534" y2="-5.0" style=""></line><line x1="177.36492636239788" y1="0" x2="177.36492636239788" y2="-5.0" style=""></line></g><g><g transform="translate(17.38561221287033,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(70.71205026271285,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(124.03848831255534,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(177.36492636239788,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3e74ccafbbfb46508c4f41f4b6b6aeb1"><clipPath id="tf64d58c5f1f74742934865f4c690069a"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tf64d58c5f1f74742934865f4c690069a)"><g class="toytree-mark-Toytree" id="ta1b3ef31d5314d4fb7a8129932091084"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 174.0 196.0 L 174.0 215.5 L 227.4 215.5" id="5,0" style=""></path><path d="M 174.0 196.0 L 174.0 176.5 L 227.4 176.5" id="5,1" style=""></path><path d="M 174.0 118.0 L 174.0 137.5 L 227.4 137.5" id="6,2" style=""></path><path d="M 174.0 118.0 L 174.0 98.5 L 227.4 98.5" id="6,3" style=""></path><path d="M 67.4 124.5 L 67.4 59.5 L 227.4 59.5" id="7,4" style=""></path><path d="M 67.4 124.5 L 67.4 196.0 L 174.0 196.0" id="7,5" style=""></path><path d="M 67.4 124.5 L 67.4 118.0 L 174.0 118.0" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(174.038,196.008)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(174.038,117.997)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(67.3856,124.498)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(174.038,196.008)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(174.038,117.997)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(67.3856,124.498)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(227.365,215.511)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(227.365,176.505)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(227.365,137.5)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(227.365,98.4946)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(227.365,59.4892)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tef75402101794fd2abea156bba82d9c2";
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
        })(modules["toyplot.coordinates.Axis"],"t3431721f4e7f47e08475b735641f333f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4244625080048636, "min": -3.326022379305}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## collapse_nodes

Remove an internal branch when you do not want the drawing or analysis to distinguish its clade. Its descendants reconnect to its parent, producing a polytomy: a node with more than two children. The descendant tips remain in the tree.

An internal node can be selected by name, if it has one, by index, or with a Node object. Here we select the node named `AB`. To identify that ancestor from its descendants instead, pass `tree.get_mrca_node("a", "b")`. Unlike `rotate_node`, supplying several names directly selects each named node, not their most recent common ancestor. See [node queries](core-query.md) for additional selectors.


```python
# This mod function returns a modified copy of the tree.
collapsed = tree.mod.collapse_nodes("AB", min_dist=None, min_support=None)

# Draw the two trees side-by-side.
toytree.mtree([tree, collapsed]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Collapse AB"],
    scale_bar=True,
);
```


<div class="toyplot" id="tb6fcc9da9ec74753a24346b799af595c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t091c2d66ff8f4151b4e6ddc7018c8bc6"><g class="toyplot-coordinates-Cartesian" id="t6e25fef0f4ad408ebb284ba5398eccbd"><clipPath id="tab80aeff01ba4f99ba520588211e6b5b"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tab80aeff01ba4f99ba520588211e6b5b)"></g><g class="toyplot-coordinates-Axis" id="te101f29ffa404ade884b82912d1932c5" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1c770ad664aa4b77927c34b7bd590080"><clipPath id="te0f290fa377b4581b72043e763d00e6a"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#te0f290fa377b4581b72043e763d00e6a)"><g class="toytree-mark-Toytree" id="tb52adf66a4cc4827a3c3660b82c2a09f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="6,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="7,5" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t14784b496b2b43298f02c25188e2df67"><clipPath id="t7785016706f94ec1be38a11d6490fc56"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t7785016706f94ec1be38a11d6490fc56)"></g><g class="toyplot-coordinates-Axis" id="ta72bcbcfd9ff4ad181dadb6fbfb8e8ed" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2b6ede44fad942f18365ae2e667c7562"><clipPath id="t4c1954b790534df98ef2b7617f43d7c8"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t4c1954b790534df98ef2b7617f43d7c8)"><g class="toytree-mark-Toytree" id="ta9179048973b4baa95c6626b85dc8c32"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 272.4 118.5 L 272.4 170.5 L 422.3 170.5" id="6,0" style=""></path><path d="M 272.4 118.5 L 272.4 142.8 L 422.3 142.8" id="6,1" style=""></path><path d="M 372.3 101.1 L 372.3 115.0 L 422.3 115.0" id="5,2" style=""></path><path d="M 372.3 101.1 L 372.3 87.2 L 422.3 87.2" id="5,3" style=""></path><path d="M 272.4 118.5 L 272.4 59.5 L 422.3 59.5" id="6,4" style=""></path><path d="M 272.4 118.5 L 272.4 101.1 L 372.3 101.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(372.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(272.402,118.47)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,118.47)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-41.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Collapse AB</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t091c2d66ff8f4151b4e6ddc7018c8bc6";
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
        })(modules["toyplot.coordinates.Axis"],"te101f29ffa404ade884b82912d1932c5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta72bcbcfd9ff4ad181dadb6fbfb8e8ed",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The node `AB` disappears, and `a` and `b` connect directly to `R`. All five tips remain in the same relative order. The root stem and unselected unary nodes are retained. The removed 2-unit branch is added to each child branch, so both tips remain 3 units from `R`. Their distance from each other increases from 2 to 6: collapsing an internal branch does not preserve every tip-to-tip distance.

### Select by support or length

Thresholds let you collapse several branches without selecting them by name. `min_support` removes internal nodes whose support is strictly below the threshold; `min_dist` does the same for incoming branch lengths. These criteria also apply alongside any explicit selections. Here we assign illustrative support values to the two internal clades and collapse the one below 50.


```python
# Assign illustrative support values to the two clades.
supported = tree.set_node_data("support", {"AB": 40, "CD": 95})

# Return a copy with internal branches below the support threshold collapsed.
collapsed = supported.mod.collapse_nodes(min_support=50, min_dist=None)

# Draw the two trees side-by-side.
toytree.mtree([supported, collapsed]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["AB: 40, CD: 95", "Below 50 collapsed"],
    scale_bar=True,
);
```


<div class="toyplot" id="t558b4763c54348ab999ca82f77ac3d79" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1de62b57e9f1438b86fb280055fd5e87"><g class="toyplot-coordinates-Cartesian" id="t33d7a0c6288f49269e2469ad5a8a11a9"><clipPath id="t11eaaca781794647aee841b51a708a2c"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t11eaaca781794647aee841b51a708a2c)"></g><g class="toyplot-coordinates-Axis" id="tcc8087893b67465ab7d54c14a5145d48" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3f8b7d1e120449dba4242d92d3c9a2f2"><clipPath id="t7bb5bf9ee4b34480b18bc80af51b872b"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t7bb5bf9ee4b34480b18bc80af51b872b)"><g class="toytree-mark-Toytree" id="t80dac9ef560d4e43b8918b45402fc134"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="6,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="7,5" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-48.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">AB: 40, CD: 95</text></g></g><g class="toyplot-coordinates-Cartesian" id="t7ea3f834890f4635a7f0a18b14c709de"><clipPath id="tdaf0410af772461f99dce47079c4f301"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tdaf0410af772461f99dce47079c4f301)"></g><g class="toyplot-coordinates-Axis" id="tc97adfa0e7e54c3f8efc787712cf0da2" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t35b8f91b800f4c3f81ea798948893cf2"><clipPath id="td1f05713236b4e1fb4439eddbb9d1643"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#td1f05713236b4e1fb4439eddbb9d1643)"><g class="toytree-mark-Toytree" id="t410ed5dd5e024850ab4f21ef7c7bf8af"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 272.4 118.5 L 272.4 170.5 L 422.3 170.5" id="6,0" style=""></path><path d="M 272.4 118.5 L 272.4 142.8 L 422.3 142.8" id="6,1" style=""></path><path d="M 372.3 101.1 L 372.3 115.0 L 422.3 115.0" id="5,2" style=""></path><path d="M 372.3 101.1 L 372.3 87.2 L 422.3 87.2" id="5,3" style=""></path><path d="M 272.4 118.5 L 272.4 59.5 L 422.3 59.5" id="6,4" style=""></path><path d="M 272.4 118.5 L 272.4 101.1 L 372.3 101.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(372.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(272.402,118.47)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,118.47)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-64.58200000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Below 50 collapsed</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1de62b57e9f1438b86fb280055fd5e87";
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
        })(modules["toyplot.coordinates.Axis"],"tcc8087893b67465ab7d54c14a5145d48",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc97adfa0e7e54c3f8efc787712cf0da2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Only `AB` falls below 50, so the result matches the named selection above. Criteria are combined by union and comparisons are strict: equality is retained. Support uses its stored units, with no conversion between proportions and percentages; missing support does not match a support threshold.

The Python defaults remain `min_dist=1e-6` and `min_support=0`. Use `min_dist=None` for support-only filtering, or set both thresholds to `None` for explicit selection only. Tips and the root are never collapsed.

Surviving nodes keep their features and scientific metadata. Attributes on removed nodes are discarded rather than aggregated onto children; metadata declarations disappear when their last stored attribute is removed. Branch lengths must be finite and nonnegative. Invalid data or overflowing branch sums leave the input unchanged, including with `inplace=True`.

### Collapse in a CLI pipeline

The `collapse` command requires explicit criteria and disables omitted thresholds. It returns metadata-preserving Newick for further analysis or drawing; use `io -x` at the end to export plain Newick.

```bash
toytree collapse -i tree.nwk --min-support 70 \
  | toytree draw --edge-labels support -o collapsed.svg

toytree collapse -i tree.nwk --min-dist 0.001 \
  | toytree io -x -o collapsed.nwk
```

See the [tree workflow guide](cli-trees.md#collapse-internal-branches) for downloadable inputs, node selection, and executable pipelines. CLI selectors also accept `idx:` and `name:` prefixes to distinguish numeric names from node indices.

The CLI checks selector syntax and output paths before reading the tree. Its `--schema` describes union selection, threshold rules, and atomic publication; see [safe tree editing](cli-trees.md) for pipeline and same-path output conventions.

## remove_nodes

Delete individual nodes when you need more control over what is removed. Selecting a tip removes that taxon; selecting an internal node reconnects its children to its parent, rather than deleting its whole clade.

Names, indices, Node objects, and regular-expression queries select nodes individually. For example, `remove_nodes("a", "b")` removes both tips. To remove their ancestor instead, select its name or pass `tree.get_mrca_node("a", "b")`.


```python
# This mod function returns a modified copy of the tree.
removed = tree.mod.remove_nodes("b")

# Draw the two trees side-by-side.
toytree.mtree([tree, removed]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Remove b"],
    scale_bar=True,
);
```


<div class="toyplot" id="t94b635777cbb45e9a6508234539f6e3c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t590fa84c79e34cee8eb5435a34fc2fb4"><g class="toyplot-coordinates-Cartesian" id="t22575ee359fc4c7d9ffb9a8aa782b721"><clipPath id="tca4629254276479cba95fb6fffa0290c"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tca4629254276479cba95fb6fffa0290c)"></g><g class="toyplot-coordinates-Axis" id="t926695316fcd40e0ba5460b957a6acfd" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td121d9b7b5c94482914e7cd737fb9193"><clipPath id="t7479df56510b470a92d85ccbab19aa39"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t7479df56510b470a92d85ccbab19aa39)"><g class="toytree-mark-Toytree" id="t0cb67fd385424410a3797e530ddd1cea"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="6,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="7,5" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t4e4bc7967f214eb780abf93cfebdf70a"><clipPath id="tb3b8109118524b0a9e0d21fcf9861e3b"><rect x="255.0" y="65.02533565795417" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tb3b8109118524b0a9e0d21fcf9861e3b)"></g><g class="toyplot-coordinates-Axis" id="tcd4ecc6991544e48901b742d409991b5" transform="translate(255.0,195.02533565795417)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t5f3fb2718c73438dae7d35155d6f2fe6"><clipPath id="t8d3ce27593204829b658d0802767dc13"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t8d3ce27593204829b658d0802767dc13)"><g class="toytree-mark-Toytree" id="tbdf3416ce5974124aabf010df1b7a654"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 170.5 L 372.3 170.5 L 422.3 170.5" id="4,0" style=""></path><path d="M 372.3 115.0 L 372.3 133.5 L 422.3 133.5" id="5,1" style=""></path><path d="M 372.3 115.0 L 372.3 96.5 L 422.3 96.5" id="5,2" style=""></path><path d="M 272.4 115.0 L 272.4 59.5 L 422.3 59.5" id="6,3" style=""></path><path d="M 272.4 115.0 L 272.4 170.5 L 372.3 170.5" id="6,4" style=""></path><path d="M 272.4 115.0 L 272.4 115.0 L 372.3 115.0" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-4" transform="translate(372.345,170.525)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-5" transform="translate(372.345,115)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(272.402,115)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,170.525)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(372.345,115)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,115)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,133.508)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,96.4916)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-33.452999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Remove b</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t590fa84c79e34cee8eb5435a34fc2fb4";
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
        })(modules["toyplot.coordinates.Axis"],"t926695316fcd40e0ba5460b957a6acfd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tcd4ecc6991544e48901b742d409991b5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Tip `b` is gone, but `AB` remains with just one child, `a`. Unlike [drop_tips](mod-prune.md#drop_tips), `remove_nodes` can leave these unary nodes in place. The distances among the remaining tips are unchanged in this example.

### Keep or discard a removed branch's length

When removing an internal node, the default `preserve_dists=True` adds its incoming length to each child branch, as in the collapse example. Set it to `False` to discard that length instead. This changes distances as well as the branching structure.


```python
# Remove AB and discard its incoming branch length in the returned copy.
shortened = tree.mod.remove_nodes("AB", preserve_dists=False)

# Draw the two trees side-by-side.
toytree.mtree([tree, shortened]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Remove AB and its length"],
    scale_bar=True,
);
```


<div class="toyplot" id="tffb123dc6e194bb1b733627e169fffc5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t73c20e33fa9e43fe87cdc70b64218199"><g class="toyplot-coordinates-Cartesian" id="t0a740e3ac1a642d9aaf41e975a12bbbd"><clipPath id="tdceb5c63f0c44d8fbad1a8cd01426fab"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tdceb5c63f0c44d8fbad1a8cd01426fab)"></g><g class="toyplot-coordinates-Axis" id="t822ba4b0fd3e4818b99053a39a8d3205" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td39720fa772547fcbf78df9978d1872c"><clipPath id="t251c4cbf3c2d4173b7b61efa3b755611"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t251c4cbf3c2d4173b7b61efa3b755611)"><g class="toytree-mark-Toytree" id="te053709192a0449ca8ea62ded3332b0c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="6,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="7,5" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t3db2fdd61c8d4095bacb5c300f1f88e6"><clipPath id="t796d2cd3c20b4ea0aafea5210039d5fa"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t796d2cd3c20b4ea0aafea5210039d5fa)"></g><g class="toyplot-coordinates-Axis" id="tf024c676e96b4bd49992b36a1b6ab3fd" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8e3dca040a564bb28c9de30299f4a592"><clipPath id="t3caedaf0c01b4e1ba91d011950c6d863"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t3caedaf0c01b4e1ba91d011950c6d863)"><g class="toytree-mark-Toytree" id="tc5941ea8a55e4491b527c5a17178ca96"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 156.6 L 372.3 170.5 L 422.3 170.5" id="5,0" style=""></path><path d="M 372.3 156.6 L 372.3 142.8 L 422.3 142.8" id="5,1" style=""></path><path d="M 272.4 104.6 L 272.4 115.0 L 422.3 115.0" id="6,2" style=""></path><path d="M 272.4 104.6 L 272.4 87.2 L 322.4 87.2" id="6,3" style=""></path><path d="M 272.4 104.6 L 272.4 59.5 L 322.4 59.5" id="6,4" style=""></path><path d="M 272.4 104.6 L 272.4 156.6 L 372.3 156.6" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(372.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(272.402,104.589)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,156.644)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,104.589)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(322.373,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(322.373,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-86.73700000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Remove AB and its length</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t73c20e33fa9e43fe87cdc70b64218199";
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
        })(modules["toyplot.coordinates.Axis"],"t822ba4b0fd3e4818b99053a39a8d3205",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf024c676e96b4bd49992b36a1b6ab3fd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Now `a` and `b` connect directly to `R` through their original 1-unit branches. They are closer to the root than `c`, `d`, and `e`, unlike the earlier collapse result. Neither setting preserves every distance when an internal branching point is removed.

Root removal is a separate structural change: a remaining internal child is promoted, the other children are attached to it, and its root distance is set to zero. This requires an internal child to remain. To change ancestral direction while preserving the unrooted relationships, use [rerooting](rooting.md) instead.

## remove_unary_nodes

Remove nodes with only one child when they interrupt a branch without representing a split. This can clean up a tree after editing or importing it. No node selection is needed: the method finds every unary node.

Here we insert a named node `X` on the branch leading to `a`, then simplify the tree.


```python
# Insert a unary node on the branch leading to a.
with_unary = tree.mod.add_internal_node("a", name="X")

# This mod function returns a modified copy of the tree.
cleaned = with_unary.mod.remove_unary_nodes()

# Draw the two trees side-by-side.
toytree.mtree([with_unary, cleaned]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Unary node X", "Unary node removed"],
    scale_bar=True,
);
```


<div class="toyplot" id="t485f81a1ae9b4f07b9ea3bb91e53a660" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t15e7e45c355a4a5f852c23bb8916db07"><g class="toyplot-coordinates-Cartesian" id="t318dff370f7e433b86e6f2673045798d"><clipPath id="t6f2b8d7718a0431eace660a184be62d9"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t6f2b8d7718a0431eace660a184be62d9)"></g><g class="toyplot-coordinates-Axis" id="te3e9a1596a3342b193e23e3bdb873cef" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfc7a7a3d5fa3461cb0b4b894a792e08a"><clipPath id="t49c1d5156e2847cd96aacd34aafa72c6"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t49c1d5156e2847cd96aacd34aafa72c6)"><g class="toytree-mark-Toytree" id="tfe2aa01bbf78441597e6a4a3709105d8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="6,0" style=""></path><path d="M 172.3 142.8 L 172.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="7,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="7,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="8,4" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 172.3 142.8" id="6,5" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="8,6" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(172.33,142.763)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(172.33,142.763)"><text x="-3.0015" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">X</text></g><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-45.12199999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Unary node X</text></g></g><g class="toyplot-coordinates-Cartesian" id="tebd45a8ba13242f49c4444f0926479d4"><clipPath id="tbcae332df00a4ba5a7a2c79700ea69ee"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tbcae332df00a4ba5a7a2c79700ea69ee)"></g><g class="toyplot-coordinates-Axis" id="t113cb961b59448b4a7044c5fb5bdac68" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfcba073148b540c9bfa2790b6b4830c0"><clipPath id="t690268d4809f44fa839b311c363a806a"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t690268d4809f44fa839b311c363a806a)"><g class="toytree-mark-Toytree" id="t94888969d4c54ddcbca3077c961f5ad5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 156.6 L 372.3 170.5 L 422.3 170.5" id="5,0" style=""></path><path d="M 372.3 156.6 L 372.3 142.8 L 422.3 142.8" id="5,1" style=""></path><path d="M 372.3 101.1 L 372.3 115.0 L 422.3 115.0" id="6,2" style=""></path><path d="M 372.3 101.1 L 372.3 87.2 L 422.3 87.2" id="6,3" style=""></path><path d="M 272.4 105.7 L 272.4 59.5 L 422.3 59.5" id="7,4" style=""></path><path d="M 272.4 105.7 L 272.4 156.6 L 372.3 156.6" id="7,5" style=""></path><path d="M 272.4 105.7 L 272.4 101.1 L 372.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(372.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(372.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(272.402,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(372.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-69.629" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Unary node removed</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t15e7e45c355a4a5f852c23bb8916db07";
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
        })(modules["toyplot.coordinates.Axis"],"te3e9a1596a3342b193e23e3bdb873cef",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t113cb961b59448b4a7044c5fb5bdac68",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


`X` disappears and its two branch segments become one edge with their combined length. The tips and their pairwise distances are unchanged. Nodes with two or more children remain.

If the root itself has only one child, that child is promoted, continuing until the root is no longer unary. The promoted root's distance is set to zero, so a discarded root chain is not retained as a stem.

## merge_nodes

Keep one representative of a clade when all its tips belong to the same group. This is useful for simplifying a figure with repeated samples while retaining the larger-scale relationships. Shared group membership alone is not enough: the tips must form a clade whose descendants all share that value.

Unlike the selectors above, the first argument names the feature to compare. Here `"group"` contains the sample groups, and only `a` and `b` share a group within one clade.


```python
# Give a and b the same group; keep the other tips in separate groups.
grouped = tree.set_node_data("group", {
    "a": "AB", "b": "AB", "c": "C", "d": "D", "e": "E",
})

# This mod function returns a modified copy of the tree.
merged = grouped.mod.merge_nodes("group")

# Draw the two trees side-by-side.
toytree.mtree([grouped, merged]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original groups", "One representative"],
    scale_bar=True,
);
```


<div class="toyplot" id="t368d341b12464f47b66b6aa5eafdc2d7" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc5835ceacafe4eabbb4296d13404e170"><g class="toyplot-coordinates-Cartesian" id="tb5af414509494be4bdaaaeebc78029b8"><clipPath id="tfbfdddc5bd9f4b9898b73798eb870532"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tfbfdddc5bd9f4b9898b73798eb870532)"></g><g class="toyplot-coordinates-Axis" id="t69f76587733d4fab8062481fc17ab2df" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2402dc523c01466c9d056d65110a0ca9"><clipPath id="t3096aae27fac430d954a4958b7e518e5"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t3096aae27fac430d954a4958b7e518e5)"><g class="toytree-mark-Toytree" id="t80533c95079e4aae90f89640876d33ca"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="6,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="7,5" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-52.12199999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original groups</text></g></g><g class="toyplot-coordinates-Cartesian" id="t6b47201981dd44d38aeabc16fc7b4dc1"><clipPath id="t6514eb3fb2e14313981866c1e4053886"><rect x="255.0" y="65.02533565795417" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t6514eb3fb2e14313981866c1e4053886)"></g><g class="toyplot-coordinates-Axis" id="t1d0befe34bd6448490a94f174f0c6666" transform="translate(255.0,195.02533565795417)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t24b3a02f961f4e9884387c22bcd40e6b"><clipPath id="ta956527cbf1c4cf593f8987d409813ed"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#ta956527cbf1c4cf593f8987d409813ed)"><g class="toytree-mark-Toytree" id="t74dfd6d6454346e7af50614d74cf4e1b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 152.0 L 372.3 170.5 L 422.3 170.5" id="4,0" style=""></path><path d="M 372.3 152.0 L 372.3 133.5 L 422.3 133.5" id="4,1" style=""></path><path d="M 272.4 102.7 L 272.4 96.5 L 422.3 96.5" id="5,2" style=""></path><path d="M 272.4 102.7 L 272.4 59.5 L 422.3 59.5" id="5,3" style=""></path><path d="M 272.4 102.7 L 272.4 152.0 L 372.3 152.0" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-4" transform="translate(372.345,152.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-5" transform="translate(272.402,102.661)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,152.017)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,102.661)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,133.508)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,96.4916)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-63.41300000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">One representative</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc5835ceacafe4eabbb4296d13404e170";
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
        })(modules["toyplot.coordinates.Axis"],"t69f76587733d4fab8062481fc17ab2df",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1d0befe34bd6448490a94f174f0c6666",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Tip `a` now represents group `AB`; `b` and the internal node `AB` are removed. The 2-unit incoming branch of `AB` is combined with `a`'s 1-unit branch, keeping `a` 3 units from `R`. The retained tips have the same pairwise distances in this example, but the result no longer contains the variation among the discarded samples.

### Choose the representative

The default `selection_method=min` keeps the descendant tip with the lowest node index. Supply another function when a different representative is appropriate. For example, `max` keeps the highest-index tip, which is `b` in this clade.


```python
# Return a copy using the highest-index tip as each group's representative.
merged_b = grouped.mod.merge_nodes("group", selection_method=max)

# Draw the original tree and the alternative representative side-by-side.
toytree.mtree([grouped, merged_b]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original groups", "Keep b for group AB"],
    scale_bar=True,
);
```


<div class="toyplot" id="t51f45b4b4ead4ea384c57fb5ed36c97a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8ac5836ad50f4a2f89177df39f1a43bf"><g class="toyplot-coordinates-Cartesian" id="t67a2be916b8643e98931d2825b465164"><clipPath id="t643011d2f73e4c1da8eb02a8570ca1ca"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t643011d2f73e4c1da8eb02a8570ca1ca)"></g><g class="toyplot-coordinates-Axis" id="t699dc73604f84e139ba47586251539f8" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1cf8a9862439497d98bfac7911cb098a"><clipPath id="ta0b26838823546609d7c900cea417b91"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#ta0b26838823546609d7c900cea417b91)"><g class="toytree-mark-Toytree" id="t00f1e0795482416aa08edd1122755d92"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 147.3 101.1 L 147.3 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 101.1 L 147.3 87.2 L 197.3 87.2" id="6,3" style=""></path><path d="M 47.4 105.7 L 47.4 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 47.4 105.7 L 47.4 156.6 L 147.3 156.6" id="7,5" style=""></path><path d="M 47.4 105.7 L 47.4 101.1 L 147.3 101.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(147.345,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(47.4016,105.746)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(147.345,101.119)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,105.746)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-52.12199999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original groups</text></g></g><g class="toyplot-coordinates-Cartesian" id="t7e7e81d18da947cda0340b74de6d9f35"><clipPath id="t786cb9bbfed34e8c8fd2e854dd9ce51c"><rect x="255.0" y="65.02533565795417" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t786cb9bbfed34e8c8fd2e854dd9ce51c)"></g><g class="toyplot-coordinates-Axis" id="tccdcdf4761344515a0fd29f4ee1ea8c7" transform="translate(255.0,195.02533565795417)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t311636554b8243e1b24e5a01b3c0dcc5"><clipPath id="t0a68ae6b1c4e4e4ba9a91579441075a4"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t0a68ae6b1c4e4e4ba9a91579441075a4)"><g class="toytree-mark-Toytree" id="t07299c869681413e976ae825800a29cc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 372.3 152.0 L 372.3 170.5 L 422.3 170.5" id="4,0" style=""></path><path d="M 372.3 152.0 L 372.3 133.5 L 422.3 133.5" id="4,1" style=""></path><path d="M 272.4 102.7 L 272.4 96.5 L 422.3 96.5" id="5,2" style=""></path><path d="M 272.4 102.7 L 272.4 59.5 L 422.3 59.5" id="5,3" style=""></path><path d="M 272.4 102.7 L 272.4 152.0 L 372.3 152.0" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-4" transform="translate(372.345,152.017)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-5" transform="translate(272.402,102.661)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(372.345,152.017)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(272.402,102.661)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,133.508)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(422.316,96.4916)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-68.44600000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Keep b for group AB</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8ac5836ad50f4a2f89177df39f1a43bf";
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
        })(modules["toyplot.coordinates.Axis"],"t699dc73604f84e139ba47586251539f8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tccdcdf4761344515a0fd29f4ee1ea8c7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The surviving representative is now `b`; the other groups are unchanged. A custom `selection_method` receives the descendant tips and must return one of them. For more specialized grouping rules, `merge_method` can instead be a function that receives an internal node and returns `True` or `False` to decide whether to merge its clade.

Removed nodes lose their annotations. Features on retained nodes are not re-estimated, so reconsider support values or other branch-associated data when the represented split changes. See [rooting and branch data](mod-rooting-data.md) for the distinction between node and branch annotations.

## Validation

We developed a test suite to check that these edits retain the intended taxa and branching structure, and handle branch lengths according to each method's rules. It also checks that invalid edits and failed merge callbacks leave the input unchanged. See the [test summary](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/mod) for the evidence and scope of these checks.

Collapse regression tests additionally cover nested selections, stable tip order, root-to-tip lengths, sparse typed features, repeated metadata Newick round trips, and atomic CLI publication. See [collapse API tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/mod/test_collapse.py) and [CLI tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/cli/test_cli_collapse.py).
