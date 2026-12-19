<div class="nb-md-page-hook" aria-hidden="true"></div>

# Prune and extract

Use `prune` to keep selected taxa, or `drop_tips` to remove them. Use `extract_subtree` when you want an entire clade, including descendants you did not name. To separate a clade from the rest of the tree and keep both pieces, use `bisect`.

These methods accept node names, indices, Node objects, and regular-expression queries. The examples use tip names so the selections are easy to follow in the drawings. See [node queries](core-query.md) for other selection options.


```python
import toytree
```


```python
# Create a tree with five named tips.
tree = toytree.tree("(((a:1,b:1)AB:1,c:2)ABC:1,(d:1,e:1)DE:2)R;")

# Draw the starting tree.
tree.draw(ts="r", tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="t813a3c719fb841388d25f723fd6683f6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8c774c38c9b246318d1ab2f6e8969dae"><g class="toyplot-coordinates-Cartesian" id="t864bbb098a974b17b28ff9ab89604b07"><clipPath id="tf27c272d66294e3c8f1687e459265dae"><rect x="50.0" y="65.0108396974756" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tf27c272d66294e3c8f1687e459265dae)"></g><g class="toyplot-coordinates-Axis" id="t3de74781e52a42b4b490fb3818ddd374" transform="translate(50.0,240.0108396974756)"><line x1="17.38561221287033" y1="0" x2="177.36492636239788" y2="0" style=""></line><g><line x1="17.38561221287033" y1="0" x2="17.38561221287033" y2="-5.0" style=""></line><line x1="70.71205026271285" y1="0" x2="70.71205026271285" y2="-5.0" style=""></line><line x1="124.03848831255534" y1="0" x2="124.03848831255534" y2="-5.0" style=""></line><line x1="177.36492636239788" y1="0" x2="177.36492636239788" y2="-5.0" style=""></line></g><g><g transform="translate(17.38561221287033,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(70.71205026271285,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(124.03848831255534,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(177.36492636239788,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t40f05865a2d7470fb1a7c7e032ff0d85"><clipPath id="ta0c4fa16dbb846d79931934be987071b"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#ta0c4fa16dbb846d79931934be987071b)"><g class="toytree-mark-Toytree" id="tb4e42163f6774bd9a27e915865adec8b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 174.0 196.0 L 174.0 215.5 L 227.4 215.5" id="5,0" style=""></path><path d="M 174.0 196.0 L 174.0 176.5 L 227.4 176.5" id="5,1" style=""></path><path d="M 120.7 166.8 L 120.7 137.5 L 227.4 137.5" id="6,2" style=""></path><path d="M 174.0 79.0 L 174.0 98.5 L 227.4 98.5" id="7,3" style=""></path><path d="M 174.0 79.0 L 174.0 59.5 L 227.4 59.5" id="7,4" style=""></path><path d="M 120.7 166.8 L 120.7 196.0 L 174.0 196.0" id="6,5" style=""></path><path d="M 67.4 122.9 L 67.4 166.8 L 120.7 166.8" id="8,6" style=""></path><path d="M 67.4 122.9 L 67.4 79.0 L 174.0 79.0" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(174.038,196.008)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(120.712,166.754)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(174.038,78.9919)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(67.3856,122.873)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(174.038,196.008)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(120.712,166.754)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(174.038,78.9919)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(67.3856,122.873)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(227.365,215.511)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(227.365,176.505)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(227.365,137.5)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(227.365,98.4946)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(227.365,59.4892)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8c774c38c9b246318d1ab2f6e8969dae";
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
        })(modules["toyplot.coordinates.Axis"],"t3de74781e52a42b4b490fb3818ddd374",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4244625080048636, "min": -3.326022379305}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## prune

Keep the selected nodes and the branches needed to connect them. Listing several tip names selects those tips individually; it does not retain every descendant of their common ancestor. Here, we keep `a` and `c`, leaving out `b` even though it belongs to the same clade.


```python
# This mod function returns a modified copy of the tree.
pruned = tree.mod.prune("a", "c")

# Draw the two trees side-by-side.
toytree.mtree([tree, pruned]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Pruned"],
    scale_bar=True,
);
```


<div class="toyplot" id="tf12f62401f60454bb58a8e5680c92b9f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tcb456416dbf443c6b31969da0b05124b"><g class="toyplot-coordinates-Cartesian" id="te8e3e27827024b6dafb4463a6e33dc99"><clipPath id="tbd7286f3cfdd465c90837d121ee4fba4"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tbd7286f3cfdd465c90837d121ee4fba4)"></g><g class="toyplot-coordinates-Axis" id="t2f88f8968116417880976430e21d0c62" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te5475e3c979949d68cf11ce73432c973"><clipPath id="t8262804bc8fd42258b906fad52580d77"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t8262804bc8fd42258b906fad52580d77)"><g class="toytree-mark-Toytree" id="td4e09582509b4d1c93c5c243c11abd70"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 97.4 135.8 L 97.4 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 73.4 L 147.3 87.2 L 197.3 87.2" id="7,3" style=""></path><path d="M 147.3 73.4 L 147.3 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 97.4 135.8 L 97.4 156.6 L 147.3 156.6" id="6,5" style=""></path><path d="M 47.4 104.6 L 47.4 135.8 L 97.4 135.8" id="8,6" style=""></path><path d="M 47.4 104.6 L 47.4 73.4 L 147.3 73.4" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(97.3731,135.822)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(147.345,73.356)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(47.4016,104.589)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(97.3731,135.822)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(147.345,73.356)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,104.589)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb476c35a3cdb433091e61f08baecaca2"><clipPath id="t26645cdd6f2044f69083b927416565a3"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t26645cdd6f2044f69083b927416565a3)"></g><g class="toyplot-coordinates-Axis" id="t31e36bd8d01e416c877d5b53cdadf94a" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531065" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531065" y1="0" x2="17.401615240531065" y2="-5.0" style=""></line><line x1="54.88020678128967" y1="0" x2="54.88020678128967" y2="-5.0" style=""></line><line x1="92.35879832204827" y1="0" x2="92.35879832204827" y2="-5.0" style=""></line><line x1="129.83738986280687" y1="0" x2="129.83738986280687" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531065,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(54.88020678128967,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(92.35879832204827,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(129.83738986280687,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t727b1cbcd1af49a49a9a3d2e8e90994b"><clipPath id="t9c4204fdc3b144fb86e204c193ba18c0"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t9c4204fdc3b144fb86e204c193ba18c0)"><g class="toytree-mark-Toytree" id="t67b7dca7f193420e828ae6d1b584cad6"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 272.4 115.0 L 272.4 170.5 L 422.3 170.5" id="2,0" style=""></path><path d="M 272.4 115.0 L 272.4 59.5 L 422.3 59.5" id="2,1" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-2" transform="translate(272.402,115)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(272.402,115)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-24.115" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Pruned</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tcb456416dbf443c6b31969da0b05124b";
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
        })(modules["toyplot.coordinates.Axis"],"t2f88f8968116417880976430e21d0c62",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t31e36bd8d01e416c877d5b53cdadf94a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.23592160043158047, "min": -2.2321540714998123}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The pruned tree contains only `a` and `c`, in their original relative order, with their common ancestor as its root. Their distance is unchanged because the default `preserve_dists=True` combines branch lengths along paths where intermediate nodes are removed.

Additional arguments control what is retained. Use `preserve_dists=False` to discard those intermediate lengths, which can shorten distances, or `require_root=True` to keep the original root even when all selected tips lie within one clade. You can also explicitly select internal nodes to retain them, even when unary. An internal node becomes a tip if none of its descendants are selected; selecting `AB` alone does not retain `a` and `b`. Like most modification methods, `prune` returns a copy unless you set `inplace=True`.

`include_stem=False` omits the incoming branch above the returned root. Use `include_stem=True` to retain that one branch, independently of `preserve_dists`. This differs from `require_root=True`, which retains the original root and its connecting paths. If both are enabled, the original root’s own stored stem is retained.

## drop_tips

Remove selected tips when it is easier to list the taxa you want to exclude. Each name identifies a tip to remove, rather than their common ancestor. Here, we remove `b` and `d`.


```python
# This mod function returns a modified copy of the tree.
reduced = tree.mod.drop_tips("b", "d")

# Draw the two trees side-by-side.
toytree.mtree([tree, reduced]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Tips removed"],
    scale_bar=True,
);
```


<div class="toyplot" id="tfa78d1e8c7424dbbb14f9f9bb15a0e24" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8f55c9b1fc0d4fda8c70f0e06c2c6e09"><g class="toyplot-coordinates-Cartesian" id="t7597515e3eb742dab2a76fa0290456e1"><clipPath id="t3ef5acfd2584438898012033ff000826"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t3ef5acfd2584438898012033ff000826)"></g><g class="toyplot-coordinates-Axis" id="tb4ab3d56a3a14e8c9a01583ffee81e07" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t9998085a12e845b6a2018e1d52761a2c"><clipPath id="td045ce28ce2346e3b3f897b501c7dedb"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#td045ce28ce2346e3b3f897b501c7dedb)"><g class="toytree-mark-Toytree" id="t38c52b224b58423ea653f74554d59904"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 97.4 135.8 L 97.4 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 73.4 L 147.3 87.2 L 197.3 87.2" id="7,3" style=""></path><path d="M 147.3 73.4 L 147.3 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 97.4 135.8 L 97.4 156.6 L 147.3 156.6" id="6,5" style=""></path><path d="M 47.4 104.6 L 47.4 135.8 L 97.4 135.8" id="8,6" style=""></path><path d="M 47.4 104.6 L 47.4 73.4 L 147.3 73.4" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(97.3731,135.822)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(147.345,73.356)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(47.4016,104.589)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(97.3731,135.822)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(147.345,73.356)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,104.589)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t624cd91733074c8e8db2ac57dc11d5e1"><clipPath id="t89d1219afb0549eeaaaf598af9c5ad09"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t89d1219afb0549eeaaaf598af9c5ad09)"></g><g class="toyplot-coordinates-Axis" id="tc594ec50407d4d0dbf19863993da4665" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531115" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531115" y1="0" x2="17.401615240531115" y2="-5.0" style=""></line><line x1="67.37307062820923" y1="0" x2="67.37307062820923" y2="-5.0" style=""></line><line x1="117.34452601588737" y1="0" x2="117.34452601588737" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531115,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588737,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t08383c54fdc64f6486ce727806752715"><clipPath id="tb30acf323dba42a2a1606576ae6221a1"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#tb30acf323dba42a2a1606576ae6221a1)"><g class="toytree-mark-Toytree" id="t26dcb50a2a5a4c7291406b1443aa060e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 322.4 142.8 L 322.4 170.5 L 422.3 170.5" id="3,0" style=""></path><path d="M 322.4 142.8 L 322.4 115.0 L 422.3 115.0" id="3,1" style=""></path><path d="M 272.4 101.1 L 272.4 59.5 L 422.3 59.5" id="4,2" style=""></path><path d="M 272.4 101.1 L 272.4 142.8 L 322.4 142.8" id="4,3" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-3" transform="translate(322.373,142.763)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-4" transform="translate(272.402,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(322.373,142.763)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(272.402,101.119)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-45.514" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tips removed</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8f55c9b1fc0d4fda8c70f0e06c2c6e09";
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
        })(modules["toyplot.coordinates.Axis"],"tb4ab3d56a3a14e8c9a01583ffee81e07",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc594ec50407d4d0dbf19863993da4665",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473707, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The result retains `a`, `c`, and `e`, with the distances between them unchanged. Ancestors left with a single child by the removal are simplified; unrelated unary nodes remain. The original root and its stored stem are retained, even if the root becomes unary. Retained tips keep their original order. Use `inplace=True` to update the original tree instead of returning a copy.

Only tip selections are removed. Internal selections are ignored with a warning; they do not remove whole clades. Removing every tip is an error.

## extract_subtree

Keep an entire clade as an independent tree. You can select its ancestral node by name, if it has one, or by index. It is often easier to list two descendants whose most recent common ancestor (MRCA) defines the clade. Unlike `prune`, all descendants of that ancestor are retained.


```python
# Select the common ancestor of a and c and copy its entire clade.
clade = tree.mod.extract_subtree("a", "c")

# Draw the original tree and extracted clade side-by-side.
toytree.mtree([tree, clade]).draw(
    shape=(1, 2), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Extracted clade"],
    scale_bar=True,
);
```


<div class="toyplot" id="t6e168d9e5ec447d3a7ca36d676e7864e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tdac09e538dc34f50ac097453c3c14a93"><g class="toyplot-coordinates-Cartesian" id="tf44f1d32a76840849758c27e39e0d002"><clipPath id="t1763072d13d1462b89cfcf5529c0132f"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t1763072d13d1462b89cfcf5529c0132f)"></g><g class="toyplot-coordinates-Axis" id="t1e3003f4561f4cf3af3cb0878fe9b3ce" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8cf7f4529a37470eb13c41cc62e7f43d"><clipPath id="tcec426eadec74d2c848fc7378a86ea91"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#tcec426eadec74d2c848fc7378a86ea91)"><g class="toytree-mark-Toytree" id="tc4b9b19bcf3840dca559926d10601095"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 97.4 135.8 L 97.4 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 73.4 L 147.3 87.2 L 197.3 87.2" id="7,3" style=""></path><path d="M 147.3 73.4 L 147.3 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 97.4 135.8 L 97.4 156.6 L 147.3 156.6" id="6,5" style=""></path><path d="M 47.4 104.6 L 47.4 135.8 L 97.4 135.8" id="8,6" style=""></path><path d="M 47.4 104.6 L 47.4 73.4 L 147.3 73.4" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(97.3731,135.822)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(147.345,73.356)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(47.4016,104.589)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(97.3731,135.822)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(147.345,73.356)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,104.589)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="tc5c484ede48e437f95dcb8a8681be2ec"><clipPath id="t2f336266eb73428c8add07fe46e02a83"><rect x="255.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t2f336266eb73428c8add07fe46e02a83)"></g><g class="toyplot-coordinates-Axis" id="t81d4ce73958d4712ae963398ac396f54" transform="translate(255.0,195.02533565795414)"><line x1="17.401615240531065" y1="0" x2="167.31598140356547" y2="0" style=""></line><g><line x1="17.401615240531065" y1="0" x2="17.401615240531065" y2="-5.0" style=""></line><line x1="54.88020678128967" y1="0" x2="54.88020678128967" y2="-5.0" style=""></line><line x1="92.35879832204827" y1="0" x2="92.35879832204827" y2="-5.0" style=""></line><line x1="129.83738986280687" y1="0" x2="129.83738986280687" y2="-5.0" style=""></line><line x1="167.31598140356547" y1="0" x2="167.31598140356547" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531065,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(54.88020678128967,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(92.35879832204827,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(129.83738986280687,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(167.31598140356547,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2b737270ee504807a0780a2c72ac6814"><clipPath id="t97a9cbd43f924431a59947ca9f687259"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t97a9cbd43f924431a59947ca9f687259)"><g class="toytree-mark-Toytree" id="td56835e150534785b93cd1b2a5033270"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 347.4 142.8 L 347.4 170.5 L 422.3 170.5" id="3,0" style=""></path><path d="M 347.4 142.8 L 347.4 115.0 L 422.3 115.0" id="3,1" style=""></path><path d="M 272.4 101.1 L 272.4 59.5 L 422.3 59.5" id="4,2" style=""></path><path d="M 272.4 101.1 L 272.4 142.8 L 347.4 142.8" id="4,3" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-3" transform="translate(347.359,142.763)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-4" transform="translate(272.402,101.119)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(347.359,142.763)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(272.402,101.119)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-51.744" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Extracted clade</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tdac09e538dc34f50ac097453c3c14a93";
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
        })(modules["toyplot.coordinates.Axis"],"t1e3003f4561f4cf3af3cb0878fe9b3ce",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t81d4ce73958d4712ae963398ac396f54",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.23592160043158047, "min": -2.2321540714998123}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The extracted clade contains `a`, `b`, and `c`, even though only `a` and `c` were named. Their common ancestor becomes the new root. Branch lengths within the clade are unchanged. By default, `include_stem=False` excludes the branch above the new root. Use `include_stem=True` to retain that incoming length as a visible stem. This keeps only that branch, not the original root or the whole ancestral path. `extract_subtree` always returns an independent tree and has no `inplace` option.

Pruning and extraction retain surviving feature values and scientific metadata. Removed-node annotations are discarded without aggregating support or other data. A metadata declaration disappears if its last stored attribute was removed. Branch lengths must be finite and nonnegative; overflowing path sums are rejected. Failed in-place pruning leaves the input unchanged.

## CLI pruning workflows

The flat `prune` command requires one selection mode. Keep named nodes with `--nodes`, remove tips with `--drop`, or extract a complete clade with `--clade`:

```bash
toytree prune -i tree.nwk --nodes a c -o kept.nwk
toytree prune -i tree.nwk --drop b d --stats -o reduced.nwk
toytree prune -i tree.nwk --clade a c \
  | toytree draw -o clade.svg
```

CLI keep/drop modes share Python `prune` defaults: use the retained nodes' common ancestor as the root and omit its stem. `--require-root` retains the original root and connecting paths; `--include-stem` retains the returned root's original incoming length. Python `drop_tips` retains the original root and its stem by default, so those two flags reproduce its root policy in CLI drop mode. `--not-preserve-dists` discards suppressed branch lengths in keep/drop mode. Clade mode accepts `--include-stem`, but rejects the other two controls.

Selectors also accept `idx:`, `name:`, and `~regex`. Bare integer queries select indices; use `name:` for numeric names. Unlike Python `drop_tips`, CLI drop mode rejects internal-node selections. All modes return metadata-preserving Newick; finish with `io -x` for plain Newick export. See the [tree workflow guide](cli-trees.md#prune-or-extract-a-clade) for downloadable inputs and executable examples.

`prune --schema` describes the three selection modes and their applicable root and length controls. Selector syntax and output paths are checked before reading input; the [tree workflow guide](cli-trees.md) explains safe same-path replacement.

## bisect

Cut the branch above a selected node and keep both the descendant clade and the remaining tree. Selection works like `extract_subtree`: one named internal node or the MRCA of several descendants identifies where to cut.


```python
# Cut above the common ancestor of a and c, returning two independent trees.
clade, remainder = tree.mod.bisect("a", "c")

# Draw the original tree and the two pieces side-by-side.
toytree.mtree([tree, clade, remainder]).draw(
    shape=(1, 3), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Clade", "Remainder"],
    scale_bar=True,
);
```


<div class="toyplot" id="tb9c66ad511bf4e9181fd44014a061b66" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="675.0px" height="250.0px" viewBox="0 0 675.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7593307ddc834d458565935e721a6d1a"><g class="toyplot-coordinates-Cartesian" id="t927e32e7758d491db42d3e8d2b49194e"><clipPath id="t186dddb30d9f463f8addb6c9dd48072f"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t186dddb30d9f463f8addb6c9dd48072f)"></g><g class="toyplot-coordinates-Axis" id="t55f35f0941bc44eea12695df6160cdbe" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf845916b89c44b94b7faa4d5cf215a0c"><clipPath id="tacecdff6dc414d3191a34caec7c7a423"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#tacecdff6dc414d3191a34caec7c7a423)"><g class="toytree-mark-Toytree" id="taa5b3096955c451da72616818bbe7601"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 97.4 135.8 L 97.4 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 73.4 L 147.3 87.2 L 197.3 87.2" id="7,3" style=""></path><path d="M 147.3 73.4 L 147.3 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 97.4 135.8 L 97.4 156.6 L 147.3 156.6" id="6,5" style=""></path><path d="M 47.4 104.6 L 47.4 135.8 L 97.4 135.8" id="8,6" style=""></path><path d="M 47.4 104.6 L 47.4 73.4 L 147.3 73.4" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(97.3731,135.822)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(147.345,73.356)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(47.4016,104.589)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(97.3731,135.822)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(147.345,73.356)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,104.589)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t2e6842f4b94b43c39f5902ae4ed7608c"><clipPath id="t71d1b7e7c65948d69099cb4dce88b573"><rect x="255.0" y="65.17381278191675" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t71d1b7e7c65948d69099cb4dce88b573)"></g><g class="toyplot-coordinates-Axis" id="t46fb3cbe4d224daea4930ba8ce484953" transform="translate(255.0,195.17381278191675)"><line x1="0.9907276750547729" y1="0" x2="167.38089902682606" y2="0" style=""></line><g><line x1="0.9907276750547729" y1="0" x2="0.9907276750547729" y2="-5.0" style=""></line><line x1="56.454118125645195" y1="0" x2="56.454118125645195" y2="-5.0" style=""></line><line x1="111.91750857623562" y1="0" x2="111.91750857623562" y2="-5.0" style=""></line><line x1="167.38089902682606" y1="0" x2="167.38089902682606" y2="-5.0" style=""></line></g><g><g transform="translate(0.9907276750547729,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(56.454118125645195,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(111.91750857623562,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.38089902682606,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t200edeb35237435a800e83755e02df53"><clipPath id="td732f52744e0421cb4abb1dbec0e62f2"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#td732f52744e0421cb4abb1dbec0e62f2)"><g class="toytree-mark-Toytree" id="t33f6910ea08d4b389fd0aead92611c18"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 366.9 142.8 L 366.9 170.7 L 422.4 170.7" id="3,0" style=""></path><path d="M 366.9 142.8 L 366.9 115.0 L 422.4 115.0" id="3,1" style=""></path><path d="M 311.5 101.1 L 311.5 59.3 L 422.4 59.3" id="4,2" style=""></path><path d="M 311.5 101.1 L 311.5 142.8 L 366.9 142.8" id="4,3" style=""></path><path d="M 255.990728 101.081547 L 311.454118 101.081547" id="stem,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-3" transform="translate(366.918,142.837)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-4" transform="translate(311.454,101.082)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(366.918,142.837)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(311.454,101.082)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.381,170.674)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.381,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.381,59.3262)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-19.061" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Clade</text></g></g><g class="toyplot-coordinates-Cartesian" id="tad71fd8b74004896abbb5b7d66e84bfe"><clipPath id="t7a652d36a39643aeb35cd3c98c80702c"><rect x="480.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t7a652d36a39643aeb35cd3c98c80702c)"></g><g class="toyplot-coordinates-Axis" id="tb2dc26a4e31948e7842872c33fc56fe3" transform="translate(480.0,195.02533565795414)"><line x1="17.401615240531108" y1="0" x2="167.31598140356542" y2="0" style=""></line><g><line x1="17.401615240531108" y1="0" x2="17.401615240531108" y2="-5.0" style=""></line><line x1="67.3730706282092" y1="0" x2="67.3730706282092" y2="-5.0" style=""></line><line x1="117.34452601588733" y1="0" x2="117.34452601588733" y2="-5.0" style=""></line><line x1="167.31598140356542" y1="0" x2="167.31598140356542" y2="-5.0" style=""></line></g><g><g transform="translate(17.401615240531108,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.3730706282092,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588733,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356542,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0b7332f9dc4f4621994d6fc41defe685"><clipPath id="t1c6928b9a5b14622bad4b9f8e0d1b55d"><rect x="470.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t1c6928b9a5b14622bad4b9f8e0d1b55d)"><g class="toytree-mark-Toytree" id="t27e021eff44c48d387991399e6ee1a29"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 597.3 115.0 L 597.3 170.5 L 647.3 170.5" id="2,0" style=""></path><path d="M 597.3 115.0 L 597.3 59.5 L 647.3 59.5" id="2,1" style=""></path><path d="M 497.4 115.0 L 497.4 115.0 L 597.3 115.0" id="3,2" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-2" transform="translate(597.345,115)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-3" transform="translate(497.402,115)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(597.345,115)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(497.402,115)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(647.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(647.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(572.5,42.0)"><text x="-36.176" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Remainder</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t7593307ddc834d458565935e721a6d1a";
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
        })(modules["toyplot.coordinates.Axis"],"t55f35f0941bc44eea12695df6160cdbe",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t46fb3cbe4d224daea4930ba8ce484953",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3176708244850258, "min": -3.0178627319211104}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb2dc26a4e31948e7842872c33fc56fe3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.35388240064737236, "min": -3.3482311072497195}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The two pieces contain `a`, `b`, `c` and `d`, `e`, respectively. In the remainder, the visible basal branch is the original **2-unit branch from the root toward `d` and `e`**. The original root remains, now with only one child.

The **1-unit branch cut above the `a`, `b`, `c` clade** is stored separately as `clade.treenode.dist`. This is the new root’s stem: the line extending left from `ABC` to a free endpoint with no node marker. It has not been added to the remainder’s basal branch. Both returned trees are independent of the input.

Positive stored stems are drawn automatically. Set `root_stem=False` to hide them without changing their lengths; see [root stems](drawing-options.md#root_stem) for circular layouts and styling.

### Divide the basal branch lengths

Splitting at a binary root is a special case: there is no parent branch to cut above it. Instead, `bisect` returns its two child clades without retaining the original root in either piece. For this selection, `dist_partition` controls the fraction of their combined basal length assigned to the first returned tree’s stem. The second receives the remaining fraction.

Here the root is named `R`, and its child branches have lengths 1 and 2. Setting `dist_partition=0.25` assigns one quarter of their combined length to the first clade.


```python
# Split at the named root and divide its two basal branch lengths.
first, second = tree.mod.bisect("R", dist_partition=0.25)

# Draw the original tree and the two returned clades side-by-side.
toytree.mtree([tree, first, second]).draw(
    shape=(1, 3), layout="r", ts="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "First clade", "Second clade"],
    scale_bar=True,
);
```


<div class="toyplot" id="t4830f4a806d046518694f9bbc2a438c9" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="675.0px" height="250.0px" viewBox="0 0 675.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6fa23556a7ef4aaead6c6c38b54a72c7"><g class="toyplot-coordinates-Cartesian" id="tb8999c46eda84481967d842c51f38d54"><clipPath id="tf471771e5bea41e79a0b71cbc2e9085d"><rect x="30.0" y="65.02533565795414" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tf471771e5bea41e79a0b71cbc2e9085d)"></g><g class="toyplot-coordinates-Axis" id="t5cc922b4e45f4429817670107de40e23" transform="translate(30.0,195.02533565795414)"><line x1="17.40161524053109" y1="0" x2="167.31598140356544" y2="0" style=""></line><g><line x1="17.40161524053109" y1="0" x2="17.40161524053109" y2="-5.0" style=""></line><line x1="67.37307062820922" y1="0" x2="67.37307062820922" y2="-5.0" style=""></line><line x1="117.34452601588734" y1="0" x2="117.34452601588734" y2="-5.0" style=""></line><line x1="167.31598140356544" y1="0" x2="167.31598140356544" y2="-5.0" style=""></line></g><g><g transform="translate(17.40161524053109,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(67.37307062820922,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(117.34452601588734,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.31598140356544,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t927802b8d82b4040a09ddd9961d1471b"><clipPath id="tacbe3d4e832948a883c9343637fcab63"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#tacbe3d4e832948a883c9343637fcab63)"><g class="toytree-mark-Toytree" id="t59b02bf4ee8940fbb7fd3ad2f402f77e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 147.3 156.6 L 147.3 170.5 L 197.3 170.5" id="5,0" style=""></path><path d="M 147.3 156.6 L 147.3 142.8 L 197.3 142.8" id="5,1" style=""></path><path d="M 97.4 135.8 L 97.4 115.0 L 197.3 115.0" id="6,2" style=""></path><path d="M 147.3 73.4 L 147.3 87.2 L 197.3 87.2" id="7,3" style=""></path><path d="M 147.3 73.4 L 147.3 59.5 L 197.3 59.5" id="7,4" style=""></path><path d="M 97.4 135.8 L 97.4 156.6 L 147.3 156.6" id="6,5" style=""></path><path d="M 47.4 104.6 L 47.4 135.8 L 97.4 135.8" id="8,6" style=""></path><path d="M 47.4 104.6 L 47.4 73.4 L 147.3 73.4" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-5" transform="translate(147.345,156.644)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(97.3731,135.822)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-7" transform="translate(147.345,73.356)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-8" transform="translate(47.4016,104.589)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(147.345,156.644)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(97.3731,135.822)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g><g class="toytree-NodeLabel" transform="translate(147.345,73.356)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g><g class="toytree-NodeLabel" transform="translate(47.4016,104.589)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.316,170.525)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.316,142.763)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.316,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.316,87.2373)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.316,59.4747)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="tdd16fbf303794d6fb95ae01d888e9dbd"><clipPath id="t5aacaebace5a44608ff09d59d7cbefe1"><rect x="255.0" y="65.17381278191675" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t5aacaebace5a44608ff09d59d7cbefe1)"></g><g class="toyplot-coordinates-Axis" id="tdbfb5df6cfe44234ade6243f11a90f29" transform="translate(255.0,195.17381278191675)"><line x1="0.9907276750547864" y1="0" x2="167.38089902682606" y2="0" style=""></line><g><line x1="16.117106888852174" y1="0" x2="16.117106888852174" y2="-5.0" style=""></line><line x1="46.36986531644695" y1="0" x2="46.36986531644695" y2="-5.0" style=""></line><line x1="76.62262374404172" y1="0" x2="76.62262374404172" y2="-5.0" style=""></line><line x1="106.87538217163649" y1="0" x2="106.87538217163649" y2="-5.0" style=""></line><line x1="137.12814059923127" y1="0" x2="137.12814059923127" y2="-5.0" style=""></line><line x1="167.38089902682606" y1="0" x2="167.38089902682606" y2="-5.0" style=""></line></g><g><g transform="translate(16.117106888852174,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(46.36986531644695,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(76.62262374404172,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(106.87538217163649,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(137.12814059923127,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(167.38089902682606,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta41e06bbee964603a0ec46b1274e7438"><clipPath id="t272d7a6cd44041febe47704f107a0be3"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t272d7a6cd44041febe47704f107a0be3)"><g class="toytree-mark-Toytree" id="tb3539312a9fa4358b9e7e554c2a1cb27"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 361.9 142.8 L 361.9 170.7 L 422.4 170.7" id="3,0" style=""></path><path d="M 361.9 142.8 L 361.9 115.0 L 422.4 115.0" id="3,1" style=""></path><path d="M 301.4 101.1 L 301.4 59.3 L 422.4 59.3" id="4,2" style=""></path><path d="M 301.4 101.1 L 301.4 142.8 L 361.9 142.8" id="4,3" style=""></path><path d="M 255.990728 101.081547 L 301.369865 101.081547" id="stem,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-3" transform="translate(361.875,142.837)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-4" transform="translate(301.37,101.082)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(361.875,142.837)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(301.37,101.082)"><text x="-9.252" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">ABC</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.381,170.674)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.381,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.381,59.3262)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-35.014" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">First clade</text></g></g><g class="toyplot-coordinates-Cartesian" id="t0ebc145339c54d169221c62bdcff8039"><clipPath id="tdc23fbeccda94411be2b9d932b77e725"><rect x="480.0" y="65.17381278191675" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#tdc23fbeccda94411be2b9d932b77e725)"></g><g class="toyplot-coordinates-Axis" id="t9a539f59fc004666a5dbff493efe5c23" transform="translate(480.0,195.17381278191675)"><line x1="0.9907276750547617" y1="0" x2="167.38089902682606" y2="0" style=""></line><g><line x1="13.789971625191013" y1="0" x2="13.789971625191013" y2="-5.0" style=""></line><line x1="64.98694742573602" y1="0" x2="64.98694742573602" y2="-5.0" style=""></line><line x1="116.18392322628102" y1="0" x2="116.18392322628102" y2="-5.0" style=""></line><line x1="167.38089902682606" y1="0" x2="167.38089902682606" y2="-5.0" style=""></line></g><g><g transform="translate(13.789971625191013,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(64.98694742573602,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(116.18392322628102,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.38089902682606,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te649c6fbcf044b49bc09479c0a4038eb"><clipPath id="t4cf5cedf464a45ff9855813457e20864"><rect x="470.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t4cf5cedf464a45ff9855813457e20864)"><g class="toytree-mark-Toytree" id="tf936c929d50b465dafda975892718a6c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 596.2 115.0 L 596.2 170.7 L 647.4 170.7" id="2,0" style=""></path><path d="M 596.2 115.0 L 596.2 59.3 L 647.4 59.3" id="2,1" style=""></path><path d="M 480.990728 115.000000 L 596.183923 115.000000" id="stem,2" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-2" transform="translate(596.184,115)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(596.184,115)"><text x="-6.2505" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">DE</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(647.381,170.674)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(647.381,59.3262)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(572.5,42.0)"><text x="-45.129" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second clade</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6fa23556a7ef4aaead6c6c38b54a72c7";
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
        })(modules["toyplot.coordinates.Axis"],"t5cc922b4e45f4429817670107de40e23",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3538824006473715, "min": -3.348231107249719}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tdbfb5df6cfe44234ade6243f11a90f29",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.29119825577794034, "min": -2.766374170927685}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t9a539f59fc004666a5dbff493efe5c23",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.34414339319211135, "min": -3.269351292914536}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The original root is absent from both returned clades, unlike the remainder in the previous example. The stored stems (`first.treenode.dist` and `second.treenode.dist`) are **0.75** and **2.25**, and still sum to **3**. These stems are now visible to the left of `ABC` and `DE`; branches within each clade are unchanged. The free endpoints are not extra nodes.

A value of `0.5` would divide the combined length equally; the default `1.0` assigns it all to the first clade. This option applies when selecting a binary root, rather than cutting a branch below it.

## Validation

We developed a test suite to check that pruning and extraction retain the intended taxa and preserve distances where specified. It also checks that returned trees are independent and that invalid edits leave the input unchanged. See the [test summary](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/mod) for the results and scope of these checks.

The pruning regressions cover all nonempty tip subsets of a small tree, retained order and distances, internal-node selection, root/stem controls, sparse typed data, repeated metadata round trips, overflow rollback, and atomic CLI publication. See the [shared-method tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/mod/test_prune_hardening.py) and [CLI tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/cli/test_cli_prune.py).
