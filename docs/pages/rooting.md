<div class="nb-md-page-hook" aria-hidden="true"></div>

# Rooting basics

Rooting a tree assigns a direction from ancestors to descendants. An unrooted tree describes relationships among tips without identifying their common ancestral starting point. To interpret the order of evolutionary events, you need a root justified by biological information or an explicit inference method.

If you know an **outgroup**—a lineage outside the group you want to study—use `tree.root()` to place the root on the branch separating it from the other tips.


```python
import toytree
```


```python
# Read a small unrooted tree with an explicitly named outgroup.
tree = toytree.tree("((a:1,b:1):1,c:2,outgroup:3);")

# Insert the root on the outgroup branch.
rooted = tree.root("outgroup")
rooted.draw(scale_bar=True);
```


<div class="toyplot" id="tfb857b42c3f2418eac67878ee95f68ff" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2ee9b3c6544d43aebbae404455a62d95"><g class="toyplot-coordinates-Cartesian" id="t0a3508eb48304a1b8110052caaa70970"><clipPath id="tccbd8a554bcf4f01a8ca4abb0e5ca49f"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tccbd8a554bcf4f01a8ca4abb0e5ca49f)"></g><g class="toyplot-coordinates-Axis" id="t2cf07674677d4906bad9b3d29749ce97" transform="translate(50.0,240.04476420858973)"><line x1="0.9885896200411165" y1="0" x2="178.57528575446858" y2="0" style=""></line><g><line x1="26.358117639245044" y1="0" x2="26.358117639245044" y2="-5.0" style=""></line><line x1="77.0971736776529" y1="0" x2="77.0971736776529" y2="-5.0" style=""></line><line x1="127.83622971606074" y1="0" x2="127.83622971606074" y2="-5.0" style=""></line><line x1="178.57528575446858" y1="0" x2="178.57528575446858" y2="-5.0" style=""></line></g><g><g transform="translate(26.358117639245044,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(77.0971736776529,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(127.83622971606074,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(178.57528575446858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t92a09ce012894e5490fe6edd7f4fd9f5"><clipPath id="tb3cb63c620fc4dfcb00abe602860b751"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tb3cb63c620fc4dfcb00abe602860b751)"><g class="toytree-mark-Toytree" id="tc2345aaa2c8c48038c4e5b2377ca5eaa"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 157.6 L 51.0 217.8 L 127.1 217.8" id="6,0" style=""></path><path d="M 177.8 137.5 L 177.8 164.3 L 228.6 164.3" id="4,1" style=""></path><path d="M 177.8 137.5 L 177.8 110.7 L 228.6 110.7" id="4,2" style=""></path><path d="M 127.1 97.3 L 127.1 57.2 L 228.6 57.2" id="5,3" style=""></path><path d="M 127.1 97.3 L 127.1 137.5 L 177.8 137.5" id="5,4" style=""></path><path d="M 51.0 157.6 L 51.0 97.3 L 127.1 97.3" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(127.097,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">outgroup</text></g><g class="toytree-TipLabel" transform="translate(228.575,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(228.575,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(228.575,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t2ee9b3c6544d43aebbae404455a62d95";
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
        })(modules["toyplot.coordinates.Axis"],"t2cf07674677d4906bad9b3d29749ce97",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4222529136000002, "min": -3.5194837999999997}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The outgroup is now on one side of the root and `a`, `b`, and `c` are on the other. The method uses the outgroup you supplied; it does not establish that this is the biologically correct outgroup. By default it places the root halfway along that branch.

## Rooting visualized

Rerooting changes ancestor–descendant relationships while preserving the underlying unrooted splits and distances between tips. Compare the outgroup root with a root on `a`: these are different ancestral interpretations of the same connected branches.


```python
# Remove the root, or move it directly to a different branch.
unrooted = rooted.unroot()
alternative = rooted.root("a")

# A rectangular layout makes the contrasting root placements visible.
toytree.mtree([rooted, unrooted, alternative]).draw(
    shape=(1, 3), layout="d",
    tip_labels_style={"font-size": 12},
    width=600, height=300,
    label=["Outgroup root", "Unrooted", "Root on a"],
);
```


<div class="toyplot" id="t584f173ffe984e5a89be9529c1e37446" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="300.0px" viewBox="0 0 600.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4733cf1a5f404dfab1a332e1fbdb168a"><g class="toyplot-coordinates-Cartesian" id="t7806cac3ce894a0d81b949c7936ad4ee"><clipPath id="t0e0fb99d909d4a32851c5a123c378407"><rect x="20.0" y="40.0" width="180.0" height="220.0"></rect></clipPath><g clip-path="url(#t0e0fb99d909d4a32851c5a123c378407)"><g class="toytree-mark-Toytree" id="t8307f51b8b9f43d1a454b5908a455bf2"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 91.8 51.0 L 37.1 51.0 L 37.1 129.2" id="6,0" style=""></path><path d="M 110.0 181.3 L 85.7 181.3 L 85.7 233.4" id="4,1" style=""></path><path d="M 110.0 181.3 L 134.3 181.3 L 134.3 233.4" id="4,2" style=""></path><path d="M 146.4 129.2 L 182.9 129.2 L 182.9 233.4" id="5,3" style=""></path><path d="M 146.4 129.2 L 110.0 129.2 L 110.0 181.3" id="5,4" style=""></path><path d="M 91.8 51.0 L 146.4 51.0 L 146.4 129.2" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(37.1469,129.187)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">outgroup</text></g><g class="toytree-TipLabel" transform="translate(85.7156,233.447)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(134.284,233.447)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(182.853,233.447)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(110.0,42.0)"><text x="-47.439" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Outgroup root</text></g></g><g class="toyplot-coordinates-Cartesian" id="t336b5b6bd6a24c61b09b37d5f63539ca"><clipPath id="t3ae4feda03fb4324a6b9579b51841dd3"><rect x="220.0" y="40.0" width="180.0" height="220.0"></rect></clipPath><g clip-path="url(#t3ae4feda03fb4324a6b9579b51841dd3)"><g class="toytree-mark-Toytree" id="t2300e79d7cd9487698d9549e2edae974"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 261.5 98.3 L 237.2 98.3 L 237.2 145.6" id="4,0" style=""></path><path d="M 261.5 98.3 L 285.7 98.3 L 285.7 145.6" id="4,1" style=""></path><path d="M 326.2 51.0 L 334.3 51.0 L 334.3 145.6" id="5,2" style=""></path><path d="M 326.2 51.0 L 382.8 51.0 L 382.8 192.9" id="5,3" style=""></path><path d="M 326.2 51.0 L 261.5 51.0 L 261.5 98.3" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(237.2,145.619)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(285.733,145.619)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(334.267,145.619)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(382.8,192.931)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">outgroup</text></g></g></g></g><g transform="translate(310.0,42.0)"><text x="-31.108" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Unrooted</text></g></g><g class="toyplot-coordinates-Cartesian" id="te113815ec79e44219a355232dfc50504"><clipPath id="tc83c6071f0054a76a4045cd1ed3993bf"><rect x="420.0" y="40.0" width="180.0" height="220.0"></rect></clipPath><g clip-path="url(#tc83c6071f0054a76a4045cd1ed3993bf)"><g class="toytree-mark-Toytree" id="t2c803f36fff748c0a4895bdfd9ab8282"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 479.7 51.0 L 437.2 51.0 L 437.2 66.8" id="6,0" style=""></path><path d="M 522.1 66.8 L 485.7 66.8 L 485.7 98.3" id="5,1" style=""></path><path d="M 558.5 98.3 L 534.3 98.3 L 534.3 161.4" id="4,2" style=""></path><path d="M 558.5 98.3 L 582.8 98.3 L 582.8 192.9" id="4,3" style=""></path><path d="M 522.1 66.8 L 558.5 66.8 L 558.5 98.3" id="5,4" style=""></path><path d="M 479.7 51.0 L 522.1 51.0 L 522.1 66.8" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(437.2,66.7656)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(485.733,98.307)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(534.267,161.39)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(582.8,192.931)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">outgroup</text></g></g></g></g><g transform="translate(510.0,42.0)"><text x="-32.276999999999994" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Root on a</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The middle tree is unrooted even though the drawing puts one node at the top. A layout organizes a picture; it does not supply evidence for a root. An undirected layout can make that distinction easier to see.


```python
# Show the unrooted relationships without a top-to-bottom direction.
unrooted.draw(layout="unrooted");
```


<div class="toyplot" id="t042e9f307f3240f0b89169878af8cdad" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="462.0px" viewBox="0 0 500.0 462.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t015469703d104564bd271b5d5ca2a233"><g class="toyplot-coordinates-Cartesian" id="t638a22dee3f840eabd4da388a8376300"><clipPath id="t7fc407b1be464d5cab5e9f220b57c938"><rect x="35.0" y="35.0" width="430.0" height="392.0"></rect></clipPath><g clip-path="url(#t7fc407b1be464d5cab5e9f220b57c938)"><g class="toytree-mark-Toytree" id="tc164a5fb01654111be50898289896afa"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 366.7 187.1 L 427.3 245.8" id="4,0" style=""></path><path d="M 366.7 187.1 L 427.3 128.5" id="4,1" style=""></path><path d="M 280.9 187.1 L 159.6 69.8" id="5,2" style=""></path><path d="M 280.9 187.1 L 99.0 363.1" id="5,3" style=""></path><path d="M 280.9 187.1 L 366.7 187.1" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(427.331,245.784)rotate(22.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.331,128.48)rotate(-22.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(159.605,69.8279)rotate(45)"><text x="-21.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(98.954,363.088)rotate(-45)"><text x="-62.364000000000004" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">outgroup</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Changing to `layout="unrooted"` changes only the picture. Always state how a tree was rooted in a figure caption, especially when drawing an unrooted tree in a rectangular layout.

## Check root status

`is_rooted()` reports ToyTree's structural convention. A top-level node with more than two children is treated as unrooted; it cannot distinguish an unrooted representation from a biological root with a polytomy.


```python
# Check the objects rather than inferring root status from their pictures.
print("Outgroup-rooted:", rooted.is_rooted())
print("Unrooted:", unrooted.is_rooted())
```

    Outgroup-rooted: True
    Unrooted: False


The first value is `True` and the second is `False`. Neither value evaluates the biological evidence for the rooting.

## Copies and unrooting

The default calls return separate tree objects. Use `inplace=True` when you intend to change the original object.


```python
# Modify a working copy while leaving the original example available.
working = tree.copy()
working.root("outgroup", inplace=True)
print(working.is_rooted(), tree.is_rooted())
```

    True False


The working copy is rooted and the original remains unrooted. Unrooting removes the root position, so recovering an exact previous rooting requires remembering both its branch and its position along that branch. Node indices can change during these operations; use tip names to identify groups across trees.

## Rooting methods

| Available information | Tutorial | Main consideration |
| --- | --- | --- |
| A justified outgroup | [Outgroup rooting](mod-rooting-outgroup.md) | Select the branch, then choose a position on it |
| Branch lengths that are approximately clocklike | [Midpoint rooting](mod-rooting-midpoint.md) | Rate differences can displace the midpoint |
| Branch lengths with rate variation | [MAD rooting](mod-rooting-mad.md) | Compare deviations and competing root placements |
| A rooted species tree and gene-copy assignments | [Gene-tree rooting](mod-rooting-dlc.md) | Compare reconciliation costs under chosen weights |

These methods answer different questions. Agreement can be informative, but none guarantees the correct root for every dataset. See [rooting and branch data](mod-rooting-data.md) before rerooting a tree carrying support values or custom edge annotations.

## The treenode

Every ToyTree has a top-level `treenode`, including unrooted trees. In a rooted tree it represents the root; in an unrooted tree it is a node chosen to store the hierarchy. It is also accessible as `tree[-1]`. Rooting a binary unrooted tree inserts one node on an edge; unrooting removes that degree-two root. This storage convention is separate from biological ancestry.

## Command-line rooting

The CLI has one command per method: `root outgroup`, `root midpoint`,
`root mad`, `root dlc`, and `root unroot`. Run `toytree root` for the overview,
or append `--help` after a method for its options and examples.

```bash
toytree root outgroup -i TREE.nwk -n outgroup -o ROOTED.nwk
toytree root midpoint -i TREE.nwk | toytree view
toytree root unroot -i ROOTED.nwk -o UNROOTED.nwk
```

Commands preserve supported feature values and ownership automatically in
Newick output. Pipe to `toytree io -m` for extended NHX, or `toytree io -x`
for plain Newick retaining support and branch lengths. Add `-s` to remove
support or `-l` to omit lengths; `toytree io -x -s -l` writes topology only. The old `root --mad` and
`root --dlc` syntax becomes `root mad` and `root dlc`.
See the [CLI guide](cli-trees.md#root-and-subset) for complete examples.

## Validation

Rooting checks compare named tip-to-tip distances and underlying splits before and after operations, including in-place calls and failed selections. The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rooting) describes these checks and the method-specific scoring checks.

<details>
<summary>Sections from the earlier tutorial</summary>

<ul>
<li id="rooting">See the opening example above.</li>
<li id="unrooting">See Copies and unrooting above.</li>
<li id="re-rooting">See Rooting visualized above.</li>
<li id="accessing-the-treenode">See The treenode above.</li>
<li id="manually-set-outgroup"><a href="../mod-rooting-outgroup/">Outgroup selection</a></li>
<li id="root-dist"><a href="../mod-rooting-outgroup/#root-position">Root position</a></li>
<li id="midpoint-deviation"><a href="../mod-rooting-midpoint/">Midpoint rooting</a></li>
<li id="balanced-midpoint-deviation"><a href="../mod-rooting-midpoint/#balanced-midpoint">Balanced midpoint</a></li>
<li id="minimal-ancestor-deviation"><a href="../mod-rooting-mad/">MAD rooting</a></li>
<li id="infer-root-w-mad"><a href="../mod-rooting-mad/">Inferring a root with MAD</a></li>
<li id="mad-statistics"><a href="../mod-rooting-mad/#diagnostics">MAD statistics</a></li>
<li id="compare-mad-rootings"><a href="../mod-rooting-mad/#candidate-edges">Comparing MAD placements</a></li>
<li id="featuresdata-and-rooting"><a href="../mod-rooting-data/">Features and rooting</a></li>
<li id="support-values"><a href="../mod-rooting-data/#support-values">Support values</a></li>
</ul>

</details>

For command-line pipelines, see [rooting workflows](cli-trees.md#root-and-subset).
`toytree root --list --json` describes the available methods and
`toytree root mad --schema` describes its controls without reading a tree.
Use `name:` to select numeric names and `idx:` for explicit indices. MAD and DLC
save score fields only with `--store-scores`; choose `--prefix` when retaining
results from another analysis. Collisions require explicit replacement.
