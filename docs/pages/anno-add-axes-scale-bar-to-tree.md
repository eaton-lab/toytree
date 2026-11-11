<div class="nb-md-page-hook" aria-hidden="true"></div>

# Add a tree scale bar

`annotate.add_axes_scale_bar_to_tree` adds a ruler for the depth of a drawn tree. Use it to communicate branch-length units and customize ticks, labels, or spacing after drawing. The ruler follows tree depth, rather than expanding to include unrelated annotation values.

For the values encoded by tip bars, use a [mark scale bar](anno-add-axes-scale-bar-to-mark.md). A [color scale](anno-add-color-scale.md) serves a different purpose: it explains a mapping from values to colors.


```python
import toytree

```


```python
# Branch lengths are illustrative; units are chosen by the analysis.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=10, seed=123, crown_age=1.0,
)

# Rescale this same topology for a thousands-of-units example.
tree = tree.mod.edges_scale_to_root_height(1000)

```

## Example

Draw the tree without its automatic scale, then add a labeled ruler. The displayed numbers use branch-length units. Call them years, substitutions per site, or another quantity only when that is what the input branch lengths represent.

`padding` separates the ruler from the tree. `expand_margin=20` reserves extra canvas space for the ruler and its label, keeping the full text visible.


```python
c, a, m = tree.draw(width=650, height=430, scale_bar=False)
tree.annotate.add_axes_scale_bar_to_tree(
    a, label="Branch-length units", padding=20, expand_margin=20,
);
```


<div class="toyplot" id="t0a5f668ffe5d4f788a7cb6bab2a6624b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="430.0px" viewBox="0 0 650.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb003a2c60f74411dba13636c0e90cd50"><g class="toyplot-coordinates-Cartesian" id="tae173dd3fde84ffa804201c445bde6f2"><clipPath id="t138527d495444d32a13a671646823dca"><rect x="70.0" y="90.01687313863306" width="510.0" height="290.0"></rect></clipPath><g clip-path="url(#t138527d495444d32a13a671646823dca)"></g><g class="toyplot-coordinates-Axis" id="t6bbe69c39db54a79b0ad7b27083cc176" transform="translate(70.0,380.01687313863306)"><line x1="0.9974083400833123" y1="0" x2="484.39852272674256" y2="0" style=""></line><g><line x1="0.9974083400833123" y1="0" x2="0.9974083400833123" y2="-5.0" style=""></line><line x1="121.84768693674813" y1="0" x2="121.84768693674813" y2="-5.0" style=""></line><line x1="242.69796553341294" y1="0" x2="242.69796553341294" y2="-5.0" style=""></line><line x1="363.54824413007776" y1="0" x2="363.54824413007776" y2="-5.0" style=""></line><line x1="484.39852272674256" y1="0" x2="484.39852272674256" y2="-5.0" style=""></line></g><g><g transform="translate(0.9974083400833123,6.0)"><text x="-11.12" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1000</text></g><g transform="translate(121.84768693674813,6.0)"><text x="-8.34" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">750</text></g><g transform="translate(242.69796553341294,6.0)"><text x="-8.34" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">500</text></g><g transform="translate(363.54824413007776,6.0)"><text x="-8.34" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">250</text></g><g transform="translate(484.39852272674256,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g><g transform="translate(242.69796553341294,22)"><text x="-56.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch-length units</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="tdd87a715190a4682aa176bb5692e0b6b"><clipPath id="tf1dd5f9c50fe4e328349da475ed1e4df"><rect x="55.0" y="55.0" width="540.0" height="320.0"></rect></clipPath><g clip-path="url(#tf1dd5f9c50fe4e328349da475ed1e4df)"><g class="toytree-mark-Toytree" id="t88707f124567463f90c020d9334e77a8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 481.9 329.8 L 481.9 352.8 L 554.4 352.8" id="11,0" style=""></path><path d="M 494.5 306.9 L 494.5 322.2 L 554.4 322.2" id="10,1" style=""></path><path d="M 494.5 306.9 L 494.5 291.6 L 554.4 291.6" id="10,2" style=""></path><path d="M 206.3 295.4 L 206.3 260.9 L 554.4 260.9" id="12,3" style=""></path><path d="M 461.5 215.0 L 461.5 230.3 L 554.4 230.3" id="13,4" style=""></path><path d="M 461.5 215.0 L 461.5 199.7 L 554.4 199.7" id="13,5" style=""></path><path d="M 281.5 142.3 L 281.5 169.1 L 554.4 169.1" id="16,6" style=""></path><path d="M 497.4 115.5 L 497.4 138.4 L 554.4 138.4" id="15,7" style=""></path><path d="M 537.7 92.5 L 537.7 107.8 L 554.4 107.8" id="14,8" style=""></path><path d="M 537.7 92.5 L 537.7 77.2 L 554.4 77.2" id="14,9" style=""></path><path d="M 481.9 329.8 L 481.9 306.9 L 494.5 306.9" id="11,10" style=""></path><path d="M 206.3 295.4 L 206.3 329.8 L 481.9 329.8" id="12,11" style=""></path><path d="M 71.0 237.0 L 71.0 295.4 L 206.3 295.4" id="18,12" style=""></path><path d="M 130.8 178.6 L 130.8 215.0 L 461.5 215.0" id="17,13" style=""></path><path d="M 497.4 115.5 L 497.4 92.5 L 537.7 92.5" id="15,14" style=""></path><path d="M 281.5 142.3 L 281.5 115.5 L 497.4 115.5" id="16,15" style=""></path><path d="M 130.8 178.6 L 130.8 142.3 L 281.5 142.3" id="17,16" style=""></path><path d="M 71.0 237.0 L 71.0 178.6 L 130.8 178.6" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(554.399,352.817)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(554.399,322.191)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(554.399,291.565)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(554.399,260.939)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(554.399,230.313)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(554.399,199.687)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(554.399,169.061)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(554.399,138.435)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(554.399,107.809)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(554.399,77.1831)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tb003a2c60f74411dba13636c0e90cd50";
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
        })(modules["toyplot.coordinates.Axis"],"t6bbe69c39db54a79b0ad7b27083cc176",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 52.961146574394334, "min": -1002.0633141099578}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 510.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Display units and tick positions

`scale` divides the displayed tick values without changing branch lengths. Here `scale=1000` reports thousands of branch-length units. Formatting is applied after that division.

Explicit tick positions use drawing-depth coordinates before scaling: right- and up-facing trees use negative values toward the root, while left- and down-facing trees use positive values. The displayed tree labels use absolute distances. Positions outside the depth domain are clipped to its endpoints.


```python
c, a, m = tree.draw(width=650, height=430, scale_bar=False)
tree.annotate.add_axes_scale_bar_to_tree(
    a, tick_locations=[-1000, -500, 0], scale=1000,
    formatter="{:.1f}", label="Thousands of branch-length units",
);
```


<div class="toyplot" id="tfc30e42a0d4d462b8a970715e3254a7c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="430.0px" viewBox="0 0 650.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t36ca769876c242b6add2eca761a0066e"><g class="toyplot-coordinates-Cartesian" id="t9003c616ccb04cc081328d3f6dbc279d"><clipPath id="t7b7a24ca61df4ace994fb5c88b216f4e"><rect x="50.0" y="65.01311259785751" width="550.0" height="330.0"></rect></clipPath><g clip-path="url(#t7b7a24ca61df4ace994fb5c88b216f4e)"></g><g class="toyplot-coordinates-Axis" id="t33f4ba1f06c14351ba92efb339c7a505" transform="translate(50.0,395.0131125978575)"><line x1="0.9977627236820278" y1="0" x2="524.3894264085297" y2="0" style=""></line><g><line x1="0.9977627236820278" y1="0" x2="0.9977627236820278" y2="-5.0" style=""></line><line x1="262.69359456610584" y1="0" x2="262.69359456610584" y2="-5.0" style=""></line><line x1="524.3894264085297" y1="0" x2="524.3894264085297" y2="-5.0" style=""></line></g><g><g transform="translate(0.9977627236820278,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(262.69359456610584,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(524.3894264085297,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g></g><g transform="translate(262.69359456610584,22)"><text x="-97.008" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Thousands of branch-length units</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="tce8ddde1ed96465eac90e6db663c0115"><clipPath id="t27690bafe0c94213a96e82f673d63142"><rect x="35.0" y="35.0" width="580.0" height="360.0"></rect></clipPath><g clip-path="url(#t27690bafe0c94213a96e82f673d63142)"><g class="toytree-mark-Toytree" id="tabcff2cfdc4e40a19c0e8bc321bc92fd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 495.9 346.5 L 495.9 372.8 L 574.4 372.8" id="11,0" style=""></path><path d="M 509.5 320.2 L 509.5 337.7 L 574.4 337.7" id="10,1" style=""></path><path d="M 509.5 320.2 L 509.5 302.7 L 574.4 302.7" id="10,2" style=""></path><path d="M 197.4 307.1 L 197.4 267.6 L 574.4 267.6" id="12,3" style=""></path><path d="M 473.8 215.0 L 473.8 232.5 L 574.4 232.5" id="13,4" style=""></path><path d="M 473.8 215.0 L 473.8 197.5 L 574.4 197.5" id="13,5" style=""></path><path d="M 279.0 131.7 L 279.0 162.4 L 574.4 162.4" id="16,6" style=""></path><path d="M 512.7 101.0 L 512.7 127.3 L 574.4 127.3" id="15,7" style=""></path><path d="M 556.3 74.7 L 556.3 92.3 L 574.4 92.3" id="14,8" style=""></path><path d="M 556.3 74.7 L 556.3 57.2 L 574.4 57.2" id="14,9" style=""></path><path d="M 495.9 346.5 L 495.9 320.2 L 509.5 320.2" id="11,10" style=""></path><path d="M 197.4 307.1 L 197.4 346.5 L 495.9 346.5" id="12,11" style=""></path><path d="M 51.0 240.2 L 51.0 307.1 L 197.4 307.1" id="18,12" style=""></path><path d="M 115.8 173.4 L 115.8 215.0 L 473.8 215.0" id="17,13" style=""></path><path d="M 512.7 101.0 L 512.7 74.7 L 556.3 74.7" id="15,14" style=""></path><path d="M 279.0 131.7 L 279.0 101.0 L 512.7 101.0" id="16,15" style=""></path><path d="M 115.8 173.4 L 115.8 131.7 L 279.0 131.7" id="17,16" style=""></path><path d="M 51.0 240.2 L 51.0 173.4 L 115.8 173.4" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(574.389,372.813)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(574.389,337.744)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.389,302.674)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(574.389,267.604)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(574.389,232.535)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(574.389,197.465)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(574.389,162.396)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(574.389,127.326)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(574.389,92.2565)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(574.389,57.1869)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t36ca769876c242b6add2eca761a0066e";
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
        })(modules["toyplot.coordinates.Axis"],"t33f4ba1f06c14351ba92efb339c7a505",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 48.93194784793381, "min": -1001.9063404958678}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Spacing and style

`padding` sets the minimum pixel gap between the tree and ruler. By default, rulers on the same axes share an outer baseline, so alignment can increase this gap. Use `align=False` to keep a ruler at its own local gap; see the [independent-placement example](anno-add-axes-scale-bar-to-mark.md#position-rulers-independently). Use `expand_margin` when the canvas needs more surrounding space for labels. Spine, tick, and label styles can be set separately.

Repeated calls update the ruler associated with that drawing. They do not add a new independent ruler each time. Margin expansion is additive, so apply it only when you intend to reserve more space.


```python
c, a, m = tree.draw(width=650, height=430, scale_bar=False)
tree.annotate.add_axes_scale_bar_to_tree(
    a, label="Branch-length units", padding=20, expand_margin=20,
    show_spine=False, ticks_far=7,
    ticks_style={"stroke": "darkcyan"},
    tick_labels_style={"fill": "darkcyan"},
);
```


<div class="toyplot" id="t538090ef264a4ffaa6944ee14dfc8968" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="430.0px" viewBox="0 0 650.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t34f660c680984436a53932ce557ae1b3"><g class="toyplot-coordinates-Cartesian" id="t73f62a9e6c8f4b7e94fd41c4aab75988"><clipPath id="t0e950c2fe3c3427780c1e0b01120d09c"><rect x="70.0" y="90.01687313863306" width="510.0" height="290.0"></rect></clipPath><g clip-path="url(#t0e950c2fe3c3427780c1e0b01120d09c)"></g><g class="toyplot-coordinates-Axis" id="tff29051a207c4b98a638484521f10b00" transform="translate(70.0,380.01687313863306)"><g><g transform="translate(0.9974083400833123,6.0)"><text x="-11.12" y="8.555" style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1000</text></g><g transform="translate(121.84768693674813,6.0)"><text x="-8.34" y="8.555" style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">750</text></g><g transform="translate(242.69796553341294,6.0)"><text x="-8.34" y="8.555" style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">500</text></g><g transform="translate(363.54824413007776,6.0)"><text x="-8.34" y="8.555" style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">250</text></g><g transform="translate(484.39852272674256,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g><g transform="translate(242.69796553341294,22)"><text x="-56.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch-length units</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t11cba66bd9fb403798521ea48437d304"><clipPath id="t5b2f54fbfeba40cd889dc7ee4e3e04d8"><rect x="55.0" y="55.0" width="540.0" height="320.0"></rect></clipPath><g clip-path="url(#t5b2f54fbfeba40cd889dc7ee4e3e04d8)"><g class="toytree-mark-Toytree" id="t920ef9d613ba4b099aff0dd544c30315"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 481.9 329.8 L 481.9 352.8 L 554.4 352.8" id="11,0" style=""></path><path d="M 494.5 306.9 L 494.5 322.2 L 554.4 322.2" id="10,1" style=""></path><path d="M 494.5 306.9 L 494.5 291.6 L 554.4 291.6" id="10,2" style=""></path><path d="M 206.3 295.4 L 206.3 260.9 L 554.4 260.9" id="12,3" style=""></path><path d="M 461.5 215.0 L 461.5 230.3 L 554.4 230.3" id="13,4" style=""></path><path d="M 461.5 215.0 L 461.5 199.7 L 554.4 199.7" id="13,5" style=""></path><path d="M 281.5 142.3 L 281.5 169.1 L 554.4 169.1" id="16,6" style=""></path><path d="M 497.4 115.5 L 497.4 138.4 L 554.4 138.4" id="15,7" style=""></path><path d="M 537.7 92.5 L 537.7 107.8 L 554.4 107.8" id="14,8" style=""></path><path d="M 537.7 92.5 L 537.7 77.2 L 554.4 77.2" id="14,9" style=""></path><path d="M 481.9 329.8 L 481.9 306.9 L 494.5 306.9" id="11,10" style=""></path><path d="M 206.3 295.4 L 206.3 329.8 L 481.9 329.8" id="12,11" style=""></path><path d="M 71.0 237.0 L 71.0 295.4 L 206.3 295.4" id="18,12" style=""></path><path d="M 130.8 178.6 L 130.8 215.0 L 461.5 215.0" id="17,13" style=""></path><path d="M 497.4 115.5 L 497.4 92.5 L 537.7 92.5" id="15,14" style=""></path><path d="M 281.5 142.3 L 281.5 115.5 L 497.4 115.5" id="16,15" style=""></path><path d="M 130.8 178.6 L 130.8 142.3 L 281.5 142.3" id="17,16" style=""></path><path d="M 71.0 237.0 L 71.0 178.6 L 130.8 178.6" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(554.399,352.817)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(554.399,322.191)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(554.399,291.565)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(554.399,260.939)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(554.399,230.313)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(554.399,199.687)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(554.399,169.061)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(554.399,138.435)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(554.399,107.809)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(554.399,77.1831)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t34f660c680984436a53932ce557ae1b3";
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
        })(modules["toyplot.coordinates.Axis"],"tff29051a207c4b98a638484521f10b00",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 52.961146574394334, "min": -1002.0633141099578}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 510.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Orientation and the meaning of the scale

Linear layouts choose the ruler axis automatically. Circular and fan layouts show an outward-distance ruler on a selected half of the drawing, rather than an age axis running from every tip to the root.

If branch lengths are disabled in the drawing, the ruler describes the displayed topology-based depth. It should not be labeled as evolutionary time or sequence divergence.


```python
c, a, m = tree.draw(layout="d", width=650, height=450, scale_bar=False)
tree.annotate.add_axes_scale_bar_to_tree(
    a, label="Branch-length units", padding=20, expand_margin=20,
);
```


<div class="toyplot" id="t5af54c98e2a24bf4996b510a52f1f04c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="450.0px" viewBox="0 0 650.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t386b7af0fa544d28a5a22af21953a227"><g class="toyplot-coordinates-Cartesian" id="tbeee0a514cde42ccb7a13759d3580da3"><clipPath id="t445244f046ca4c599cfb6a9204577b36"><rect x="49.994421877774116" y="70.0" width="510.0" height="310.0"></rect></clipPath><g clip-path="url(#t445244f046ca4c599cfb6a9204577b36)"></g><g class="toyplot-coordinates-Axis" id="t09bcf43209204bfbabe45b3a64678a7d" transform="translate(49.994421877774116,380.0)rotate(-90.0)"><line x1="25.494275911503767" y1="0" x2="309.0067681193898" y2="0" style=""></line><g><line x1="25.494275911503767" y1="0" x2="25.494275911503767" y2="5.0" style=""></line><line x1="167.2505220154468" y1="0" x2="167.2505220154468" y2="5.0" style=""></line><line x1="309.0067681193898" y1="0" x2="309.0067681193898" y2="5.0" style=""></line></g><g><g transform="translate(25.494275911503767,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(167.2505220154468,-6.0)"><text x="-8.34" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">500</text></g><g transform="translate(309.0067681193898,-6.0)"><text x="-11.12" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1000</text></g></g><g transform="translate(167.2505220154468,-22)"><text x="-56.669999999999995" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch-length units</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="tccd2edbd2e0c43ba91979eae3229a42d"><clipPath id="tf1684ffc45db4708b8aa821b8802e1ad"><rect x="55.0" y="55.0" width="540.0" height="340.0"></rect></clipPath><g clip-path="url(#tf1684ffc45db4708b8aa821b8802e1ad)"><g class="toytree-mark-Toytree" id="t0c55b23f2ed74229aa3f2887961cea97"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 118.5 312.0 L 77.2 312.0 L 77.2 354.5" id="11,0" style=""></path><path d="M 159.8 319.4 L 132.3 319.4 L 132.3 354.5" id="10,1" style=""></path><path d="M 159.8 319.4 L 187.3 319.4 L 187.3 354.5" id="10,2" style=""></path><path d="M 180.4 150.3 L 242.4 150.3 L 242.4 354.5" id="12,3" style=""></path><path d="M 325.0 300.0 L 297.5 300.0 L 297.5 354.5" id="13,4" style=""></path><path d="M 325.0 300.0 L 352.5 300.0 L 352.5 354.5" id="13,5" style=""></path><path d="M 455.8 194.5 L 407.6 194.5 L 407.6 354.5" id="16,6" style=""></path><path d="M 504.0 321.1 L 462.7 321.1 L 462.7 354.5" id="15,7" style=""></path><path d="M 545.3 344.7 L 517.7 344.7 L 517.7 354.5" id="14,8" style=""></path><path d="M 545.3 344.7 L 572.8 344.7 L 572.8 354.5" id="14,9" style=""></path><path d="M 118.5 312.0 L 159.8 312.0 L 159.8 319.4" id="11,10" style=""></path><path d="M 180.4 150.3 L 118.5 150.3 L 118.5 312.0" id="12,11" style=""></path><path d="M 285.4 71.0 L 180.4 71.0 L 180.4 150.3" id="18,12" style=""></path><path d="M 390.4 106.1 L 325.0 106.1 L 325.0 300.0" id="17,13" style=""></path><path d="M 504.0 321.1 L 545.3 321.1 L 545.3 344.7" id="15,14" style=""></path><path d="M 455.8 194.5 L 504.0 194.5 L 504.0 321.1" id="16,15" style=""></path><path d="M 390.4 106.1 L 455.8 106.1 L 455.8 194.5" id="17,16" style=""></path><path d="M 285.4 71.0 L 390.4 71.0 L 390.4 106.1" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(77.1944,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(132.262,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(187.33,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(242.398,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(297.466,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(352.534,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(407.602,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(462.67,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(517.738,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(572.806,354.506)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t386b7af0fa544d28a5a22af21953a227";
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
        })(modules["toyplot.coordinates.Axis"],"t09bcf43209204bfbabe45b3a64678a7d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1003.5033090530695, "min": -89.92293677419352}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 310.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Target a particular drawing

When the same tree has several drawings on one axes, the tree method targets its latest drawing. To identify a particular drawing explicitly, pass the tree mark returned by `draw` to `add_axes_scale_bar_to_mark`.

Both methods return the original host axes. The ruler uses companion axes internally, leaving the tree and its annotations on their original axes.
