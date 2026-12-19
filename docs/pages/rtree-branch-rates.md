<div class="nb-md-page-hook" aria-hidden="true"></div>

# Branch rates

A time tree records how long lineages existed. Molecular branch lengths also depend on how quickly they evolved. `simulate_branch_rates` converts branch durations to evolutionary distances, letting you explore how a strict or relaxed molecular clock changes a tree's appearance and the assumptions of analyses that use its lengths.

The method returns a new tree with the same topology and labels. Each branch's new distance is its original duration multiplied by its simulated rate. The input tree is preserved, and the output stores both the durations and rates for inspection and plotting.

This tutorial uses one time tree for three clock models. It does not simulate sequence alignments: the resulting lengths are **expected** substitutions per site.

## A time tree

First generate a modest species tree. We interpret the supplied crown age as four million years and all its branch lengths as durations in Myr. A [coalescent genealogy](rtree-coalescent.md) could also be used, with rates expressed per generation instead.


```python
import toytree
```


```python
# Create the time tree that all three rate models will use.
timetree = toytree.rtree.birth_death_conditioned_tree(
    ntips=10, birth_rate=0.8, death_rate=0.2,
    crown_age=4, seed=123,
)
timetree.draw(scale_bar=True);
```


<div class="toyplot" id="t0218f6931672436abafbc18bdcf722c7" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2257f81971b942628b93d79cc67b5979"><g class="toyplot-coordinates-Cartesian" id="tb859c82ffc1a4d73a318766b48dd99fb"><clipPath id="tfa4c008a46404e6bbd3ab937f40d2c22"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tfa4c008a46404e6bbd3ab937f40d2c22)"></g><g class="toyplot-coordinates-Axis" id="tdc7342adf9d34b2aa24f687087e3b25f" transform="translate(50.0,240.04476420858973)"><line x1="0.9845545534228147" y1="0" x2="174.72845372274378" y2="0" style=""></line><g><line x1="0.9845545534228147" y1="0" x2="0.9845545534228147" y2="-5.0" style=""></line><line x1="44.42052934575306" y1="0" x2="44.42052934575306" y2="-5.0" style=""></line><line x1="87.8565041380833" y1="0" x2="87.8565041380833" y2="-5.0" style=""></line><line x1="131.29247893041352" y1="0" x2="131.29247893041352" y2="-5.0" style=""></line><line x1="174.72845372274378" y1="0" x2="174.72845372274378" y2="-5.0" style=""></line></g><g><g transform="translate(0.9845545534228147,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(44.42052934575306,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(87.8565041380833,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(131.29247893041352,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(174.72845372274378,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf051c11a5b83469a9e797552ac0553fc"><clipPath id="t8c82c3ce21f04e3d809c8c71d3195c74"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t8c82c3ce21f04e3d809c8c71d3195c74)"><g class="toytree-mark-Toytree" id="tf5a888088aef469b88359a31d86a05f4"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 211.9 204.5 L 211.9 217.8 L 224.7 217.8" id="11,0" style=""></path><path d="M 214.3 191.1 L 214.3 200.0 L 224.7 200.0" id="10,1" style=""></path><path d="M 214.3 191.1 L 214.3 182.1 L 224.7 182.1" id="10,2" style=""></path><path d="M 137.9 184.4 L 137.9 164.3 L 224.7 164.3" id="12,3" style=""></path><path d="M 208.0 137.5 L 208.0 146.4 L 224.7 146.4" id="13,4" style=""></path><path d="M 208.0 137.5 L 208.0 128.6 L 224.7 128.6" id="13,5" style=""></path><path d="M 164.3 95.1 L 164.3 110.7 L 224.7 110.7" id="16,6" style=""></path><path d="M 214.8 79.5 L 214.8 92.9 L 224.7 92.9" id="15,7" style=""></path><path d="M 221.9 66.1 L 221.9 75.0 L 224.7 75.0" id="14,8" style=""></path><path d="M 221.9 66.1 L 221.9 57.2 L 224.7 57.2" id="14,9" style=""></path><path d="M 211.9 204.5 L 211.9 191.1 L 214.3 191.1" id="11,10" style=""></path><path d="M 137.9 184.4 L 137.9 204.5 L 211.9 204.5" id="12,11" style=""></path><path d="M 51.0 150.3 L 51.0 184.4 L 137.9 184.4" id="18,12" style=""></path><path d="M 100.4 116.3 L 100.4 137.5 L 208.0 137.5" id="17,13" style=""></path><path d="M 214.8 79.5 L 214.8 66.1 L 221.9 66.1" id="15,14" style=""></path><path d="M 164.3 95.1 L 164.3 79.5 L 214.8 79.5" id="16,15" style=""></path><path d="M 100.4 116.3 L 100.4 95.1 L 164.3 95.1" id="17,16" style=""></path><path d="M 51.0 150.3 L 51.0 116.3 L 100.4 116.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,199.99)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,182.136)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.728,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.728,146.427)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.728,128.573)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,92.864)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.728,75.0096)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t2257f81971b942628b93d79cc67b5979";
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
        })(modules["toyplot.coordinates.Axis"],"tdc7342adf9d34b2aa24f687087e3b25f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5818114224000006, "min": -4.0226668000000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Every tip is four million years from the root. Below, rates are in expected substitutions per site per Myr, so multiplying duration by rate produces branch lengths in expected substitutions per site. Keep these units consistent when using a different time tree.

## Strict clock

A strict clock assigns the same rate to every branch. It is useful as a baseline for asking what changes when rates vary. Set `model="strict"` and supply `mean_rate`; omit `sigma`, which this model does not accept.


```python
# Apply one evolutionary rate to every branch.
strict = toytree.rtree.simulate_branch_rates(
    timetree, model="strict", mean_rate=0.01,
)
strict.draw(scale_bar=True);
```


<div class="toyplot" id="t0be955b7e2634e15ac64e27bbe9e26d3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t669eaf4b9adb4cb3a0d4f18075da2a9a"><g class="toyplot-coordinates-Cartesian" id="t207b05a8baec49d68591effe1d25e13f"><clipPath id="t106cacc6d78d45f9b1aad6ebb7cfee8d"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t106cacc6d78d45f9b1aad6ebb7cfee8d)"></g><g class="toyplot-coordinates-Axis" id="tcd75e87ad3b84192a195ec5dae81e550" transform="translate(50.0,240.04476420858973)"><line x1="0.9845545534228182" y1="0" x2="174.7284537227438" y2="0" style=""></line><g><line x1="0.9845545534228484" y1="0" x2="0.9845545534228484" y2="-5.0" style=""></line><line x1="44.420529345753096" y1="0" x2="44.420529345753096" y2="-5.0" style=""></line><line x1="87.85650413808332" y1="0" x2="87.85650413808332" y2="-5.0" style=""></line><line x1="131.29247893041355" y1="0" x2="131.29247893041355" y2="-5.0" style=""></line><line x1="174.7284537227438" y1="0" x2="174.7284537227438" y2="-5.0" style=""></line></g><g><g transform="translate(0.9845545534228484,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.04</text></g><g transform="translate(44.420529345753096,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.03</text></g><g transform="translate(87.85650413808332,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.02</text></g><g transform="translate(131.29247893041355,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.01</text></g><g transform="translate(174.7284537227438,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t13a8a09a8a6d4508b35202ed634396c8"><clipPath id="t1a44e9a4e3b64bfe86d5e9394fb8ea29"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t1a44e9a4e3b64bfe86d5e9394fb8ea29)"><g class="toytree-mark-Toytree" id="tf3e33014230b46eebf9b6457ad0c77d5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 211.9 204.5 L 211.9 217.8 L 224.7 217.8" id="11,0" style=""></path><path d="M 214.3 191.1 L 214.3 200.0 L 224.7 200.0" id="10,1" style=""></path><path d="M 214.3 191.1 L 214.3 182.1 L 224.7 182.1" id="10,2" style=""></path><path d="M 137.9 184.4 L 137.9 164.3 L 224.7 164.3" id="12,3" style=""></path><path d="M 208.0 137.5 L 208.0 146.4 L 224.7 146.4" id="13,4" style=""></path><path d="M 208.0 137.5 L 208.0 128.6 L 224.7 128.6" id="13,5" style=""></path><path d="M 164.3 95.1 L 164.3 110.7 L 224.7 110.7" id="16,6" style=""></path><path d="M 214.8 79.5 L 214.8 92.9 L 224.7 92.9" id="15,7" style=""></path><path d="M 221.9 66.1 L 221.9 75.0 L 224.7 75.0" id="14,8" style=""></path><path d="M 221.9 66.1 L 221.9 57.2 L 224.7 57.2" id="14,9" style=""></path><path d="M 211.9 204.5 L 211.9 191.1 L 214.3 191.1" id="11,10" style=""></path><path d="M 137.9 184.4 L 137.9 204.5 L 211.9 204.5" id="12,11" style=""></path><path d="M 51.0 150.3 L 51.0 184.4 L 137.9 184.4" id="18,12" style=""></path><path d="M 100.4 116.3 L 100.4 137.5 L 208.0 137.5" id="17,13" style=""></path><path d="M 214.8 79.5 L 214.8 66.1 L 221.9 66.1" id="15,14" style=""></path><path d="M 164.3 95.1 L 164.3 79.5 L 214.8 79.5" id="16,15" style=""></path><path d="M 100.4 116.3 L 100.4 95.1 L 164.3 95.1" id="17,16" style=""></path><path d="M 51.0 150.3 L 51.0 116.3 L 100.4 116.3" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,199.99)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,182.136)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.728,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.728,146.427)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.728,128.573)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,92.864)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(224.728,75.0096)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t669eaf4b9adb4cb3a0d4f18075da2a9a";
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
        })(modules["toyplot.coordinates.Axis"],"tcd75e87ad3b84192a195ec5dae81e550",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.005818114223999997, "min": -0.040226668000000014}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The relationships and relative branch lengths are unchanged. The root-to-tip distance is now `4 * 0.01 = 0.04` expected substitutions per site. All tips remain equally distant from the root.

## Independent rates

An uncorrelated lognormal clock gives each branch an independent positive rate. Use it to explore rate variation without assuming that parent and descendant branches have similar rates. This type of relaxed clock is discussed by [Drummond et al. (2006)](#references).

Set `model="uncorrelated_lognormal"`. `mean_rate` is the arithmetic mean of the rate distribution, rather than the mean of log rates or the exact average of every finite simulation. `sigma` is the dimensionless standard deviation of log rates; larger values create greater rate variation.


```python
# Draw an independent rate for each branch.
independent = toytree.rtree.simulate_branch_rates(
    timetree, model="uncorrelated_lognormal",
    mean_rate=0.01, sigma=0.5, seed=456,
)
```

These rates retain the same expected scale as the strict clock, but individual branches can be faster or slower. The shared comparison below will show how this changes the root-to-tip distances.

## Inherited rates

An autocorrelated clock allows descendant lineages to inherit their ancestor's rate, then change through time. Use it when exploring persistent differences in evolutionary rate among related lineages.

Set `model="autocorrelated_lognormal"`. `mean_rate` sets the starting rate at the root (or the origin when an explicit stem is present). Endpoint log rates evolve with a drift that preserves their conditional arithmetic mean. Here `sigma` measures log-rate change per square-root time unit, so longer branches allow more change. Its numerical value is not directly comparable with the independent model's `sigma`.


```python
# Let rates change along branches while inheriting ancestral rates.
inherited = toytree.rtree.simulate_branch_rates(
    timetree, model="autocorrelated_lognormal",
    mean_rate=0.01, sigma=0.3, seed=789,
)
```

The simulator stores start and end rates for each branch and calculates an effective branch rate from their logarithmic mean. This corresponds to averaging rates under a linear interpolation of log rate between the endpoints; the simulator does not sample an entire continuous rate trajectory. Thus the displayed edge rate summarizes its two simulated endpoints.

## Compare the clocks

The following plots use the same topology, the same distance scale, and one common color scale for branch rates. The color therefore tells you the rate independently of branch length: a long branch may reflect a long duration, a high rate, or both.


```python
# Find one numerical color range spanning all three simulations.
all_rates = [
    n.rate
    for tree in (strict, independent, inherited)
    for n in tree
    if not n.is_root()
]
rate_min, rate_max = min(all_rates), max(all_rates)

# Each panel uses the same color mapping and substitution-distance scale.
trees = toytree.mtree([strict, independent, inherited])
canvas, axes, marks = trees.draw(
    shape=(3, 1), layout="r", shared_axes=True, tip_labels=False,
    width=560, height=850, scale_bar=True,
    label=["Strict clock", "Independent rates", "Inherited rates"],
    edge_colors={
        "feature": "rate", "cmap": "Spectral",
        "domain_min": rate_min, "domain_max": rate_max,
    },
    edge_widths=3,
)

# Add a matching rate key below the final tree.
trees[2].annotate.add_color_scale(
    axes[2], domain_min=rate_min, domain_max=rate_max,
    colormap="Spectral", side="bottom", length=180, gap=45,
    ticks=[0.005, 0.01, 0.02], label="Rate (subs/site/Myr)",
);
```


<div class="toyplot" id="t99b6c6e4b2a744dd8dbdfa4226cadb18" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="850.0px" viewBox="0 0 560.0 850.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t5576d9d1921840458bdee1d2b5db27bb"><defs><linearGradient x1="0%" y1="0%" x2="100%" y2="0%" id="t9d5e95a120db4778ac6d66a8fb7fc98e-gradient-0"><stop offset="0.0%" stop-color="rgb(36.9%,31.0%,63.5%)" stop-opacity="1.0"></stop><stop offset="0.39215686274509803%" stop-color="rgb(36.2%,31.9%,63.9%)" stop-opacity="1.0"></stop><stop offset="0.7843137254901961%" stop-color="rgb(35.5%,32.7%,64.4%)" stop-opacity="1.0"></stop><stop offset="1.1764705882352942%" stop-color="rgb(34.8%,33.6%,64.8%)" stop-opacity="1.0"></stop><stop offset="1.5686274509803921%" stop-color="rgb(34.2%,34.5%,65.2%)" stop-opacity="1.0"></stop><stop offset="1.9607843137254901%" stop-color="rgb(33.5%,35.4%,65.6%)" stop-opacity="1.0"></stop><stop offset="2.3529411764705883%" stop-color="rgb(32.8%,36.2%,66.0%)" stop-opacity="1.0"></stop><stop offset="2.7450980392156863%" stop-color="rgb(32.1%,37.1%,66.4%)" stop-opacity="1.0"></stop><stop offset="3.1372549019607843%" stop-color="rgb(31.4%,38.0%,66.9%)" stop-opacity="1.0"></stop><stop offset="3.5294117647058822%" stop-color="rgb(30.8%,38.9%,67.3%)" stop-opacity="1.0"></stop><stop offset="3.9215686274509802%" stop-color="rgb(30.1%,39.7%,67.7%)" stop-opacity="1.0"></stop><stop offset="4.313725490196078%" stop-color="rgb(29.4%,40.6%,68.1%)" stop-opacity="1.0"></stop><stop offset="4.705882352941177%" stop-color="rgb(28.7%,41.5%,68.5%)" stop-opacity="1.0"></stop><stop offset="5.098039215686274%" stop-color="rgb(28.1%,42.4%,68.9%)" stop-opacity="1.0"></stop><stop offset="5.490196078431373%" stop-color="rgb(27.4%,43.3%,69.3%)" stop-opacity="1.0"></stop><stop offset="5.88235294117647%" stop-color="rgb(26.7%,44.1%,69.8%)" stop-opacity="1.0"></stop><stop offset="6.2745098039215685%" stop-color="rgb(26.0%,45.0%,70.2%)" stop-opacity="1.0"></stop><stop offset="6.666666666666667%" stop-color="rgb(25.4%,45.9%,70.6%)" stop-opacity="1.0"></stop><stop offset="7.0588235294117645%" stop-color="rgb(24.7%,46.8%,71.0%)" stop-opacity="1.0"></stop><stop offset="7.450980392156863%" stop-color="rgb(24.0%,47.6%,71.4%)" stop-opacity="1.0"></stop><stop offset="7.8431372549019605%" stop-color="rgb(23.3%,48.5%,71.8%)" stop-opacity="1.0"></stop><stop offset="8.235294117647058%" stop-color="rgb(22.7%,49.4%,72.2%)" stop-opacity="1.0"></stop><stop offset="8.627450980392156%" stop-color="rgb(22.0%,50.3%,72.7%)" stop-opacity="1.0"></stop><stop offset="9.019607843137255%" stop-color="rgb(21.3%,51.1%,73.1%)" stop-opacity="1.0"></stop><stop offset="9.411764705882353%" stop-color="rgb(20.6%,52.0%,73.5%)" stop-opacity="1.0"></stop><stop offset="9.803921568627452%" stop-color="rgb(19.9%,52.9%,73.9%)" stop-opacity="1.0"></stop><stop offset="10.196078431372548%" stop-color="rgb(20.0%,53.8%,73.9%)" stop-opacity="1.0"></stop><stop offset="10.588235294117647%" stop-color="rgb(20.8%,54.7%,73.6%)" stop-opacity="1.0"></stop><stop offset="10.980392156862745%" stop-color="rgb(21.6%,55.6%,73.2%)" stop-opacity="1.0"></stop><stop offset="11.372549019607844%" stop-color="rgb(22.4%,56.5%,72.8%)" stop-opacity="1.0"></stop><stop offset="11.76470588235294%" stop-color="rgb(23.2%,57.3%,72.5%)" stop-opacity="1.0"></stop><stop offset="12.156862745098039%" stop-color="rgb(24.0%,58.2%,72.1%)" stop-opacity="1.0"></stop><stop offset="12.549019607843137%" stop-color="rgb(24.8%,59.1%,71.7%)" stop-opacity="1.0"></stop><stop offset="12.941176470588236%" stop-color="rgb(25.6%,60.0%,71.3%)" stop-opacity="1.0"></stop><stop offset="13.333333333333334%" stop-color="rgb(26.4%,60.9%,71.0%)" stop-opacity="1.0"></stop><stop offset="13.72549019607843%" stop-color="rgb(27.2%,61.8%,70.6%)" stop-opacity="1.0"></stop><stop offset="14.117647058823529%" stop-color="rgb(28.0%,62.7%,70.2%)" stop-opacity="1.0"></stop><stop offset="14.509803921568627%" stop-color="rgb(28.8%,63.6%,69.9%)" stop-opacity="1.0"></stop><stop offset="14.901960784313726%" stop-color="rgb(29.6%,64.5%,69.5%)" stop-opacity="1.0"></stop><stop offset="15.294117647058822%" stop-color="rgb(30.4%,65.4%,69.1%)" stop-opacity="1.0"></stop><stop offset="15.686274509803921%" stop-color="rgb(31.2%,66.3%,68.8%)" stop-opacity="1.0"></stop><stop offset="16.07843137254902%" stop-color="rgb(32.0%,67.2%,68.4%)" stop-opacity="1.0"></stop><stop offset="16.470588235294116%" stop-color="rgb(32.8%,68.1%,68.0%)" stop-opacity="1.0"></stop><stop offset="16.862745098039216%" stop-color="rgb(33.6%,68.9%,67.7%)" stop-opacity="1.0"></stop><stop offset="17.254901960784313%" stop-color="rgb(34.4%,69.8%,67.3%)" stop-opacity="1.0"></stop><stop offset="17.647058823529413%" stop-color="rgb(35.2%,70.7%,66.9%)" stop-opacity="1.0"></stop><stop offset="18.03921568627451%" stop-color="rgb(36.0%,71.6%,66.6%)" stop-opacity="1.0"></stop><stop offset="18.431372549019606%" stop-color="rgb(36.8%,72.5%,66.2%)" stop-opacity="1.0"></stop><stop offset="18.823529411764707%" stop-color="rgb(37.6%,73.4%,65.8%)" stop-opacity="1.0"></stop><stop offset="19.215686274509803%" stop-color="rgb(38.4%,74.3%,65.4%)" stop-opacity="1.0"></stop><stop offset="19.607843137254903%" stop-color="rgb(39.2%,75.2%,65.1%)" stop-opacity="1.0"></stop><stop offset="20.0%" stop-color="rgb(40.0%,76.1%,64.7%)" stop-opacity="1.0"></stop><stop offset="20.392156862745097%" stop-color="rgb(41.1%,76.5%,64.7%)" stop-opacity="1.0"></stop><stop offset="20.784313725490197%" stop-color="rgb(42.1%,76.9%,64.7%)" stop-opacity="1.0"></stop><stop offset="21.176470588235293%" stop-color="rgb(43.2%,77.3%,64.7%)" stop-opacity="1.0"></stop><stop offset="21.56862745098039%" stop-color="rgb(44.2%,77.7%,64.6%)" stop-opacity="1.0"></stop><stop offset="21.96078431372549%" stop-color="rgb(45.3%,78.2%,64.6%)" stop-opacity="1.0"></stop><stop offset="22.352941176470587%" stop-color="rgb(46.4%,78.6%,64.6%)" stop-opacity="1.0"></stop><stop offset="22.745098039215687%" stop-color="rgb(47.4%,79.0%,64.6%)" stop-opacity="1.0"></stop><stop offset="23.137254901960784%" stop-color="rgb(48.5%,79.4%,64.6%)" stop-opacity="1.0"></stop><stop offset="23.52941176470588%" stop-color="rgb(49.6%,79.8%,64.6%)" stop-opacity="1.0"></stop><stop offset="23.92156862745098%" stop-color="rgb(50.6%,80.2%,64.6%)" stop-opacity="1.0"></stop><stop offset="24.313725490196077%" stop-color="rgb(51.7%,80.6%,64.5%)" stop-opacity="1.0"></stop><stop offset="24.705882352941178%" stop-color="rgb(52.7%,81.1%,64.5%)" stop-opacity="1.0"></stop><stop offset="25.098039215686274%" stop-color="rgb(53.8%,81.5%,64.5%)" stop-opacity="1.0"></stop><stop offset="25.49019607843137%" stop-color="rgb(54.9%,81.9%,64.5%)" stop-opacity="1.0"></stop><stop offset="25.88235294117647%" stop-color="rgb(55.9%,82.3%,64.5%)" stop-opacity="1.0"></stop><stop offset="26.274509803921568%" stop-color="rgb(57.0%,82.7%,64.5%)" stop-opacity="1.0"></stop><stop offset="26.666666666666668%" stop-color="rgb(58.0%,83.1%,64.4%)" stop-opacity="1.0"></stop><stop offset="27.058823529411764%" stop-color="rgb(59.1%,83.6%,64.4%)" stop-opacity="1.0"></stop><stop offset="27.45098039215686%" stop-color="rgb(60.2%,84.0%,64.4%)" stop-opacity="1.0"></stop><stop offset="27.84313725490196%" stop-color="rgb(61.2%,84.4%,64.4%)" stop-opacity="1.0"></stop><stop offset="28.235294117647058%" stop-color="rgb(62.3%,84.8%,64.4%)" stop-opacity="1.0"></stop><stop offset="28.627450980392158%" stop-color="rgb(63.3%,85.2%,64.4%)" stop-opacity="1.0"></stop><stop offset="29.019607843137255%" stop-color="rgb(64.4%,85.6%,64.4%)" stop-opacity="1.0"></stop><stop offset="29.41176470588235%" stop-color="rgb(65.5%,86.0%,64.3%)" stop-opacity="1.0"></stop><stop offset="29.80392156862745%" stop-color="rgb(66.5%,86.5%,64.3%)" stop-opacity="1.0"></stop><stop offset="30.19607843137255%" stop-color="rgb(67.5%,86.9%,64.2%)" stop-opacity="1.0"></stop><stop offset="30.588235294117645%" stop-color="rgb(68.4%,87.2%,64.0%)" stop-opacity="1.0"></stop><stop offset="30.980392156862745%" stop-color="rgb(69.3%,87.6%,63.9%)" stop-opacity="1.0"></stop><stop offset="31.372549019607842%" stop-color="rgb(70.2%,88.0%,63.7%)" stop-opacity="1.0"></stop><stop offset="31.764705882352942%" stop-color="rgb(71.1%,88.3%,63.5%)" stop-opacity="1.0"></stop><stop offset="32.15686274509804%" stop-color="rgb(72.0%,88.7%,63.3%)" stop-opacity="1.0"></stop><stop offset="32.549019607843135%" stop-color="rgb(73.0%,89.1%,63.1%)" stop-opacity="1.0"></stop><stop offset="32.94117647058823%" stop-color="rgb(73.9%,89.4%,62.9%)" stop-opacity="1.0"></stop><stop offset="33.333333333333336%" stop-color="rgb(74.8%,89.8%,62.7%)" stop-opacity="1.0"></stop><stop offset="33.72549019607843%" stop-color="rgb(75.7%,90.2%,62.6%)" stop-opacity="1.0"></stop><stop offset="34.11764705882353%" stop-color="rgb(76.6%,90.5%,62.4%)" stop-opacity="1.0"></stop><stop offset="34.509803921568626%" stop-color="rgb(77.5%,90.9%,62.2%)" stop-opacity="1.0"></stop><stop offset="34.90196078431372%" stop-color="rgb(78.4%,91.3%,62.0%)" stop-opacity="1.0"></stop><stop offset="35.294117647058826%" stop-color="rgb(79.3%,91.6%,61.8%)" stop-opacity="1.0"></stop><stop offset="35.68627450980392%" stop-color="rgb(80.2%,92.0%,61.6%)" stop-opacity="1.0"></stop><stop offset="36.07843137254902%" stop-color="rgb(81.1%,92.4%,61.5%)" stop-opacity="1.0"></stop><stop offset="36.470588235294116%" stop-color="rgb(82.0%,92.8%,61.3%)" stop-opacity="1.0"></stop><stop offset="36.86274509803921%" stop-color="rgb(82.9%,93.1%,61.1%)" stop-opacity="1.0"></stop><stop offset="37.254901960784316%" stop-color="rgb(83.8%,93.5%,60.9%)" stop-opacity="1.0"></stop><stop offset="37.64705882352941%" stop-color="rgb(84.8%,93.9%,60.7%)" stop-opacity="1.0"></stop><stop offset="38.03921568627451%" stop-color="rgb(85.7%,94.2%,60.5%)" stop-opacity="1.0"></stop><stop offset="38.431372549019606%" stop-color="rgb(86.6%,94.6%,60.3%)" stop-opacity="1.0"></stop><stop offset="38.8235294117647%" stop-color="rgb(87.5%,95.0%,60.2%)" stop-opacity="1.0"></stop><stop offset="39.21568627450981%" stop-color="rgb(88.4%,95.3%,60.0%)" stop-opacity="1.0"></stop><stop offset="39.6078431372549%" stop-color="rgb(89.3%,95.7%,59.8%)" stop-opacity="1.0"></stop><stop offset="40.0%" stop-color="rgb(90.2%,96.1%,59.6%)" stop-opacity="1.0"></stop><stop offset="40.3921568627451%" stop-color="rgb(90.6%,96.2%,60.2%)" stop-opacity="1.0"></stop><stop offset="40.78431372549019%" stop-color="rgb(91.0%,96.4%,60.8%)" stop-opacity="1.0"></stop><stop offset="41.1764705882353%" stop-color="rgb(91.3%,96.5%,61.4%)" stop-opacity="1.0"></stop><stop offset="41.568627450980394%" stop-color="rgb(91.7%,96.7%,62.0%)" stop-opacity="1.0"></stop><stop offset="41.96078431372549%" stop-color="rgb(92.1%,96.8%,62.6%)" stop-opacity="1.0"></stop><stop offset="42.35294117647059%" stop-color="rgb(92.5%,97.0%,63.2%)" stop-opacity="1.0"></stop><stop offset="42.745098039215684%" stop-color="rgb(92.9%,97.2%,63.8%)" stop-opacity="1.0"></stop><stop offset="43.13725490196078%" stop-color="rgb(93.3%,97.3%,64.4%)" stop-opacity="1.0"></stop><stop offset="43.529411764705884%" stop-color="rgb(93.7%,97.5%,65.0%)" stop-opacity="1.0"></stop><stop offset="43.92156862745098%" stop-color="rgb(94.0%,97.6%,65.6%)" stop-opacity="1.0"></stop><stop offset="44.31372549019608%" stop-color="rgb(94.4%,97.8%,66.2%)" stop-opacity="1.0"></stop><stop offset="44.705882352941174%" stop-color="rgb(94.8%,97.9%,66.8%)" stop-opacity="1.0"></stop><stop offset="45.09803921568627%" stop-color="rgb(95.2%,98.1%,67.4%)" stop-opacity="1.0"></stop><stop offset="45.490196078431374%" stop-color="rgb(95.6%,98.2%,68.0%)" stop-opacity="1.0"></stop><stop offset="45.88235294117647%" stop-color="rgb(96.0%,98.4%,68.6%)" stop-opacity="1.0"></stop><stop offset="46.27450980392157%" stop-color="rgb(96.3%,98.5%,69.2%)" stop-opacity="1.0"></stop><stop offset="46.666666666666664%" stop-color="rgb(96.7%,98.7%,69.8%)" stop-opacity="1.0"></stop><stop offset="47.05882352941176%" stop-color="rgb(97.1%,98.8%,70.4%)" stop-opacity="1.0"></stop><stop offset="47.450980392156865%" stop-color="rgb(97.5%,99.0%,71.0%)" stop-opacity="1.0"></stop><stop offset="47.84313725490196%" stop-color="rgb(97.9%,99.2%,71.6%)" stop-opacity="1.0"></stop><stop offset="48.23529411764706%" stop-color="rgb(98.3%,99.3%,72.2%)" stop-opacity="1.0"></stop><stop offset="48.627450980392155%" stop-color="rgb(98.7%,99.5%,72.8%)" stop-opacity="1.0"></stop><stop offset="49.01960784313725%" stop-color="rgb(99.0%,99.6%,73.4%)" stop-opacity="1.0"></stop><stop offset="49.411764705882355%" stop-color="rgb(99.4%,99.8%,74.0%)" stop-opacity="1.0"></stop><stop offset="49.80392156862745%" stop-color="rgb(99.8%,99.9%,74.6%)" stop-opacity="1.0"></stop><stop offset="50.19607843137255%" stop-color="rgb(100.0%,99.8%,74.5%)" stop-opacity="1.0"></stop><stop offset="50.588235294117645%" stop-color="rgb(100.0%,99.3%,73.7%)" stop-opacity="1.0"></stop><stop offset="50.98039215686274%" stop-color="rgb(100.0%,98.8%,72.9%)" stop-opacity="1.0"></stop><stop offset="51.372549019607845%" stop-color="rgb(99.9%,98.3%,72.1%)" stop-opacity="1.0"></stop><stop offset="51.76470588235294%" stop-color="rgb(99.9%,97.9%,71.3%)" stop-opacity="1.0"></stop><stop offset="52.15686274509804%" stop-color="rgb(99.9%,97.4%,70.5%)" stop-opacity="1.0"></stop><stop offset="52.549019607843135%" stop-color="rgb(99.9%,96.9%,69.7%)" stop-opacity="1.0"></stop><stop offset="52.94117647058823%" stop-color="rgb(99.9%,96.4%,68.9%)" stop-opacity="1.0"></stop><stop offset="53.333333333333336%" stop-color="rgb(99.9%,95.9%,68.1%)" stop-opacity="1.0"></stop><stop offset="53.72549019607843%" stop-color="rgb(99.9%,95.5%,67.3%)" stop-opacity="1.0"></stop><stop offset="54.11764705882353%" stop-color="rgb(99.8%,95.0%,66.5%)" stop-opacity="1.0"></stop><stop offset="54.509803921568626%" stop-color="rgb(99.8%,94.5%,65.7%)" stop-opacity="1.0"></stop><stop offset="54.90196078431372%" stop-color="rgb(99.8%,94.0%,64.9%)" stop-opacity="1.0"></stop><stop offset="55.294117647058826%" stop-color="rgb(99.8%,93.6%,64.1%)" stop-opacity="1.0"></stop><stop offset="55.68627450980392%" stop-color="rgb(99.8%,93.1%,63.3%)" stop-opacity="1.0"></stop><stop offset="56.07843137254902%" stop-color="rgb(99.8%,92.6%,62.5%)" stop-opacity="1.0"></stop><stop offset="56.470588235294116%" stop-color="rgb(99.7%,92.1%,61.7%)" stop-opacity="1.0"></stop><stop offset="56.86274509803921%" stop-color="rgb(99.7%,91.7%,60.9%)" stop-opacity="1.0"></stop><stop offset="57.254901960784316%" stop-color="rgb(99.7%,91.2%,60.1%)" stop-opacity="1.0"></stop><stop offset="57.64705882352941%" stop-color="rgb(99.7%,90.7%,59.3%)" stop-opacity="1.0"></stop><stop offset="58.03921568627451%" stop-color="rgb(99.7%,90.2%,58.5%)" stop-opacity="1.0"></stop><stop offset="58.431372549019606%" stop-color="rgb(99.7%,89.8%,57.7%)" stop-opacity="1.0"></stop><stop offset="58.8235294117647%" stop-color="rgb(99.7%,89.3%,56.9%)" stop-opacity="1.0"></stop><stop offset="59.2156862745098%" stop-color="rgb(99.6%,88.8%,56.1%)" stop-opacity="1.0"></stop><stop offset="59.6078431372549%" stop-color="rgb(99.6%,88.3%,55.3%)" stop-opacity="1.0"></stop><stop offset="60.0%" stop-color="rgb(99.6%,87.8%,54.5%)" stop-opacity="1.0"></stop><stop offset="60.3921568627451%" stop-color="rgb(99.6%,87.1%,53.9%)" stop-opacity="1.0"></stop><stop offset="60.78431372549019%" stop-color="rgb(99.6%,86.3%,53.2%)" stop-opacity="1.0"></stop><stop offset="61.17647058823529%" stop-color="rgb(99.6%,85.5%,52.6%)" stop-opacity="1.0"></stop><stop offset="61.568627450980394%" stop-color="rgb(99.5%,84.8%,51.9%)" stop-opacity="1.0"></stop><stop offset="61.96078431372549%" stop-color="rgb(99.5%,84.0%,51.3%)" stop-opacity="1.0"></stop><stop offset="62.35294117647059%" stop-color="rgb(99.5%,83.2%,50.6%)" stop-opacity="1.0"></stop><stop offset="62.745098039215684%" stop-color="rgb(99.5%,82.5%,50.0%)" stop-opacity="1.0"></stop><stop offset="63.13725490196078%" stop-color="rgb(99.5%,81.7%,49.3%)" stop-opacity="1.0"></stop><stop offset="63.529411764705884%" stop-color="rgb(99.5%,80.9%,48.7%)" stop-opacity="1.0"></stop><stop offset="63.92156862745098%" stop-color="rgb(99.5%,80.2%,48.1%)" stop-opacity="1.0"></stop><stop offset="64.31372549019608%" stop-color="rgb(99.4%,79.4%,47.4%)" stop-opacity="1.0"></stop><stop offset="64.70588235294117%" stop-color="rgb(99.4%,78.6%,46.8%)" stop-opacity="1.0"></stop><stop offset="65.09803921568627%" stop-color="rgb(99.4%,77.8%,46.1%)" stop-opacity="1.0"></stop><stop offset="65.49019607843137%" stop-color="rgb(99.4%,77.1%,45.5%)" stop-opacity="1.0"></stop><stop offset="65.88235294117646%" stop-color="rgb(99.4%,76.3%,44.8%)" stop-opacity="1.0"></stop><stop offset="66.27450980392157%" stop-color="rgb(99.4%,75.5%,44.2%)" stop-opacity="1.0"></stop><stop offset="66.66666666666667%" stop-color="rgb(99.3%,74.8%,43.5%)" stop-opacity="1.0"></stop><stop offset="67.05882352941177%" stop-color="rgb(99.3%,74.0%,42.9%)" stop-opacity="1.0"></stop><stop offset="67.45098039215686%" stop-color="rgb(99.3%,73.2%,42.2%)" stop-opacity="1.0"></stop><stop offset="67.84313725490196%" stop-color="rgb(99.3%,72.5%,41.6%)" stop-opacity="1.0"></stop><stop offset="68.23529411764706%" stop-color="rgb(99.3%,71.7%,40.9%)" stop-opacity="1.0"></stop><stop offset="68.62745098039215%" stop-color="rgb(99.3%,70.9%,40.3%)" stop-opacity="1.0"></stop><stop offset="69.01960784313725%" stop-color="rgb(99.3%,70.2%,39.7%)" stop-opacity="1.0"></stop><stop offset="69.41176470588235%" stop-color="rgb(99.2%,69.4%,39.0%)" stop-opacity="1.0"></stop><stop offset="69.80392156862744%" stop-color="rgb(99.2%,68.6%,38.4%)" stop-opacity="1.0"></stop><stop offset="70.19607843137254%" stop-color="rgb(99.1%,67.7%,37.8%)" stop-opacity="1.0"></stop><stop offset="70.58823529411765%" stop-color="rgb(99.0%,66.7%,37.3%)" stop-opacity="1.0"></stop><stop offset="70.98039215686275%" stop-color="rgb(98.9%,65.7%,36.9%)" stop-opacity="1.0"></stop><stop offset="71.37254901960785%" stop-color="rgb(98.7%,64.7%,36.4%)" stop-opacity="1.0"></stop><stop offset="71.76470588235294%" stop-color="rgb(98.6%,63.7%,36.0%)" stop-opacity="1.0"></stop><stop offset="72.15686274509804%" stop-color="rgb(98.5%,62.7%,35.5%)" stop-opacity="1.0"></stop><stop offset="72.54901960784314%" stop-color="rgb(98.3%,61.7%,35.0%)" stop-opacity="1.0"></stop><stop offset="72.94117647058823%" stop-color="rgb(98.2%,60.7%,34.6%)" stop-opacity="1.0"></stop><stop offset="73.33333333333333%" stop-color="rgb(98.0%,59.7%,34.1%)" stop-opacity="1.0"></stop><stop offset="73.72549019607843%" stop-color="rgb(97.9%,58.7%,33.7%)" stop-opacity="1.0"></stop><stop offset="74.11764705882352%" stop-color="rgb(97.8%,57.7%,33.2%)" stop-opacity="1.0"></stop><stop offset="74.50980392156863%" stop-color="rgb(97.6%,56.7%,32.7%)" stop-opacity="1.0"></stop><stop offset="74.90196078431373%" stop-color="rgb(97.5%,55.7%,32.3%)" stop-opacity="1.0"></stop><stop offset="75.29411764705883%" stop-color="rgb(97.3%,54.7%,31.8%)" stop-opacity="1.0"></stop><stop offset="75.68627450980392%" stop-color="rgb(97.2%,53.7%,31.3%)" stop-opacity="1.0"></stop><stop offset="76.07843137254902%" stop-color="rgb(97.1%,52.7%,30.9%)" stop-opacity="1.0"></stop><stop offset="76.47058823529412%" stop-color="rgb(96.9%,51.7%,30.4%)" stop-opacity="1.0"></stop><stop offset="76.86274509803921%" stop-color="rgb(96.8%,50.7%,30.0%)" stop-opacity="1.0"></stop><stop offset="77.25490196078431%" stop-color="rgb(96.7%,49.7%,29.5%)" stop-opacity="1.0"></stop><stop offset="77.6470588235294%" stop-color="rgb(96.5%,48.7%,29.0%)" stop-opacity="1.0"></stop><stop offset="78.0392156862745%" stop-color="rgb(96.4%,47.7%,28.6%)" stop-opacity="1.0"></stop><stop offset="78.43137254901961%" stop-color="rgb(96.2%,46.7%,28.1%)" stop-opacity="1.0"></stop><stop offset="78.82352941176471%" stop-color="rgb(96.1%,45.7%,27.7%)" stop-opacity="1.0"></stop><stop offset="79.2156862745098%" stop-color="rgb(96.0%,44.7%,27.2%)" stop-opacity="1.0"></stop><stop offset="79.6078431372549%" stop-color="rgb(95.8%,43.7%,26.7%)" stop-opacity="1.0"></stop><stop offset="80.0%" stop-color="rgb(95.7%,42.7%,26.3%)" stop-opacity="1.0"></stop><stop offset="80.3921568627451%" stop-color="rgb(95.2%,42.0%,26.5%)" stop-opacity="1.0"></stop><stop offset="80.7843137254902%" stop-color="rgb(94.7%,41.3%,26.6%)" stop-opacity="1.0"></stop><stop offset="81.17647058823529%" stop-color="rgb(94.3%,40.6%,26.8%)" stop-opacity="1.0"></stop><stop offset="81.56862745098039%" stop-color="rgb(93.8%,39.9%,27.0%)" stop-opacity="1.0"></stop><stop offset="81.96078431372548%" stop-color="rgb(93.3%,39.1%,27.2%)" stop-opacity="1.0"></stop><stop offset="82.3529411764706%" stop-color="rgb(92.8%,38.4%,27.4%)" stop-opacity="1.0"></stop><stop offset="82.74509803921569%" stop-color="rgb(92.3%,37.7%,27.6%)" stop-opacity="1.0"></stop><stop offset="83.13725490196079%" stop-color="rgb(91.9%,37.0%,27.8%)" stop-opacity="1.0"></stop><stop offset="83.52941176470588%" stop-color="rgb(91.4%,36.2%,27.9%)" stop-opacity="1.0"></stop><stop offset="83.92156862745098%" stop-color="rgb(90.9%,35.5%,28.1%)" stop-opacity="1.0"></stop><stop offset="84.31372549019608%" stop-color="rgb(90.4%,34.8%,28.3%)" stop-opacity="1.0"></stop><stop offset="84.70588235294117%" stop-color="rgb(90.0%,34.1%,28.5%)" stop-opacity="1.0"></stop><stop offset="85.09803921568627%" stop-color="rgb(89.5%,33.3%,28.7%)" stop-opacity="1.0"></stop><stop offset="85.49019607843137%" stop-color="rgb(89.0%,32.6%,28.9%)" stop-opacity="1.0"></stop><stop offset="85.88235294117646%" stop-color="rgb(88.5%,31.9%,29.0%)" stop-opacity="1.0"></stop><stop offset="86.27450980392156%" stop-color="rgb(88.1%,31.2%,29.2%)" stop-opacity="1.0"></stop><stop offset="86.66666666666667%" stop-color="rgb(87.6%,30.5%,29.4%)" stop-opacity="1.0"></stop><stop offset="87.05882352941177%" stop-color="rgb(87.1%,29.7%,29.6%)" stop-opacity="1.0"></stop><stop offset="87.45098039215686%" stop-color="rgb(86.6%,29.0%,29.8%)" stop-opacity="1.0"></stop><stop offset="87.84313725490196%" stop-color="rgb(86.2%,28.3%,30.0%)" stop-opacity="1.0"></stop><stop offset="88.23529411764706%" stop-color="rgb(85.7%,27.6%,30.1%)" stop-opacity="1.0"></stop><stop offset="88.62745098039215%" stop-color="rgb(85.2%,26.8%,30.3%)" stop-opacity="1.0"></stop><stop offset="89.01960784313725%" stop-color="rgb(84.7%,26.1%,30.5%)" stop-opacity="1.0"></stop><stop offset="89.41176470588235%" stop-color="rgb(84.2%,25.4%,30.7%)" stop-opacity="1.0"></stop><stop offset="89.80392156862744%" stop-color="rgb(83.8%,24.7%,30.9%)" stop-opacity="1.0"></stop><stop offset="90.19607843137254%" stop-color="rgb(83.1%,23.8%,30.9%)" stop-opacity="1.0"></stop><stop offset="90.58823529411765%" stop-color="rgb(82.3%,22.9%,30.7%)" stop-opacity="1.0"></stop><stop offset="90.98039215686275%" stop-color="rgb(81.4%,22.0%,30.5%)" stop-opacity="1.0"></stop><stop offset="91.37254901960785%" stop-color="rgb(80.6%,21.0%,30.3%)" stop-opacity="1.0"></stop><stop offset="91.76470588235294%" stop-color="rgb(79.7%,20.1%,30.1%)" stop-opacity="1.0"></stop><stop offset="92.15686274509804%" stop-color="rgb(78.9%,19.2%,29.9%)" stop-opacity="1.0"></stop><stop offset="92.54901960784314%" stop-color="rgb(78.0%,18.2%,29.7%)" stop-opacity="1.0"></stop><stop offset="92.94117647058823%" stop-color="rgb(77.2%,17.3%,29.5%)" stop-opacity="1.0"></stop><stop offset="93.33333333333333%" stop-color="rgb(76.3%,16.3%,29.3%)" stop-opacity="1.0"></stop><stop offset="93.72549019607843%" stop-color="rgb(75.5%,15.4%,29.1%)" stop-opacity="1.0"></stop><stop offset="94.11764705882352%" stop-color="rgb(74.6%,14.5%,28.9%)" stop-opacity="1.0"></stop><stop offset="94.50980392156863%" stop-color="rgb(73.8%,13.5%,28.7%)" stop-opacity="1.0"></stop><stop offset="94.90196078431373%" stop-color="rgb(73.0%,12.6%,28.5%)" stop-opacity="1.0"></stop><stop offset="95.29411764705883%" stop-color="rgb(72.1%,11.6%,28.3%)" stop-opacity="1.0"></stop><stop offset="95.68627450980392%" stop-color="rgb(71.3%,10.7%,28.1%)" stop-opacity="1.0"></stop><stop offset="96.07843137254902%" stop-color="rgb(70.4%,9.8%,27.9%)" stop-opacity="1.0"></stop><stop offset="96.47058823529412%" stop-color="rgb(69.6%,8.8%,27.7%)" stop-opacity="1.0"></stop><stop offset="96.86274509803921%" stop-color="rgb(68.7%,7.9%,27.5%)" stop-opacity="1.0"></stop><stop offset="97.25490196078431%" stop-color="rgb(67.9%,7.0%,27.3%)" stop-opacity="1.0"></stop><stop offset="97.6470588235294%" stop-color="rgb(67.0%,6.0%,27.1%)" stop-opacity="1.0"></stop><stop offset="98.0392156862745%" stop-color="rgb(66.2%,5.1%,26.9%)" stop-opacity="1.0"></stop><stop offset="98.43137254901961%" stop-color="rgb(65.3%,4.1%,26.7%)" stop-opacity="1.0"></stop><stop offset="98.82352941176471%" stop-color="rgb(64.5%,3.2%,26.5%)" stop-opacity="1.0"></stop><stop offset="99.2156862745098%" stop-color="rgb(63.7%,2.3%,26.3%)" stop-opacity="1.0"></stop><stop offset="99.6078431372549%" stop-color="rgb(62.8%,1.3%,26.1%)" stop-opacity="1.0"></stop><stop offset="100.0%" stop-color="rgb(62.0%,0.4%,25.9%)" stop-opacity="1.0"></stop></linearGradient></defs><g class="toyplot-coordinates-Cartesian" id="t640b3c6f6aae4543b5f217882d666f76"><clipPath id="tddb5b06c7acd483297d510fdd80e02e5"><rect x="30.0" y="54.99999999999994" width="500.0" height="203.33333333333331"></rect></clipPath><g clip-path="url(#tddb5b06c7acd483297d510fdd80e02e5)"></g><g class="toyplot-coordinates-Axis" id="tb83ece9eca0149e583a641185ed9a566" transform="translate(30.0,258.33333333333326)"><line x1="186.9077372170095" y1="0" x2="500.0" y2="0" style=""></line><g><line x1="30.361605825514328" y1="0" x2="30.361605825514328" y2="-5.0" style=""></line><line x1="186.90773721700958" y1="0" x2="186.90773721700958" y2="-5.0" style=""></line><line x1="343.4538686085048" y1="0" x2="343.4538686085048" y2="-5.0" style=""></line><line x1="500.0" y1="0" x2="500.0" y2="-5.0" style=""></line></g><g><g transform="translate(30.361605825514328,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.06</text></g><g transform="translate(186.90773721700958,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.04</text></g><g transform="translate(343.4538686085048,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.02</text></g><g transform="translate(500.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td180e0b3bb3149c1bd0e4ac513d059bc"><clipPath id="tcd7ee7c548ee4be7a0fd4d64dbe580ba"><rect x="20.0" y="30.0" width="520.0" height="223.33333333333331"></rect></clipPath><g clip-path="url(#tcd7ee7c548ee4be7a0fd4d64dbe580ba)"><g class="toytree-mark-Toytree" id="tb664453f98364bcaac77a291557f4071"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 506.9 225.1 L 506.9 241.8 L 530.0 241.8" id="11,0" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 511.2 208.4 L 511.2 219.6 L 530.0 219.6" id="10,1" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 511.2 208.4 L 511.2 197.3 L 530.0 197.3" id="10,2" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 373.5 200.1 L 373.5 175.1 L 530.0 175.1" id="12,3" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 499.9 141.7 L 499.9 152.8 L 530.0 152.8" id="13,4" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 499.9 141.7 L 499.9 130.5 L 530.0 130.5" id="13,5" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 421.1 88.8 L 421.1 108.3 L 530.0 108.3" id="16,6" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 512.1 69.3 L 512.1 86.0 L 530.0 86.0" id="15,7" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 524.9 52.6 L 524.9 63.8 L 530.0 63.8" id="14,8" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 524.9 52.6 L 524.9 41.5 L 530.0 41.5" id="14,9" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 506.9 225.1 L 506.9 208.4 L 511.2 208.4" id="11,10" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 373.5 200.1 L 373.5 225.1 L 506.9 225.1" id="12,11" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 216.9 157.7 L 216.9 200.1 L 373.5 200.1" id="18,12" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 305.9 115.2 L 305.9 141.7 L 499.9 141.7" id="17,13" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 512.1 69.3 L 512.1 52.6 L 524.9 52.6" id="15,14" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 421.1 88.8 L 421.1 69.3 L 512.1 69.3" id="16,15" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 305.9 115.2 L 305.9 88.8 L 421.1 88.8" id="17,16" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 216.9 157.7 L 216.9 115.2 L 305.9 115.2" id="18,17" style="stroke:rgb(81.6%,92.6%,61.4%);stroke-opacity:1.0;stroke-width:3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(280.0,32.0)"><text x="-37.737" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Strict clock</text></g></g><g class="toyplot-coordinates-Cartesian" id="t8485fa9e0a6846c48ce295164c27488b"><clipPath id="tc7728e9241bc46fab72c9f6c56cf34ed"><rect x="30.0" y="328.3333333333333" width="500.0" height="203.33333333333331"></rect></clipPath><g clip-path="url(#tc7728e9241bc46fab72c9f6c56cf34ed)"></g><g class="toyplot-coordinates-Axis" id="t8cd9f319283c4840b46ef612d47a8943" transform="translate(30.0,531.6666666666666)"><line x1="123.17012785227149" y1="0" x2="500.0" y2="0" style=""></line><g><line x1="30.361605825514328" y1="0" x2="30.361605825514328" y2="-5.0" style=""></line><line x1="186.90773721700958" y1="0" x2="186.90773721700958" y2="-5.0" style=""></line><line x1="343.4538686085048" y1="0" x2="343.4538686085048" y2="-5.0" style=""></line><line x1="500.0" y1="0" x2="500.0" y2="-5.0" style=""></line></g><g><g transform="translate(30.361605825514328,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.06</text></g><g transform="translate(186.90773721700958,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.04</text></g><g transform="translate(343.4538686085048,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.02</text></g><g transform="translate(500.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t29d14ad8fc9d427dbe6834d807fddf93"><clipPath id="t5ce175b20f774be3b6894e2f157c0842"><rect x="20.0" y="303.3333333333333" width="520.0" height="223.33333333333331"></rect></clipPath><g clip-path="url(#t5ce175b20f774be3b6894e2f157c0842)"><g class="toytree-mark-Toytree" id="t391bb8d9c80945378864cba2535c2a64"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 421.4 498.5 L 421.4 515.2 L 453.3 515.2" id="11,0" style="stroke:rgb(99.8%,94.5%,65.7%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 427.6 481.8 L 427.6 492.9 L 433.3 492.9" id="10,1" style="stroke:rgb(31.5%,37.9%,66.8%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 427.6 481.8 L 427.6 470.6 L 465.3 470.6" id="10,2" style="stroke:rgb(90.5%,34.9%,28.3%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 267.4 473.4 L 267.4 448.4 L 403.1 448.4" id="12,3" style="stroke:rgb(66.9%,86.6%,64.3%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 433.7 415.0 L 433.7 426.1 L 440.9 426.1" id="13,4" style="stroke:rgb(36.9%,31.0%,63.5%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 433.7 415.0 L 433.7 403.9 L 457.9 403.9" id="13,5" style="stroke:rgb(58.6%,83.3%,64.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 356.6 362.1 L 356.6 381.6 L 425.5 381.6" id="16,6" style="stroke:rgb(37.5%,73.3%,65.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 489.6 342.7 L 489.6 359.4 L 502.4 359.4" id="15,7" style="stroke:rgb(47.5%,79.0%,64.6%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 518.2 326.0 L 518.2 337.1 L 522.1 337.1" id="14,8" style="stroke:rgb(53.4%,81.3%,64.5%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 518.2 326.0 L 518.2 314.8 L 530.0 314.8" id="14,9" style="stroke:rgb(62.0%,0.4%,25.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 421.4 498.5 L 421.4 481.8 L 427.6 481.8" id="11,10" style="stroke:rgb(99.7%,90.0%,58.1%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 267.4 473.4 L 267.4 498.5 L 421.4 498.5" id="12,11" style="stroke:rgb(93.8%,97.5%,65.2%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 153.2 431.0 L 153.2 473.4 L 267.4 473.4" id="18,12" style="stroke:rgb(49.1%,79.7%,64.6%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 204.1 388.6 L 204.1 415.0 L 433.7 415.0" id="17,13" style="stroke:rgb(95.2%,98.1%,67.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 489.6 342.7 L 489.6 326.0 L 518.2 326.0" id="15,14" style="stroke:rgb(72.4%,12.0%,28.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 356.6 362.1 L 356.6 342.7 L 489.6 342.7" id="16,15" style="stroke:rgb(99.7%,89.9%,57.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 204.1 388.6 L 204.1 362.1 L 356.6 362.1" id="17,16" style="stroke:rgb(99.9%,97.9%,71.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 153.2 431.0 L 153.2 388.6 L 204.1 388.6" id="18,17" style="stroke:rgb(31.6%,66.7%,68.6%);stroke-opacity:1.0;stroke-width:3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(280.0,305.3333333333333)"><text x="-60.291" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Independent rates</text></g></g><g class="toyplot-coordinates-Cartesian" id="teefe2414e0ad441b86f7340e0e56ef85"><clipPath id="tf60cf08f2998449895410fa911a633eb"><rect x="30.0" y="511.8917451351715" width="500.0" height="203.33333333333337"></rect></clipPath><g clip-path="url(#tf60cf08f2998449895410fa911a633eb)"></g><g class="toyplot-coordinates-Axis" id="t09a5028731e8438090588ad49742fb6f" transform="translate(30.0,715.2250784685049)"><line x1="0" y1="0" x2="500.0" y2="0" style=""></line><g><line x1="30.361605825514328" y1="0" x2="30.361605825514328" y2="-5.0" style=""></line><line x1="186.90773721700958" y1="0" x2="186.90773721700958" y2="-5.0" style=""></line><line x1="343.4538686085048" y1="0" x2="343.4538686085048" y2="-5.0" style=""></line><line x1="500.0" y1="0" x2="500.0" y2="-5.0" style=""></line></g><g><g transform="translate(30.361605825514328,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.06</text></g><g transform="translate(186.90773721700958,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.04</text></g><g transform="translate(343.4538686085048,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.02</text></g><g transform="translate(500.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t27cbe3a87c7a48fbbe99c722fdf9a47b"><clipPath id="t3343476d65f9433ebd41802d039d1e88"><rect x="20.0" y="576.6666666666666" width="520.0" height="223.33333333333337"></rect></clipPath><g clip-path="url(#t3343476d65f9433ebd41802d039d1e88)"><g class="toytree-mark-Toytree" id="t1d1d8245aa7f419fab76111cf4b5ac88"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 315.1 689.5 L 315.1 698.7 L 327.9 698.7" id="11,0" style="stroke:rgb(29.7%,64.6%,69.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 317.5 680.3 L 317.5 686.4 L 328.3 686.4" id="10,1" style="stroke:rgb(31.5%,66.6%,68.6%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 317.5 680.3 L 317.5 674.2 L 329.9 674.2" id="10,2" style="stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 202.5 675.7 L 202.5 661.9 L 417.8 661.9" id="12,3" style="stroke:rgb(99.8%,94.8%,66.2%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 427.3 643.4 L 427.3 649.6 L 479.5 649.6" id="13,4" style="stroke:rgb(98.7%,64.8%,36.5%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 427.3 643.4 L 427.3 637.3 L 466.7 637.3" id="13,5" style="stroke:rgb(100.0%,98.8%,72.9%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 307.6 614.3 L 307.6 625.0 L 530.0 625.0" id="16,6" style="stroke:rgb(88.3%,31.5%,29.1%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 436.7 603.5 L 436.7 612.7 L 458.3 612.7" id="15,7" style="stroke:rgb(96.5%,98.6%,69.5%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 452.0 594.3 L 452.0 600.5 L 457.0 600.5" id="14,8" style="stroke:rgb(80.0%,91.9%,61.7%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 452.0 594.3 L 452.0 588.2 L 457.5 588.2" id="14,9" style="stroke:rgb(90.7%,96.3%,60.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 315.1 689.5 L 315.1 680.3 L 317.5 680.3" id="11,10" style="stroke:rgb(31.2%,66.3%,68.8%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 202.5 675.7 L 202.5 689.5 L 315.1 689.5" id="12,11" style="stroke:rgb(63.9%,85.4%,64.4%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 30.0 652.3 L 30.0 675.7 L 202.5 675.7" id="18,12" style="stroke:rgb(91.3%,96.5%,61.3%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 137.3 628.9 L 137.3 643.4 L 427.3 643.4" id="17,13" style="stroke:rgb(99.6%,87.9%,54.6%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 436.7 603.5 L 436.7 594.3 L 452.0 594.3" id="15,14" style="stroke:rgb(95.7%,98.3%,68.2%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 307.6 614.3 L 307.6 603.5 L 436.7 603.5" id="16,15" style="stroke:rgb(99.8%,92.4%,62.2%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 137.3 628.9 L 137.3 614.3 L 307.6 614.3" id="17,16" style="stroke:rgb(99.6%,88.9%,56.3%);stroke-opacity:1.0;stroke-width:3"></path><path d="M 30.0 652.3 L 30.0 628.9 L 137.3 628.9" id="18,17" style="stroke:rgb(96.2%,98.5%,69.0%);stroke-opacity:1.0;stroke-width:3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g id="t9d5e95a120db4778ac6d66a8fb7fc98e" class="toytree-Annotation-ColorScale" transform="translate(190.0,768.0000000002768)"><rect style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:0.75;fill:url(#t9d5e95a120db4778ac6d66a8fb7fc98e-gradient-0)" x="0" y="0" width="180.0" height="12.0"></rect><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="22.338325425751847" y1="12.0" x2="22.338325425751847" y2="17.0"></line><g transform="translate(22.338325425751847,17.0)"><text x="-15.012" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.005</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="65.32577004046811" y1="12.0" x2="65.32577004046811" y2="17.0"></line><g transform="translate(65.32577004046811,17.0)"><text x="-11.676" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.01</text></g><line style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.0" x1="151.30065926990065" y1="12.0" x2="151.30065926990065" y2="17.0"></line><g transform="translate(151.30065926990065,17.0)"><text x="-11.676" y="15.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.02</text></g><g transform="translate(90.0,-15.575)"><text x="-57.012" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Rate (subs/site/Myr)</text></g></g></g><g transform="translate(280.0,578.6666666666666)"><text x="-48.237" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Inherited rates</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t5576d9d1921840458bdee1d2b5db27bb";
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
        })(modules["toyplot.coordinates.Axis"],"tb83ece9eca0149e583a641185ed9a566",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -0.06387893403121986}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8cd9f319283c4840b46ef612d47a8943",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -0.06387893403121986}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t09a5028731e8438090588ad49742fb6f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -0.06387893403121986}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 500.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The strict-clock branches all have the same color and its tips align. In the variable-rate trees, tips can end at different evolutionary distances even though the original samples were contemporaneous. The independent model assigns a fresh rate to each edge, whereas the inherited model links descendant endpoint rates to ancestral ones. These are single realizations; assessing the consequences for an inference method requires repeated simulations.

The axes here measure expected substitutions per site. The earlier time-tree axis measured Myr, so its numerical range should not be shared with these phylograms. See [color mapping](color-mapping.md) and [axes styling](anno-axes-styling.md) for further ways to explain rates and units in drawings.

## Inspect branch data

The output retains the quantities used to calculate each distance. Inspecting them is useful when passing a phylogram to another analysis or checking the units of a simulation. `time` stores the original duration, `rate` the effective branch rate, and `expected_substitutions` the resulting distance. The last equals the new `dist`.


```python
# Inspect five branches from the inherited-rate simulation.
inherited.get_node_data([
    "time", "start_rate", "end_rate", "rate",
    "expected_substitutions", "dist",
]).head().round(5)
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
      <th>time</th>
      <th>start_rate</th>
      <th>end_rate</th>
      <th>rate</th>
      <th>expected_substitutions</th>
      <th>dist</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0.29470</td>
      <td>0.00561</td>
      <td>0.00546</td>
      <td>0.00554</td>
      <td>0.00163</td>
      <td>0.00163</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0.24059</td>
      <td>0.00576</td>
      <td>0.00567</td>
      <td>0.00572</td>
      <td>0.00138</td>
      <td>0.00138</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0.24059</td>
      <td>0.00576</td>
      <td>0.00750</td>
      <td>0.00659</td>
      <td>0.00159</td>
      <td>0.00159</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1.99905</td>
      <td>0.01209</td>
      <td>0.01557</td>
      <td>0.01376</td>
      <td>0.02751</td>
      <td>0.02751</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0.38500</td>
      <td>0.01554</td>
      <td>0.01927</td>
      <td>0.01734</td>
      <td>0.00667</td>
      <td>0.00667</td>
    </tr>
  </tbody>
</table>
</div>



For each row, multiplying `time` by `rate` gives `dist` before rounding. `start_rate` and `end_rate` are available for the autocorrelated model; the other models store only the effective rate. A nonzero root distance is treated as an explicit stem duration and is converted as well.

Use the original time tree for an analysis that requires elapsed time, and the phylogram when the analysis requires evolutionary distance. See [seeds and labels](random-trees.md#reproducibility-and-labels) for generating reproducible replicates.



## Discrete rate categories

Use `model="discrete"` when each branch should independently draw from a finite set of rates. Here, slow and fast categories have probabilities 0.7 and 0.3. These are absolute rates in substitutions/site/Myr, not multipliers of `mean_rate`. Omit `mean_rate` and `sigma` for this model.



```python
# Draw categories and return a modified copy with expected branch lengths.
categorical = toytree.rtree.simulate_branch_rates(
    timetree, model="discrete", category_rates=[0.005, 0.02],
    category_weights=[0.7, 0.3], seed=17,
)

# Compare times with distances; each panel has its own units.
toytree.mtree([timetree, categorical]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Generating times", "Categorical rates"], scale_bar=True,
);

```


<div class="toyplot" id="t13f886bd4aa247c99ce0685e49ff2e4c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4736ad1d43e147c192afbd84696e18cf"><g class="toyplot-coordinates-Cartesian" id="t72f7514863f84283aaf9978668895623"><clipPath id="tca85646ea28b49c9b604261b185497ff"><rect x="30.0" y="65.04155954888529" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tca85646ea28b49c9b604261b185497ff)"></g><g class="toyplot-coordinates-Axis" id="tcf66f89d06fb42dcb73b546e4cac9446" transform="translate(30.0,295.0415595488853)"><line x1="0.9920228526420921" y1="0" x2="227.7330550495964" y2="0" style=""></line><g><line x1="0.9920228526420921" y1="0" x2="0.9920228526420921" y2="-5.0" style=""></line><line x1="57.67728090188067" y1="0" x2="57.67728090188067" y2="-5.0" style=""></line><line x1="114.36253895111925" y1="0" x2="114.36253895111925" y2="-5.0" style=""></line><line x1="171.04779700035783" y1="0" x2="171.04779700035783" y2="-5.0" style=""></line><line x1="227.7330550495964" y1="0" x2="227.7330550495964" y2="-5.0" style=""></line></g><g><g transform="translate(0.9920228526420921,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(57.67728090188067,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(114.36253895111925,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(171.04779700035783,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(227.7330550495964,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t94e19684dc9048d88a8f25d1bea736b9"><clipPath id="t96992e4b31d348c9b81178335391570a"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t96992e4b31d348c9b81178335391570a)"><g class="toytree-mark-Toytree" id="t657fd38bde96422a8689176313bd7a20"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 241.0 253.9 L 241.0 271.6 L 257.7 271.6" id="11,0" style=""></path><path d="M 244.1 236.1 L 244.1 247.9 L 257.7 247.9" id="10,1" style=""></path><path d="M 244.1 236.1 L 244.1 224.2 L 257.7 224.2" id="10,2" style=""></path><path d="M 144.4 227.2 L 144.4 200.5 L 257.7 200.5" id="12,3" style=""></path><path d="M 235.9 165.0 L 235.9 176.8 L 257.7 176.8" id="13,4" style=""></path><path d="M 235.9 165.0 L 235.9 153.2 L 257.7 153.2" id="13,5" style=""></path><path d="M 178.9 108.7 L 178.9 129.5 L 257.7 129.5" id="16,6" style=""></path><path d="M 244.8 88.0 L 244.8 105.8 L 257.7 105.8" id="15,7" style=""></path><path d="M 254.1 70.2 L 254.1 82.1 L 257.7 82.1" id="14,8" style=""></path><path d="M 254.1 70.2 L 254.1 58.4 L 257.7 58.4" id="14,9" style=""></path><path d="M 241.0 253.9 L 241.0 236.1 L 244.1 236.1" id="11,10" style=""></path><path d="M 144.4 227.2 L 144.4 253.9 L 241.0 253.9" id="12,11" style=""></path><path d="M 31.0 182.0 L 31.0 227.2 L 144.4 227.2" id="18,12" style=""></path><path d="M 95.5 136.9 L 95.5 165.0 L 235.9 165.0" id="17,13" style=""></path><path d="M 244.8 88.0 L 244.8 70.2 L 254.1 70.2" id="15,14" style=""></path><path d="M 178.9 108.7 L 178.9 88.0 L 244.8 88.0" id="16,15" style=""></path><path d="M 95.5 136.9 L 95.5 108.7 L 178.9 108.7" id="17,16" style=""></path><path d="M 31.0 182.0 L 31.0 136.9 L 95.5 136.9" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(257.733,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(257.733,247.943)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(257.733,224.245)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(257.733,200.547)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(257.733,176.849)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(257.733,153.151)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(257.733,129.453)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(257.733,105.755)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(257.733,82.0566)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(257.733,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-57.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating times</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb70d402f5e254ddd99ad771c00b6ed31"><clipPath id="t333eb21328ef45c9b0b16ecad1c271fc"><rect x="320.0" y="65.04155954888529" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t333eb21328ef45c9b0b16ecad1c271fc)"></g><g class="toyplot-coordinates-Axis" id="t2d75ffef25d24f6d8a3bfa990ce70e86" transform="translate(320.0,295.0415595488853)"><line x1="0.9920228526420621" y1="0" x2="227.73305504959643" y2="0" style=""></line><g><line x1="29.418386824514887" y1="0" x2="29.418386824514887" y2="-5.0" style=""></line><line x1="128.57572093705565" y1="0" x2="128.57572093705565" y2="-5.0" style=""></line><line x1="227.73305504959643" y1="0" x2="227.73305504959643" y2="-5.0" style=""></line></g><g><g transform="translate(29.418386824514887,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(128.57572093705565,6.0)"><text x="-12.51" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.025</text></g><g transform="translate(227.73305504959643,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf5fcbcf1f8874d7aa9f0850790c40b2c"><clipPath id="tfb0ca56351b14579ba9d9821615d3e42"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#tfb0ca56351b14579ba9d9821615d3e42)"><g class="toytree-mark-Toytree" id="t2a5932be89ec4dae98df9fef80daf76b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 394.5 253.9 L 394.5 271.6 L 417.9 271.6" id="11,0" style=""></path><path d="M 395.5 236.1 L 395.5 247.9 L 400.3 247.9" id="10,1" style=""></path><path d="M 395.5 236.1 L 395.5 224.2 L 400.3 224.2" id="10,2" style=""></path><path d="M 360.7 227.2 L 360.7 200.5 L 400.3 200.5" id="12,3" style=""></path><path d="M 540.1 165.0 L 540.1 176.8 L 547.7 176.8" id="13,4" style=""></path><path d="M 540.1 165.0 L 540.1 153.2 L 547.7 153.2" id="13,5" style=""></path><path d="M 372.7 108.7 L 372.7 129.5 L 400.3 129.5" id="16,6" style=""></path><path d="M 395.8 88.0 L 395.8 105.8 L 400.3 105.8" id="15,7" style=""></path><path d="M 408.8 70.2 L 408.8 82.1 L 413.9 82.1" id="14,8" style=""></path><path d="M 408.8 70.2 L 408.8 58.4 L 410.1 58.4" id="14,9" style=""></path><path d="M 394.5 253.9 L 394.5 236.1 L 395.5 236.1" id="11,10" style=""></path><path d="M 360.7 227.2 L 360.7 253.9 L 394.5 253.9" id="12,11" style=""></path><path d="M 321.0 182.0 L 321.0 227.2 L 360.7 227.2" id="18,12" style=""></path><path d="M 343.5 136.9 L 343.5 165.0 L 540.1 165.0" id="17,13" style=""></path><path d="M 395.8 88.0 L 395.8 70.2 L 408.8 70.2" id="15,14" style=""></path><path d="M 372.7 108.7 L 372.7 88.0 L 395.8 88.0" id="16,15" style=""></path><path d="M 343.5 136.9 L 343.5 108.7 L 372.7 108.7" id="17,16" style=""></path><path d="M 321.0 182.0 L 321.0 136.9 L 343.5 136.9" id="18,17" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(417.851,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(400.318,247.943)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(400.318,224.245)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(400.318,200.547)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(547.733,176.849)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(547.733,153.151)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(400.318,129.453)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(400.318,105.755)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(413.897,82.0566)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(410.052,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-56.798" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Categorical rates</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t4736ad1d43e147c192afbd84696e18cf";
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
        })(modules["toyplot.coordinates.Axis"],"tcf66f89d06fb42dcb73b546e4cac9446",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3928172106240006, "min": -4.017500544000001}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2d75ffef25d24f6d8a3bfa990ce70e86",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.005614043870202085, "min": -0.05741709806133096}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The topology stays the same, but branch proportions and tip alignment change. Every nonroot branch has a `rate_category` (zero-based, in the supplied order), `rate`, `time`, and `expected_substitutions`. Its distance is exactly `time * rate`; this simulation does not add observation noise.

Weights default to equal probabilities. A finite sample need not contain every category or match the probabilities exactly. One category, repeated rates, and zero-weight categories are allowed. A positive root stem draws a category too; an absent stem has category `None` and the weighted mean rate, without a random draw.

The [discrete-rate dating tutorial](mod-discrete.md) uses this model to compare fitted rates and ages with their generating values. Poisson observations can be generated separately for testing the full count-valued mixture likelihood; expected or fractional distances exercise its pseudolikelihood formulation.


## Preserve and inspect simulation records

Rate outputs carry edge ownership. Discrete categories declare ordered integer
states, with category rates and weights recorded in metadata notes. Choose the
root before simulation: later rerooting moves edge annotations but does not
split durations, combine rates, or reverse the original endpoint direction.

A prefix names a separate set of output features. Each call still converts the
current `dist`; use the original time tree for independent replicates.



```python
# Simulate from the original durations, with an independent feature namespace.
trial = toytree.rtree.simulate_branch_rates(
    timetree, model="discrete", category_rates=[0.005, 0.02],
    category_weights=[0.7, 0.3], seed=18, prefix="trial",
)

```


```python
trial.get_node_data(
    ["trial_time", "trial_rate", "trial_rate_category"], view="metadata",
)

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
      <th>association</th>
      <th>dtype</th>
      <th>type</th>
      <th>state_labels</th>
      <th>present</th>
      <th>missing</th>
      <th>absent</th>
      <th>notes</th>
    </tr>
    <tr>
      <th>feature</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trial_time</th>
      <td>edge</td>
      <td>float</td>
      <td></td>
      <td>()</td>
      <td>19</td>
      <td>0</td>
      <td>0</td>
      <td>{'model': 'discrete', 'record': 'simulation-ti...</td>
    </tr>
    <tr>
      <th>trial_rate</th>
      <td>edge</td>
      <td>float</td>
      <td></td>
      <td>()</td>
      <td>19</td>
      <td>0</td>
      <td>0</td>
      <td>{'model': 'discrete', 'record': 'simulation-ti...</td>
    </tr>
    <tr>
      <th>trial_rate_category</th>
      <td>edge</td>
      <td>NoneType, int</td>
      <td>categorical</td>
      <td>(0, 1)</td>
      <td>19</td>
      <td>1</td>
      <td>0</td>
      <td>{'model': 'discrete', 'record': 'simulation-ti...</td>
    </tr>
  </tbody>
</table>
</div>



The namespace reserves `time`, `rate`, `expected_substitutions`, `start_rate`,
`end_rate`, and `rate_category`, each with the selected prefix. Existing values
or metadata in that namespace raise before sampling. Explicit
`overwrite_features=True` replaces the namespace, removing fields unused by the
new model; unrelated data remain intact. It does not recover original durations.

For shell commands, use `--prefix trial` or `--overwrite-features`. Inspect all
controls with `toytree rtree simulate-branch-rates --schema`. Numerical overflow
or positive rates/lengths that underflow to zero raise without returning a tree.


## Command-line pipeline

Generate a time tree, simulate branch rates, and draw the resulting phylogram
with edge colors showing the saved `rate` feature. Darker blue edges have
higher rates, while their lengths reflect both duration and rate.

```bash
toytree rtree unittree -n 20 --treeheight 5 --seed 123 \
    | toytree rtree simulate-branch-rates \
        --model uncorrelated-lognormal --mean-rate 0.01 --sigma 0.5 --seed 456 \
    | toytree draw --edge-colors rate --edge-colormap Blues -o figure.svg
```

`simulate-branch-rates` accepts a tree from `-i` or stdin and writes
metadata-preserving Newick by default. Saved durations, rates, categories,
and supported input features can therefore be read by later commands.
Use `-o RATES.nwk` to save the annotated tree instead of piping it to `draw`.
For discrete models, use `--model discrete --category-rates 0.005 0.02
--category-weights 0.7 0.3`; omit `--mean-rate` and `--sigma`.
See `toytree rtree simulate-branch-rates --help` for model options and units.



## Validation

Categorical-rate tests check seeded assignments, category frequencies, stored durations and rates, and agreement with an independently evaluated Poisson-mixture likelihood. A two-category fitting example is checked across repeated starts; this is a focused integration check, not a statistical recovery study.

The branch-rate checks compare independent lognormal draws with their expected moments and independence, and autocorrelated endpoint changes with the expected time-scaled log-rate increments. These checks support the stated rate parameterizations; they do not validate a sequence simulator or a clock-inference method. The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rtree) includes saved results and reproduction instructions.

## References

- Drummond, A. J., Ho, S. Y. W., Phillips, M. J., and Rambaut, A. (2006). [Relaxed phylogenetics and dating with confidence](https://doi.org/10.1371/journal.pbio.0040088). *PLOS Biology*, 4, e88. Background on strict and uncorrelated relaxed clocks.
