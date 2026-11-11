<div class="nb-md-page-hook" aria-hidden="true"></div>

# Tree likelihood and fitting

A tree and a substitution model predict the bases we might observe at homologous sites. `sequence_tree_loglikelihood` scores an alignment under those predictions; `fit_sequence_tree` adjusts branch lengths on a fixed topology and can optionally estimate selected substitution parameters for K80, F81, HKY85, TN93, or GTR. By default, the substitution model stays fixed. Both use the same `NucleotideModel` as [Likelihood-based distances](infer-sequence-likelihood.md).

These tools also support simulation studies and the development of alignment methods: we can generate homologous sequences under a known history, inspect individual site scores, and test how analysis choices affect them. This implementation models substitutions only. Gaps are unknown observations, not insertion or deletion events; raw scores from differently gapped or masked alignments are **not** an alignment-quality criterion.

To compare fitted model families while accounting for their different numbers of parameters, see [Compare substitution models](infer-sequence-comparison.md).

To change relationships as well as lengths, use [Topology search by likelihood](infer-sequence-search.md), which holds the supplied model and site-rate mixture fixed.

To alternate topology search with selected-parameter fitting, use [joint sequence-tree search](infer-sequence-search.md#refit-model-parameters-during-search). Its fixed-model topology stages and parameter fits share explicit work limits.


```python
import toytree
import pandas as pd
```

## Simulate a known history

Use the same named history and JC69 simulation as the [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md). Here we focus on scoring sites and fitting lengths on a supplied topology. See [Substitution models and simulation](infer-sequence-models.md) for the generating assumptions and ancestral output.


```python
# Simulate homologous sites on a named reference tree.
reference = toytree.tree("((a:0.08,b:0.15):0.12,c:0.20,d:0.10);")

# Specify a fixed model for the generating process.
model = toytree.infer.NucleotideModel("JC69")

# Simulate aligned DNA directly into an Alignment object.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=model, seed=21, return_type="alignment",
)
```


```python
# Inspect the compact Alignment preview.
alignment
```




<div style="overflow-x:auto"><p><strong>DNA Alignment</strong> · 4 sequences × 2000 sites · 8,000 bytes</p><div>Sites (1-based): 1–30 … 1971–2000</div><div role="table" aria-label="Sites (1-based): 1–30 … 1971–2000" style="display:table;font-size:0.9em"><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">a</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">b</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">c</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">d</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span></span></div></div></div>




```python
# Draw the generating history.
reference.draw(
    layout="r", width=500, height=280,
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t19ec2bc75fc343a1ae34f777a8a23205" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="280.0px" viewBox="0 0 500.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tceb251547b434f5d99ef713cf3e4d6fb"><g class="toyplot-coordinates-Cartesian" id="t86d78ef7d90e439bb517b111fd4e475e"><clipPath id="t24d4a5d5733143ed87ea4935fc0fd274"><rect x="50.0" y="65.06639780609774" width="400.0" height="180.0"></rect></clipPath><g clip-path="url(#t24d4a5d5733143ed87ea4935fc0fd274)"></g><g class="toyplot-coordinates-Axis" id="tc00520a5f5b5476793f4fe9bb5e607a0" transform="translate(50.0,245.06639780609774)"><line x1="0.9966740295438771" y1="0" x2="377.29177891087124" y2="0" style=""></line><g><line x1="28.870385502234814" y1="0" x2="28.870385502234814" y2="-5.0" style=""></line><line x1="98.55466418396207" y1="0" x2="98.55466418396207" y2="-5.0" style=""></line><line x1="168.23894286568938" y1="0" x2="168.23894286568938" y2="-5.0" style=""></line><line x1="237.9232215474167" y1="0" x2="237.9232215474167" y2="-5.0" style=""></line><line x1="307.60750022914397" y1="0" x2="307.60750022914397" y2="-5.0" style=""></line><line x1="377.29177891087124" y1="0" x2="377.29177891087124" y2="-5.0" style=""></line></g><g><g transform="translate(28.870385502234814,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(98.55466418396207,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(168.23894286568938,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(237.9232215474167,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(307.60750022914397,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(377.29177891087124,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t25b9e459e4d947adaf5991bfb35f27cf"><clipPath id="t6a030a746c554cedb36895a87b513fe5"><rect x="35.0" y="35.0" width="430.0" height="210.0"></rect></clipPath><g clip-path="url(#t6a030a746c554cedb36895a87b513fe5)"><g class="toytree-mark-Toytree" id="t61891c7f7c8740ff944429aa81df4e30"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 218.2 194.4 L 218.2 221.7 L 329.7 221.7" id="4,0" style=""></path><path d="M 218.2 194.4 L 218.2 167.2 L 427.3 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 329.7 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 190.4 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 218.2 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(329.734,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.292,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(329.734,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(190.365,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tceb251547b434f5d99ef713cf3e4d6fb";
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
        })(modules["toyplot.coordinates.Axis"],"tc00520a5f5b5476793f4fe9bb5e607a0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.016293647231999962, "min": -0.2707151355}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The simulation provides a known history against which to compare fitted lengths. The following calculations keep the model and topology fixed; only the branch lengths will change.

## Score the alignment

The pruning algorithm sums over possible ancestral bases rather than assigning one ancestral sequence. Site patterns are compressed for efficiency, but the returned site scores remain in the original alignment order. Internal rescaling keeps long alignments and large trees from losing likelihood to numerical underflow. This calculation follows [Felsenstein (1981)](https://doi.org/10.1007/BF01734359).


```python
# Evaluate all sites without changing the tree or model.
score = toytree.infer.sequence_tree_loglikelihood(
    reference, alignment, model=model, full=True,
)
```


```python
# Inspect the total and the first few site contributions separately.
print(f"Log-likelihood: {score['log_likelihood']:.3f}")
print("Sites:", score["n_sites"], "Unique patterns:", score["n_patterns"])

# Display the first site contributions.
print(score["site_log_likelihoods"].head(6).round(3))
```

    Log-likelihood: -7188.252
    Sites: 2000 Unique patterns: 164
    0   -8.518
    1   -2.020
    2   -4.642
    3   -5.104
    4   -8.106
    5   -2.020
    Name: log_likelihood, dtype: float64


The total is the sum of the site log-likelihoods. Less likely observed patterns contribute more negative values, but a low score is not automatically evidence of an alignment error: genuine substitutions, model mismatch, and uncertainty all affect it. Comparisons require the same observations and a clearly specified model; the score is not a confidence measure.

## Fit lengths on a fixed topology

Now deliberately replace the generating branch lengths with equal lengths. `fit_sequence_tree` returns an independent tree with the same topology, tip names, child order, features, and indexing. It estimates nonnegative lengths only; the JC69 model remains fixed.


```python
# Alter branch lengths while retaining the known relationships.
altered = reference.set_node_data(
    "dist", {node.idx: 0.20 for node in reference[:-1]},
)

# Optimize lengths from the simulated sequences, retaining diagnostics.
fit = toytree.infer.fit_sequence_tree(
    altered, alignment, model=model, full=True,
)

# Retrieve the fitted copy for the comparison figure.
refitted = fit["tree"]
```


```python
# Compare the generating, starting, and fitted lengths on independent scales.
toytree.mtree([reference, altered, refitted]).draw(
    shape=(1, 3), layout="r", width=680, height=300,
    label=["Generating lengths", "Altered lengths", "Fitted lengths"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t8e3fcfe0d4614a009ebe72cb0d0d779d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="300.0px" viewBox="0 0 680.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te806346922cd4377952bb9ea1cd0f7f3"><g class="toyplot-coordinates-Cartesian" id="t55d0a292cb9c451a9dcdd3def3daaffb"><clipPath id="t16246da2e8ad40a597652dbd8421ab8b"><rect x="30.0" y="65.06639780609774" width="186.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#t16246da2e8ad40a597652dbd8421ab8b)"></g><g class="toyplot-coordinates-Axis" id="tdf9195dadb6648b49df4b6c5ab62f311" transform="translate(30.0,245.06639780609774)"><line x1="0.9908835771186307" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="13.43932132186456" y1="0" x2="13.43932132186456" y2="-5.0" style=""></line><line x1="44.56041568372934" y1="0" x2="44.56041568372934" y2="-5.0" style=""></line><line x1="75.68151004559415" y1="0" x2="75.68151004559415" y2="-5.0" style=""></line><line x1="106.80260440745894" y1="0" x2="106.80260440745894" y2="-5.0" style=""></line><line x1="137.92369876932372" y1="0" x2="137.92369876932372" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(13.43932132186456,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(44.56041568372934,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(75.68151004559415,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(106.80260440745894,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(137.92369876932372,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8d7e873b97c54ec78775b80f647f6888"><clipPath id="tfafdd75d5e4048d9b5378d0f0e12a5dc"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#tfafdd75d5e4048d9b5378d0f0e12a5dc)"><g class="toytree-mark-Toytree" id="tbde0488fa6d7471faa2ef778df72cf72"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 105.7 194.4 L 105.7 221.7 L 155.5 221.7" id="4,0" style=""></path><path d="M 105.7 194.4 L 105.7 167.2 L 199.0 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 155.5 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 93.2 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 105.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(155.475,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(155.475,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(93.2331,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-63.791" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating lengths</text></g></g><g class="toyplot-coordinates-Cartesian" id="tf64024f356994f1496f78742d6cc2a26"><clipPath id="t7d3502179baf4071a640d62ad554e8bc"><rect x="256.66666666666663" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t7d3502179baf4071a640d62ad554e8bc)"></g><g class="toyplot-coordinates-Axis" id="tafa747c99bc84021a4264b2d3f245cda" transform="translate(256.66666666666663,245.06639780609774)"><line x1="0.9908835771186482" y1="0" x2="169.04479313118856" y2="0" style=""></line><g><line x1="0.9908835771186482" y1="0" x2="0.9908835771186482" y2="-5.0" style=""></line><line x1="43.00436096563612" y1="0" x2="43.00436096563612" y2="-5.0" style=""></line><line x1="85.01783835415361" y1="0" x2="85.01783835415361" y2="-5.0" style=""></line><line x1="127.0313157426711" y1="0" x2="127.0313157426711" y2="-5.0" style=""></line><line x1="169.04479313118856" y1="0" x2="169.04479313118856" y2="-5.0" style=""></line></g><g><g transform="translate(0.9908835771186482,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(43.00436096563612,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(85.01783835415361,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(127.0313157426711,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.04479313118856,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tcb74626a9f924577966403c65dbaaaca"><clipPath id="tcab54235de494f9382ce358bba4a047f"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#tcab54235de494f9382ce358bba4a047f)"><g class="toytree-mark-Toytree" id="tf00524147acb46eaac490bee8195ba45"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 341.7 194.4 L 341.7 221.7 L 425.7 221.7" id="4,0" style=""></path><path d="M 341.7 194.4 L 341.7 167.2 L 425.7 167.2" id="4,1" style=""></path><path d="M 257.7 121.9 L 257.7 112.8 L 341.7 112.8" id="5,2" style=""></path><path d="M 257.7 121.9 L 257.7 58.3 L 341.7 58.3" id="5,3" style=""></path><path d="M 257.7 121.9 L 257.7 194.4 L 341.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(425.711,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(341.685,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(341.685,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-50.953" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Altered lengths</text></g></g><g class="toyplot-coordinates-Cartesian" id="t2f2a63178ca44391a20d00ee907bfb8b"><clipPath id="tb545e7dbf2ec417da5f32d4d81e0a7ac"><rect x="483.3333333333333" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#tb545e7dbf2ec417da5f32d4d81e0a7ac)"></g><g class="toyplot-coordinates-Axis" id="te48d2027f24d4193993ff8cb22f8c2c0" transform="translate(483.3333333333333,245.06639780609774)"><line x1="0.9908835771186488" y1="0" x2="169.04479313118853" y2="0" style=""></line><g><line x1="6.224259647416009" y1="0" x2="6.224259647416009" y2="-5.0" style=""></line><line x1="38.7883663441705" y1="0" x2="38.7883663441705" y2="-5.0" style=""></line><line x1="71.352473040925" y1="0" x2="71.352473040925" y2="-5.0" style=""></line><line x1="103.91657973767953" y1="0" x2="103.91657973767953" y2="-5.0" style=""></line><line x1="136.48068643443403" y1="0" x2="136.48068643443403" y2="-5.0" style=""></line><line x1="169.04479313118853" y1="0" x2="169.04479313118853" y2="-5.0" style=""></line></g><g><g transform="translate(6.224259647416009,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(38.7883663441705,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(71.352473040925,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(103.91657973767953,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(136.48068643443403,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.04479313118853,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf9d8d993fe764825a9d63549cfc42f6a"><clipPath id="t1efcc0f911bc40cd98f1724c53bb2009"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t1efcc0f911bc40cd98f1724c53bb2009)"><g class="toytree-mark-Toytree" id="t10e79e0b7e214aac92df28d5b01d10a0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 566.2 194.4 L 566.2 221.7 L 626.8 221.7" id="4,0" style=""></path><path d="M 566.2 194.4 L 566.2 167.2 L 652.4 167.2" id="4,1" style=""></path><path d="M 484.3 121.9 L 484.3 112.8 L 603.1 112.8" id="5,2" style=""></path><path d="M 484.3 121.9 L 484.3 58.3 L 543.7 58.3" id="5,3" style=""></path><path d="M 484.3 121.9 L 484.3 194.4 L 566.2 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(626.753,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(603.074,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(543.669,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-45.891999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fitted lengths</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te806346922cd4377952bb9ea1cd0f7f3";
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
        })(modules["toyplot.coordinates.Axis"],"tdf9195dadb6648b49df4b6c5ab62f311",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.028311783208163258, "min": -0.2715919806122449}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tafa747c99bc84021a4264b2d3f245cda",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.04194338253061214, "min": -0.4023584897959184}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"te48d2027f24d4193993ff8cb22f8c2c0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.027057203963212782, "min": -0.25955693289144693}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The fit adjusts branch proportions toward the generating history without changing any relationships. Unlike fitting exact distances generated from a tree, finite simulated sequences contain sampling variation: the generating lengths need not maximize their likelihood, and exact recovery is not expected. This example supplies the correct topology and model; empirical analyses rarely have that guarantee.


```python
# Display the already-computed fit summaries.
print(f"Starting log-likelihood: {fit['initial_log_likelihood']:.3f}")
print(f"Fitted log-likelihood:   {fit['log_likelihood']:.3f}")
print("Converged:", fit["solver"]["success"])
```

    Starting log-likelihood: -7340.472
    Fitted log-likelihood:   -7183.829
    Converged: True



```python
# Inspect the fitted edges and their boundary flags.
fit["edges"].loc[
    :, ["original_length", "fitted_length", "fitted", "zero_bound", "upper_bound"]
].round(4)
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
      <th>original_length</th>
      <th>fitted_length</th>
      <th>fitted</th>
      <th>zero_bound</th>
      <th>upper_bound</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0.2</td>
      <td>0.0930</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0.2</td>
      <td>0.1324</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0.2</td>
      <td>0.1823</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0.2</td>
      <td>0.0911</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0.2</td>
      <td>0.1257</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>5</th>
      <td>0.0</td>
      <td>0.0000</td>
      <td>False</td>
      <td>False</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



A zero-length estimate is permitted and its edge remains in the tree. The numerical optimizer must pass convergence and independent derivative/optimality checks; failures raise an error. `max_iter` limits iterations per optimizer stage. A stalled branch-only fit can receive a fallback and one final refinement; all stages count in the reported solver work and must pass the same checks. See the [branch-fitting reliability record](https://github.com/eaton-lab/toytree/tree/master/validation/branch_fit_reliability) for the regression case and measured cost. `max_length` (default 10) bounds each identifiable split length; reaching it warns and is reported in the edge table. Increase a bound only to investigate the likelihood further, not to interpret a boundary as a well-determined estimate. Numerical-flat fits are rejected; locally flat edge groups warn.

A [BIONJ](infer-bionj.md) tree can provide an empirical starting topology. Negative distance-based lengths are not valid substitution lengths: use [Fit branch lengths to distances](infer-distance-fit.md) to obtain a valid starting tree first. Sequence likelihood fitting does not search alternative topologies, and its local optimum is not guaranteed to be global.

## Estimate selected substitution parameters

A supplied model need not have the right transition bias or base composition. K80 can estimate `kappa`, the transition-to-transversion **exchangeability ratio**; HKY85 can estimate `kappa`, `base_frequencies`, or both. This ratio is not the observed proportion of transition versus transversion substitutions, which also depends on base composition and time. Unselected parameters remain fixed, and all these fits still optimize branch lengths on the supplied topology.

Here we simulate an HKY85 alignment with unequal base frequencies and kappa 4. We start from equal frequencies and kappa 2, then compare fitting lengths alone with fitting lengths and the selected parameters together.


```python
# Specify the generating process, including unequal base composition.
generating_model = toytree.infer.NucleotideModel(
    "HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.20, 0.30],
)

# Simulate observations with known generating parameters.
variable_alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=generating_model, seed=98, return_type="alignment",
)

# Provide starting values that will also define the fixed-model comparison.
starting_model = toytree.infer.NucleotideModel(
    "HKY85", kappa=2, base_frequencies=[0.25, 0.25, 0.25, 0.25],
)
```


```python
# Fit branch lengths while keeping all substitution parameters fixed.
fixed_fit = toytree.infer.fit_sequence_tree(
    altered, variable_alignment, model=starting_model, full=True,
)

# Jointly estimate lengths, transition bias, and equilibrium frequencies.
joint_fit = toytree.infer.fit_sequence_tree(
    altered, variable_alignment, model=starting_model,
    fit_parameters=("kappa", "base_frequencies"), full=True,
)
```


```python
# Compare the same topology under the generating and fitted lengths.
toytree.mtree([reference, fixed_fit["tree"], joint_fit["tree"]]).draw(
    shape=(1, 3), layout="r", width=680, height=300,
    label=["Generating lengths", "Fixed parameters", "Estimated parameters"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t892fc9db535d438ebe0660f7fccc780e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="300.0px" viewBox="0 0 680.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t11d5d18272ca48cd8593c70759932a77"><g class="toyplot-coordinates-Cartesian" id="tc7baec347470419fa1466a47653a8822"><clipPath id="tc4eeaacbc86645f4b96bb9c07f083439"><rect x="30.0" y="65.06639780609774" width="186.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#tc4eeaacbc86645f4b96bb9c07f083439)"></g><g class="toyplot-coordinates-Axis" id="ta0429d5fe0ae4d05883cc3ca148ef8db" transform="translate(30.0,245.06639780609774)"><line x1="0.9908835771186307" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="13.43932132186456" y1="0" x2="13.43932132186456" y2="-5.0" style=""></line><line x1="44.56041568372934" y1="0" x2="44.56041568372934" y2="-5.0" style=""></line><line x1="75.68151004559415" y1="0" x2="75.68151004559415" y2="-5.0" style=""></line><line x1="106.80260440745894" y1="0" x2="106.80260440745894" y2="-5.0" style=""></line><line x1="137.92369876932372" y1="0" x2="137.92369876932372" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(13.43932132186456,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(44.56041568372934,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(75.68151004559415,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(106.80260440745894,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(137.92369876932372,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t773234436423487aa25cd07e95a8e96b"><clipPath id="t9dbd6ec423f04011be84315ae503d27b"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#t9dbd6ec423f04011be84315ae503d27b)"><g class="toytree-mark-Toytree" id="tfe32cac8911d4bb496bff689370d4482"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 105.7 194.4 L 105.7 221.7 L 155.5 221.7" id="4,0" style=""></path><path d="M 105.7 194.4 L 105.7 167.2 L 199.0 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 155.5 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 93.2 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 105.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(155.475,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(155.475,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(93.2331,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-63.791" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating lengths</text></g></g><g class="toyplot-coordinates-Cartesian" id="t9c95194ccf2047b98089ce8699500a2f"><clipPath id="t8b607a1402934b4ca5885c8fedec1109"><rect x="256.66666666666663" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t8b607a1402934b4ca5885c8fedec1109)"></g><g class="toyplot-coordinates-Axis" id="t4440cda3ca464ad4bc235fb339735be3" transform="translate(256.66666666666663,245.06639780609774)"><line x1="0.9908835771186187" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="6.57841548639716" y1="0" x2="6.57841548639716" y2="-5.0" style=""></line><line x1="39.07169101535542" y1="0" x2="39.07169101535542" y2="-5.0" style=""></line><line x1="71.56496654431369" y1="0" x2="71.56496654431369" y2="-5.0" style=""></line><line x1="104.05824207327198" y1="0" x2="104.05824207327198" y2="-5.0" style=""></line><line x1="136.55151760223023" y1="0" x2="136.55151760223023" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(6.57841548639716,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(39.07169101535542,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(71.56496654431369,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(104.05824207327198,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(136.55151760223023,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t5fa13516991a45db8c35990749092226"><clipPath id="t4297ac1e1c12420a900c220364d96427"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t4297ac1e1c12420a900c220364d96427)"><g class="toytree-mark-Toytree" id="t9a309f93243947718f78151c6cee9b24"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 328.5 194.4 L 328.5 221.7 L 378.5 221.7" id="4,0" style=""></path><path d="M 328.5 194.4 L 328.5 167.2 L 425.7 167.2" id="4,1" style=""></path><path d="M 257.7 121.9 L 257.7 112.8 L 377.8 112.8" id="5,2" style=""></path><path d="M 257.7 121.9 L 257.7 58.3 L 312.5 58.3" id="5,3" style=""></path><path d="M 257.7 121.9 L 257.7 194.4 L 328.5 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(378.462,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(377.801,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(312.465,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-57.967000000000006" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fixed parameters</text></g></g><g class="toyplot-coordinates-Cartesian" id="t619c1d01fe7f43c6a99a9b6c636c98f3"><clipPath id="t0e64971950b74434b085606f48f424c3"><rect x="483.3333333333333" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t0e64971950b74434b085606f48f424c3)"></g><g class="toyplot-coordinates-Axis" id="tf8009071d49c4c3d97c5ea84cadc9875" transform="translate(483.3333333333333,245.06639780609774)"><line x1="0.9908835771186414" y1="0" x2="169.04479313118853" y2="0" style=""></line><g><line x1="14.40257938697638" y1="0" x2="14.40257938697638" y2="-5.0" style=""></line><line x1="45.3310221358188" y1="0" x2="45.3310221358188" y2="-5.0" style=""></line><line x1="76.25946488466123" y1="0" x2="76.25946488466123" y2="-5.0" style=""></line><line x1="107.18790763350367" y1="0" x2="107.18790763350367" y2="-5.0" style=""></line><line x1="138.11635038234607" y1="0" x2="138.11635038234607" y2="-5.0" style=""></line><line x1="169.04479313118853" y1="0" x2="169.04479313118853" y2="-5.0" style=""></line></g><g><g transform="translate(14.40257938697638,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(45.3310221358188,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(76.25946488466123,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(107.18790763350367,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(138.11635038234607,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.04479313118853,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t14f25b5a291840b78aa57202d87b2617"><clipPath id="tf7bff18d8cde4aa7aeabd714c5302fc4"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#tf7bff18d8cde4aa7aeabd714c5302fc4)"><g class="toytree-mark-Toytree" id="t849dfc2422f448d1bf7197742c6643d2"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 556.5 194.4 L 556.5 221.7 L 605.0 221.7" id="4,0" style=""></path><path d="M 556.5 194.4 L 556.5 167.2 L 652.4 167.2" id="4,1" style=""></path><path d="M 484.3 121.9 L 484.3 112.8 L 604.6 112.8" id="5,2" style=""></path><path d="M 484.3 121.9 L 484.3 58.3 L 536.6 58.3" id="5,3" style=""></path><path d="M 484.3 121.9 L 484.3 194.4 L 556.5 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(605.018,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(604.644,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(536.599,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-73.13600000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated parameters</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t11d5d18272ca48cd8593c70759932a77";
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
        })(modules["toyplot.coordinates.Axis"],"ta0429d5fe0ae4d05883cc3ca148ef8db",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.028311783208163258, "min": -0.2715919806122449}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4440cda3ca464ad4bc235fb339735be3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.02711618519310779, "min": -0.26012273367228617}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf8009071d49c4c3d97c5ea84cadc9875",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.028488135789083234, "min": -0.2732837125100898}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Changing the substitution model can change the inferred lengths as well as the likelihood. The extra parameters allow a better fit to these observations, but that alone does not establish a better biological model. Finite sequences need not recover the generating values exactly, even on the correct topology.


```python
# Inspect estimates and flags after fitting, separately from the calls above.
joint_fit["parameters"].loc[
    :, ["initial", "fitted", "estimated", "at_bound", "locally_flat"]
].round(4)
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
      <th>initial</th>
      <th>fitted</th>
      <th>estimated</th>
      <th>at_bound</th>
      <th>locally_flat</th>
    </tr>
    <tr>
      <th>parameter</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>kappa</th>
      <td>2.00</td>
      <td>3.8998</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_A</th>
      <td>0.25</td>
      <td>0.3452</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_C</th>
      <td>0.25</td>
      <td>0.1574</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_G</th>
      <td>0.25</td>
      <td>0.1981</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_T</th>
      <td>0.25</td>
      <td>0.2994</td>
      <td>True</td>
      <td>False</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Compare likelihoods computed from exactly the same observed alignment.
print(f"Fixed parameters:     {fixed_fit['log_likelihood']:.3f}")
print(f"Estimated parameters: {joint_fit['log_likelihood']:.3f}")

# Reuse the fitted model with the fitted tree in a subsequent calculation.
rescored = toytree.infer.sequence_tree_loglikelihood(
    joint_fit["tree"], variable_alignment, model=joint_fit["fitted_model"],
)

# Confirm that the returned model reproduces the fitted score.
print(f"Rescored fit:          {rescored:.3f}")
```

    Fixed parameters:     -6954.788
    Estimated parameters: -6771.994
    Rescored fit:          -6771.994


`full=True` returns a reusable `fitted_model` and a parameter table alongside the tree and edge diagnostics. The starting model, tree, and alignment remain unchanged. To estimate only transition bias, use `fit_parameters=("kappa",)`; for HKY85 frequencies alone, use `fit_parameters=("base_frequencies",)`.

The optimizer tries the supplied values and a neutral model start, and retains the best solution that passes independent numerical checks. `kappa_bounds` defaults to `(0.001, 1000)` and `min_frequency` to `0.000001`. These are numerical constraints, not priors. Starting values outside the allowed region raise an error; frequencies being estimated must strictly exceed the floor. Boundary or locally flat estimates warn and are flagged. Two starts and local checks cannot guarantee a global maximum or supply confidence intervals.

The [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) accepts these options through `fit_kwargs` when using likelihood refinement. Its bootstrap still resamples and infers distance trees; it does not refit substitution parameters in every replicate.

Runtime depends on the number of taxa, unique site patterns, rate categories, and optimization steps. Analytic parameter gradients reduce work during optimization, but independent numerical verification still costs additional likelihood evaluations. Repeated columns compress well, so site count alone does not predict cost. The [joint-fitting reliability record](https://github.com/eaton-lab/toytree/tree/master/validation/joint_fit_reliability) reports complete-fit timings and unfinished larger cases; older gradient benchmarks describe the preceding verification implementation.

Branch-length verification reuses likelihood calculations for unchanged parts of the tree. Joint model and gamma-shape fits now use this cache too, rebuilding it at each fitted starting point. Parameter probes still use full pruning, and adaptive derivative checks, stationarity checks, and final full-tree rescoring remain in place. The cache trades temporary memory for speed; see the [joint verification performance study](https://github.com/eaton-lab/toytree/tree/master/validation/joint_fit_cache) for complete-fit comparisons and limits. The [earlier fixed-model study](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search/edge_cache) covers branch-only fits.

Full likelihood evaluations also use faster four-state normalization and bounded reuse of forward calculations for rate-mixture gradients. These changes retain the same numerical checks and do not expand search budgets. See the [pruning performance record](https://github.com/eaton-lab/toytree/tree/master/validation/joint_pruning) for measured costs, memory limits, and harder workloads.

### Check numerical verification

An optimizer reporting success is not enough to accept a fit. ToyTree separately checks the likelihood derivatives, feasible improvements, and stationarity. Joint fits refine numerical derivative steps until the estimates stabilize; this matters for short branches, where a coarse step can give a misleading derivative. These are numerical checks, not confidence estimates or evidence that the chosen model is biologically appropriate.



```python
# Inspect verification of the previously fitted tree and model.
verification = joint_fit["solver"]["verification"]
attempts = joint_fit["solver"]["attempts"]

# Display a compact summary rather than all coordinate checks.
print("Verification passed:", verification["passed"])
print("Parameter starts attempted:", len(attempts))
print("Failed starts:", len(joint_fit["solver"]["failed_starts"]))

```

    Verification passed: True
    Parameter starts attempted: 1
    Failed starts: 0


`solver["attempts"]` records the optimizer stages and checks for each starting point; `solver["verification"]` describes the selected fit. A rejected joint fit raises `ToytreeError` with structured `diagnostics`, distinguishing nonconvergence, derivative disagreement, unresolved numerical derivatives, and other failed checks. A failed check is not repaired simply by increasing the topology-search budget. The [joint-fitting reliability record](https://github.com/eaton-lab/toytree/tree/master/validation/joint_fit_reliability) documents reproducible failures, numerical fixes, and remaining limits.


## Fit F81, TN93, and GTR

The same fitter can estimate the remaining reversible model families. Select only the parameter groups you want to estimate; branch lengths are always fitted.

| Model | Available `fit_parameters` | Interpretation |
| --- | --- | --- |
| F81 | `"base_frequencies"` | Unequal equilibrium composition, equal exchangeabilities |
| TN93 | `"kappa"`, `"base_frequencies"` | Separate A↔G and C↔T ratios relative to transversions |
| GTR | `"exchangeabilities"`, `"base_frequencies"` | Five independent exchangeability ratios and unequal composition |

GTR has six exchangeabilities but their common multiplier is redundant with rate normalization. During estimation, G↔T is fixed to one and the other five rates are expressed relative to it. Branch lengths still measure expected substitutions per site. This reference choice does not assert that G↔T occurs at one event per unit time.

Here we simulate unequal exchangeabilities and frequencies under GTR, then fit F81, TN93, and GTR to the same alignment on the known topology. This isolates substitution-model flexibility; all sites share a rate in this example.


```python
# Define the generating history and rates in AC, AG, AT, CG, CT, GT order.
rate_tree = toytree.tree(
    "(((a:0.10,b:0.15):0.08,c:0.20):0.12,d:0.25,(e:0.12,f:0.18):0.10);"
)
rate_model = toytree.infer.NucleotideModel(
    "GTR", base_frequencies=[0.32, 0.18, 0.22, 0.28],
    exchangeabilities=[1.0, 4.0, 1.5, 0.5, 2.0, 0.8],
)

# Simulate a named Alignment from this known process.
rate_alignment = rate_tree.pcm.simulate_sequence_alignment(
    nsites=5000, model=rate_model, seed=31, return_type="alignment",
)

# Inspect the history before fitting its branch lengths and model parameters.
rate_tree.draw(
    layout="r", width=500, height=300,
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t499a87d33ee24b0f81926437b4d9ebb2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="300.0px" viewBox="0 0 500.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t02c546813982406b956a40a7564564d9"><g class="toyplot-coordinates-Cartesian" id="te533422ff40148c19a6691eea796dcb6"><clipPath id="ta69096b56d0744d09c63a4ba096f4058"><rect x="50.0" y="65.05432388438362" width="400.0" height="200.0"></rect></clipPath><g clip-path="url(#ta69096b56d0744d09c63a4ba096f4058)"></g><g class="toyplot-coordinates-Axis" id="t32cfc5deb92e4b95960bc61d64c75035" transform="translate(50.0,265.0543238843836)"><line x1="0.9966740295439388" y1="0" x2="377.29177891087124" y2="0" style=""></line><g><line x1="54.75311758401919" y1="0" x2="54.75311758401919" y2="-5.0" style=""></line><line x1="162.26600469296986" y1="0" x2="162.26600469296986" y2="-5.0" style=""></line><line x1="269.7788918019205" y1="0" x2="269.7788918019205" y2="-5.0" style=""></line><line x1="377.29177891087124" y1="0" x2="377.29177891087124" y2="-5.0" style=""></line></g><g><g transform="translate(54.75311758401919,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(162.26600469296986,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(269.7788918019205,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(377.29177891087124,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t90f78f25b5814812943bb858647c8849"><clipPath id="t7a852a5637364af388e09581ac5eb394"><rect x="35.0" y="35.0" width="430.0" height="230.0"></rect></clipPath><g clip-path="url(#t7a852a5637364af388e09581ac5eb394)"><g class="toytree-mark-Toytree" id="t1d3ce2cce60c4e97b9abedde056d12db"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 266.0 223.3 L 266.0 241.7 L 373.5 241.7" id="6,0" style=""></path><path d="M 266.0 223.3 L 266.0 205.0 L 427.3 205.0" id="6,1" style=""></path><path d="M 180.0 195.8 L 180.0 168.3 L 395.0 168.3" id="7,2" style=""></path><path d="M 51.0 134.7 L 51.0 131.7 L 319.8 131.7" id="9,3" style=""></path><path d="M 158.5 76.7 L 158.5 95.0 L 287.5 95.0" id="8,4" style=""></path><path d="M 158.5 76.7 L 158.5 58.3 L 352.0 58.3" id="8,5" style=""></path><path d="M 180.0 195.8 L 180.0 223.3 L 266.0 223.3" id="7,6" style=""></path><path d="M 51.0 134.7 L 51.0 195.8 L 180.0 195.8" id="9,7" style=""></path><path d="M 51.0 134.7 L 51.0 76.7 L 158.5 76.7" id="9,8" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(373.535,241.654)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.292,204.993)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(395.038,168.331)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(319.779,131.669)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(287.525,95.0074)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(352.033,58.3457)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t02c546813982406b956a40a7564564d9";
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
        })(modules["toyplot.coordinates.Axis"],"t32cfc5deb92e4b95960bc61d64c75035",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.021121394559999947, "min": -0.3509270275}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Fit frequencies while requiring equal exchangeabilities.
f81_start = toytree.infer.NucleotideModel("F81", base_frequencies=[0.25] * 4)
f81_fit = toytree.infer.fit_sequence_tree(
    rate_tree, rate_alignment, model=f81_start,
    fit_parameters=("base_frequencies",), full=True,
)

# Allow the two transition classes to have different exchangeabilities.
tn93_start = toytree.infer.NucleotideModel(
    "TN93", kappa=(2, 2), base_frequencies=[0.25] * 4,
)
tn93_fit = toytree.infer.fit_sequence_tree(
    rate_tree, rate_alignment, model=tn93_start,
    fit_parameters=("kappa", "base_frequencies"), full=True,
)

# Estimate all five GTR ratios as well as equilibrium frequencies.
gtr_start = toytree.infer.NucleotideModel(
    "GTR", exchangeabilities=[1] * 6, base_frequencies=[0.25] * 4,
)
gtr_fit = toytree.infer.fit_sequence_tree(
    rate_tree, rate_alignment, model=gtr_start,
    fit_parameters=("exchangeabilities", "base_frequencies"), full=True,
)
```


```python
# Compare fitted lengths on the same topology using independent scales.
toytree.mtree([f81_fit["tree"], tn93_fit["tree"], gtr_fit["tree"]]).draw(
    shape=(1, 3), layout="r", width=680, height=330,
    label=["F81", "TN93", "GTR"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t69aa0d85d4584b66aa2b446544502dc1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="330.0px" viewBox="0 0 680.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbe313a68727944e8be6deb5ea23c44f6"><g class="toyplot-coordinates-Cartesian" id="t5583b1a94f514c88bb2d3341dfd8c311"><clipPath id="t01ad05b9aa2a47a08fd5852d5e814c36"><rect x="30.0" y="65.0494845360825" width="186.66666666666666" height="210.0"></rect></clipPath><g clip-path="url(#t01ad05b9aa2a47a08fd5852d5e814c36)"></g><g class="toyplot-coordinates-Axis" id="teb3f8601a27c4f0eab5ddd48b5611515" transform="translate(30.0,275.0494845360825)"><line x1="0.9908835771186938" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="8.768292094005428" y1="0" x2="8.768292094005428" y2="-5.0" style=""></line><line x1="62.19379243973312" y1="0" x2="62.19379243973312" y2="-5.0" style=""></line><line x1="115.61929278546081" y1="0" x2="115.61929278546081" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(8.768292094005428,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(62.19379243973312,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(115.61929278546081,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t5a5136d9384943b2aa2e1ef4b03dcf92"><clipPath id="ta85eb6588efe422d982cf8048b914487"><rect x="20.0" y="40.0" width="206.66666666666666" height="230.0"></rect></clipPath><g clip-path="url(#ta85eb6588efe422d982cf8048b914487)"><g class="toytree-mark-Toytree" id="t2ce2182d27e14d8e9b88c481ce456b65"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 130.0 232.3 L 130.0 251.6 L 183.5 251.6" id="6,0" style=""></path><path d="M 130.0 232.3 L 130.0 213.0 L 199.0 213.0" id="6,1" style=""></path><path d="M 85.1 203.3 L 85.1 174.3 L 178.0 174.3" id="7,2" style=""></path><path d="M 31.0 138.9 L 31.0 135.7 L 150.8 135.7" id="9,3" style=""></path><path d="M 84.1 77.7 L 84.1 97.0 L 143.2 97.0" id="8,4" style=""></path><path d="M 84.1 77.7 L 84.1 58.4 L 174.4 58.4" id="8,5" style=""></path><path d="M 85.1 203.3 L 85.1 232.3 L 130.0 232.3" id="7,6" style=""></path><path d="M 31.0 138.9 L 31.0 203.3 L 85.1 203.3" id="9,7" style=""></path><path d="M 31.0 138.9 L 31.0 77.7 L 84.1 77.7" id="9,8" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(183.482,251.649)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,212.99)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(177.982,174.33)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(150.764,135.67)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(143.205,97.0103)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(174.382,58.3505)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-12.061" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">F81</text></g></g><g class="toyplot-coordinates-Cartesian" id="t314f22bb8bcf4ae293d532180fa3b553"><clipPath id="tc15914e147ae49a1b8176a379881aee2"><rect x="256.66666666666663" y="65.0494845360825" width="186.66666666666669" height="210.0"></rect></clipPath><g clip-path="url(#tc15914e147ae49a1b8176a379881aee2)"></g><g class="toyplot-coordinates-Axis" id="t1e139baf5ac94845a34201304124ea44" transform="translate(256.66666666666663,275.0494845360825)"><line x1="0.9908835771185924" y1="0" x2="169.04479313118856" y2="0" style=""></line><g><line x1="17.117712181282368" y1="0" x2="17.117712181282368" y2="-5.0" style=""></line><line x1="67.76007249791776" y1="0" x2="67.76007249791776" y2="-5.0" style=""></line><line x1="118.40243281455315" y1="0" x2="118.40243281455315" y2="-5.0" style=""></line><line x1="169.04479313118856" y1="0" x2="169.04479313118856" y2="-5.0" style=""></line></g><g><g transform="translate(17.117712181282368,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(67.76007249791776,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(118.40243281455315,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.04479313118856,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0eab8222d58c423aa8be95d1a47aef06"><clipPath id="ta1be98d998c64e159f458783e779256d"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="230.0"></rect></clipPath><g clip-path="url(#ta1be98d998c64e159f458783e779256d)"><g class="toytree-mark-Toytree" id="t325930a2bc714b389bb621b5a3294a9f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 357.7 232.3 L 357.7 251.6 L 409.8 251.6" id="6,0" style=""></path><path d="M 357.7 232.3 L 357.7 213.0 L 425.7 213.0" id="6,1" style=""></path><path d="M 312.9 203.3 L 312.9 174.3 L 404.5 174.3" id="7,2" style=""></path><path d="M 257.7 138.9 L 257.7 135.7 L 378.8 135.7" id="9,3" style=""></path><path d="M 309.5 77.7 L 309.5 97.0 L 368.2 97.0" id="8,4" style=""></path><path d="M 309.5 77.7 L 309.5 58.4 L 398.8 58.4" id="8,5" style=""></path><path d="M 312.9 203.3 L 312.9 232.3 L 357.7 232.3" id="7,6" style=""></path><path d="M 257.7 138.9 L 257.7 203.3 L 312.9 203.3" id="9,7" style=""></path><path d="M 257.7 138.9 L 257.7 77.7 L 309.5 77.7" id="9,8" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(409.756,251.649)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,212.99)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(404.497,174.33)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(378.849,135.67)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(368.222,97.0103)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(398.778,58.3505)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-17.115" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TN93</text></g></g><g class="toyplot-coordinates-Cartesian" id="t8c74477a8a8240628a34cfba1b121888"><clipPath id="tf84ebaaf58bd462294f9c5c9c5b6c627"><rect x="483.3333333333333" y="65.0494845360825" width="186.66666666666669" height="210.0"></rect></clipPath><g clip-path="url(#tf84ebaaf58bd462294f9c5c9c5b6c627)"></g><g class="toyplot-coordinates-Axis" id="tc7b6123a7ffc446fae349edc2a2e4283" transform="translate(483.3333333333333,275.0494845360825)"><line x1="0.9908835771186952" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="18.73121913231798" y1="0" x2="18.73121913231798" y2="-5.0" style=""></line><line x1="68.83574379860815" y1="0" x2="68.83574379860815" y2="-5.0" style=""></line><line x1="118.94026846489832" y1="0" x2="118.94026846489832" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(18.73121913231798,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(68.83574379860815,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(118.94026846489832,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta1d7eaae2e134d64b81aa72e64dd979f"><clipPath id="tc248d982072c44ed98ce44c758b33f80"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="230.0"></rect></clipPath><g clip-path="url(#tc248d982072c44ed98ce44c758b33f80)"><g class="toytree-mark-Toytree" id="tb89aaf809f924a8eb815efadb5329542"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 584.5 232.3 L 584.5 251.6 L 636.3 251.6" id="6,0" style=""></path><path d="M 584.5 232.3 L 584.5 213.0 L 652.4 213.0" id="6,1" style=""></path><path d="M 539.6 203.3 L 539.6 174.3 L 631.2 174.3" id="7,2" style=""></path><path d="M 484.3 138.9 L 484.3 135.7 L 605.8 135.7" id="9,3" style=""></path><path d="M 536.0 77.7 L 536.0 97.0 L 594.3 97.0" id="8,4" style=""></path><path d="M 536.0 77.7 L 536.0 58.4 L 625.0 58.4" id="8,5" style=""></path><path d="M 539.6 203.3 L 539.6 232.3 L 584.5 232.3" id="7,6" style=""></path><path d="M 484.3 138.9 L 484.3 203.3 L 539.6 203.3" id="9,7" style=""></path><path d="M 484.3 138.9 L 484.3 77.7 L 536.0 77.7" id="9,8" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(636.344,251.649)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,212.99)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(631.21,174.33)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(605.82,135.67)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(594.305,97.0103)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(625.023,58.3505)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-14.777000000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">GTR</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tbe313a68727944e8be6deb5ea23c44f6";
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
        })(modules["toyplot.coordinates.Axis"],"teb3f8601a27c4f0eab5ddd48b5611515",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.032984012169176305, "min": -0.3164121852622137}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1e139baf5ac94845a34201304124ea44",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.03479670660154747, "min": -0.3338011737096295}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc7b6123a7ffc446fae349edc2a2e4283",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.035170223952516635, "min": -0.33738428666287734}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The topology is unchanged, while the fitted lengths can adjust to compensate for different restrictions on substitution rates. Inspect the independent scales as well as branch proportions. GTR contains the generating process in this simulation, but finite data still give estimation error. More flexible models can improve likelihood by fitting noise; these fits alone do not select a biological model or validate the topology.


```python
# Display likelihoods only after the inference calls have completed.
pd.Series({
    "F81": f81_fit["log_likelihood"],
    "TN93": tn93_fit["log_likelihood"],
    "GTR": gtr_fit["log_likelihood"],
}, name="Log likelihood").round(3)
```




    F81    -26871.090
    TN93   -26127.926
    GTR    -26058.221
    Name: Log likelihood, dtype: float64




```python
# Compare known and fitted rates on the same GT=1 reference scale.
rate_estimates = gtr_fit["parameters"].loc[
    ["r_AC", "r_AG", "r_AT", "r_CG", "r_CT", "r_GT"],
    ["fitted", "estimated", "at_bound"],
].copy()
rate_estimates.insert(
    0, "generating", rate_model.exchangeabilities / rate_model.exchangeabilities[-1],
)

# The GT row is a reference constraint, not an estimated sixth rate.
rate_estimates.round(3)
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
      <th>generating</th>
      <th>fitted</th>
      <th>estimated</th>
      <th>at_bound</th>
    </tr>
    <tr>
      <th>parameter</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>r_AC</th>
      <td>1.250</td>
      <td>1.240</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>r_AG</th>
      <td>5.000</td>
      <td>5.237</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>r_AT</th>
      <td>1.875</td>
      <td>1.755</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>r_CG</th>
      <td>0.625</td>
      <td>0.657</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>r_CT</th>
      <td>2.500</td>
      <td>2.410</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>r_GT</th>
      <td>1.000</td>
      <td>1.000</td>
      <td>False</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



The `r_GT` row is fixed at one. The other rate ratios are fitted on a log scale within `exchangeability_bounds=(0.001, 1000)` by default. A common rescaling of all supplied starting rates leaves the fitted problem unchanged. TN93 instead reports `kappa_AG` and `kappa_CT`, each constrained by `kappa_bounds`. Starting values must satisfy the selected bounds; values are not silently clipped. Frequency constraints and numerical boundary warnings follow the earlier HKY85 example.

The returned `fitted_model` retains the estimated parameters and can be used directly for simulation or rescoring. All these selections also work with gamma-shape fitting and [gamma profiles](infer-site-rates.md#examine-how-well-alpha-is-determined). At every profile point, selected model parameters and branch lengths are reestimated; unselected parameters remain fixed. The [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) forwards these controls through `fit_kwargs`.

## Roots and unidentifiable lengths

For these stationary reversible models, moving the drawing root does not change the likelihood. The two halves of a binary drawing-root edge identify one sum, not two separate evolutionary lengths. The fitter estimates that sum and preserves its original nonnegative proportions (equal shares if both start at zero). Serial unary edges follow the same rule. Stored stems and edges above all observed tips are left unchanged.


```python
# Add a drawing root without changing the underlying unrooted tree.
rooted = altered.root("a")

# Fit the same observations and model on that representation.
rooted_fit = toytree.infer.fit_sequence_tree(
    rooted, alignment, model=model, full=True,
)

# Identify the two incoming edges adjacent to the drawing root.
basal_indices = [node.idx for node in rooted.treenode.children]
```


```python
# Show how one fitted split sum is allocated to the two basal edges.
rooted_fit["edges"].loc[
    basal_indices, ["group", "allocation", "group_length", "fitted_length"]
].round(4)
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
      <th>group</th>
      <th>allocation</th>
      <th>group_length</th>
      <th>fitted_length</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>0.5</td>
      <td>0.093</td>
      <td>0.0465</td>
    </tr>
    <tr>
      <th>5</th>
      <td>0</td>
      <td>0.5</td>
      <td>0.093</td>
      <td>0.0465</td>
    </tr>
  </tbody>
</table>
</div>



The two rows belong to the same fitted group. Their lengths add to the fitted group length; the allocation is inherited from the starting representation, not inferred evidence about where the root belongs.

## Uncertain and missing observations

Partial IUPAC codes such as R (A or G) use compatible-state likelihood sums by default. `ambiguity="missing"` instead ignores that observation. N, `?`, `.`, and gaps always permit all four bases. Columns are not deleted: a fully unknown column contributes exactly zero, while a partly observed column can still inform the likelihood. These sums differ from the fractional counting option in the [Mismatch and corrected distances](infer-sequence-distances.md).


```python
# Parse a small alignment to inspect each observation policy.
uncertain = toytree.Alignment.from_string(
    """>a
AR-N
>b
AGNN
>c
AYNN
>d
ATNN
""",
    format="fasta",
)

# Score partial codes using their compatible states.
partial = toytree.infer.sequence_tree_loglikelihood(
    reference, uncertain, model=model, full=True,
)

# Score the same columns while treating partial codes as missing.
missing = toytree.infer.sequence_tree_loglikelihood(
    reference, uncertain, model=model, ambiguity="missing", full=True,
)
```


```python
# Compare the site scores after evaluating both policies.
pd.DataFrame({
    "Compatible states": partial["site_log_likelihoods"],
    "Partial codes missing": missing["site_log_likelihoods"],
}).round(4)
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
      <th>Compatible states</th>
      <th>Partial codes missing</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>-2.0197</td>
      <td>-2.0197</td>
    </tr>
    <tr>
      <th>1</th>
      <td>-4.8569</td>
      <td>-3.7157</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0.0000</td>
      <td>0.0000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0.0000</td>
      <td>0.0000</td>
    </tr>
  </tbody>
</table>
</div>



The final two columns contain only unknown observations and therefore contribute zero under both policies. The policies score different observed information, so their raw likelihood difference does not choose a better ambiguity treatment. Conflicting observations connected entirely by zero-length branches instead have probability zero and log-likelihood `-inf`; this is a valid evaluation, while the fitter seeks a finite starting point.

## Scope and validation

Sites are independent under one stationary reversible substitution model, optionally with a [Rate variation among sites](infer-site-rates.md). Supply the returned `rate_mixture` when rescoring. Categories remain fixed unless `fit_alpha=True` selects the shape of a discrete-gamma mixture; see the site-rate tutorial for fitting and interpreting alpha. Category count and arbitrary category probabilities are not estimated. This implementation has no indel process, topology search, nonreversible models, or confidence intervals. Root location and some edge allocations remain unidentifiable. Gaps and masking can remove information and make apparently improved raw likelihoods misleading when developing alignment methods.

We tested pruning against exhaustive ancestral-state enumeration, pair likelihoods, and phangorn, checked branch derivatives and fitted lengths independently, and measured simulation recovery. See the [validation record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_tree) for reference fixtures, study results, and limitations.

The [parameter-fitting and performance record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_parameters) adds matched phangorn comparisons, multi-seed simulations, and differential checks against the previous likelihood evaluator. The [gradient validation record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_gradients) checks the analytic model scores against finite differences and independent matrix-exponential derivatives, and compares complete fits with the previous implementation. These checks establish numerical agreement under the tested assumptions, not universal accuracy or model adequacy.

For F81/TN93/GTR estimation, we checked analytical derivatives, constrained model reductions, independent phangorn likelihood fits, multi-seed recovery, and gamma/workflow integration. The [reversible-parameter validation record](https://github.com/eaton-lab/toytree/blob/master/validation/reversible_parameters/README.md) gives reference optimization details, tolerances, runtimes, and limitations.

## Optional compiled evaluation

For repeated fits, install the optional `toytree[acceleration]` extra and set the environment variable `TOYTREE_PRUNING_BACKEND=numba` before starting an analysis. This enables compiled full-tree likelihood and branch/model gradient calculations in scoring, fitting, and topology searches. Set it to `numpy` to restore the default. The separate `TOYTREE_NNI_BACKEND` option controls local topology proposals; neither setting enables the other.

The compiled evaluator reuses working arrays within a fit. It retains scaling, ambiguity and site-rate semantics, numerical verification, and the same optimizer controls. The first call has compilation or cache-loading overhead, and the compiler adds process memory, so a faster warmed fit does not guarantee a faster short analysis. An explicitly requested backend raises if its optional dependency is unavailable.

The [pruning and refitting performance record](https://github.com/eaton-lab/toytree/tree/master/validation/pruning_workspace) compares complete fits and searches, including larger alignments, rate mixtures, memory costs, and numerical agreement. The default remains NumPy.


An additional opt-in, `TOYTREE_BRANCH_BACKEND=coordinate`, enables compiled
single-edge optimization with cached directional likelihoods when fitting fixed
models on unrooted binary trees. It requires the same acceleration extra; use
`TOYTREE_PRUNING_BACKEND=numba` as well to accelerate full-tree checks. The default
branch optimizer remains `scipy`. Rooted trees, grouped edges, multifurcations,
and joint model-parameter estimation retain the general fitter. Unconverged
coordinate sweeps fall back to that fitter; every returned result must still
pass the existing independent derivative and optimality checks.

This backend adds temporary cache memory and compilation overhead. Its
[performance and compatibility record](https://github.com/eaton-lab/toytree/tree/master/validation/coordinate_backend)
compares complete fits and searches, rather than timing only a likelihood kernel.

## References

- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359): likelihood evaluation of sequence evolution on trees.
- [Schliep (2011)](https://doi.org/10.1093/bioinformatics/btq706): phangorn; its [pml documentation](https://klausvigo.github.io/phangorn/reference/pml.html) describes the independent reference calculations.
