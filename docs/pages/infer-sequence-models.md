<div class="nb-md-page-hook" aria-hidden="true"></div>

# Substitution models and simulation

A nucleotide substitution model describes changes along branches. `NucleotideModel` supplies the same numerical model to sequence simulation and fixed-topology likelihood calculations. Pairwise likelihood distances use equivalent named model options. Choosing a model is a biological and statistical assumption, not just a numerical setting.

| Model | Stationary frequencies | Relative exchangeabilities |
| --- | --- | --- |
| JC69 | Equal | All equal |
| K80 | Equal | One transition `kappa` |
| F81 | Supplied | All equal |
| HKY85 | Supplied | One transition `kappa` |
| TN93 | Supplied | Separate A–G and C–T `kappa` values |
| GTR | Supplied | Six values: AC, AG, AT, CG, CT, GT |

Transitions exchange A with G or C with T; other base changes are transversions. Exchangeabilities describe relative changes after accounting for stationary frequencies. Model objects require positive frequencies and rates and do not estimate them. K80/HKY85 default to `kappa=2`; TN93 defaults to `(2, 2)`.

The generator is normalized to one expected substitution per site per unit branch length at stationarity. Branch lengths therefore measure expected substitutions per site, not time. All these models are stationary and reversible, and these simulations use independent sites without indels or among-site rate variation.

To compare fitted model families while accounting for their different numbers of parameters, see [Compare substitution models](infer-sequence-comparison.md).


```python
import toytree
```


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
# Inspect a bounded preview rather than printing the whole alignment.
alignment
```




<div style="overflow-x:auto"><p><strong>DNA Alignment</strong> · 4 sequences × 2000 sites · 8,000 bytes</p><div>Sites (1-based): 1–30 … 1971–2000</div><div role="table" aria-label="Sites (1-based): 1–30 … 1971–2000" style="display:table;font-size:0.9em"><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">a</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">b</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">c</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span></span></div><div role="row" style="display:table-row"><span role="rowheader" title="" style="display:table-cell;padding:4px 12px 4px 0;font-weight:bold">d</span><span role="cell" style="display:table-cell;padding:4px 0;font-family:monospace;white-space:pre"><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#666">…</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#2766a3">C</span><span style="color:#996600">G</span><span style="color:#26733d">A</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span><span style="color:#2766a3">C</span><span style="color:#26733d">A</span><span style="color:#996600">G</span><span style="color:#ad3939">T</span><span style="color:#996600">G</span></span></div></div></div>




```python
# Display the history used to generate the aligned sequences.
reference.draw(
    layout="r", width=500, height=280,
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t3b518ea0782b48a0beae53a506a40798" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="280.0px" viewBox="0 0 500.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t386c1a40e44d4128b20d74b55b0cb51a"><g class="toyplot-coordinates-Cartesian" id="t056c605e065a478082ce748fa26d9eca"><clipPath id="t85a39782a285400499393dd1adb97372"><rect x="50.0" y="65.06639780609774" width="400.0" height="180.0"></rect></clipPath><g clip-path="url(#t85a39782a285400499393dd1adb97372)"></g><g class="toyplot-coordinates-Axis" id="tda1a69957bd04183ba1c2049bb5018e9" transform="translate(50.0,245.06639780609774)"><line x1="0.9966740295438771" y1="0" x2="377.29177891087124" y2="0" style=""></line><g><line x1="28.870385502234814" y1="0" x2="28.870385502234814" y2="-5.0" style=""></line><line x1="98.55466418396207" y1="0" x2="98.55466418396207" y2="-5.0" style=""></line><line x1="168.23894286568938" y1="0" x2="168.23894286568938" y2="-5.0" style=""></line><line x1="237.9232215474167" y1="0" x2="237.9232215474167" y2="-5.0" style=""></line><line x1="307.60750022914397" y1="0" x2="307.60750022914397" y2="-5.0" style=""></line><line x1="377.29177891087124" y1="0" x2="377.29177891087124" y2="-5.0" style=""></line></g><g><g transform="translate(28.870385502234814,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(98.55466418396207,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(168.23894286568938,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(237.9232215474167,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(307.60750022914397,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(377.29177891087124,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf0bb5f1f308b4a3f82f8a26decf74bd6"><clipPath id="tb2ce6a17284c45948eb281e701c6ea3f"><rect x="35.0" y="35.0" width="430.0" height="210.0"></rect></clipPath><g clip-path="url(#tb2ce6a17284c45948eb281e701c6ea3f)"><g class="toytree-mark-Toytree" id="t647892dadbb94e6c8619b1d266c33056"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 218.2 194.4 L 218.2 221.7 L 329.7 221.7" id="4,0" style=""></path><path d="M 218.2 194.4 L 218.2 167.2 L 427.3 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 329.7 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 190.4 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 218.2 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(329.734,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.292,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(329.734,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(190.365,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t386c1a40e44d4128b20d74b55b0cb51a";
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
        })(modules["toyplot.coordinates.Axis"],"tda1a69957bd04183ba1c2049bb5018e9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.016293647231999962, "min": -0.2707151355}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Every simulated column descends from one ancestral site, so the sequences are aligned and equally long. This same four-tip history, JC69 model, 2,000 sites, and seed 21 are used in the main inference workflow. A fixed seed makes an example reproducible; it does not remove sampling error.

## Unequal composition and transition bias


```python
# Specify a fixed model with unequal composition and transition bias.
hky = toytree.infer.NucleotideModel(
    "HKY85", base_frequencies=[0.4, 0.1, 0.2, 0.3], kappa=3,
)

# Calculate A/C/G/T transition probabilities across length 0.2.
transition = hky.transition_matrix(0.2)
```


```python
# Each row is a probability distribution over the destination base.
transition.round(4)
```




    array([[0.8504, 0.0161, 0.0853, 0.0483],
           [0.0644, 0.7728, 0.0322, 0.1307],
           [0.1706, 0.0161, 0.7651, 0.0483],
           [0.0644, 0.0436, 0.0322, 0.8599]])



These probabilities sum to one along each row. They include the possibility of repeated, unobserved substitutions; observed mismatches alone need not equal evolutionary distance. [Mismatch and corrected distances](infer-sequence-distances.md) explains analytical corrections, while [Likelihood-based distances](infer-sequence-likelihood.md) explains fitting distance under fixed parameters and empirical composition plug-ins.

## Retain simulated ancestors


```python
# Retain generating states as well as the tip Alignment.
simulation = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=hky, seed=21, return_type="alignment", full=True,
)
```


```python
# Show only node identifiers and a short sequence excerpt.
ancestors = simulation["ancestral_sequences"].copy()
ancestors["sequence"] = ancestors["sequence"].str[:36]
ancestors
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
      <th>name</th>
      <th>sequence</th>
    </tr>
    <tr>
      <th>node_idx</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>4</th>
      <td></td>
      <td>TGTAGTCATGAGTGTGAATACGTGACTGCATATCGA</td>
    </tr>
    <tr>
      <th>5</th>
      <td></td>
      <td>TGTAGTCATGAGTATGAATACGCAACTGCATATCGA</td>
    </tr>
  </tbody>
</table>
</div>



These ancestral states are simulated truth, not inferred reconstructions. The root is drawn from the stationary distribution; a stored root stem is ignored. Without `full=True`, the simulator returns sequences directly. Its default return type is a dictionary; `return_type="alignment"` enables compact previews and column selection.

## Variation among sites

A substitution model describes relative changes among bases. A separate `SiteRateMixture` allows some alignment columns to evolve faster than others while keeping one category per site across the tree. The [Rate variation among sites](infer-site-rates.md) demonstrates matched simulation, likelihood distances, and fixed-topology fitting, including the distinction from rate variation among branches.

## Interpretation and validation

Simulation lets us test recovery under controlled assumptions and study failures when assumptions differ. One favorable realization is insufficient evidence for universal accuracy. The [likelihood validation record](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_likelihood/README.md) and [whole-tree validation record](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_tree/README.md) describe numerical references and simulation studies. A discrete-gamma site-rate mixture is available separately. Models do not include nonstationarity, indels, or polymorphic genotypes.

[Felsenstein (1981)](https://doi.org/10.1007/BF01734359) develops nucleotide likelihood inference; [Hasegawa, Kishino and Yano (1985)](https://doi.org/10.1007/BF02101694) describes HKY85.
