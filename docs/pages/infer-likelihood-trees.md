<div class="nb-md-page-hook" aria-hidden="true"></div>

# Likelihood trees

`infer_likelihood_tree` estimates an unrooted tree from aligned DNA by building a distance starting tree, then searching alternative relationships under a nucleotide substitution model. Use it when you want topology and branch lengths assessed together by likelihood. It does not automatically select the model family or guarantee a global optimum.

Supply at least four taxa. See [Alignments](infer-alignments.md) to read your data; the example below uses simulated DNA with a known history.

<a id="infer-a-tree"></a>
## Quick Example


```python
import toytree
```

### Sequence Data (simulated)


```python
# Simulate homologous sites on a named reference tree.
reference = toytree.tree("((a:0.08,b:0.15):0.12,c:0.20,d:0.10);")

# Specify a fixed model for the generating process.
generating_model = toytree.infer.NucleotideModel("K80", kappa=2)

# Simulate aligned DNA directly into an Alignment object.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=generating_model, seed=21, return_type="alignment",
)
```

### Infer tree

Specify `model="K80"` to estimate kappa along with the topology and branch lengths. Only the model name is needed; the generating value is not supplied to inference. Use `full=True` to keep the fitted model and diagnostics alongside the inferred tree.


```python
# Search from a distance starting tree and estimate the K80 model parameters.
result = toytree.infer.infer_likelihood_tree(
    alignment, model="K80",
    full=True,
)
```

### Plot trees


```python
# Compare the generating and inferred trees on independent scales.
inferred = result["tree"]
toytree.mtree([reference, inferred]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, scale_bar=True,
    label=["Generating history", "Likelihood tree"],
);
```


<div class="toyplot" id="t3ff14feffc31425ab728a0088b67af63" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfd185da736c74c62a751a6e4123a658b"><g class="toyplot-coordinates-Cartesian" id="ta9b618a0d9084f5e98f2a4092a9e29a0"><clipPath id="td8d1cb69a8704592882b8eb3515b6d02"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#td8d1cb69a8704592882b8eb3515b6d02)"></g><g class="toyplot-coordinates-Axis" id="tf198517423d547fda72f4f69897152a1" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113097" y1="0" x2="232.3088940124383" y2="0" style=""></line><g><line x1="18.12915561204295" y1="0" x2="18.12915561204295" y2="-5.0" style=""></line><line x1="60.965103292122016" y1="0" x2="60.965103292122016" y2="-5.0" style=""></line><line x1="103.80105097220108" y1="0" x2="103.80105097220108" y2="-5.0" style=""></line><line x1="146.63699865228017" y1="0" x2="146.63699865228017" y2="-5.0" style=""></line><line x1="189.47294633235921" y1="0" x2="189.47294633235921" y2="-5.0" style=""></line><line x1="232.3088940124383" y1="0" x2="232.3088940124383" y2="-5.0" style=""></line></g><g><g transform="translate(18.12915561204295,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(60.965103292122016,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(103.80105097220108,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(146.63699865228017,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(189.47294633235921,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.3088940124383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te22d475637bf412db4af10f744cd38b5"><clipPath id="tc340fc7ed4d7477a9955b9374b1e483e"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tc340fc7ed4d7477a9955b9374b1e483e)"><g class="toytree-mark-Toytree" id="t72dcb87cd17b42df9be0901b2b2bb7cc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 133.8 194.4 L 133.8 221.7 L 202.3 221.7" id="4,0" style=""></path><path d="M 133.8 194.4 L 133.8 167.2 L 262.3 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 202.3 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 116.7 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 133.8 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(202.339,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(202.339,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(116.667,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-62.237" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating history</text></g></g><g class="toyplot-coordinates-Cartesian" id="t390878b694f24a46bbb4a55a828dad20"><clipPath id="t858ca9ee90064ee7a82ae41f5ec9dd34"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t858ca9ee90064ee7a82ae41f5ec9dd34)"></g><g class="toyplot-coordinates-Axis" id="t0d39c4dd3275418e8829107a3cabeefc" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400113335" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="1.3759603826026137" y1="0" x2="1.3759603826026137" y2="-5.0" style=""></line><line x1="47.56254710856974" y1="0" x2="47.56254710856974" y2="-5.0" style=""></line><line x1="93.74913383453689" y1="0" x2="93.74913383453689" y2="-5.0" style=""></line><line x1="139.93572056050405" y1="0" x2="139.93572056050405" y2="-5.0" style=""></line><line x1="186.1223072864712" y1="0" x2="186.1223072864712" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(1.3759603826026137,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(47.56254710856974,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(93.74913383453689,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(139.93572056050405,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.1223072864712,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t563f22c9c9e548a589e5fbc61ada48f7"><clipPath id="td0dd184186574e67886d50a5ba3f2908"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#td0dd184186574e67886d50a5ba3f2908)"><g class="toytree-mark-Toytree" id="t28adfffdfa20489782170aaaa350270e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 321.0 158.1 L 321.0 221.7 L 490.2 221.7" id="5,0" style=""></path><path d="M 321.0 158.1 L 321.0 167.2 L 403.6 167.2" id="5,1" style=""></path><path d="M 429.3 85.6 L 429.3 112.8 L 552.3 112.8" id="4,2" style=""></path><path d="M 429.3 85.6 L 429.3 58.3 L 514.4 58.3" id="4,3" style=""></path><path d="M 321.0 158.1 L 321.0 85.6 L 429.3 85.6" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(490.195,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(403.589,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(514.361,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-49.791000000000004" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Likelihood tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfd185da736c74c62a751a6e4123a658b";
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
        })(modules["toyplot.coordinates.Axis"],"tf198517423d547fda72f4f69897152a1",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.020649836113919996, "min": -0.27116114688}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0d39c4dd3275418e8829107a3cabeefc",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.019151778948860217, "min": -0.2514895670801205}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The panels compare the known generating tree with the inferred likelihood tree. Their display order can differ without changing the unrooted relationships. Lengths measure expected substitutions per site, and the drawing root has no ancestral interpretation.

### Compare estimate to known truth

Because the alignment is simulated, we can compare the estimate with its generating tree: RF distance measures disagreement in unrooted splits, while path-length RMSE measures differences in tip-to-tip distances. These accuracy checks require the known truth; they are unavailable for an empirical alignment.


```python
# Compare the estimated relationships with the generating topology.
rf = reference.distance.get_treedist_rf(inferred)

# Compare inferred paths with the generating branch lengths.
true_distances = reference.distance.get_tip_distance_matrix(df=True)
truth_comparison = toytree.infer.distance_tree_diagnostics(inferred, true_distances)

# Retrieve the fitted K80 transition/transversion rate ratio.
fitted_model = result["fitted_model"]
inferred_kappa = (
    fitted_model.exchangeabilities[1] / fitted_model.exchangeabilities[0]
)
generating_kappa = 2.0
kappa_error = abs(inferred_kappa - generating_kappa)
```


```python
# Display accuracy against the known simulation history.
print("RF distance to truth:", rf)
print("Path-length RMSE to truth:", round(truth_comparison["rmse"], 6))
print("Generating kappa:", generating_kappa)
print("Inferred kappa:", round(inferred_kappa, 4))
print("Absolute kappa error:", round(kappa_error, 4))
```

    RF distance to truth: 0
    Path-length RMSE to truth: 0.022617
    Generating kappa: 2.0
    Inferred kappa: 1.8886
    Absolute kappa error: 0.1114


The RF distance of zero means our inferred tree topology matches the true tree topology exactly, treating both as unrooted trees. RMSE measures differences in branch-length estimates through their resulting tip-to-tip path lengths. Here it is positive because the estimated lengths differ from the true lengths, even though the topology matches. Lower RMSE means closer agreement with the true path lengths.

The inferred kappa is **1.8886**, compared with the generating value of **2.0**: an absolute difference of **0.1114**, or about **5.6% below** the truth. A finite sample of 2,000 sites need not recover the generating parameter exactly. This comparison measures recovery in this simulation; it is not a confidence interval.

### Assess fit to the observed data

The returned log likelihood instead measures how well the tree and model explain the observed alignment. **It does not require knowing the true tree.** For the same alignment and model assumptions, a higher (less negative) log likelihood indicates a better fit. It is not an accuracy measure or a probability that the tree is correct. Comparing models with different numbers of fitted parameters requires accounting for complexity; see [model comparison](infer-sequence-comparison.md).

Check search completion separately from fit: a score can be verified even when a search stops before completing its requested checks.


```python
# Check the stopping status separately from the score.
summary = result["summary"]
print("Log likelihood:", round(summary["log_likelihood"], 3))
print("Search complete:", summary["search_complete"])
print("Stopping reason:", summary["stop_reason"])
```

    Log likelihood: -7090.949
    Search complete: True
    Stopping reason: coordinate_stall


<a id="choose-a-model-and-common-options"></a>
## Parameter options

### `model`: evolutionary assumptions

Specify a [supported substitution model](infer-sequence-models.md) by name, such as `"K80"` or `"GTR"`; JC69 is the default. The workflow estimates the model's supported parameters along with branch lengths. A `NucleotideModel` object can be supplied instead to specify parameter starting values; otherwise, default starting values are used. Parameters can be held fixed using the [`fixed_parameters` argument](#fixed_parameters-hold-selected-parameters-fixed) below. Keep the returned `fitted_model` together with its tree.

### `fixed_parameters`: hold selected parameters fixed

Parameters are estimated by default. To hold K80's kappa at a known value, supply that value in a model object and name the group in `fixed_parameters`. The example below fixes kappa at the generating value while still estimating topology and branch lengths.



```python
# Fix kappa while estimating the tree topology and branch lengths.
fixed_model = toytree.infer.NucleotideModel("K80", kappa=2)
fixed_fit = toytree.infer.infer_likelihood_tree(
    alignment, model=fixed_model, fixed_parameters=("kappa",),
    full=True,
)
```

Use `fixed_parameters="all"` to hold all substitution and site-rate parameters fixed. See [parameter fitting](infer-sequence-tree.md) for the parameter groups.

### `rate_mixture`: site-rate variation

Use `model="K80+G"` for four discrete-gamma categories with estimated shape, or supply a `SiteRateMixture` as `rate_mixture`. Gamma shape is estimated by default; custom category rates and weights remain fixed. See [site-rate variation](infer-site-rates.md).

### `search_kwargs`: search and fitting controls

Pass search budgets and numerical controls in this dictionary.

| Option in `search_kwargs` | Practical purpose |
| --- | --- |
| `max_evaluations` | Limit topology proposals. |
| `max_refits` | Limit refitting work during the search. |

Use larger budgets when the reported stopping reason shows that checks remain unfinished. Investigate numerical failures rather than assuming a larger budget will resolve them. See [topology search](infer-sequence-search.md) for how the search works and how to check sensitivity to starting trees.

<a id="read-completion-and-full-results"></a>
### `full`: return diagnostics

The default `full=False` returns a ToyTree. With `full=True`, the result also retains the distance `starting` result, detailed `search` report, `summary`, `fitted_model`, `rate_mixture`, optional `bootstrap`, and `settings`. `resolved_start` records whether starting polytomies were resolved with zero-length edges for the binary search; that arbitrary resolution does not establish branch support.

<a id="add-bootstrap-support"></a>
### `nreplicates` and `seed`: add bootstrap support

Set `nreplicates` to repeat the likelihood workflow on resampled alignment columns; the default zero skips resampling. `seed` makes those column draws reproducible. Each replicate receives its own search budget and begins with the original model settings, reestimating selected parameters.

A resample can fail if it loses comparable observations needed for the distance starting tree, yields undefined starting distances, or encounters a numerical fitting failure. A search can also be incomplete because it exhausts its budget. A valid, completed replicate with different relationships is not a failure: it contributes normally to support.


```python
# Demonstrate five likelihood-search resamples and retain failure reports.
supported = toytree.infer.infer_likelihood_tree(
    alignment, model="K80",
    nreplicates=5, seed=12, on_failure="report", full=True,
)

# Inspect how many replicates contributed to support.
print("Successful resamples:", supported["bootstrap"]["n_successful"])
print("Failed resamples:", supported["bootstrap"]["n_failed"])
```

    Successful resamples: 5
    Failed resamples: 0


Five replicates demonstrate the interface, not a stable support estimate. Support annotates the all-site tree without replacing its topology or lengths; a separate bootstrap consensus summarizes accepted replicate trees. Likelihood resampling can require substantially more work than distance resampling.

### `on_failure`: retain or raise failures

Failures raise by default. Use `on_failure="report", full=True` to retain replicate failure records and calculate support from accepted replicates. Check successful and failed counts before interpreting proportions. A failed primary analysis is not repaired by reporting bootstrap failures.

### `on_incomplete`: handle unfinished replicate searches

`on_incomplete="exclude"` is the default: incomplete searches are excluded, and trigger an error unless failure reporting is enabled. `on_incomplete="include"` allows eligible unfinished endpoints to contribute; their support then reflects unfinished searches. See [bootstrap inference](infer-sequence-bootstrap.md#bootstrap-the-likelihood-search) for acceptance rules and denominators.

## Results: assess confidence

For empirical data, assess several kinds of evidence together:

- **Fit:** compare log likelihoods on the same alignment under comparable model assumptions. A better fit does not prove the topology is correct.
- **Completion:** inspect `summary["search_complete"]` and `stop_reason`. Local completion does not establish a global optimum; a budget-limited endpoint needs further checking.
- **Support:** inspect bootstrap proportions, accepted-replicate counts, and stability with more replicates. High support does not rule out alignment or model errors.
- **Sensitivity:** examine reasonable model choices and starting trees using the [component search tools](infer-sequence-search.md). Retain each tree with its own fitted model and rate mixture.

Inspect warnings and numerical diagnostics before interpreting the result. Model comparison, optimization mechanics, and search strategies are covered in Tutorial rather than repeated here.

<a id="validation-and-limitations"></a>
## Validation

We test likelihood calculations against independent enumeration of ancestral states, derivatives against finite differences, and branch-length recovery on simulated trees with known parameters. Workflow tests check composition, unchanged inputs, and bootstrap accounting. See the [whole-tree likelihood validation](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_tree/README.md) and [release assessment](https://github.com/eaton-lab/toytree/tree/master/validation/inference_release).

Independent fixtures compare fixed-tree likelihoods and optimized lengths with R's **phangorn 2.12.1** under matched frequencies and exchangeabilities for six nucleotide models. A separate five-tip HKY fixture compares branch fits across all 15 unrooted binary topologies and checks that the search reaches the best exhaustive score for that fixture. See the [search validation record](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_search/README.md) for reference versions, tolerances, and limits. These checks establish numerical agreement on the tested cases, not guaranteed global optimality or accurate recovery for every empirical alignment.
