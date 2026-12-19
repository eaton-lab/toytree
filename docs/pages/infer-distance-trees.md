<div class="nb-md-page-hook" aria-hidden="true"></div>

# Distance trees

`infer_distance_tree` turns aligned DNA into an unrooted tree by estimating pairwise distances, applying NJ or BIONJ, and optionally refining branch lengths and estimating bootstrap support. It is a straightforward starting point when you want a tree without likelihood topology search.

The defaults are JC69 corrected distances, BIONJ, and nonnegative least-squares lengths. Supply at least three taxa in an `Alignment` or another supported alignment input. Read files explicitly with `toytree.io.read_alignment`; see [Alignments](infer-alignments.md) for formats and selection.

<a id="infer-a-tree"></a>
## Quick Example

We simulate a short alignment so the generating history is known. For your own analysis, substitute a parsed alignment. The [simulation tutorial](infer-sequence-models.md) explains the generating model.


```python
import toytree
```

### Sequence Data (simulated)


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

### Infer tree

`full=True` retains diagnostics alongside the tree; without it, the method returns the ToyTree directly.


```python
# Infer the topology and lengths, retaining diagnostics.
result = toytree.infer.infer_distance_tree(alignment, full=True)

# Retrieve the tree inferred from all sites.
inferred = result["tree"]
```

### Plot trees


```python
# Compare the generating and inferred trees on independent scales.
toytree.mtree([reference, inferred]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, scale_bar=True,
    label=["Generating history", "Distance tree"],
);
```


<div class="toyplot" id="tfab6905a83d44b9da3a379fafea071a2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t09a10fae41954aa0a36c55854f8473e6"><g class="toyplot-coordinates-Cartesian" id="t225705a9956348149f2fe9691f42cf00"><clipPath id="tbe942d6b6ca04ccb9fe5fbd4a3275275"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#tbe942d6b6ca04ccb9fe5fbd4a3275275)"></g><g class="toyplot-coordinates-Axis" id="t8ee70cadb8534e21b45a0552b9e0980d" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113097" y1="0" x2="232.3088940124383" y2="0" style=""></line><g><line x1="18.12915561204295" y1="0" x2="18.12915561204295" y2="-5.0" style=""></line><line x1="60.965103292122016" y1="0" x2="60.965103292122016" y2="-5.0" style=""></line><line x1="103.80105097220108" y1="0" x2="103.80105097220108" y2="-5.0" style=""></line><line x1="146.63699865228017" y1="0" x2="146.63699865228017" y2="-5.0" style=""></line><line x1="189.47294633235921" y1="0" x2="189.47294633235921" y2="-5.0" style=""></line><line x1="232.3088940124383" y1="0" x2="232.3088940124383" y2="-5.0" style=""></line></g><g><g transform="translate(18.12915561204295,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(60.965103292122016,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(103.80105097220108,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(146.63699865228017,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(189.47294633235921,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.3088940124383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2ec9134d5ffd4d9da1121ce82372200b"><clipPath id="t6d0b7ac2f99a457394007ee80773af31"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t6d0b7ac2f99a457394007ee80773af31)"><g class="toytree-mark-Toytree" id="t1ba4437895f5469e94e5dcb09861b2b8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 133.8 194.4 L 133.8 221.7 L 202.3 221.7" id="4,0" style=""></path><path d="M 133.8 194.4 L 133.8 167.2 L 262.3 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 202.3 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 116.7 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 133.8 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(202.339,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(202.339,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(116.667,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-62.237" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating history</text></g></g><g class="toyplot-coordinates-Cartesian" id="t63a85b2c28fd4041b03db9d098293e2f"><clipPath id="t3ff0c50748194b9486ae08b1d6cf37c7"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t3ff0c50748194b9486ae08b1d6cf37c7)"></g><g class="toyplot-coordinates-Axis" id="t8fa93b8a3d914a5a8e1239518d85a56f" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400113089" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="3.3893069718870374" y1="0" x2="3.3893069718870374" y2="-5.0" style=""></line><line x1="49.173224379997286" y1="0" x2="49.173224379997286" y2="-5.0" style=""></line><line x1="94.95714178810755" y1="0" x2="94.95714178810755" y2="-5.0" style=""></line><line x1="140.74105919621783" y1="0" x2="140.74105919621783" y2="-5.0" style=""></line><line x1="186.52497660432806" y1="0" x2="186.52497660432806" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(3.3893069718870374,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(49.173224379997286,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(94.95714178810755,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(140.74105919621783,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.52497660432806,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t79618f29a2d049a983016eb357454b84"><clipPath id="t6a51ec793a174d268667566cb357e6c7"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t6a51ec793a174d268667566cb357e6c7)"><g class="toytree-mark-Toytree" id="tff9fed8f089d4745bcbce479a3b815b1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 433.7 194.4 L 433.7 221.7 L 552.3 221.7" id="4,0" style=""></path><path d="M 433.7 194.4 L 433.7 167.2 L 520.6 167.2" id="4,1" style=""></path><path d="M 321.0 121.9 L 321.0 112.8 L 485.7 112.8" id="5,2" style=""></path><path d="M 321.0 121.9 L 321.0 58.3 L 405.1 58.3" id="5,3" style=""></path><path d="M 321.0 121.9 L 321.0 194.4 L 433.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(520.581,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(485.745,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(405.13,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-43.96" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Distance tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t09a10fae41954aa0a36c55854f8473e6";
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
        })(modules["toyplot.coordinates.Axis"],"t8ee70cadb8534e21b45a0552b9e0980d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.020649836113919996, "min": -0.27116114688}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8fa93b8a3d914a5a8e1239518d85a56f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.019320218746100404, "min": -0.2537014165276371}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Compare estimate to known truth

The inferred tree recovers the generating tree's unrooted split, `{a, b} | {c, d}`. Swapping the displayed order of `a` and `b` does not change that relationship. Branch lengths estimate expected substitutions per site and differ slightly from the generating values because we simulated a finite sample of sites.

We can check topology with Robinson–Foulds (RF) distance and compare inferred tip-to-tip path lengths against the generating paths. These comparisons are possible because this is a simulation; the true tree would be unknown for empirical data.


```python
# Compare the inferred topology with the known generating topology.
rf = reference.distance.get_treedist_rf(inferred)

# Compare inferred path lengths with the generating distances.
true_distances = reference.distance.get_tip_distance_matrix(df=True)
truth_comparison = toytree.infer.distance_tree_diagnostics(inferred, true_distances)
```


```python
# Show topology disagreement and branch-length error separately.
print("RF distance to truth:", rf)
print("Path-length RMSE to truth:", round(truth_comparison["rmse"], 6))
```

    RF distance to truth: 0
    Path-length RMSE to truth: 0.022289


RF is zero because the estimated and generating trees have the same unrooted splits. Their branch lengths differ, giving a path-length RMSE to truth of 0.022289. **Both comparisons above require knowing the generating tree**, which is possible here because we simulated the data.

### Assess fit to the observed data

The **Distance RMSE** below is different: it is a fit diagnostic returned by `infer_distance_tree` and **does not require the true tree**. For each pair of tips, it compares the path length along the inferred tree with the evolutionary distance estimated from their aligned sequences. It squares these differences, averages them over all unordered pairs, and takes the square root.

Lower Distance RMSE means the tree fits that estimated distance matrix more closely; zero means all those distances are reproduced exactly. Its units are substitutions per site in this example. Use it with empirical data too, but do not interpret a low value as proof that the topology or model is correct, or compare different distance models solely by this value.


```python
# Inspect how closely the fitted paths reproduce the estimated distances.
print("Distance RMSE:", round(result["diagnostics"]["rmse"], 6))
```

    Distance RMSE: 0.001009


<a id="choose-distances-and-lengths"></a>
## Parameter options

### `method`: NJ or BIONJ

`method="bionj"` is the default; `method="nj"` selects neighbor joining. Both repeatedly join clusters to estimate an unrooted tree. BIONJ modifies NJ's distance-reduction step using a variance model for estimated distances. This can change the result for noisy distances, but does not guarantee a better tree for every dataset. See [NJ](infer-neighbor-joining.md) and [BIONJ](infer-bionj.md) for explanations and comparisons. UPGMA is available separately as [`matrix_to_upgma`](infer-upgma.md).

### `distance_method`: how distances are estimated

`distance_method="correction"` applies an analytical correction (JC69 by default). `distance_method="likelihood"` estimates pairwise distances numerically under a likelihood model. See [corrected distances](infer-sequence-distances.md) and [likelihood distances](infer-sequence-likelihood.md) for their assumptions.

### `distance_kwargs`: model and observation settings

Pass settings for the selected distance estimator in this dictionary. For example, the call below selects NJ and K80 corrected distances. Observation settings include how missing and ambiguous sites are handled; see the relevant distance tutorial for supported choices.

For corrected distances, choose a [supported model name](infer-sequence-distances.md#compare-distance-models): `"p"`, `"JC69"`, `"K80"`, `"F81"`, or `"TN93"`. The correction estimates evolutionary distance from the observed sequence differences; K80, for example, uses transition and transversion proportions estimated from each pair. These estimates are calculated analytically from the data. F81 and TN93 use empirical base frequencies by default; see [base-composition options](infer-sequence-distances.md#unequal-base-composition) for controlling their estimation.


```python
# Use NJ with K80 corrected distances.
nj_tree = toytree.infer.infer_distance_tree(
    alignment, method="nj", distance_kwargs={"model": "K80"},
)
```

### `branch_lengths`: retain or refine lengths

Length refinement keeps the inferred relationships fixed. Likelihood refinement can estimate model parameters along with branch lengths. NJ and BIONJ estimate lengths as they join clusters; with noisy distances, these initial estimates need not give the best overall fit on the resulting topology and can include negative lengths.

Use the default distance refinement to fit all lengths jointly to the estimated distance matrix while requiring nonnegative lengths. Choose likelihood refinement to fit lengths directly to the alignment under a substitution model; this uses a different fitting criterion and adds computation. Retain the joining lengths when you want the original NJ/BIONJ result or want to avoid the extra fitting step. Refinement may make little difference when the initial estimates already fit well, and it cannot correct an incorrect topology.

| Length option | When to use it |
| --- | --- |
| `branch_lengths="distance"` (default) | Fit nonnegative lengths to the estimated distance matrix. |
| `branch_lengths="joining"` | Inspect raw NJ/BIONJ estimates, including possible negative lengths. |
| `branch_lengths="likelihood"` | Refine lengths on the same topology under the selected `model`. |

### `model`: model for likelihood stages

For `distance_method="likelihood"` or `branch_lengths="likelihood"`, supply a model name such as `"JC69"`, `"K80"`, or `"GTR+G"`. Supported model parameters are estimated automatically. A `NucleotideModel` can supply starting values; use [`fixed_parameters`](infer-likelihood-trees.md#fixed_parameters-hold-selected-parameters-fixed) to hold selected groups fixed. Likelihood distances use one shared model fitted on a preliminary JC69/BIONJ tree. Final length refinement jointly fits lengths and model parameters on the distance topology, starting from that earlier fit when present.


```python
# Refine lengths under the supplied model while keeping the topology fixed.
refined = toytree.infer.infer_distance_tree(
    alignment, branch_lengths="likelihood", model="JC69", full=True,
)
```

### `fit_kwargs`: refinement controls

Use `fit_kwargs` for optimization controls. Select the model and fixed parameter groups with the top-level arguments. Inspect `fitting` and `warnings` in the full result. The [fitting tutorial](infer-sequence-tree.md) explains optimization and verification; the [distance-fitting tutorial](infer-distance-fit.md) explains least squares and residuals.

### `full`: return diagnostics

The default `full=False` returns a ToyTree. Use `full=True` to retain the tree together with estimated distances, diagnostics, fitting details, bootstrap results, settings, and warnings, as in the quick example.

<a id="add-bootstrap-support"></a>
### `nreplicates` and `seed`: add bootstrap support

Start by checking the all-site analysis, then increase `nreplicates` to resample alignment columns. The small count here demonstrates the interface; use enough replicates to assess stability for your analysis.

A replicate can fail if resampling removes all comparable sites for a taxon pair, produces a saturated distance correction, or causes numerical estimation to fail. Such a draw cannot supply a valid tree. A valid replicate with a different topology is not a failure: it contributes normally to the support calculation.


```python
# Repeat distance inference on 20 resampled alignments.
supported = toytree.infer.infer_distance_tree(
    alignment, nreplicates=20, seed=12, full=True,
)

# Inspect the number of replicates contributing to support.
print("Successful resamples:", supported["bootstrap"]["n_successful"])
print("Failed resamples:", supported["bootstrap"]["n_failed"])
```

    Successful resamples: 20
    Failed resamples: 0



```python
# Draw the all-site tree and label its internal split support.
tree = supported["tree"]
canvas, axes, mark = tree.draw(
    layout="r", width=500, height=280, scale_bar=True,
    tip_labels_style={"font-size": 14},
)
tree.annotate.add_edge_labels(
    axes, labels="support", mask=(False, True, False),
    font_size=14, color="black", yshift=-12,
);
```


<div class="toyplot" id="ta412c6a34a0949a48cd9f4329519fa2f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="280.0px" viewBox="0 0 500.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tffb86aa62d6344ae965655b90d8da47d"><g class="toyplot-coordinates-Cartesian" id="td16dc82dd7ea475ab38a8bc211838189"><clipPath id="td40dc8f7a18642fab04ad5b6f3c2a605"><rect x="50.0" y="65.06639780609774" width="400.0" height="180.0"></rect></clipPath><g clip-path="url(#td40dc8f7a18642fab04ad5b6f3c2a605)"></g><g class="toyplot-coordinates-Axis" id="td9fb81ae3c6740a7af14fbeb5d269a72" transform="translate(50.0,245.06639780609774)"><line x1="0.9966740295439104" y1="0" x2="377.29177891087124" y2="0" style=""></line><g><line x1="4.892026763955435" y1="0" x2="4.892026763955435" y2="-5.0" style=""></line><line x1="79.37197719333858" y1="0" x2="79.37197719333858" y2="-5.0" style=""></line><line x1="153.85192762272177" y1="0" x2="153.85192762272177" y2="-5.0" style=""></line><line x1="228.33187805210494" y1="0" x2="228.33187805210494" y2="-5.0" style=""></line><line x1="302.81182848148813" y1="0" x2="302.81182848148813" y2="-5.0" style=""></line><line x1="377.29177891087124" y1="0" x2="377.29177891087124" y2="-5.0" style=""></line></g><g><g transform="translate(4.892026763955435,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(79.37197719333858,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(153.85192762272177,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(228.33187805210494,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(302.81182848148813,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(377.29177891087124,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td36f07c06b8f4de2bf3e5f2020053f08"><clipPath id="tbe68955166034b60886481e9d239ff99"><rect x="35.0" y="35.0" width="430.0" height="210.0"></rect></clipPath><g clip-path="url(#tbe68955166034b60886481e9d239ff99)"><g class="toytree-mark-Toytree" id="t7714ef54cd5a4da7b09a10e7656b6023"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 234.3 194.4 L 234.3 221.7 L 427.3 221.7" id="4,0" style=""></path><path d="M 234.3 194.4 L 234.3 167.2 L 375.7 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 319.0 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 187.9 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 234.3 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(427.292,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(375.677,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(319.007,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(187.865,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toyplot-mark-Text" id="t0a5b6dd8c2f7427791e2a34475ee578a"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(142.6448009631311,194.44426520406518)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tffb86aa62d6344ae965655b90d8da47d";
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
        })(modules["toyplot.coordinates.Axis"],"td9fb81ae3c6740a7af14fbeb5d269a72",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.015244519470148673, "min": -0.253284123267908}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The labels are proportions of successful replicate trees containing each split. `tree` keeps the all-site topology and lengths; `bootstrap["consensus"]` is a separate summary that can omit its splits. Length or model refinement on the primary tree does not turn these into likelihood-search bootstrap replicates.

### `on_failure`: handle failed resamples

Failures raise by default. With `on_failure="report", full=True`, failures are retained and support is conditional on successful replicates. If none succeed, support is undefined and the consensus is `None`. See [bootstrap inference](infer-sequence-bootstrap.md) for interpretation, failure accounting, and computational planning.

<a id="results-and-validation"></a>
## Results: assess confidence

For empirical data, the true tree is unknown. Assess several kinds of evidence together:

- **Bootstrap support:** check split proportions, successful-replicate counts, and stability with more replicates. High support does not rule out systematic alignment or model errors.
- **Distance fit:** inspect the returned residuals and RMSE. Lower RMSE indicates closer agreement with the estimated distance matrix, not necessarily more accurate relationships.
- **Sensitivity:** compare reasonable models and NJ/BIONJ choices, and investigate relationships that change. Do not choose a distance model solely for its residual error.
- **Data and numerical quality:** inspect missing observations, alignment quality, warnings, and fitting or resampling failures before interpreting the tree.

The full result retains `tree`, `joining_tree`, `distances`, `diagnostics`, optional `fitting` and `bootstrap` results, `settings`, and `warnings`. Reporting bootstrap failures does not suppress an invalid primary distance matrix or a failed primary fit.

## Validation

We developed tests using known additive trees to check topology and path-length recovery, and controlled examples to verify branch-length fitting, unchanged inputs, and bootstrap split counts. Workflow tests compare the combined function with explicit component calls. See the [workflow validation record](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_workflow/README.md) and [distance-fitting validation](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_distance_fit/README.md).

Independent fixtures compare NJ and BIONJ with R's **ape 5.8.1** on 12 seven-taxon matrices. All NJ and BIONJ topologies agree; NJ path lengths agree to floating-point error, and BIONJ paths agree within the recorded tolerances in 11 cases. One tied BIONJ case has different length estimates because of numerical tie handling; it is documented rather than counted as a length agreement. See the [distance-inference validation record](https://github.com/eaton-lab/toytree/blob/master/validation/distance_inference/README.md) for the fixtures and limits. These checks do not establish universal recovery from empirical sequences.
