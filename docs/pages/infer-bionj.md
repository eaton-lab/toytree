<div class="nb-md-page-hook" aria-hidden="true"></div>

# BIONJ

BIONJ estimates an unrooted tree from distances using NJ's joining criterion and a variance-weighted rule for reducing the distance matrix after each join. Its approximation lets two joined clusters contribute unequally to the next round, rather than always averaging equally.

[Gascuel (1997)](https://pubmed.ncbi.nlm.nih.gov/9254330/) introduced this extension. It is useful when distances contain estimation error, but it does not guarantee a better topology or smaller residual for every dataset. Like [Neighbor joining](infer-neighbor-joining.md), it does not assume a clock or infer branch support.

For an alignment-to-tree workflow, see [Mismatch and corrected distances](infer-sequence-distances.md). To fit nonnegative lengths while preserving a topology, see [Fit branch lengths to distances](infer-distance-fit.md).


```python
import toytree
import numpy as np
```

## Compare reconstructions from perturbed distances

Start with known branch lengths and perturb their pairwise distances. This controlled example illustrates an imperfect distance estimate; these multiplicative perturbations are not a sequence-evolution likelihood model.


```python
# Create a known nonclocklike tree and retain names in its distance matrix.
truth = toytree.tree("((a:1,b:2):2,(c:1,d:3):1,e:2);")

# Measure exact pairwise distances while retaining taxon labels.
distances = truth.distance.get_tip_distance_matrix(df=True)
```


```python
# Perturb distances symmetrically, leaving the diagonal at zero.
rng = np.random.default_rng(42)
factors = rng.lognormal(0, 0.25, distances.shape)
observed = distances * (factors + factors.T) / 2

# Apply the two estimators to exactly the same input.
nj = toytree.infer.matrix_to_nj(observed)

# Apply the variance-weighted BIONJ reduction to the same matrix.
bionj = toytree.infer.matrix_to_bionj(observed)
```


```python
# Compare the two reconstructions of the same distance matrix.
toytree.mtree([nj, bionj]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14},
    label=['Neighbor joining', 'BIONJ'], scale_bar=True,
);
```


<div class="toyplot" id="t0f28fb0061a64cd7bd3f7aedb68896b8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t29049616ccf049c5bcedfa578786b0f8"><g class="toyplot-coordinates-Cartesian" id="t0f118b67e3f243eab1669890a6e49fac"><clipPath id="tda966b4bbfc846858516a3ccbd9df94b"><rect x="30.0" y="65.06639780609777" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#tda966b4bbfc846858516a3ccbd9df94b)"></g><g class="toyplot-coordinates-Axis" id="t0be7f59fde164b02b225cac6ef4e1737" transform="translate(30.0,245.06639780609777)"><line x1="0.9947765400113485" y1="0" x2="232.3088940124383" y2="0" style=""></line><g><line x1="31.63062961281347" y1="0" x2="31.63062961281347" y2="-5.0" style=""></line><line x1="131.96976181262588" y1="0" x2="131.96976181262588" y2="-5.0" style=""></line><line x1="232.3088940124383" y1="0" x2="232.3088940124383" y2="-5.0" style=""></line></g><g><g transform="translate(31.63062961281347,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(131.96976181262588,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(232.3088940124383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te3afbbf0e2e14bb99e574893cd2127a7"><clipPath id="tb2b92fe9c9884f7384d120f8813fff7b"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tb2b92fe9c9884f7384d120f8813fff7b)"><g class="toytree-mark-Toytree" id="t2a4a1b67720344c189035c4faa58904f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 31.0 153.6 L 31.0 221.7 L 101.3 221.7" id="7,0" style=""></path><path d="M 127.2 160.4 L 127.2 180.8 L 163.0 180.8" id="5,1" style=""></path><path d="M 127.2 160.4 L 127.2 140.0 L 203.7 140.0" id="5,2" style=""></path><path d="M 125.9 78.8 L 125.9 99.2 L 201.5 99.2" id="6,3" style=""></path><path d="M 125.9 78.8 L 125.9 58.3 L 262.3 58.3" id="6,4" style=""></path><path d="M 31.0 153.6 L 31.0 160.4 L 127.2 160.4" id="7,5" style=""></path><path d="M 31.0 153.6 L 31.0 78.8 L 125.9 78.8" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(101.292,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(162.992,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(203.725,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(201.522,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-55.615" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Neighbor joining</text></g></g><g class="toyplot-coordinates-Cartesian" id="t14a38c7af4df4298b8385c3f6627e672"><clipPath id="tc53691110d544b2b94036453a947c7aa"><rect x="320.0" y="65.06639780609777" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#tc53691110d544b2b94036453a947c7aa)"></g><g class="toyplot-coordinates-Axis" id="t225540841d974f98802aa6b7403e9c7f" transform="translate(320.0,245.06639780609777)"><line x1="0.9947765400113574" y1="0" x2="232.3088940124383" y2="0" style=""></line><g><line x1="31.290180818118444" y1="0" x2="31.290180818118444" y2="-5.0" style=""></line><line x1="131.79953741527837" y1="0" x2="131.79953741527837" y2="-5.0" style=""></line><line x1="232.3088940124383" y1="0" x2="232.3088940124383" y2="-5.0" style=""></line></g><g><g transform="translate(31.290180818118444,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(131.79953741527837,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(232.3088940124383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td77304e68d4446c08e32d39c756b0308"><clipPath id="t6a1d5d8438ae45f689a8553d01f02859"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t6a1d5d8438ae45f689a8553d01f02859)"><g class="toytree-mark-Toytree" id="t6ba70c3ce27c4cca81f1b65bc2fe9b88"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 415.1 201.2 L 415.1 221.7 L 491.8 221.7" id="5,0" style=""></path><path d="M 415.1 201.2 L 415.1 180.8 L 451.0 180.8" id="5,1" style=""></path><path d="M 417.6 119.6 L 417.6 140.0 L 552.3 140.0" id="6,2" style=""></path><path d="M 417.6 119.6 L 417.6 99.2 L 495.2 99.2" id="6,3" style=""></path><path d="M 321.0 126.4 L 321.0 58.3 L 391.6 58.3" id="7,4" style=""></path><path d="M 321.0 126.4 L 321.0 201.2 L 415.1 201.2" id="7,5" style=""></path><path d="M 321.0 126.4 L 321.0 119.6 L 417.6 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(491.827,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(451.026,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(495.213,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(391.596,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-21.392" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BIONJ</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t29049616ccf049c5bcedfa578786b0f8";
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
        })(modules["toyplot.coordinates.Axis"],"t0be7f59fde164b02b225cac6ef4e1737",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3526262505904901, "min": -4.630474450383429}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t225540841d974f98802aa6b7403e9c7f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.35202903662924406, "min": -4.622632198184872}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Different branch proportions reflect the different reduction rules. The arbitrary drawing root is not an inferred ancestor. Compare path residuals separately from topology: neither is a confidence measure.


```python
# Compute each diagnostic result before formatting the comparison.
nj_fit = toytree.infer.distance_tree_diagnostics(nj, observed)

# Measure the BIONJ residuals against the same observations.
bionj_fit = toytree.infer.distance_tree_diagnostics(bionj, observed)

# Show root-mean-square residuals in distance units.
print("NJ:", nj_fit["rmse"])
print("BIONJ:", bionj_fit["rmse"])
```

    NJ: 0.19203765840771544
    BIONJ: 0.2020143451936482


## Options and interpretation

BIONJ shares [shared matrix requirements](infer-neighbor-joining.md#distance-matrices): at least three taxa, unique aligned labels, and `negative_edges="allow"` (preserve and warn) or `"raise"`. Initial variances equal the input distances. Mixing weights are bounded between zero and one; zero variance uses equal weights.

Ties follow a deterministic active-index order, with the merged cluster retaining the larger original index. Even the complementary joins at the final four clusters can yield different branch estimates under variance-weighted reduction. Thus tied implementations can agree on topology while differing in lengths. Our reference comparisons record this distinction explicitly.

## Validation

We developed numerical and structural tests to check matrix validation, taxon preservation, branch lengths, and distance recovery. Independent comparisons use ape and SciPy, alongside clocklike and nonclocklike simulations. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/master/validation/distance_inference/README.md) for results and limits.

## References

[Gascuel (1997)](https://doi.org/10.1093/oxfordjournals.molbev.a025808) describes the variance model and reduction equations. [ape's BIONJ documentation](https://search.r-project.org/CRAN/refmans/ape/html/bionj.html) describes the independent implementation used in validation.
