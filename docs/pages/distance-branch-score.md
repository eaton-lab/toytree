<div class="nb-md-page-hook" aria-hidden="true"></div>

# Branch-score distance

Use branch-score distance when branch lengths matter as well as relationships. The Kuhner–Felsenstein score compares lengths on the union of unrooted splits, treating a missing split as length zero. The result is the square root of the sum of squared differences.


```python
import toytree
import pandas as pd
```


```python
# Keep topology fixed and change one terminal length.
first = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
second = toytree.tree("((a:2,b:1):1,(c:1,d:1):1);")

# Draw the two trees side-by-side with their own scale bars.
toytree.mtree([first, second]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, label=["Original", "Longer a"],
    scale_bar=True,
);
```


<div class="toyplot" id="t46d650324d584a39a9fab98058aaf013" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t235924a4a13f45bd8b9a2fed923fc812"><g class="toyplot-coordinates-Cartesian" id="t80235397acdf4d788edf6f0eb119f63d"><clipPath id="t3752d97cfd36410598663ef399d44725"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t3752d97cfd36410598663ef399d44725)"></g><g class="toyplot-coordinates-Axis" id="tcdc26e23164e44a9aff5ab6920863a4d" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t71255f38ff4740158823f39924ebb206"><clipPath id="t75cb5e709a6d4180ac406df342eb7ed6"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t75cb5e709a6d4180ac406df342eb7ed6)"><g class="toytree-mark-Toytree" id="t06a120998c494265b866b4d38b5b5f53"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 194.4 L 146.7 221.7 L 262.3 221.7" id="4,0" style=""></path><path d="M 146.7 194.4 L 146.7 167.2 L 262.3 167.2" id="4,1" style=""></path><path d="M 146.7 85.6 L 146.7 112.8 L 262.3 112.8" id="5,2" style=""></path><path d="M 146.7 85.6 L 146.7 58.3 L 262.3 58.3" id="5,3" style=""></path><path d="M 31.0 140.0 L 31.0 194.4 L 146.7 194.4" id="6,4" style=""></path><path d="M 31.0 140.0 L 31.0 85.6 L 146.7 85.6" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="t4d68d308ef844e3d90e5a2f920a5c311"><clipPath id="t01ed60dfb25d4cd3b8ed3d65f634838e"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t01ed60dfb25d4cd3b8ed3d65f634838e)"></g><g class="toyplot-coordinates-Axis" id="ta3cd2e9c6c374d598eb32a3f17ab61ff" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400112852" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400112852" y1="0" x2="0.9947765400112852" y2="-5.0" style=""></line><line x1="78.09948236415362" y1="0" x2="78.09948236415362" y2="-5.0" style=""></line><line x1="155.20418818829594" y1="0" x2="155.20418818829594" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400112852,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(78.09948236415362,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(155.20418818829594,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2db62adb778f4562b4ae3013081a5120"><clipPath id="t973aae0eb80b46c986416debfb8ecefa"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t973aae0eb80b46c986416debfb8ecefa)"><g class="toytree-mark-Toytree" id="td08f6e077b1e4061aa8e41557ebaa9d0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 398.1 194.4 L 398.1 221.7 L 552.3 221.7" id="4,0" style=""></path><path d="M 398.1 194.4 L 398.1 167.2 L 475.2 167.2" id="4,1" style=""></path><path d="M 398.1 85.6 L 398.1 112.8 L 475.2 112.8" id="5,2" style=""></path><path d="M 398.1 85.6 L 398.1 58.3 L 475.2 58.3" id="5,3" style=""></path><path d="M 321.0 140.0 L 321.0 194.4 L 398.1 194.4" id="6,4" style=""></path><path d="M 321.0 140.0 L 321.0 85.6 L 398.1 85.6" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(475.204,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(475.204,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(475.204,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-29.560999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Longer a</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t235924a4a13f45bd8b9a2fed923fc812";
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
        })(modules["toyplot.coordinates.Axis"],"tcdc26e23164e44a9aff5ab6920863a4d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.15296174899199996, "min": -2.0086010880000003}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta3cd2e9c6c374d598eb32a3f17ab61ff",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.22944262348799993, "min": -3.0129016319999993}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## get_treedist_kf_branch_score

The terminal edge to `a` changes by one unit. All other corresponding lengths stay the same.


```python
# Compare topology alone using RF.
rf = first.distance.get_treedist_rf(second)

# Include branch lengths using branch-score distance.
branch_score = first.distance.get_treedist_kf_branch_score(second)
```


```python
# Display the computed scores together.
pd.Series({
    "RF": rf,
    "Branch score": branch_score,
})
```




    RF              0.0
    Branch score    1.0
    dtype: float64



RF is zero; branch-score distance is one. Terminal branches contribute, so this is not merely an internal-branch comparison. The units match the input lengths. Multiplying both trees' lengths by a common positive factor multiplies the score by that factor.

## Different topologies

Missing branches contribute their squared lengths. Two branches adjacent to a binary root represent a single unrooted split and their lengths are added.


```python
# Change the four-tip relationship while keeping the supplied lengths at one.
conflicting = toytree.tree("((a:1,c:1):1,(b:1,d:1):1);")
first.distance.get_treedist_kf_branch_score(conflicting)
```




    2.8284271247461903



Each tree contributes a different internal split of length two. Terminal splits match, so the score is `sqrt(2² + 2²)`, about 2.828.

## Roots and zero-length edges

Rerooting alone does not affect the score. Root stems do not separate tip sets and are excluded. Serial unary edges with the same split have their lengths added. Zero-length splits can differ topologically without changing branch score, so zero is not proof that every represented node is identical.

All nonroot lengths must be finite and nonnegative. Equivalent basal/unary lengths are summed with overflow checks, and an unrepresentable final distance raises an error. The method does not normalize tree heights or total tree length before comparison. Use comparable biological units; rescaling changes the question.

Use `toytree distance -i first.nwk -j second.nwk -m branch-score` for the equivalent [CLI workflow](cli-analysis.md#compare-trees).

## Validation

Independent edge-deletion calculations verify split ownership and length sums, including terminal edges, binary roots, unary chains, zero lengths, and rerooting. A recorded ape branch-score comparison uses equal terminal lengths because ape’s comparison omits terminal contributions. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/distance/README.md) for reproducible checks and their limits.

## References

[Kuhner and Felsenstein (1994)](https://doi.org/10.1093/oxfordjournals.molbev.a040126) introduce branch-score comparison in a simulation study of phylogenetic methods.
