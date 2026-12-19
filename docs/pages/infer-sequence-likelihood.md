<div class="nb-md-page-hook" aria-hidden="true"></div>

# Likelihood-based distances

A substitution model describes how bases change along evolutionary branches. Given an aligned pair of sequences, `sequence_distance_matrix_ml` finds the evolutionary distance that makes those observations most likely **under a fixed model**. The result is a labeled matrix suitable for [Neighbor joining](infer-neighbor-joining.md) or [BIONJ](infer-bionj.md).

This extends the [Mismatch and corrected distances](infer-sequence-distances.md) to HKY85 and GTR and provides likelihood-based handling of uncertain bases. Only distance is fitted: frequencies and exchangeabilities are supplied or estimated beforehand and held fixed. It does not search for a topology or jointly estimate substitution parameters.


```python
import toytree
```

## Compare two fixed models

We simulate the same named four-tip history as the [Mismatch and corrected distances](infer-sequence-distances.md), using JC69, 2,000 sites, and seed 21. Both estimators below receive the resulting `Alignment` object. JC69 gives every base the same equilibrium frequency and every change the same exchangeability. HKY85 allows unequal equilibrium frequencies and a transition exchangeability `kappa` relative to transversions. This ratio is not the observed ratio of transition to transversion counts.


```python
# Specify the generating history in substitutions per site.
reference = toytree.tree("((a:0.08,b:0.15):0.12,c:0.20,d:0.10);")

# Use a fixed JC69 model for this controlled comparison.
model = toytree.infer.NucleotideModel("JC69")

# Simulate aligned DNA directly into an Alignment object.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=model, seed=21, return_type="alignment",
)
```


```python
# Fit distances while holding the JC69 model fixed.
jc69 = toytree.infer.sequence_distance_matrix_ml(alignment, full=True)

# Fit distances with a specified HKY85 composition and transition bias.
hky85 = toytree.infer.sequence_distance_matrix_ml(
    alignment, model="HKY85", kappa=3,
    base_frequencies={"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3},
    full=True,
)
```


```python
# Compare one pair after fitting each matrix.
print(f"a–d JC69:  {jc69['distances'].loc['a', 'd']:.4f}")
print(f"a–d HKY85: {hky85['distances'].loc['a', 'd']:.4f}")
```

    a–d JC69:  0.3086
    a–d HKY85: 0.3180


The two fitted distances use the same observations but different assumptions. Neither a smaller distance nor a more elaborate model establishes greater accuracy. Here JC69 matches the generating model; the chosen HKY85 parameters illustrate an alternative, rather than estimates from this alignment.


```python
# Infer unrooted relationships from each fitted distance matrix.
jc_tree = toytree.infer.matrix_to_bionj(jc69["distances"])

# Infer from the fixed HKY85 likelihood distances.
hky_tree = toytree.infer.matrix_to_bionj(hky85["distances"])

# Compare branch proportions using independent distance scales.
toytree.mtree([jc_tree, hky_tree]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    label=["JC69 distances", "Fixed HKY85 distances"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t95ab6c41a74347368d5a20e47ff3c905" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta4a6abdc30824b7895f628bcd2b43155"><g class="toyplot-coordinates-Cartesian" id="te91f1472f63544c59f784dd6602b924a"><clipPath id="t67d2d11d4e2e4a03a4301aee2f4f715f"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t67d2d11d4e2e4a03a4301aee2f4f715f)"></g><g class="toyplot-coordinates-Axis" id="tccf872559a50496d93af6ea91b503e74" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113474" y1="0" x2="232.30889401243834" y2="0" style=""></line><g><line x1="3.3893101478571976" y1="0" x2="3.3893101478571976" y2="-5.0" style=""></line><line x1="49.173226920773416" y1="0" x2="49.173226920773416" y2="-5.0" style=""></line><line x1="94.95714369368967" y1="0" x2="94.95714369368967" y2="-5.0" style=""></line><line x1="140.74106046660592" y1="0" x2="140.74106046660592" y2="-5.0" style=""></line><line x1="186.52497723952214" y1="0" x2="186.52497723952214" y2="-5.0" style=""></line><line x1="232.30889401243834" y1="0" x2="232.30889401243834" y2="-5.0" style=""></line></g><g><g transform="translate(3.3893101478571976,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(49.173226920773416,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(94.95714369368967,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(140.74106046660592,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.52497723952214,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243834,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t24182f8ac6734f03b8941d673a7946d4"><clipPath id="t6013999fe123427788e2e5b63f3575a4"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t6013999fe123427788e2e5b63f3575a4)"><g class="toytree-mark-Toytree" id="t140eebc6da764e3184aaa54ce6621f47"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 143.7 194.4 L 143.7 221.7 L 262.3 221.7" id="4,0" style=""></path><path d="M 143.7 194.4 L 143.7 167.2 L 230.6 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 195.9 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 115.0 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 143.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(230.581,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(195.92,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(114.955,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-50.967000000000006" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">JC69 distances</text></g></g><g class="toyplot-coordinates-Cartesian" id="t898a0f79636f427cb85f907539b56b6b"><clipPath id="t937dee48870b47439a87e5a2f2bb7962"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t937dee48870b47439a87e5a2f2bb7962)"></g><g class="toyplot-coordinates-Axis" id="t00827f11abfa48b89a5a8688c6d893ed" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400113437" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="13.857699399679573" y1="0" x2="13.857699399679573" y2="-5.0" style=""></line><line x1="57.54793832223131" y1="0" x2="57.54793832223131" y2="-5.0" style=""></line><line x1="101.23817724478309" y1="0" x2="101.23817724478309" y2="-5.0" style=""></line><line x1="144.92841616733483" y1="0" x2="144.92841616733483" y2="-5.0" style=""></line><line x1="188.61865508988657" y1="0" x2="188.61865508988657" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(13.857699399679573,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(57.54793832223131,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(101.23817724478309,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(144.92841616733483,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(188.61865508988657,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te03617c7e37f42b08eaf3f4127a17349"><clipPath id="t34872f6fe69349e189f93e6ceeae6484"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t34872f6fe69349e189f93e6ceeae6484)"><g class="toytree-mark-Toytree" id="ta8d408f5ea5543a182c95ef3d6d0ceeb"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 437.4 194.4 L 437.4 221.7 L 552.3 221.7" id="4,0" style=""></path><path d="M 437.4 194.4 L 437.4 167.2 L 520.8 167.2" id="4,1" style=""></path><path d="M 321.0 121.9 L 321.0 112.8 L 484.7 112.8" id="5,2" style=""></path><path d="M 321.0 121.9 L 321.0 58.3 L 400.3 58.3" id="5,3" style=""></path><path d="M 321.0 121.9 L 321.0 194.4 L 437.4 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(520.803,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(484.743,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(400.279,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-77.028" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fixed HKY85 distances</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "ta4a6abdc30824b7895f628bcd2b43155";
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
        })(modules["toyplot.coordinates.Axis"],"tccf872559a50496d93af6ea91b503e74",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.019320219014143977, "min": -0.2537014200474239}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t00827f11abfa48b89a5a8688c6d893ed",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.02024606230572706, "min": -0.2658590336668159}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Both reconstructions retain the unrooted split separating `a,b` from `c,d`, with different branch lengths. The displayed root does not establish an ancestor. Likelihood distances still need not fit one tree exactly; the [Fit branch lengths to distances](infer-distance-fit.md) explains a subsequent least-squares fit on a fixed topology.


```python
# Read convergence and the likelihood at each fitted distance.
hky85["pair_diagnostics"].loc[
    :, ["taxon1", "taxon2", "status", "log_likelihood"]
].head(4)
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
      <th>taxon1</th>
      <th>taxon2</th>
      <th>status</th>
      <th>log_likelihood</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>a</td>
      <td>b</td>
      <td>converged</td>
      <td>-4276.792603</td>
    </tr>
    <tr>
      <th>1</th>
      <td>a</td>
      <td>c</td>
      <td>converged</td>
      <td>-4831.518174</td>
    </tr>
    <tr>
      <th>2</th>
      <td>a</td>
      <td>d</td>
      <td>converged</td>
      <td>-4569.956897</td>
    </tr>
    <tr>
      <th>3</th>
      <td>b</td>
      <td>c</td>
      <td>converged</td>
      <td>-4887.105576</td>
    </tr>
  </tbody>
</table>
</div>



A `converged` status means the numerical fit passed its checks. `zero_distance` is also valid. The reported log-likelihood is the sum for retained observations, including equilibrium base probabilities. It is not a confidence score, and values from different retained site sets should not be compared as if they used the same data.

## Choose the fixed substitution model

See [Substitution models and simulation](infer-sequence-models.md) for the model comparison and branch-length units.

For unequal-frequency models, omitting `base_frequencies` estimates composition from usable observations across the alignment. `"pairwise"` estimates it from each pair's comparable sites; a vector or A/C/G/T mapping supplies it explicitly. Estimated frequencies are plug-in values, not likelihood-optimized parameters. All four frequencies and all exchangeabilities must be positive in this numerical implementation. Inspect `base_frequencies` in the full result to see exactly what each pair used.

Formula-based K80/TN93 distances and their fixed-parameter likelihood counterparts need not agree: the former use observed transition classes in a closed-form correction; the latter optimize distance under specified exchangeability ratios. JC69 has a matching analytical solution on unambiguous data.


```python
# Specify all six GTR exchangeabilities, keeping the same frequencies.
gtr = toytree.infer.sequence_distance_matrix_ml(
    alignment, model="GTR",
    base_frequencies=[0.3, 0.2, 0.2, 0.3],
    exchangeabilities=[1, 3, 1, 1, 2, 1], full=True,
)
```

## Uncertain bases in a likelihood

The default `ambiguity="likelihood"` sums over states compatible with a partial IUPAC code. R permits A or G. It represents uncertainty about an observation, not a polymorphic genotype. A likelihood contribution for R–R includes all four compatible state combinations, weighted by the substitution model.

This differs from assigning independent uniform bases and counting expected mismatches. The latter convention remains available through `sequence_distance_matrix(..., ambiguity="fractional")`.


```python
# Parse two identical rows with an uncertain first base.
uncertain = toytree.Alignment.from_string(
    """>first
RACGT
>second
RACGT
""",
    format="fasta",
)

# Sum over compatible states in the pairwise likelihood.
likelihood = toytree.infer.sequence_distance_matrix_ml(uncertain)

# Compare with fractional mismatch counting on the same observations.
fractional = toytree.infer.sequence_distance_matrix(
    uncertain, ambiguity="fractional",
)
```


```python
# Display the results of the two different observation conventions.
print("Likelihood distance:", likelihood.iloc[0, 1])
print("Fractional p-distance:", fractional.iloc[0, 1])
```

    Likelihood distance: 0.0
    Fractional p-distance: 0.1


The JC69 likelihood is maximized at distance zero here. Fractional counting instead gives distance 0.1 because R–R contributes half an expected mismatch across five sites. Neither operation treats R as a fifth nucleotide state.

Use `ambiguity="missing"` to remove partial observations. N, gaps, `?`, and `.` are always excluded from comparable pairs: with model parameters fixed, a fully unknown base provides no information about distance. Pairwise deletion retains usable sites for each pair; complete deletion retains columns usable in every row. Partial codes contribute uniform fractional weights only when estimating plug-in composition; the pair likelihood itself uses compatible-state sums.

<a id="inspect-a-numerical-model"></a>
## Numerical model objects

The [Substitution models and simulation](infer-sequence-models.md) demonstrates `NucleotideModel`, its transition probabilities, and sequence simulation. This page focuses on optimizing pairwise distances under those models.

## Undefined and boundary estimates

Some data do not identify a finite distance. All unknown observations give no comparable sites. A likelihood can be flat, or can keep improving as the distance grows. The method reports these cases explicitly rather than returning the largest permitted number as an estimate.

`max_distance` is the search ceiling in expected substitutions per site, default 10. It can be changed, but extending it does not cure saturation. An optimum indistinguishable from the ceiling is reported as `upper_boundary`. The search scans brackets before refining local candidates; convergence checks cannot prove global optimality for every possible input.


```python
# Parse a pair with an unbounded distance optimum.
boundary_alignment = toytree.Alignment.from_string(
    """>first
AAAA
>second
CCCC
""",
    format="fasta",
)

# Report the search boundary instead of treating it as a finite estimate.
boundary = toytree.infer.sequence_distance_matrix_ml(
    boundary_alignment, on_invalid="nan", full=True,
)
```

    /tmp/ipykernel_1379082/395431412.py:12: UserWarning: 1 invalid likelihood-distance pair(s); first: ('first', 'second', 'upper_boundary').
      boundary = toytree.infer.sequence_distance_matrix_ml(



```python
# Read the failure reason before considering tree inference.
boundary["invalid_pairs"]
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
      <th>taxon1</th>
      <th>taxon2</th>
      <th>reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>first</td>
      <td>second</td>
      <td>upper_boundary</td>
    </tr>
  </tbody>
</table>
</div>



The default would raise an error. With `on_invalid="nan"`, one summary warning accompanies off-diagonal NaNs and pair-level diagnostics. NJ/BIONJ require finite distances, so this matrix cannot be passed directly to them. A numerically valid but nearly flat fit can still be poorly determined; this first implementation does not provide confidence intervals.

## Limitations and validation

Models are stationary and reversible, with constant rates across sites. There is no gamma variation, joint parameter estimation, topology optimization, or genotype model. Alignment error and model misspecification can bias apparently well-converged estimates. [Bootstrap branch support](infer-sequence-bootstrap.md) assesses resampling stability, not those assumptions.

We tested generator invariants, analytical special cases, all compatible IUPAC state pairs, numerical failure reporting, and simulated distance recovery. Independent `phangorn::pml` likelihoods and R-optimized distances agree under matched fixed parameters and deletion policies. See the [validation record](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_likelihood/README.md) for versions, simulation results, and limitations.

## References

[Felsenstein (1981)](https://doi.org/10.1007/BF01734359) develops likelihood inference for nucleotide sequences. [Hasegawa, Kishino and Yano (1985)](https://doi.org/10.1007/BF02101694) describes HKY85. [phangorn's distance documentation](https://klausvigo.github.io/phangorn/reference/dist.hamming.html) describes related distance and ambiguity options.
