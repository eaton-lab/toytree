<div class="nb-md-page-hook" aria-hidden="true"></div>

# Compare substitution models

A more flexible substitution model can increase likelihood simply because it has more parameters. `compare_sequence_models` fits several models to the **same alignment and fixed topology**, then reports information criteria that balance fit against complexity. This is useful for choosing a working substitution model before further analysis, or for examining how model assumptions affect fitted branch lengths.

The best-ranked candidate is conditional on this topology, these observations, and the models you included. It is not a test that evolution followed that model. For the meaning of each model's rates and frequencies, see [Substitution models and simulation](infer-sequence-models.md); for optimization and diagnostic details, see [Tree likelihood and fitting](infer-sequence-tree.md).


```python
import toytree
```

## Simulate a known process

We use a small named tree and generate sequences under HKY85 with unequal base frequencies, a transition bias of three, and four discrete-gamma rate categories with shape 0.7. Simulation lets us compare the selected model with a known process. Real data do not give us that answer, and finite simulated data need not select the generating model.


```python
# Define the history and generating substitution process.
reference = toytree.tree("((a:0.10,b:0.15):0.08,c:0.20,d:0.18);")
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.30, 0.20, 0.20, 0.30],
)
mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, ncategories=4)

# Simulate a compact Alignment with homologous columns.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=model, rate_mixture=mixture,
    seed=35, return_type="alignment",
)
```


```python
# Inspect the generating history before comparing fitted models.
reference.draw(
    layout="r", width=500, height=280,
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t9c492a82fc01439e9bddc71afaeb30db" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="280.0px" viewBox="0 0 500.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7e204fe596114b2f93c81b1006f469a2"><g class="toyplot-coordinates-Cartesian" id="tb39d8fd79631488ebbb2a6d98ec9c7d4"><clipPath id="t3916d8401b4741b5b3517d5ec39a7751"><rect x="50.0" y="65.06639780609774" width="400.0" height="180.0"></rect></clipPath><g clip-path="url(#t3916d8401b4741b5b3517d5ec39a7751)"></g><g class="toyplot-coordinates-Axis" id="tcdb77f6c839b44b3a9c65ae804a4868a" transform="translate(50.0,245.06639780609774)"><line x1="0.996674029543966" y1="0" x2="377.29177891087124" y2="0" style=""></line><g><line x1="50.078644231456174" y1="0" x2="50.078644231456174" y2="-5.0" style=""></line><line x1="213.68521157116368" y1="0" x2="213.68521157116368" y2="-5.0" style=""></line><line x1="377.29177891087124" y1="0" x2="377.29177891087124" y2="-5.0" style=""></line></g><g><g transform="translate(50.078644231456174,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(213.68521157116368,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(377.29177891087124,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2c2748230f3249dfa457cb01821d7174"><clipPath id="t959a5d8379c547ac8d9f2ffa9ea855d1"><rect x="35.0" y="35.0" width="430.0" height="210.0"></rect></clipPath><g clip-path="url(#t959a5d8379c547ac8d9f2ffa9ea855d1)"><g class="toytree-mark-Toytree" id="tbae7ee9a1691459baa9195c20f21dbee"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 181.9 194.4 L 181.9 221.7 L 345.5 221.7" id="4,0" style=""></path><path d="M 181.9 194.4 L 181.9 167.2 L 427.3 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 378.2 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 345.5 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 181.9 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(345.488,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.292,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(378.21,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(345.488,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t7e204fe596114b2f93c81b1006f469a2";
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
        })(modules["toyplot.coordinates.Axis"],"tcdb77f6c839b44b3a9c65ae804a4868a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.013879773567999968, "min": -0.2306091895}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The scale measures expected substitutions per site, not elapsed time. All candidate fits below keep these relationships fixed and estimate new branch lengths. The generating model and mixture are used only for simulation; they are not supplied as known parameters to the comparison.

## Fit the candidate models

The default candidates are JC69, K80, F81, HKY85, TN93, and GTR without rate variation across sites. Add `+G` to a candidate name to estimate gamma shape as well; `ncategories` fixes the number of categories. Here we explicitly compare both versions of all six models.

Every free substitution parameter in each family is estimated, together with branch lengths. Fits start independently from the same input tree. The function does not search or alter the supplied topology.


```python
# Compare homogeneous rates with four-category gamma variation.
candidates = [
    "JC69", "JC69+G", "K80", "K80+G", "F81", "F81+G",
    "HKY85", "HKY85+G", "TN93", "TN93+G", "GTR", "GTR+G",
]
comparison = toytree.infer.compare_sequence_models(
    reference, alignment, models=candidates,
    ncategories=4, criterion="BIC", full=True,
)
```


```python
# Display selected columns after all fits have completed.
scores = comparison["comparison"]
scores.loc[:, [
    "n_parameters", "log_likelihood", "delta_AIC", "delta_BIC", "rank",
]].round(3)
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
      <th>n_parameters</th>
      <th>log_likelihood</th>
      <th>delta_AIC</th>
      <th>delta_BIC</th>
      <th>rank</th>
    </tr>
    <tr>
      <th>model</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>JC69</th>
      <td>5</td>
      <td>-6945.535</td>
      <td>396.889</td>
      <td>368.885</td>
      <td>12</td>
    </tr>
    <tr>
      <th>JC69+G</th>
      <td>6</td>
      <td>-6899.199</td>
      <td>306.217</td>
      <td>283.814</td>
      <td>10</td>
    </tr>
    <tr>
      <th>K80</th>
      <td>6</td>
      <td>-6855.932</td>
      <td>219.683</td>
      <td>197.279</td>
      <td>8</td>
    </tr>
    <tr>
      <th>K80+G</th>
      <td>7</td>
      <td>-6799.510</td>
      <td>108.838</td>
      <td>92.035</td>
      <td>4</td>
    </tr>
    <tr>
      <th>F81</th>
      <td>8</td>
      <td>-6901.854</td>
      <td>315.526</td>
      <td>304.324</td>
      <td>11</td>
    </tr>
    <tr>
      <th>F81+G</th>
      <td>9</td>
      <td>-6852.743</td>
      <td>219.304</td>
      <td>213.703</td>
      <td>9</td>
    </tr>
    <tr>
      <th>HKY85</th>
      <td>9</td>
      <td>-6804.145</td>
      <td>122.109</td>
      <td>116.508</td>
      <td>5</td>
    </tr>
    <tr>
      <th>HKY85+G</th>
      <td>10</td>
      <td>-6742.091</td>
      <td>0.000</td>
      <td>0.000</td>
      <td>1</td>
    </tr>
    <tr>
      <th>TN93</th>
      <td>10</td>
      <td>-6803.322</td>
      <td>122.462</td>
      <td>122.462</td>
      <td>6</td>
    </tr>
    <tr>
      <th>TN93+G</th>
      <td>11</td>
      <td>-6741.274</td>
      <td>0.367</td>
      <td>5.968</td>
      <td>2</td>
    </tr>
    <tr>
      <th>GTR</th>
      <td>13</td>
      <td>-6801.560</td>
      <td>124.938</td>
      <td>141.741</td>
      <td>7</td>
    </tr>
    <tr>
      <th>GTR+G</th>
      <td>14</td>
      <td>-6740.187</td>
      <td>4.193</td>
      <td>26.596</td>
      <td>3</td>
    </tr>
  </tbody>
</table>
</div>



Lower information criteria are preferred within the candidate set. A delta is the score minus the smallest score for that criterion, so its best candidate has delta zero. `rank` uses the selected criterion, BIC here; rows retain the supplied candidate order.

In this example HKY85+G has the lowest BIC and AIC. GTR+G obtains a higher likelihood, but its additional parameters do not improve the penalized score enough. This successful recovery is an illustration, not a guarantee: shorter sequences, a different seed, an incorrect topology, or an omitted generating model can change the ranking.


```python
# Inspect numerical flags before interpreting the ranking.
scores.loc[:, ["success", "at_bound", "locally_flat", "aicc_defined"]]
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
      <th>success</th>
      <th>at_bound</th>
      <th>locally_flat</th>
      <th>aicc_defined</th>
    </tr>
    <tr>
      <th>model</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>JC69</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>JC69+G</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>K80</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>K80+G</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>F81</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>F81+G</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>HKY85</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>HKY85+G</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>TN93</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>TN93+G</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>GTR</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
    <tr>
      <th>GTR+G</th>
      <td>True</td>
      <td>False</td>
      <td>False</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



All fits here succeeded without boundary or local-flatness flags. These checks concern numerical behavior; they do not establish biological adequacy. The `warnings` and `error` columns retain details when a fit needs attention.

## Interpret the penalty

With log likelihood ℓ, nominal fitted dimension k, and n nonempty alignment columns, the scores are:

| Criterion | Score | Interpretation |
| --- | --- | --- |
| AIC | −2ℓ + 2k | Balances likelihood and model dimension |
| AICc | AIC + 2k(k+1)/(n−k−1) | A conventional small-sample correction, undefined when n ≤ k+1 |
| BIC | −2ℓ + k log(n) | Applies a sample-size-dependent dimension penalty |

Information-criterion comparison is also used by [ModelFinder](https://doi.org/10.1038/nmeth.4285). These conventional approximations have limitations for weakly identified or boundary parameters and correlated sequence sites. A lower score does not measure the probability that a model is biologically true.

The count includes one branch length for each distinguishable unrooted edge split. The two halves of a binary drawing-root edge, or a serial chain of unary edges, count their combined length once. Root stems do not count. Substitution dimensions are 0, 1, 3, 4, 5, and 8 for JC69, K80, F81, HKY85, TN93, and GTR; estimating gamma shape adds one. Four frequencies contribute three degrees of freedom, and GTR's common exchangeability scale is fixed. An estimate at a boundary retains its nominal parameter count.


```python
# Separate the sources of model complexity.
scores.loc[["JC69", "HKY85", "HKY85+G", "GTR+G"], [
    "n_branch_parameters", "n_model_parameters", "n_rate_parameters", "n_parameters",
]]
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
      <th>n_branch_parameters</th>
      <th>n_model_parameters</th>
      <th>n_rate_parameters</th>
      <th>n_parameters</th>
    </tr>
    <tr>
      <th>model</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>JC69</th>
      <td>5</td>
      <td>0</td>
      <td>0</td>
      <td>5</td>
    </tr>
    <tr>
      <th>HKY85</th>
      <td>5</td>
      <td>4</td>
      <td>0</td>
      <td>9</td>
    </tr>
    <tr>
      <th>HKY85+G</th>
      <td>5</td>
      <td>4</td>
      <td>1</td>
      <td>10</td>
    </tr>
    <tr>
      <th>GTR+G</th>
      <td>5</td>
      <td>8</td>
      <td>1</td>
      <td>14</td>
    </tr>
  </tbody>
</table>
</div>



These four-tip trees have five fitted edge-length groups. Thus HKY85+G has 5 + 4 + 1 = 10 parameters, while GTR+G has 5 + 8 + 1 = 14. The four gamma categories are determined by their one estimated shape; they are not four separately estimated rates.

## Reuse the selected fit

With `full=True`, the result includes every successful fit and the best fit under the requested criterion. The returned tree and model can be used together for rescoring or simulation. Include the returned rate mixture as well; dropping it would switch back to homogeneous rates.


```python
# Retrieve the selected fit and the homogeneous HKY85 comparison.
best = comparison["best_fit"]
homogeneous = comparison["fits"][candidates.index("HKY85")]

# Compare lengths on the same topology with independent scales.
toytree.mtree([homogeneous["tree"], best["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    label=["HKY85", comparison["best_model"]],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="td082023efecd41d39ba81f435791e571" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t596aa2a6b2654bb385dc45b291df6189"><g class="toyplot-coordinates-Cartesian" id="td5f3b01b1de344feb769f530e7f08443"><clipPath id="tbb571daf705f4c32a75d25a8651f5f52"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#tbb571daf705f4c32a75d25a8651f5f52)"></g><g class="toyplot-coordinates-Axis" id="t8642f4d514cd414eac6f004459f63a9c" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113505" y1="0" x2="232.3088940124383" y2="0" style=""></line><g><line x1="37.02144406182989" y1="0" x2="37.02144406182989" y2="-5.0" style=""></line><line x1="102.11726071203269" y1="0" x2="102.11726071203269" y2="-5.0" style=""></line><line x1="167.21307736223548" y1="0" x2="167.21307736223548" y2="-5.0" style=""></line><line x1="232.3088940124383" y1="0" x2="232.3088940124383" y2="-5.0" style=""></line></g><g><g transform="translate(37.02144406182989,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(102.11726071203269,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(167.21307736223548,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.3088940124383,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t940cd0f954d845e691acb8380ae63f6d"><clipPath id="ta793649006f74a0e91df7a4fb3e08e82"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#ta793649006f74a0e91df7a4fb3e08e82)"><g class="toytree-mark-Toytree" id="t088a1e9b59974057a6f8245c942a7539"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 104.9 194.4 L 104.9 221.7 L 227.5 221.7" id="4,0" style=""></path><path d="M 104.9 194.4 L 104.9 167.2 L 262.3 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 235.7 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 238.7 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 104.9 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(227.508,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(235.735,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(238.735,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-22.560999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">HKY85</text></g></g><g class="toyplot-coordinates-Cartesian" id="td83298177db1477eb5974894a4b41217"><clipPath id="tfadbf3c7e92247f9874fcc773ce17a00"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#tfadbf3c7e92247f9874fcc773ce17a00)"></g><g class="toyplot-coordinates-Axis" id="t92aa7319d3504411ae8398e881ac572e" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400113463" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="25.479436162836514" y1="0" x2="25.479436162836514" y2="-5.0" style=""></line><line x1="128.8941650876374" y1="0" x2="128.8941650876374" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(25.479436162836514,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(128.8941650876374,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t69492feb526946e6a7253eda411f1d8d"><clipPath id="tb2918a40df384427bed6b83610921645"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tb2918a40df384427bed6b83610921645)"><g class="toytree-mark-Toytree" id="t33e0693d2e834c4896aab517fda9ca04"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 391.6 194.4 L 391.6 221.7 L 502.0 221.7" id="4,0" style=""></path><path d="M 391.6 194.4 L 391.6 167.2 L 552.3 167.2" id="4,1" style=""></path><path d="M 321.0 121.9 L 321.0 112.8 L 541.3 112.8" id="5,2" style=""></path><path d="M 321.0 121.9 L 321.0 58.3 L 548.2 58.3" id="5,3" style=""></path><path d="M 321.0 121.9 L 321.0 194.4 L 391.6 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(501.982,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(541.275,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(548.196,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-32.095" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">HKY85+G</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t596aa2a6b2654bb385dc45b291df6189";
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
        })(modules["toyplot.coordinates.Axis"],"t8642f4d514cd414eac6f004459f63a9c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.013588512210105723, "min": -0.17843611614918928}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t92aa7319d3504411ae8398e881ac572e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.01710695001717401, "min": -0.22463811144480605}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Allowing rate variation changes the fitted branch lengths even though the relationships are unchanged. Compare the independent scales as well as branch proportions. Neither fit determines an ancestral root location under these stationary reversible models.


```python
# Rescore using all components of the selected fit.
rescored = toytree.infer.sequence_tree_loglikelihood(
    best["tree"], alignment, model=best["fitted_model"],
    rate_mixture=best["rate_mixture"],
)

# Show the selected model and its reproducible score.
print("Selected by BIC:", comparison["best_model"])
print("Fitted score:", round(best["log_likelihood"], 3))
print("Rescored:", round(rescored, 3))
```

    Selected by BIC: HKY85+G
    Fitted score: -6742.091
    Rescored: -6742.091


## Missing data and failed fits

Every candidate uses exactly the same alignment and `ambiguity` policy. Partially observed columns remain in the likelihood. Columns with no usable observations at any tip contribute zero and are excluded from `n_sites`, the sample size used by the criteria; `n_sites_input` retains the original column count. Empty columns are removed before fitting so they cannot relax the optimizer's per-site tolerance; full fit results restore zero-valued scores at their original positions. Repeated site patterns count as their original sites, not as a single observation. Under `ambiguity="missing"`, a column containing only partial IUPAC codes is empty; under the default compatible-state likelihood policy it may contain information.

Do not compare criteria across separately masked alignments or different ambiguity policies: they represent different observations. Unequal missingness and linked sites can also limit the independent-site approximation.

The default `on_error="raise"` stops at a failed optimization. Use `on_error="record"` to retain unsuccessful candidates with an error message and NaN scores; the returned `complete` flag then becomes false. Failed rows cannot win, and all failed fits still raise. Successful boundary or locally flat fits remain ranked with diagnostic flags, so inspect them before interpreting the ranking. Shared input errors always raise.

AICc is NaN when n ≤ k+1; the function warns rather than applying an invalid correction. If AICc is the requested criterion and none of the successful fits has a defined value, `best_model` and `best_fit` are `None`. Shared numerical controls such as `max_iter` or rate-ratio bounds can be passed in `fit_kwargs`; see the [Tree likelihood and fitting](infer-sequence-tree.md) for their meaning.

## Validation and limitations

We checked independent parameter counts, explicit refits, root and unary representations, missing columns, gamma models, fit failures, and criterion formulas. Saved comparisons with phangorn's `modelTest` provide an independent reference, and simulation studies retain numerical failures and model-selection outcomes. See the [validation record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_comparison) for results and limitations.

The comparison is conditional on a fixed topology and a finite candidate set. It provides no topology search, confidence intervals, model-averaged estimates, or goodness-of-fit test. Local optimization and two model starts cannot certify a global maximum. Model selection on a topology inferred from the same data also does not account for uncertainty in that topology.

Comparing more candidates requires more independent fits. A single-thread development benchmark of all twelve candidates at 1,000 sites took median times of about 1.6 seconds for four tips and 72 seconds for 30 tips. Gamma candidates add substantial work. These are workload-specific timings, not a scaling guarantee; use `models` to select the hypotheses relevant to your question. The validation record retains the benchmark setup, memory measurements, and individual results.

## References

- [Kalyaanamoorthy et al. (2017)](https://doi.org/10.1038/nmeth.4285): ModelFinder and phylogenetic model selection.
- [Schliep (2011)](https://doi.org/10.1093/bioinformatics/btq706): phangorn; its [`modelTest` documentation](https://klausvigo.github.io/phangorn/reference/modelTest.html) describes the independent comparison used here.
