<div class="nb-md-page-hook" aria-hidden="true"></div>

# Correlated-rate dating

Favor similar rates on neighboring ancestral branches when gradual rate changes along lineages are a plausible assumption. The method transforms evolutionary-distance branches into elapsed times while fitting branch rates on a fixed topology.

A supplied smoothing penalty controls how strongly neighboring rates are encouraged to agree. The main result is the fitted time tree; comparing another plausible penalty is an optional way to examine how dependent those ages are on the smoothing assumption.


```python
import toytree
import pandas as pd
import toyplot
```


```python
# Keep model warnings visible.
toytree.set_log_level("WARNING")
```

## Example data

Use a tree with known times so we can see what the transformation recovers and where it differs. Its root age is 4 time units. We then multiply the time on each branch by a simulated rate, using a mean rate of 2 and modest independent variation. The resulting input branches measure evolutionary distance, not time.

This is the shared dataset introduced in [Make trees ultrametric](make-ultrametric.md#example-data). The generating ages are available here for comparison; they would usually be unknown in an empirical analysis.


```python
# Create a known time tree with named internal nodes.
truth = toytree.tree(
    "(((a:1,b:1)AB:1,(c:1,d:1)CD:1)LEFT:2,"
    "((e:1,f:1)EF:2,(g:2,h:2)GH:1)RIGHT:1)ROOT;"
)

# Convert known times to evolutionary distances with varying rates.
observed = toytree.rtree.simulate_branch_rates(
    truth, model="uncorrelated_lognormal",
    mean_rate=2, sigma=0.25, seed=17,
)
# Display the evolutionary-distance input before fitting times.
observed.draw(layout="r", tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="t43dbe198a2364daa92d14d0293dc2e15" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="ta06486194a524caeb3119519d9101b0f"><g class="toyplot-coordinates-Cartesian" id="t876fc4e7b65b459190b690607cbb6c66"><clipPath id="tb8166d79ac4343789bc931da6e44c851"><rect x="50.0" y="65.07004458856912" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tb8166d79ac4343789bc931da6e44c851)"></g><g class="toyplot-coordinates-Axis" id="te00c8fec603648c2885b84e28412168b" transform="translate(50.0,240.07004458856912)"><line x1="0.9910828222243688" y1="0" x2="181.27646332253718" y2="0" style=""></line><g><line x1="17.696029145538976" y1="0" x2="17.696029145538976" y2="-5.0" style=""></line><line x1="72.22284053787172" y1="0" x2="72.22284053787172" y2="-5.0" style=""></line><line x1="126.74965193020444" y1="0" x2="126.74965193020444" y2="-5.0" style=""></line><line x1="181.27646332253718" y1="0" x2="181.27646332253718" y2="-5.0" style=""></line></g><g><g transform="translate(17.696029145538976,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g><g transform="translate(72.22284053787172,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(126.74965193020444,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(181.27646332253718,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t9c532823e1c7409486960fab91a21946"><clipPath id="tb3eb2aed45fd4334b893709df5f7f6ff"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tb3eb2aed45fd4334b893709df5f7f6ff)"><g class="toytree-mark-Toytree" id="t7a1cfd266f464ced97b7dd7c2607facd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 124.2 205.4 L 124.2 216.7 L 170.6 216.7" id="8,0" style=""></path><path d="M 124.2 205.4 L 124.2 194.1 L 162.5 194.1" id="8,1" style=""></path><path d="M 125.7 160.1 L 125.7 171.4 L 156.4 171.4" id="9,2" style=""></path><path d="M 125.7 160.1 L 125.7 148.8 L 151.4 148.8" id="9,3" style=""></path><path d="M 195.9 114.9 L 195.9 126.2 L 217.8 126.2" id="11,4" style=""></path><path d="M 195.9 114.9 L 195.9 103.6 L 231.3 103.6" id="11,5" style=""></path><path d="M 128.3 69.6 L 128.3 80.9 L 185.8 80.9" id="12,6" style=""></path><path d="M 128.3 69.6 L 128.3 58.3 L 185.0 58.3" id="12,7" style=""></path><path d="M 90.9 182.7 L 90.9 205.4 L 124.2 205.4" id="10,8" style=""></path><path d="M 90.9 182.7 L 90.9 160.1 L 125.7 160.1" id="10,9" style=""></path><path d="M 51.0 137.5 L 51.0 182.7 L 90.9 182.7" id="14,10" style=""></path><path d="M 107.1 92.3 L 107.1 114.9 L 195.9 114.9" id="13,11" style=""></path><path d="M 107.1 92.3 L 107.1 69.6 L 128.3 69.6" id="13,12" style=""></path><path d="M 51.0 137.5 L 51.0 92.3 L 107.1 92.3" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(170.604,216.67)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(162.548,194.05)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(156.436,171.43)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(151.363,148.81)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(217.819,126.19)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(231.276,103.57)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(185.844,80.95)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(184.965,58.33)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "ta06486194a524caeb3119519d9101b0f";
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
        })(modules["toyplot.coordinates.Axis"],"te00c8fec603648c2885b84e28412168b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.030146612246005, "min": -9.97361437577261}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## edges_make_ultrametric_correlated

Supply a positive `lam` to set the strength of smoothing. A larger value penalizes differences between parent and child log rates more strongly. At the base of the tree, the rates are compared with a fitted root log-rate value. This encourages local similarity, unlike [UCLN](mod-uncorrelated.md), which penalizes dispersion around a common mean across the tree.

Here, we use `lam=2` and fix `ROOT` to age 4. `full=True` returns a fitted copy of the time tree together with rates and diagnostics. This dataset has independent generating rates, so it illustrates the effect of a different assumption, not recovery under a matched correlated model.


```python
# Return a fitted time tree with the root fixed to its known age.
fit = observed.mod.edges_make_ultrametric_correlated(
    calibrations={"ROOT": 4}, full=True, seed=12, lam=2,
)

# Read fit diagnostics before interpreting the candidate tree.
print("Usable:", fit["fit_usable"])
print("Reasons:", fit["failure_reasons"])

# Stop before interpreting ages if the numerical fit is unusable.
if not fit["fit_usable"]:
    raise RuntimeError(fit["failure_reasons"])
```

    Usable: True
    Reasons: []


This fit is usable and reports no failure reasons. We can therefore inspect its ages and rates, while keeping the model assumptions separate from numerical success. See [fit results](mod-calibrations.md#fit-results) for the diagnostic fields and behavior of failed fits.

## Compare node ages

The node ages are the main result when converting a distance tree into a time tree. Compare them with the generating values here to see how the fitted model allocates elapsed time within the fixed root age. In an empirical analysis, the generating values would be unknown.


```python
# Match nodes by names, not by incidental row positions.
names = ["AB", "CD", "LEFT", "EF", "GH", "RIGHT", "ROOT"]
ages = pd.DataFrame({
    "Known": [truth.get_nodes(n)[0].height for n in names],
    "Estimated": [fit["tree"].get_nodes(n)[0].height for n in names],
}, index=names)
ages.round(3)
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
      <th>Known</th>
      <th>Estimated</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AB</th>
      <td>1.0</td>
      <td>1.420</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>1.0</td>
      <td>1.118</td>
    </tr>
    <tr>
      <th>LEFT</th>
      <td>2.0</td>
      <td>2.534</td>
    </tr>
    <tr>
      <th>EF</th>
      <td>1.0</td>
      <td>0.631</td>
    </tr>
    <tr>
      <th>GH</th>
      <td>2.0</td>
      <td>1.842</td>
    </tr>
    <tr>
      <th>RIGHT</th>
      <td>3.0</td>
      <td>2.532</td>
    </tr>
    <tr>
      <th>ROOT</th>
      <td>4.0</td>
      <td>4.000</td>
    </tr>
  </tbody>
</table>
</div>



The root stays at 4, while `AB` shifts from its generating age of 1 to about 1.42 and `EF` shifts from 1 to about 0.63. The figure shows where the fitted time tree differs while preserving the topology and calibration. A usable fit does not establish that correlated rates were the correct assumption for this dataset.


```python
# Compare generating and fitted times; both use the calibration time unit.
toytree.mtree([truth, fit["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Known times", "Estimated times"],
    scale_bar=True,
);
```


<div class="toyplot" id="t1d82ddfd9c6947649767dd9da54dac29" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1e15aa7bbe1f429490d0871d9a9632be"><g class="toyplot-coordinates-Cartesian" id="t498da64e19754b3fb71816bdbfcad726"><clipPath id="t7e2091d5c99c4cf2b2b078b9e6d17303"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t7e2091d5c99c4cf2b2b078b9e6d17303)"></g><g class="toyplot-coordinates-Axis" id="t186184e08bd74e6486229475cceb34ea" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tc0d619418d8d40d2b9c40ed5e8c8a52a"><clipPath id="t52f2a4da39714895b3278870a7484d32"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t52f2a4da39714895b3278870a7484d32)"><g class="toytree-mark-Toytree" id="t473b6294999f47e7b4390d0e6611ded1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-43.561" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Known times</text></g></g><g class="toyplot-coordinates-Cartesian" id="t96f00cdd57b240a3ad3fb0f3c6129dbf"><clipPath id="tfb5dcd2d686f4f548643e2857657f1c1"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tfb5dcd2d686f4f548643e2857657f1c1)"></g><g class="toyplot-coordinates-Axis" id="t8554bc57bbdb4f679d15dddd9ff023f5" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2156b6b7a4344953b6bf56753508fa74"><clipPath id="t5b98d70c57b5477d94f459507a5436d4"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t5b98d70c57b5477d94f459507a5436d4)"><g class="toytree-mark-Toytree" id="t084e7b8198f24c6d91741f8ca9e701ba"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 470.2 256.4 L 470.2 271.6 L 552.3 271.6" id="8,0" style=""></path><path d="M 470.2 256.4 L 470.2 241.2 L 552.3 241.2" id="8,1" style=""></path><path d="M 487.6 195.5 L 487.6 210.7 L 552.3 210.7" id="9,2" style=""></path><path d="M 487.6 195.5 L 487.6 180.2 L 552.3 180.2" id="9,3" style=""></path><path d="M 515.8 134.5 L 515.8 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 515.8 134.5 L 515.8 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 445.8 73.6 L 445.8 88.8 L 552.3 88.8" id="12,6" style=""></path><path d="M 445.8 73.6 L 445.8 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 405.8 225.9 L 405.8 256.4 L 470.2 256.4" id="10,8" style=""></path><path d="M 405.8 225.9 L 405.8 195.5 L 487.6 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 405.8 225.9" id="14,10" style=""></path><path d="M 405.9 104.1 L 405.9 134.5 L 515.8 134.5" id="13,11" style=""></path><path d="M 405.9 104.1 L 405.9 73.6 L 445.8 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 405.9 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-53.683" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated times</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1e15aa7bbe1f429490d0871d9a9632be";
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
        })(modules["toyplot.coordinates.Axis"],"t186184e08bd74e6486229475cceb34ea",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8554bc57bbdb4f679d15dddd9ff023f5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Smoothing strength

Compare another scientifically plausible penalty if you want to assess whether important ages depend on the smoothing choice. A larger `lam` discourages abrupt rate changes more strongly; it is not a confidence level or an automatically selected setting. Keep the input and calibrations fixed so this comparison isolates the effect of the penalty.


```python
# Fit the same input under a stronger smoothing assumption.
stronger = observed.mod.edges_make_ultrametric_correlated(
    lam=8, calibrations={"ROOT": 4}, full=True, seed=12,
)
# Stop before interpreting ages if the numerical fit is unusable.
if not stronger["fit_usable"]:
    raise RuntimeError(stronger["failure_reasons"])

# Compare two internal ages after confirming the second fit is usable.
pd.DataFrame({
    "lambda 2": [fit["tree"].get_nodes(n)[0].height for n in ["AB", "EF"]],
    "lambda 8": [stronger["tree"].get_nodes(n)[0].height for n in ["AB", "EF"]],
}, index=["AB", "EF"]).round(3)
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
      <th>lambda 2</th>
      <th>lambda 8</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AB</th>
      <td>1.420</td>
      <td>1.380</td>
    </tr>
    <tr>
      <th>EF</th>
      <td>0.631</td>
      <td>0.674</td>
    </tr>
  </tbody>
</table>
</div>



With lambda 8, `AB` decreases from about 1.420 to 1.380, while `EF` increases from about 0.631 to 0.674. Both move toward their generating age of 1 in this example, but that single outcome does not establish that stronger smoothing is generally more accurate. Both fits pass the numerical checks; the difference reflects the supplied modeling choice. ToyTree does not automatically estimate lambda or choose between correlated and independent-rate families.

### Check all uncalibrated ages

A pair of selected nodes can miss changes elsewhere in the tree. Compare all six free internal ages between the two fits. Points on the diagonal have the same fitted age under both penalties; points away from it identify ages sensitive to smoothing. The fixed root is omitted because agreement there is guaranteed by its calibration.


```python
# Match free internal nodes by name, excluding the calibrated root.
free_names = ["AB", "CD", "LEFT", "EF", "GH", "RIGHT"]
penalty_ages = pd.DataFrame({
    "lambda 2": [fit["tree"].get_nodes(name)[0].height
                 for name in free_names],
    "lambda 8": [stronger["tree"].get_nodes(name)[0].height
                 for name in free_names],
    "Generating age": [truth.get_nodes(name)[0].height
                       for name in free_names],
}, index=free_names)

# Compare the two fits with an equal-age reference line.
canvas = toyplot.Canvas(width=450, height=400)
axes = canvas.cartesian(
    xlabel="Age with lambda 2", ylabel="Age with lambda 8",
    xmin=0, xmax=4, ymin=0, ymax=4,
)
axes.plot(
    [0, 4], [0, 4], color="grey",
    style={"stroke-dasharray": "4,4"},
)
axes.scatterplot(
    penalty_ages["lambda 2"], penalty_ages["lambda 8"], size=8,
);

```


<div class="toyplot" id="t58985ca73e2941159820e2592983ffca" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="400.0px" viewBox="0 0 450.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8218381e1ba146ddb4dc14a06edf709a"><g class="toyplot-coordinates-Cartesian" id="t6c1897a48e514635a93040a85ad016fe"><clipPath id="t6b468d1ef6d842549e6d7303dc906f86"><rect x="40.0" y="40.0" width="370.0" height="320.0"></rect></clipPath><g clip-path="url(#t6b468d1ef6d842549e6d7303dc906f86)"><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,4" id="t9999b06e5ddb4235bef5c5f92247f097"><g class="toyplot-Series"><path d="M 50.0 350.0 L 400.0 50.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:4,4;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t17844268a3934f1a8457179b5509a119"><g class="toyplot-Series"><g style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.20871697156133, 246.48987797561318)"><circle r="4.0"></circle></g><g style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(147.84362390436516, 270.9147710399792)"><circle r="4.0"></circle></g><g style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(271.7251101080325, 165.1703284284673)"><circle r="4.0"></circle></g><g style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(105.22605767626861, 299.47317301635826)"><circle r="4.0"></circle></g><g style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(211.20170868745305, 211.2538674349699)"><circle r="4.0"></circle></g><g style="fill:rgb(40%,76.1%,64.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(40%,76.1%,64.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(271.53717611502566, 156.6626747105528)"><circle r="4.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t988394fabd1b4569bac8a667161e2efb" transform="translate(50.0,350.0)translate(0,10.0)"><line x1="0" y1="0" x2="350.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(87.5,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(175.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(262.5,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(350.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(175.0,22)"><text x="-52.68" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Age with lambda 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t389f1f2481704acb90205e397f41bfcd" transform="translate(50.0,350.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="300.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(75.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(150.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(225.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(300.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(150.0,-22)"><text x="-52.68" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Age with lambda 8</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/tables"] = (function()
    {
        var tables = [];

        var module = {};

        module.set = function(owner, key, names, columns)
        {
            tables.push({owner: owner, key: key, names: names, columns: columns});
        }

        module.get = function(owner, key)
        {
            for(var i = 0; i != tables.length; ++i)
            {
                var table = tables[i];
                if(table.owner != owner)
                    continue;
                if(table.key != key)
                    continue;
                return {names: table.names, columns: table.columns};
            }
        }

        module.get_csv = function(owner, key)
        {
            var table = module.get(owner, key);
            if(table != undefined)
            {
                var csv = "";
                csv += table.names.join(",") + "\n";
                for(var i = 0; i != table.columns[0].length; ++i)
                {
                  for(var j = 0; j != table.columns.length; ++j)
                  {
                    if(j)
                      csv += ",";
                    csv += table.columns[j][i];
                  }
                  csv += "\n";
                }
                return csv;
            }
        }

        return module;
    })();
modules["toyplot/root/id"] = "t58985ca73e2941159820e2592983ffca";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t8218381e1ba146ddb4dc14a06edf709a";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot/menus/context"] = (function(root, canvas)
    {
        var wrapper = document.createElement("div");
        wrapper.innerHTML = "<ul class='toyplot-context-menu' style='background:#eee; border:1px solid #b8b8b8; border-radius:5px; box-shadow: 0px 0px 8px rgba(0%,0%,0%,0.25); margin:0; padding:3px 0; position:fixed; visibility:hidden;'></ul>"
        var menu = wrapper.firstChild;

        root.appendChild(menu);

        var items = [];

        var ignore_mouseup = null;
        function open_menu(e)
        {
            var show_menu = false;
            for(var index=0; index != items.length; ++index)
            {
                var item = items[index];
                if(item.show(e))
                {
                    item.item.style.display = "block";
                    show_menu = true;
                }
                else
                {
                    item.item.style.display = "none";
                }
            }

            if(show_menu)
            {
                ignore_mouseup = true;
                menu.style.left = (e.clientX + 1) + "px";
                menu.style.top = (e.clientY - 5) + "px";
                menu.style.visibility = "visible";
                e.stopPropagation();
                e.preventDefault();
            }
        }

        function close_menu()
        {
            menu.style.visibility = "hidden";
        }

        function contextmenu(e)
        {
            open_menu(e);
        }

        function mousemove(e)
        {
            ignore_mouseup = false;
        }

        function mouseup(e)
        {
            if(ignore_mouseup)
            {
                ignore_mouseup = false;
                return;
            }
            close_menu();
        }

        function keydown(e)
        {
            if(e.key == "Escape" || e.key == "Esc" || e.keyCode == 27)
            {
                close_menu();
            }
        }

        canvas.addEventListener("contextmenu", contextmenu);
        canvas.addEventListener("mousemove", mousemove);
        document.addEventListener("mouseup", mouseup);
        document.addEventListener("keydown", keydown);

        var module = {};
        module.add_item = function(label, show, activate)
        {
            var wrapper = document.createElement("div");
            wrapper.innerHTML = "<li class='toyplot-context-menu-item' style='background:#eee; color:#333; padding:2px 20px; list-style:none; margin:0; text-align:left;'>" + label + "</li>"
            var item = wrapper.firstChild;

            items.push({item: item, show: show});

            function mouseover()
            {
                this.style.background = "steelblue";
                this.style.color = "white";
            }

            function mouseout()
            {
                this.style.background = "#eee";
                this.style.color = "#333";
            }

            function choose_item(e)
            {
                close_menu();
                activate();

                e.stopPropagation();
                e.preventDefault();
            }

            item.addEventListener("mouseover", mouseover);
            item.addEventListener("mouseout", mouseout);
            item.addEventListener("mouseup", choose_item);
            item.addEventListener("contextmenu", choose_item);

            menu.appendChild(item);
        };
        return module;
    })(modules["toyplot/root"],modules["toyplot/canvas"]);
modules["toyplot/io"] = (function()
    {
        var module = {};
        module.save_file = function(mime_type, charset, data, filename)
        {
            var uri = "data:" + mime_type + ";charset=" + charset + "," + data;
            uri = encodeURI(uri);

            var link = document.createElement("a");
            if(typeof link.download != "undefined")
            {
              link.href = uri;
              link.style = "visibility:hidden";
              link.download = filename;

              document.body.appendChild(link);
              link.click();
              document.body.removeChild(link);
            }
            else
            {
              window.open(uri);
            }
        };
        return module;
    })();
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
(function(tables, context_menu, io, owner_id, key, label, names, columns, filename)
        {
            tables.set(owner_id, key, names, columns);

            var owner = document.querySelector("#" + owner_id);
            function show_item(e)
            {
                return owner.contains(e.target);
            }

            function choose_item()
            {
                io.save_file("text/csv", "utf-8", tables.get_csv(owner_id, key), filename + ".csv");
            }

            context_menu.add_item("Save " + label + " as CSV", show_item, choose_item);
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9999b06e5ddb4235bef5c5f92247f097","data","plot data",["x", "y0"],[[0.0, 4.0], [0.0, 4.0]],"toyplot");
(function(tables, context_menu, io, owner_id, key, label, names, columns, filename)
        {
            tables.set(owner_id, key, names, columns);

            var owner = document.querySelector("#" + owner_id);
            function show_item(e)
            {
                return owner.contains(e.target);
            }

            function choose_item()
            {
                io.save_file("text/csv", "utf-8", tables.get_csv(owner_id, key), filename + ".csv");
            }

            context_menu.add_item("Save " + label + " as CSV", show_item, choose_item);
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t17844268a3934f1a8457179b5509a119","data","point",["x", "y0"],[[1.4195281939607007, 1.118212844621316, 2.534001258377514, 0.6311549448716413, 1.8423052421423205, 2.531853441314579], [1.3801349603251576, 1.0544697194669435, 2.4643956209537694, 0.6736910264485563, 1.8499484342004016, 2.5778310038592958]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t988394fabd1b4569bac8a667161e2efb",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 350.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t389f1f2481704acb90205e397f41bfcd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The points lie close to the diagonal, so these two smoothing strengths give broadly similar ages for this dataset. This is a sensitivity check, not an accuracy check: two choices can agree while both differ from the true ages.

Here we can go further because the generating ages are known and none of these six ages was used as a calibration. In an empirical analysis, the analogous comparison would use independent age evidence for uncalibrated ancestors.


```python
# Inspect the free-node ages against information not used as a calibration.
penalty_ages.round(3)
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
      <th>lambda 2</th>
      <th>lambda 8</th>
      <th>Generating age</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AB</th>
      <td>1.420</td>
      <td>1.380</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>1.118</td>
      <td>1.054</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>LEFT</th>
      <td>2.534</td>
      <td>2.464</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>EF</th>
      <td>0.631</td>
      <td>0.674</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>GH</th>
      <td>1.842</td>
      <td>1.850</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>RIGHT</th>
      <td>2.532</td>
      <td>2.578</td>
      <td>3.0</td>
    </tr>
  </tbody>
</table>
</div>



Both fits still place `AB` too early and `EF` too recently compared with their generating ages. Thus, lambda 2 passes the numerical checks and gives results similar to lambda 8, but this example does not verify it as the best or most accurate choice. The discrepancy may reflect the correlated-rate assumption as well as the strength of its penalty.

For a practical assessment, check numerical usability, rate variation that is plausible for the study, sensitivity of the ages you care about, and any independent age evidence. Report the chosen lambda and consequential sensitivity. Do not select it just by minimizing the penalized objective across lambdas: changing lambda changes that objective. A broad range of similar results supports a robust conclusion over that range, not a precisely estimated smoothing parameter.

## Validation

We developed numerical checks and simulation studies to assess age recovery, calibration validity, optimization stability, and changes of time unit for supplied smoothing strengths. The recorded confirmation includes zero-length branches and comparisons with independently optimized versions of the same objective. It does not validate automatic selection of lambda or of a rate family. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README-v16.md) for the study design and limitations. These checks do not automatically account for errors in topology, calibrations, or estimated input branch lengths.

## References

[Sanderson (2002)](https://doi.org/10.1093/oxfordjournals.molbev.a003974) develops penalized-likelihood dating. [Paradis (2013)](https://doi.org/10.1016/j.ympev.2013.02.008) describes the chronos models. ToyTree's specific objectives and the comparisons actually performed are documented in the [validation report](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood).

Revell's [phytools chronos tutorial](https://blog.phytools.org/2024/07/obtaining-time-calibrated-ultrametric.html) illustrates graphical comparisons across smoothing strengths and checks against ages not used for calibration. Our example compares named internal ages under ToyTree's correlated-rate objective.
