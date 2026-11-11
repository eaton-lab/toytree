<div class="nb-md-page-hook" aria-hidden="true"></div>

# Uncorrelated-rate dating

Allow branch rates to vary independently when neighboring lineages need not evolve at similar rates. ToyTree's uncorrelated lognormal (UCLN) method fits a time tree and branch rates while penalizing dispersion among log rates. A supplied penalty controls the amount of variation allowed.

The result is a fitted set of ages and rates, not a Bayesian posterior or an uncertainty interval. This page shows the main fit, an optional comparison of penalty strengths, and the older `relaxed` compatibility method.


```python
import toytree
import pandas as pd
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


<div class="toyplot" id="te5af52812cc349e594c7f56cbc150cdd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tead3666f7cbc41539bcce594580e157b"><g class="toyplot-coordinates-Cartesian" id="te4b9126986544c969441c0a408f8c7ea"><clipPath id="te302920ba4fc4f1ba581e84b13080228"><rect x="50.0" y="65.07004458856912" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#te302920ba4fc4f1ba581e84b13080228)"></g><g class="toyplot-coordinates-Axis" id="t89c9a05c46f74f15ae0626d802f9e3bf" transform="translate(50.0,240.07004458856912)"><line x1="0.9910828222243688" y1="0" x2="181.27646332253718" y2="0" style=""></line><g><line x1="17.696029145538976" y1="0" x2="17.696029145538976" y2="-5.0" style=""></line><line x1="72.22284053787172" y1="0" x2="72.22284053787172" y2="-5.0" style=""></line><line x1="126.74965193020444" y1="0" x2="126.74965193020444" y2="-5.0" style=""></line><line x1="181.27646332253718" y1="0" x2="181.27646332253718" y2="-5.0" style=""></line></g><g><g transform="translate(17.696029145538976,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g><g transform="translate(72.22284053787172,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(126.74965193020444,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(181.27646332253718,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta27e88b89c764513924395c10c63ec37"><clipPath id="te3a856a1b9ed4f21a43787173c7f8a33"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#te3a856a1b9ed4f21a43787173c7f8a33)"><g class="toytree-mark-Toytree" id="t794469ab9165437ea9d29d170875b36d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 124.2 205.4 L 124.2 216.7 L 170.6 216.7" id="8,0" style=""></path><path d="M 124.2 205.4 L 124.2 194.1 L 162.5 194.1" id="8,1" style=""></path><path d="M 125.7 160.1 L 125.7 171.4 L 156.4 171.4" id="9,2" style=""></path><path d="M 125.7 160.1 L 125.7 148.8 L 151.4 148.8" id="9,3" style=""></path><path d="M 195.9 114.9 L 195.9 126.2 L 217.8 126.2" id="11,4" style=""></path><path d="M 195.9 114.9 L 195.9 103.6 L 231.3 103.6" id="11,5" style=""></path><path d="M 128.3 69.6 L 128.3 80.9 L 185.8 80.9" id="12,6" style=""></path><path d="M 128.3 69.6 L 128.3 58.3 L 185.0 58.3" id="12,7" style=""></path><path d="M 90.9 182.7 L 90.9 205.4 L 124.2 205.4" id="10,8" style=""></path><path d="M 90.9 182.7 L 90.9 160.1 L 125.7 160.1" id="10,9" style=""></path><path d="M 51.0 137.5 L 51.0 182.7 L 90.9 182.7" id="14,10" style=""></path><path d="M 107.1 92.3 L 107.1 114.9 L 195.9 114.9" id="13,11" style=""></path><path d="M 107.1 92.3 L 107.1 69.6 L 128.3 69.6" id="13,12" style=""></path><path d="M 51.0 137.5 L 51.0 92.3 L 107.1 92.3" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(170.604,216.67)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(162.548,194.05)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(156.436,171.43)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(151.363,148.81)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(217.819,126.19)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(231.276,103.57)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(185.844,80.95)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(184.965,58.33)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tead3666f7cbc41539bcce594580e157b";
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
        })(modules["toyplot.coordinates.Axis"],"t89c9a05c46f74f15ae0626d802f9e3bf",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.030146612246005, "min": -9.97361437577261}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## edges_make_ultrametric_uncorrelated_lognormal

Supply a positive `lam` to control rate dispersion. Larger values pull the log rates more strongly toward their common mean; smaller values allow more variation. Unlike the correlated model, this penalty does not depend on which branches are neighbors.

Here, `lam=2` is a supplied working assumption, and `ROOT` is fixed to age 4. `full=True` returns the fitted tree and rate information with diagnostics, leaving the input tree unchanged.


```python
# Return a fitted time tree with the root fixed to its known age.
fit = observed.mod.edges_make_ultrametric_uncorrelated_lognormal(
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
      <td>1.309</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>1.0</td>
      <td>0.964</td>
    </tr>
    <tr>
      <th>LEFT</th>
      <td>2.0</td>
      <td>2.346</td>
    </tr>
    <tr>
      <th>EF</th>
      <td>1.0</td>
      <td>0.757</td>
    </tr>
    <tr>
      <th>GH</th>
      <td>2.0</td>
      <td>1.895</td>
    </tr>
    <tr>
      <th>RIGHT</th>
      <td>3.0</td>
      <td>2.627</td>
    </tr>
    <tr>
      <th>ROOT</th>
      <td>4.0</td>
      <td>4.000</td>
    </tr>
  </tbody>
</table>
</div>



The fitted root remains at 4, but `AB` is about 1.31 instead of 1 and `EF` about 0.76 instead of 1. Allowing independent rates gives the model more flexibility, yet does not uniquely recover all generating ages from this one tree. The comparison shows the generating and fitted time trees side-by-side; the age table identifies changes at individual ancestors.


```python
# Compare generating and fitted times; both use the calibration time unit.
toytree.mtree([truth, fit["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Known times", "Estimated times"],
    scale_bar=True,
);
```


<div class="toyplot" id="t24ad1330e154420985fd3bd12f513355" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t029bb0460fa34595b0b0a167b6b0f72c"><g class="toyplot-coordinates-Cartesian" id="t0ed360fcfded4ce0abf0d551c2a6ccb8"><clipPath id="t1127565f73054f32b7f7002de0bd435c"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t1127565f73054f32b7f7002de0bd435c)"></g><g class="toyplot-coordinates-Axis" id="t59b2e2a4fb7e4b60bebe1198177a973e" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t20f3a2bac8314e848d834872deece2ae"><clipPath id="tff5e68c20b0e4425b36a80c2462b5b97"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#tff5e68c20b0e4425b36a80c2462b5b97)"><g class="toytree-mark-Toytree" id="t08cab33478184d15b6da6fc027a158f8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-43.561" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Known times</text></g></g><g class="toyplot-coordinates-Cartesian" id="tcd50b3a2d2fc4de19e57b8efcf697db6"><clipPath id="t2cfbda4634394acb8f611e963204516e"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t2cfbda4634394acb8f611e963204516e)"></g><g class="toyplot-coordinates-Axis" id="t8777f7ad787141cf845a5ac749da70c8" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t45288d9624f74f33bbe031ff4571604d"><clipPath id="t063447e11a824f0db4299b505c669640"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t063447e11a824f0db4299b505c669640)"><g class="toytree-mark-Toytree" id="te36bfd7794d64cab82c2df36032e7b77"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 476.6 256.4 L 476.6 271.6 L 552.3 271.6" id="8,0" style=""></path><path d="M 476.6 256.4 L 476.6 241.2 L 552.3 241.2" id="8,1" style=""></path><path d="M 496.5 195.5 L 496.5 210.7 L 552.3 210.7" id="9,2" style=""></path><path d="M 496.5 195.5 L 496.5 180.2 L 552.3 180.2" id="9,3" style=""></path><path d="M 508.6 134.5 L 508.6 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 508.6 134.5 L 508.6 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 442.7 73.6 L 442.7 88.8 L 552.3 88.8" id="12,6" style=""></path><path d="M 442.7 73.6 L 442.7 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 416.7 225.9 L 416.7 256.4 L 476.6 256.4" id="10,8" style=""></path><path d="M 416.7 225.9 L 416.7 195.5 L 496.5 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 416.7 225.9" id="14,10" style=""></path><path d="M 400.4 104.1 L 400.4 134.5 L 508.6 134.5" id="13,11" style=""></path><path d="M 400.4 104.1 L 400.4 73.6 L 442.7 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 400.4 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-53.683" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated times</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t029bb0460fa34595b0b0a167b6b0f72c";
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
        })(modules["toyplot.coordinates.Axis"],"t59b2e2a4fb7e4b60bebe1198177a973e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8777f7ad787141cf845a5ac749da70c8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Penalty sensitivity

An optional sensitivity comparison asks whether a conclusion changes under another plausible rate-dispersion assumption. `lam` is supplied, not estimated automatically. For this model, its implied log-rate standard deviation is `sqrt(1 / (2 * lam))`: lambda 2 corresponds to 0.5, and lambda 8 to 0.25.


```python
# Compare two supplied dispersion assumptions.
stronger = observed.mod.edges_make_ultrametric_uncorrelated_lognormal(
    lam=8, calibrations={"ROOT": 4}, full=True, seed=12,
)
# Stop before interpreting ages if the numerical fit is unusable.
if not stronger["fit_usable"]:
    raise RuntimeError(stronger["failure_reasons"])

# Compare the supplied dispersions and the resulting age of AB.
pd.DataFrame({
    "lambda 2": [fit["implied_sigma_log"], fit["tree"].get_nodes("AB")[0].height],
    "lambda 8": [stronger["implied_sigma_log"], stronger["tree"].get_nodes("AB")[0].height],
}, index=["Implied log-rate SD", "AB age"])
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
      <th>Implied log-rate SD</th>
      <td>0.500000</td>
      <td>0.25000</td>
    </tr>
    <tr>
      <th>AB age</th>
      <td>1.308727</td>
      <td>1.30889</td>
    </tr>
  </tbody>
</table>
</div>



Increasing lambda from 2 to 8 halves the implied log-rate standard deviation. The estimated `AB` age nevertheless stays near 1.309 in both fits. That particular age is insensitive to this change on this dataset; it does not show that all nodes or all datasets are insensitive to the penalty. See the [all-node comparison](mod-correlated.md#check-all-uncalibrated-ages) for a more complete sensitivity check and a discussion of independent age evidence.

## edges_make_ultrametric_relaxed

The older `relaxed` method is retained for reproducing the chronos Gamma-CDF convention. Use UCLN above for the current independent continuous-rate workflow. This optional compatibility example illustrates a different objective, rather than another step required after UCLN.

Its penalty matches a distribution of raw rates, instead of centering log rates or smoothing rates along lineages. Consequently, the same numerical `lam` does not have the same meaning in the two methods.


```python
# Compatibility example, not a recommended replacement for UCLN.
compat = observed.mod.edges_make_ultrametric_relaxed(
    lam=2, calibrations={"ROOT": 4}, full=True, seed=12,
)
print("Usable:", compat["fit_usable"])
print("Reasons:", compat["failure_reasons"])
```

    Usable: True
    Reasons: []


This compatibility example reports a usable fit with no failure reasons. That status should still be checked independently of the UCLN result. Its penalty depends on the chosen time unit, and nearly equal objective values can accompany different time trees; matching the historical objective is not evidence that this is an interchangeable replacement for UCLN.

## Validation

We developed simulation and numerical checks for UCLN at supplied penalty strengths, with positive continuous branch lengths as the primary validated setting. Fits with many zero lengths require passing their reported diagnostics. Separate recorded comparisons assess the older relaxed objective for chronos compatibility, rather than validating it as a replacement for UCLN. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README-v12.md) for the study design and limitations. These checks do not automatically account for errors in topology, calibrations, or estimated input branch lengths.

## References

[Sanderson (2002)](https://doi.org/10.1093/oxfordjournals.molbev.a003974) develops penalized-likelihood dating. [Paradis (2013)](https://doi.org/10.1016/j.ympev.2013.02.008) describes the chronos models. ToyTree's specific objectives and the comparisons actually performed are documented in the [validation report](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood).
