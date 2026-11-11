<div class="nb-md-page-hook" aria-hidden="true"></div>

# Strict-clock dating

A strict clock uses one evolutionary rate for every branch. It transforms evolutionary distances into elapsed times while keeping the topology fixed. A calibration sets the time scale; the fit returns internal node ages and the shared rate.

Use this as a simple working model when rate variation is small, or as a baseline for comparison with models that allow rates to vary. The first example uses exact clocklike distances so the expected answer is known; the second shows what changes when the same assumption is applied to variable-rate data.


```python
import toytree
import pandas as pd
```


```python
# Keep model warnings visible.
toytree.set_log_level("WARNING")
```

## A clocklike example

Create a tree with root age 4 and convert its elapsed times to distances using a rate of 2 on every branch. There is no simulated observation noise. Thus, each input branch is exactly twice its generating duration, giving us a direct check of the conversion back to time.


```python
# Create a known time tree with named internal nodes.
truth = toytree.tree(
    "(((a:1,b:1)AB:1,(c:1,d:1)CD:1)LEFT:2,"
    "((e:1,f:1)EF:2,(g:2,h:2)GH:1)RIGHT:1)ROOT;"
)

# Two distance units accrue per unit of elapsed time.
observed = toytree.rtree.simulate_branch_rates(
    truth, model="strict", mean_rate=2,
)
# Display the evolutionary-distance input before fitting times.
observed.draw(layout="r", tip_labels_style={"font-size": 14}, scale_bar=True);
```


<div class="toyplot" id="t8e916a3ed5df4002823e0c1ded491679" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t88772ce6659f49739bd8a051b7ba04c7"><g class="toyplot-coordinates-Cartesian" id="tfb0e495a5f054ef1a85554148d71a57c"><clipPath id="ta2fbb1054f0440c9a752612003bf0d83"><rect x="50.0" y="65.07004458856912" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#ta2fbb1054f0440c9a752612003bf0d83)"></g><g class="toyplot-coordinates-Axis" id="tb545113648004fbd81a6f76b2f48dd58" transform="translate(50.0,240.07004458856912)"><line x1="0.9875188058381914" y1="0" x2="177.50037152778265" y2="0" style=""></line><g><line x1="12.01957210095972" y1="0" x2="12.01957210095972" y2="-5.0" style=""></line><line x1="67.17983857656736" y1="0" x2="67.17983857656736" y2="-5.0" style=""></line><line x1="122.340105052175" y1="0" x2="122.340105052175" y2="-5.0" style=""></line><line x1="177.50037152778265" y1="0" x2="177.50037152778265" y2="-5.0" style=""></line></g><g><g transform="translate(12.01957210095972,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g><g transform="translate(67.17983857656736,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(122.340105052175,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(177.50037152778265,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8291a066741d4a589862df30b0046322"><clipPath id="t80b638bf626542db98002471c60faf37"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t80b638bf626542db98002471c60faf37)"><g class="toytree-mark-Toytree" id="t3dde68399ad14464ae896c70e11ca425"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 183.4 205.4 L 183.4 216.7 L 227.5 216.7" id="8,0" style=""></path><path d="M 183.4 205.4 L 183.4 194.1 L 227.5 194.1" id="8,1" style=""></path><path d="M 183.4 160.1 L 183.4 171.4 L 227.5 171.4" id="9,2" style=""></path><path d="M 183.4 160.1 L 183.4 148.8 L 227.5 148.8" id="9,3" style=""></path><path d="M 183.4 114.9 L 183.4 126.2 L 227.5 126.2" id="11,4" style=""></path><path d="M 183.4 114.9 L 183.4 103.6 L 227.5 103.6" id="11,5" style=""></path><path d="M 139.2 69.6 L 139.2 80.9 L 227.5 80.9" id="12,6" style=""></path><path d="M 139.2 69.6 L 139.2 58.3 L 227.5 58.3" id="12,7" style=""></path><path d="M 139.2 182.7 L 139.2 205.4 L 183.4 205.4" id="10,8" style=""></path><path d="M 139.2 182.7 L 139.2 160.1 L 183.4 160.1" id="10,9" style=""></path><path d="M 51.0 137.5 L 51.0 182.7 L 139.2 182.7" id="14,10" style=""></path><path d="M 95.1 92.3 L 95.1 114.9 L 183.4 114.9" id="13,11" style=""></path><path d="M 95.1 92.3 L 95.1 69.6 L 139.2 69.6" id="13,12" style=""></path><path d="M 51.0 137.5 L 51.0 92.3 L 95.1 92.3" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(227.5,216.67)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(227.5,194.05)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(227.5,171.43)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(227.5,148.81)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(227.5,126.19)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(227.5,103.57)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(227.5,80.95)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(227.5,58.33)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t88772ce6659f49739bd8a051b7ba04c7";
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
        })(modules["toyplot.coordinates.Axis"],"tb545113648004fbd81a6f76b2f48dd58",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0197389312, "min": -8.0447568}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## edges_make_ultrametric_clock

Fix `ROOT` to its known age of 4 and estimate the remaining internal ages under one common rate. `full=True` gives access to that rate and the fit diagnostics as well as the time tree. The returned tree is a modified copy of the input. See [calibrations](mod-calibrations.md#calibrations) for selecting other named ancestors or specifying age intervals.


```python
# Return a fitted time tree with the root fixed to its known age.
fit = observed.mod.edges_make_ultrametric_clock(
    calibrations={"ROOT": 4}, full=True, seed=12,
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


```python
# Inspect the fitted rate in distance units per time unit.
print("Estimated common rate:", round(fit["rate"], 6))
```

    Estimated common rate: 2.0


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
      <td>1.0</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>1.0</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>LEFT</th>
      <td>2.0</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>EF</th>
      <td>1.0</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>GH</th>
      <td>2.0</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>RIGHT</th>
      <td>3.0</td>
      <td>3.0</td>
    </tr>
    <tr>
      <th>ROOT</th>
      <td>4.0</td>
      <td>4.0</td>
    </tr>
  </tbody>
</table>
</div>



The fitted rate is 2, and the internal ages match their generating values to the displayed precision. The rate converts each input distance back to its original duration. This exact recovery is expected for this noiseless, clocklike example; it is not a guarantee for estimated branch lengths or lineages with varying rates.


```python
# Compare generating and fitted times; both use the calibration time unit.
toytree.mtree([truth, fit["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Known times", "Estimated times"],
    scale_bar=True,
);
```


<div class="toyplot" id="t3d054d5198a84b359e005a40f4fbfd52" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfaf301417d1143309d8eec05062e5634"><g class="toyplot-coordinates-Cartesian" id="tc765c96f53f84d949c275c50b426259d"><clipPath id="tab3c4df5feca4b108699224893d1940c"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tab3c4df5feca4b108699224893d1940c)"></g><g class="toyplot-coordinates-Axis" id="ta9061cb835fb4426a46824f7fec3a25f" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t79636750cd674440bad147b971292d25"><clipPath id="t0784e911cfff4d9bb5ce65881b27dfdb"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t0784e911cfff4d9bb5ce65881b27dfdb)"><g class="toytree-mark-Toytree" id="t5952094ed4354a358af6aa9ebe5ab0a3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-43.561" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Known times</text></g></g><g class="toyplot-coordinates-Cartesian" id="te9e3dcd609804c4abb09cc51e673b515"><clipPath id="ta7de11c7419d4a70aa2bec40ca0fa047"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#ta7de11c7419d4a70aa2bec40ca0fa047)"></g><g class="toyplot-coordinates-Axis" id="t962c806d1d154d6da380b02e0b646d98" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t101f797ad8ca46ae9adf2a2eaaae5ed0"><clipPath id="te4eb45387ec847788d2bba8149b9b41a"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#te4eb45387ec847788d2bba8149b9b41a)"><g class="toytree-mark-Toytree" id="tecdfc3f9ad97429a90c02b83e825f98f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 494.5 256.4 L 494.5 271.6 L 552.3 271.6" id="8,0" style=""></path><path d="M 494.5 256.4 L 494.5 241.2 L 552.3 241.2" id="8,1" style=""></path><path d="M 494.5 195.5 L 494.5 210.7 L 552.3 210.7" id="9,2" style=""></path><path d="M 494.5 195.5 L 494.5 180.2 L 552.3 180.2" id="9,3" style=""></path><path d="M 494.5 134.5 L 494.5 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 494.5 134.5 L 494.5 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 436.7 73.6 L 436.7 88.8 L 552.3 88.8" id="12,6" style=""></path><path d="M 436.7 73.6 L 436.7 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 436.7 225.9 L 436.7 256.4 L 494.5 256.4" id="10,8" style=""></path><path d="M 436.7 225.9 L 436.7 195.5 L 494.5 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 436.7 225.9" id="14,10" style=""></path><path d="M 378.8 104.1 L 378.8 134.5 L 494.5 134.5" id="13,11" style=""></path><path d="M 378.8 104.1 L 378.8 73.6 L 436.7 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 378.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-53.683" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated times</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfaf301417d1143309d8eec05062e5634";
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
        })(modules["toyplot.coordinates.Axis"],"ta9061cb835fb4426a46824f7fec3a25f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t962c806d1d154d6da380b02e0b646d98",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## When rates vary

Apply the strict clock to the same topology and generating times after independently varying the branch rates. This tests the consequence of the assumption: the fit still has to explain all distances with one shared rate, even though no single rate generated them.


```python
# Keep the generating times but allow rates to vary among branches.
variable = toytree.rtree.simulate_branch_rates(
    truth, model="uncorrelated_lognormal", mean_rate=2, sigma=0.25, seed=17,
)

# Fit the same strict-clock assumption to the variable-rate input.
variable_fit = variable.mod.edges_make_ultrametric_clock(
    calibrations={"ROOT": 4}, full=True, seed=12,
)

# Stop before interpreting ages if the numerical fit is unusable.
if not variable_fit["fit_usable"]:
    raise RuntimeError(variable_fit["failure_reasons"])

# Draw the generating and fitted time trees side-by-side.
toytree.mtree([truth, variable_fit["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=['Generating times', 'Clock on variable rates'],
    scale_bar=True,
);
```


<div class="toyplot" id="tb5b83cfc7b4545e7b449f06a247c87ef" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="taf48d13bacd64302a2ab57b3463e6f6c"><g class="toyplot-coordinates-Cartesian" id="tbf0264f1b0a1461687d10c39c6227153"><clipPath id="teca146bb80074fc99711943110a0a061"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#teca146bb80074fc99711943110a0a061)"></g><g class="toyplot-coordinates-Axis" id="t05a10b9fabc7413c9b7ff1a984c9e09a" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="teb15531371b4456581666eb5b35b6df5"><clipPath id="t3241c2976b59498ea453760d943e5d6d"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t3241c2976b59498ea453760d943e5d6d)"><g class="toytree-mark-Toytree" id="t9bab31148fdb4f8895be0891755f5970"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-57.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating times</text></g></g><g class="toyplot-coordinates-Cartesian" id="t47b6b60f347246129d7c5d91f2039d4a"><clipPath id="tc2ad46e3060647939027978b2ad2c0be"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tc2ad46e3060647939027978b2ad2c0be)"></g><g class="toyplot-coordinates-Axis" id="t646f44861cdb45a696c6fb0e08f008b2" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tda31b26aebe14ab784b126b09af5427a"><clipPath id="tb33b246b46fa4b98b39b0c918885efd7"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#tb33b246b46fa4b98b39b0c918885efd7)"><g class="toytree-mark-Toytree" id="t6d13ab991b3546bf933171976d5c7bc1"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 476.5 256.4 L 476.5 271.6 L 552.3 271.6" id="8,0" style=""></path><path d="M 476.5 256.4 L 476.5 241.2 L 552.3 241.2" id="8,1" style=""></path><path d="M 496.0 195.5 L 496.0 210.7 L 552.3 210.7" id="9,2" style=""></path><path d="M 496.0 195.5 L 496.0 180.2 L 552.3 180.2" id="9,3" style=""></path><path d="M 510.4 134.5 L 510.4 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 510.4 134.5 L 510.4 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 443.5 73.6 L 443.5 88.8 L 552.3 88.8" id="12,6" style=""></path><path d="M 443.5 73.6 L 443.5 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 416.1 225.9 L 416.1 256.4 L 476.5 256.4" id="10,8" style=""></path><path d="M 416.1 225.9 L 416.1 195.5 L 496.0 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 416.1 225.9" id="14,10" style=""></path><path d="M 399.4 104.1 L 399.4 134.5 L 510.4 134.5" id="13,11" style=""></path><path d="M 399.4 104.1 L 399.4 73.6 L 443.5 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 399.4 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-76.643" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Clock on variable rates</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "taf48d13bacd64302a2ab57b3463e6f6c";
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
        })(modules["toyplot.coordinates.Axis"],"t05a10b9fabc7413c9b7ff1a984c9e09a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t646f44861cdb45a696c6fb0e08f008b2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The fit is usable, but `AB` is now about 1.31 time units old instead of 1, and `EF` about 0.72 instead of 1. The shared rate is about 1.80. The model compensates for some of the rate variation by changing internal times, while the calibrated root stays at 4.

This illustrates why numerical convergence and equal root-to-tip distances are not sufficient evidence for a strict clock. The [discrete](mod-discrete.md), [uncorrelated](mod-uncorrelated.md), and [correlated](mod-correlated.md) models provide alternative rate assumptions; they are optional alternatives, not steps required after this fit. The strict clock has no smoothing lambda. To explore calibration effects, see the [calibration comparison](mod-calibrations.md#see-the-effect-of-a-calibration); lambda sensitivity belongs to the variable-rate models.

## Validation

We developed numerical tests and simulation studies to check strict-clock age and rate recovery, calibration validity, and changes of time unit. Repeated fits from different starting points also test optimizer stability. The exact example above is a simple illustration; the recorded study includes noisy observations and independent confirmation datasets. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README-v7.md) for the study design and limitations. These checks do not automatically account for errors in topology, calibrations, or estimated input branch lengths.

## References

[Sanderson (2002)](https://doi.org/10.1093/oxfordjournals.molbev.a003974) develops penalized-likelihood dating. [Paradis (2013)](https://doi.org/10.1016/j.ympev.2013.02.008) describes the chronos models. ToyTree's specific objectives and the comparisons actually performed are documented in the [validation report](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood).
