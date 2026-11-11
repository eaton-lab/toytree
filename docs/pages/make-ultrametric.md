<div class="nb-md-page-hook" aria-hidden="true"></div>

# Make trees ultrametric

A **time tree** describes elapsed time along branches. When all tips represent samples from the same time, they are equally distant from the root; this is an *ultrametric* tree. A tree whose branches measure evolutionary change need not have that property, because different lineages can accumulate change at different rates.

These methods transform the branch lengths of a fixed topology into a time tree by fitting node ages and evolutionary rates. Calibrations set the time scale, and a rate model determines how variation in the input distances is explained. The main result is the fitted time tree, accompanied by rates and diagnostics when requested. If you only need aligned tips for an example, [extend the terminal branches](mod-edges.md#edges_extend_tips_to_align) instead.


```python
import toytree
```


```python
# Keep model warnings visible.
toytree.set_log_level("WARNING")
```

## Example data

Start with a small tree whose true node ages are known. We will use it throughout these tutorials to compare the fitted ages with their generating values. The root is 4 time units old, and all tips are sampled at time zero.

Next, give the branches independently varying rates with a mean of 2 distance units per time unit. Multiplying time by rate creates the evolutionary-distance tree that the fitting methods receive. See [Branch rates](rtree-branch-rates.md) for the simulation options.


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


<div class="toyplot" id="tc96e29d2455c4beabc4a88d648c12a86" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4bd156d725294e2b8b748e2f94d2b138"><g class="toyplot-coordinates-Cartesian" id="tfc6b8757901b425c9f2c110e48d0b600"><clipPath id="tdddcc3b951c4411788728d7921b70958"><rect x="50.0" y="65.07004458856912" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tdddcc3b951c4411788728d7921b70958)"></g><g class="toyplot-coordinates-Axis" id="t36ff574ae8ea442d8d406da8f6a34db4" transform="translate(50.0,240.07004458856912)"><line x1="0.9910828222243688" y1="0" x2="181.27646332253718" y2="0" style=""></line><g><line x1="17.696029145538976" y1="0" x2="17.696029145538976" y2="-5.0" style=""></line><line x1="72.22284053787172" y1="0" x2="72.22284053787172" y2="-5.0" style=""></line><line x1="126.74965193020444" y1="0" x2="126.74965193020444" y2="-5.0" style=""></line><line x1="181.27646332253718" y1="0" x2="181.27646332253718" y2="-5.0" style=""></line></g><g><g transform="translate(17.696029145538976,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">9</text></g><g transform="translate(72.22284053787172,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(126.74965193020444,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(181.27646332253718,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2bef2d5f31c44268bfebc1e4b489a6da"><clipPath id="td83b2a5411e6486aaf14fec0d946ca95"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#td83b2a5411e6486aaf14fec0d946ca95)"><g class="toytree-mark-Toytree" id="t5f3464c2d39442b4a64f1fa772a125e3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 124.2 205.4 L 124.2 216.7 L 170.6 216.7" id="8,0" style=""></path><path d="M 124.2 205.4 L 124.2 194.1 L 162.5 194.1" id="8,1" style=""></path><path d="M 125.7 160.1 L 125.7 171.4 L 156.4 171.4" id="9,2" style=""></path><path d="M 125.7 160.1 L 125.7 148.8 L 151.4 148.8" id="9,3" style=""></path><path d="M 195.9 114.9 L 195.9 126.2 L 217.8 126.2" id="11,4" style=""></path><path d="M 195.9 114.9 L 195.9 103.6 L 231.3 103.6" id="11,5" style=""></path><path d="M 128.3 69.6 L 128.3 80.9 L 185.8 80.9" id="12,6" style=""></path><path d="M 128.3 69.6 L 128.3 58.3 L 185.0 58.3" id="12,7" style=""></path><path d="M 90.9 182.7 L 90.9 205.4 L 124.2 205.4" id="10,8" style=""></path><path d="M 90.9 182.7 L 90.9 160.1 L 125.7 160.1" id="10,9" style=""></path><path d="M 51.0 137.5 L 51.0 182.7 L 90.9 182.7" id="14,10" style=""></path><path d="M 107.1 92.3 L 107.1 114.9 L 195.9 114.9" id="13,11" style=""></path><path d="M 107.1 92.3 L 107.1 69.6 L 128.3 69.6" id="13,12" style=""></path><path d="M 51.0 137.5 L 51.0 92.3 L 107.1 92.3" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(170.604,216.67)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(162.548,194.05)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(156.436,171.43)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(151.363,148.81)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(217.819,126.19)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(231.276,103.57)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(185.844,80.95)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(184.965,58.33)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t4bd156d725294e2b8b748e2f94d2b138";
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
        })(modules["toyplot.coordinates.Axis"],"t36ff574ae8ea442d8d406da8f6a34db4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.030146612246005, "min": -9.97361437577261}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Models

Choose a rate model based on the kind of variation you want to allow. A strict clock has one shared rate; the other models allow differences among branches. Calibration and diagnostic conventions are shared across the methods.

| What do you want to allow? | Tutorial |
|---|---|
| One rate across all branches | [Strict-clock dating](mod-clock.md) |
| A small number of possible rates | [Discrete-rate dating](mod-discrete.md) |
| Independent, continuously varying branch rates | [Uncorrelated-rate dating](mod-uncorrelated.md) |
| Similar rates along neighboring ancestral branches | [Correlated-rate dating](mod-correlated.md) |
| Known ages or age bounds, and interpretation of fit status | [Calibrations and fit results](mod-calibrations.md) |

The following example demonstrates the common entry point. The linked tutorials explain the model-specific methods and their main settings.

## edges_make_ultrametric

Use `method` to choose the rate model. Here, `"uncorrelated_lognormal"` allows independent branch rates, and `lam=2` controls how strongly they are pulled toward a common log rate. We fix the root age to its known value of 4 and let the other internal ages vary.

`full=True` returns a dictionary containing the fitted tree and numerical diagnostics. It makes it possible to check the fit before interpreting its ages. The topology and the original input tree are retained; this call returns a new time tree.


```python
# Fit a time tree while fixing the known root age.
fit = observed.mod.edges_make_ultrametric(
    method="uncorrelated_lognormal", lam=2,
    calibrations={"ROOT": 4}, full=True, seed=12,
)

# Examine whether the candidate passed the numerical fit checks.
print("Usable:", fit["fit_usable"])
print("Reasons:", fit["failure_reasons"])
```

    Usable: True
    Reasons: []


This fit is usable and reports no failure reasons. That allows us to inspect its estimates; it does not demonstrate that the chosen rate model is biologically correct. The supplied penalty is illustrative, not an automatically selected optimum.

The comparison uses the generating time tree and the fitted time tree, which share time units. We do not put the evolutionary-distance input on this same numerical scale.


```python
# Stop before interpreting ages if the numerical fit is unusable.
if not fit["fit_usable"]:
    raise RuntimeError(fit["failure_reasons"])

# Draw the generating and fitted time trees side-by-side.
toytree.mtree([truth, fit["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=['Generating times', 'Fitted times'],
    scale_bar=True,
);
```


<div class="toyplot" id="t64fb5c7c0df5482ab9065bb8ece285c1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t83224557e84d4641826275f6e7135f90"><g class="toyplot-coordinates-Cartesian" id="ta93f3113abbe498489c600ec3adae17d"><clipPath id="t9bd3ac575c224b9dadb916ccac5b7e13"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t9bd3ac575c224b9dadb916ccac5b7e13)"></g><g class="toyplot-coordinates-Axis" id="t0af48ae1c31b419db546b2e98cfc7833" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t72746bfdb52346cfaeb44b306aae4a2e"><clipPath id="t59fc11caab384218b01efbb482e9b8f0"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t59fc11caab384218b01efbb482e9b8f0)"><g class="toytree-mark-Toytree" id="t1d49f6a01cd2479a99301497883e93ca"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-57.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating times</text></g></g><g class="toyplot-coordinates-Cartesian" id="t775d813790584e8f9168b3f85713d01e"><clipPath id="t5ef3583f52b04dffb2185a46cf4a4999"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t5ef3583f52b04dffb2185a46cf4a4999)"></g><g class="toyplot-coordinates-Axis" id="t8d337882de1345b6ac6af0eb73d7698f" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7c0632809e19442cbfe22f78e8cfebd4"><clipPath id="td4a808d68e984d6d84d9be151d302e21"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#td4a808d68e984d6d84d9be151d302e21)"><g class="toytree-mark-Toytree" id="ta02ed30f843c4a77a40804e9355fe99a"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 476.6 256.4 L 476.6 271.6 L 552.3 271.6" id="8,0" style=""></path><path d="M 476.6 256.4 L 476.6 241.2 L 552.3 241.2" id="8,1" style=""></path><path d="M 496.5 195.5 L 496.5 210.7 L 552.3 210.7" id="9,2" style=""></path><path d="M 496.5 195.5 L 496.5 180.2 L 552.3 180.2" id="9,3" style=""></path><path d="M 508.6 134.5 L 508.6 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 508.6 134.5 L 508.6 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 442.7 73.6 L 442.7 88.8 L 552.3 88.8" id="12,6" style=""></path><path d="M 442.7 73.6 L 442.7 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 416.7 225.9 L 416.7 256.4 L 476.6 256.4" id="10,8" style=""></path><path d="M 416.7 225.9 L 416.7 195.5 L 496.5 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 416.7 225.9" id="14,10" style=""></path><path d="M 400.4 104.1 L 400.4 134.5 L 508.6 134.5" id="13,11" style=""></path><path d="M 400.4 104.1 L 400.4 73.6 L 442.7 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 400.4 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-39.284" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fitted times</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t83224557e84d4641826275f6e7135f90";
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
        })(modules["toyplot.coordinates.Axis"],"t0af48ae1c31b419db546b2e98cfc7833",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t8d337882de1345b6ac6af0eb73d7698f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The calibrated root remains at 4, while some internal ages shift: `AB` is about 1.31 rather than 1, and `EF` about 0.76 rather than 1. All tips are at time zero. Thus, the fit produces an ultrametric tree, but it does not exactly recover the generating times. The [uncorrelated-rate tutorial](mod-uncorrelated.md) examines these estimates and their sensitivity to the penalty.

## Calibrations and scale

Calibration ages establish the returned time unit. A root age of 4 means 4 million years only if that is what the calibration represents. Without calibrations, ToyTree fixes the root to 1 and returns relative time. See [Calibrations and fit results](mod-calibrations.md#calibrations) for fixed ages and intervals.

## Fit usability and failure behavior

A full result can contain a candidate tree even when optimization fails. Read `fit_usable` and `failure_reasons` before using that tree. With the default `full=False`, the method returns a ToyTree only if the fit is usable; otherwise it raises an error. Similarly, `inplace=True` changes the input only after a usable fit. See [fit results](mod-calibrations.md#fit-results) for convergence and comparisons among starting points.

## Statistical model and validation scope

The expected distance along a branch is its duration multiplied by its rate. ToyTree fits these quantities to the supplied nonnegative, additive branch lengths using a fractional-Poisson pseudolikelihood—a fitting objective that allows noninteger distances. The methods take a tree, not a sequence alignment, and do not automatically propagate uncertainty from branch-length estimation.

## Choosing settings

Choose the rate family and supply its main setting: the category count for a discrete model, or a positive `lam` for the penalized continuous-rate models. Compare plausible settings when they could affect your conclusions. Automatic lambda selection, rate-family selection, and category-count selection are not supported. A good numerical fit alone does not choose the appropriate biological assumptions.

<a id="examples"></a>
The model tutorials provide further examples using the same tree.

## Release status

Strict-clock dating has numerical and simulation validation. Discrete-rate fitting implements the tested chronos-compatible mixture objective. Correlated and uncorrelated lognormal models are validated for supplied penalty strengths; the latter has its strongest evidence on positive branch lengths, so fits with many zero lengths need particular attention to diagnostics. The older `relaxed` method has **Compatibility only** status; use the uncorrelated lognormal model for the current independent-rate workflow.

The [release ledger](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/release-status.json) gives the precise supported scope. PHIIC was omitted because its use for comparing ToyTree's supported models has not been validated. Reporting a score could imply a reliable model-selection procedure that the available evidence does not establish; the release ledger records this as unvalidated, not as a demonstrated failure in testing.

The experimental discrete-Gamma implementation passed several recovery and calibration checks, but its fitted ages and optimization results were not sufficiently stable across starting points. Even substantially increasing the number of starts continued to reveal better solutions, so it was excluded from the public API. See the [discrete-Gamma evaluation](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README-v10.md) for the testing evidence. This decision concerns that implementation, not Gamma-based models generally. It is distinct from the supported [discrete-rate mixture](mod-discrete.md); use [UCLN](mod-uncorrelated.md) for the current independent continuous-rate workflow.

## CLI workflows and input safeguards

The [CLI time-tree workflow](cli-analysis.md#align-tips-or-fit-a-time-tree) shows
rooting before dating, internal-node calibration selectors, report files,
drawing, and final Newick export. `make-ultrametric --stats` writes a concise
summary to stderr, while `--report fit.json` saves settings and diagnostics.
A completed unusable fit still saves its requested report but never publishes
a tree. These replace the old CLI `--full` and fitting `--json` modes; Python
`full=True` retains its existing candidate-and-diagnostics contract.

Fitting requires at least two contemporaneous tips and retains the current root
position. The input root stem is preserved but excluded from estimation; it is
not an inferred duration. Optimization counts must be integers: iteration and
function limits, starts, and workers are positive; refinement rounds and seeds
are nonnegative. Python `full` and `inplace` require Boolean values. Strict-clock
`max_refine` remains accepted for Python API compatibility but is unused by the
profiled solver; the CLI rejects it. Invalid calibrations and controls fail before
fitting. Unusable in-place fits leave the input tree unchanged.


## Validation

We developed numerical tests and simulation studies to check that the models honor calibrations, return consistent time trees, and report failed or unstable fits. Recorded reference comparisons test specified fitting objectives; they do not establish that every model will recover the true dates for every dataset. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README.md) for the study design and limitations. These checks do not automatically account for errors in topology, calibrations, or estimated input branch lengths.

## References

[Sanderson (2002)](https://doi.org/10.1093/oxfordjournals.molbev.a003974) develops penalized-likelihood dating. [Paradis (2013)](https://doi.org/10.1016/j.ympev.2013.02.008) describes the chronos models. ToyTree's specific objectives and the comparisons actually performed are documented in the [validation report](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood).
