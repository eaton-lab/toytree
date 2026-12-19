<div class="nb-md-page-hook" aria-hidden="true"></div>

# Discrete-rate dating

A discrete-rate model allows branches to draw from a small set of evolutionary rates while fitting internal node ages. Use it when a finite number of rate categories is a useful working approximation, or when reproducing the chronos mixture model.

The main results are a time tree, the category rates, and their mixture weights. Our first example generates branches from two distinct rate categories and fits a model with two categories. A later example shows what happens when the fitted categories cannot be distinguished. Categories apply independently to branches; they are not inherited regimes assigned to whole clades.


```python
import toytree
import pandas as pd
```


```python
# Keep model warnings visible.
toytree.set_log_level("WARNING")
```

## Example data

Start with known divergence times, then assign each branch independently to a slow rate of 2 or a fast rate of 12, with equal probability. Multiplying duration by the assigned rate gives the evolutionary-distance input. The generating times are known for this demonstration but would usually be unknown in an empirical analysis.

Use `simulate_branch_rates` with `model="discrete"` and absolute `category_rates`; `category_weights` gives their probabilities (equal by default). The returned copy stores each branch’s generating `time`, `rate`, and zero-based `rate_category`. See [branch rates](rtree-branch-rates.md) for simulation options. We use exact expected distances without additional observation noise, so the example isolates the effect of the two rate categories. The categories are deliberately well separated to make this first demonstration clear.


```python
# Create a known time tree with named internal nodes.
truth = toytree.tree(
    "(((a:1,b:1)AB:1,(c:1,d:1)CD:1)LEFT:2,"
    "((e:1,f:1)EF:2,(g:2,h:2)GH:1)RIGHT:1)ROOT;"
)

# Simulate two rate categories and convert durations to expected distances.
observed = toytree.rtree.simulate_branch_rates(
    truth, model="discrete", category_rates=[2.0, 12.0],
    category_weights=[0.5, 0.5], seed=17,
)

# Compare the generating history with its evolutionary-distance input.
toytree.mtree([truth, observed]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Generating times", "Two-rate distances"],
    scale_bar=True,
);
```


<div class="toyplot" id="t7710869d65884eb28fbccb534fea101d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t3b955e6e78ab40abb74af1e3b96ad6a2"><g class="toyplot-coordinates-Cartesian" id="tcdc10f7b35614a0abacd6858e6fcfd9b"><clipPath id="tfda60add9b05426fbb29931e63dd68ae"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tfda60add9b05426fbb29931e63dd68ae)"></g><g class="toyplot-coordinates-Axis" id="te563602cfa004302975235c5da62e7a9" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8cb115b375d04c33a038bb1e65405379"><clipPath id="t319e12c4eae646498fc12d787cf3b342"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t319e12c4eae646498fc12d787cf3b342)"><g class="toytree-mark-Toytree" id="t857cd94d9dbb4f9eaf86a6d023b5170c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-57.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating times</text></g></g><g class="toyplot-coordinates-Cartesian" id="tc897bad50e5b439bb1096d0827c67fd0"><clipPath id="tdb270b1d8a0f459ca4104ab85bc49b1b"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#tdb270b1d8a0f459ca4104ab85bc49b1b)"></g><g class="toyplot-coordinates-Axis" id="t0221aed55326426f8e68ab7ecf40d9ad" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113032" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="49.692485481574884" y1="0" x2="49.692485481574884" y2="-5.0" style=""></line><line x1="110.56462165852936" y1="0" x2="110.56462165852936" y2="-5.0" style=""></line><line x1="171.43675783548383" y1="0" x2="171.43675783548383" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(49.692485481574884,6.0)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(110.56462165852936,6.0)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20</text></g><g transform="translate(171.43675783548383,6.0)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t9f21cce3468b46098452001e4c1d8cd7"><clipPath id="tea3931bd724c483d9af6538418b1fbd5"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#tea3931bd724c483d9af6538418b1fbd5)"><g class="toytree-mark-Toytree" id="tb49697fcb62e45bb83ca5c9a1a4c385c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 418.4 256.4 L 418.4 271.6 L 491.4 271.6" id="8,0" style=""></path><path d="M 418.4 256.4 L 418.4 241.2 L 430.6 241.2" id="8,1" style=""></path><path d="M 357.5 195.5 L 357.5 210.7 L 430.6 210.7" id="9,2" style=""></path><path d="M 357.5 195.5 L 357.5 180.2 L 369.7 180.2" id="9,3" style=""></path><path d="M 540.1 134.5 L 540.1 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 540.1 134.5 L 540.1 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 406.2 73.6 L 406.2 88.8 L 430.6 88.8" id="12,6" style=""></path><path d="M 406.2 73.6 L 406.2 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 345.3 225.9 L 345.3 256.4 L 418.4 256.4" id="10,8" style=""></path><path d="M 345.3 225.9 L 345.3 195.5 L 357.5 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 345.3 225.9" id="14,10" style=""></path><path d="M 394.0 104.1 L 394.0 134.5 L 540.1 134.5" id="13,11" style=""></path><path d="M 394.0 104.1 L 394.0 73.6 L 406.2 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 394.0 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(491.437,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(430.565,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(430.565,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(369.692,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(430.565,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-63.406" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Two-rate distances</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t3b955e6e78ab40abb74af1e3b96ad6a2";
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
        })(modules["toyplot.coordinates.Axis"],"te563602cfa004302975235c5da62e7a9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0221aed55326426f8e68ab7ecf40d9ad",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.9062732308479995, "min": -38.163420671999994}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The two panels have the same topology. The left ruler measures time, and the right ruler evolutionary distance; a long branch on the right may reflect a fast rate rather than a long duration. All tips are contemporaneous in the generating tree, but their accumulated distances differ.

## edges_make_ultrametric_discrete

Set `ncategories` to the number of rate components to fit. Here, `ncategories=2` matches the generating construction, and a root calibration of 4 establishes the time scale. Only the distances and root calibration are used: the fitter does not read the stored `rate` feature or the generating internal ages.

Each branch contributes a likelihood averaged over the mixture, rather than being assigned permanently to one rate class. `full=True` returns the fitted rates, weights, and diagnostics alongside a new time tree.


```python
# Return a fitted time tree with the root fixed to its known age.
fit = observed.mod.edges_make_ultrametric_discrete(
    calibrations={"ROOT": 4}, full=True, seed=12, ncategories=2,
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


This fit is usable, with no failure reasons or category-boundary warning. We can inspect whether it recovered two distinguishable rates before interpreting the time tree. See [fit results](mod-calibrations.md#fit-results) for the distinction between numerical usability and biological adequacy.

## Read the mixture

Compare the fitted rates and mixture weights with those supplied to the simulator. The weights describe the overall mixture, not a fixed assignment of clades. `effective_ncategories` tells us whether the requested rate components remain distinguishable.


```python
# Compare the estimated mixture with its generating parameters.
mixture = pd.DataFrame({
    "Generating rate": [2.0, 12.0],
    "Fitted rate": fit["rates"],
    "Generating weight": [0.5, 0.5],
    "Fitted weight": fit["weights"],
}, index=["Slow", "Fast"])
mixture.round(3)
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
      <th>Generating rate</th>
      <th>Fitted rate</th>
      <th>Generating weight</th>
      <th>Fitted weight</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Slow</th>
      <td>2.0</td>
      <td>1.919</td>
      <td>0.5</td>
      <td>0.384</td>
    </tr>
    <tr>
      <th>Fast</th>
      <td>12.0</td>
      <td>9.747</td>
      <td>0.5</td>
      <td>0.616</td>
    </tr>
  </tbody>
</table>
</div>



The fit distinguishes a slow rate of about **1.92** and a fast rate of about **9.75**, with mixture weights about **0.384** and **0.616**. Both categories remain active, and `effective_ncategories` is **2**. Thus, this example demonstrates a usable fit with two distinct rate classes.

The fitted parameters are not exactly the generating values of 2 and 12 with equal weights. There are only 14 branches, and their rates and durations are fitted jointly. Distinguishing two categories does not guarantee precise recovery of every parameter.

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
      <td>1.140</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>1.0</td>
      <td>1.213</td>
    </tr>
    <tr>
      <th>LEFT</th>
      <td>2.0</td>
      <td>2.303</td>
    </tr>
    <tr>
      <th>EF</th>
      <td>1.0</td>
      <td>0.230</td>
    </tr>
    <tr>
      <th>GH</th>
      <td>2.0</td>
      <td>2.473</td>
    </tr>
    <tr>
      <th>RIGHT</th>
      <td>3.0</td>
      <td>2.713</td>
    </tr>
    <tr>
      <th>ROOT</th>
      <td>4.0</td>
      <td>4.000</td>
    </tr>
  </tbody>
</table>
</div>



The calibrated root stays at 4, while the free ages differ from their generating values. For example, `AB` is about 1.14 instead of 1, and `EF` about 0.23 instead of 1. The two terminal branches below `EF` both happened to receive the slow generating rate; their short distances can also be explained by a younger ancestor and faster rates.

This illustrates the rate–time ambiguity that remains with only a root calibration. The fit recovers distinct rate categories, but its internal ages still depend on the model and available calibration information. Additional justified calibrations can constrain these ages; see [the calibration comparison](mod-calibrations.md#see-the-effect-of-a-calibration).


```python
# Compare generating and fitted times; both use the calibration time unit.
toytree.mtree([truth, fit["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14},
    label=["Known times", "Estimated times"],
    scale_bar=True,
);
```


<div class="toyplot" id="t7cf6114876d543bda67855e621615eed" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t417407e5031f482b99bcbcf9da33bf83"><g class="toyplot-coordinates-Cartesian" id="t0a5fb66ac04b49cd8ba829427017fbf9"><clipPath id="t485eb35eefc645c3b0e73b1f8df612dc"><rect x="30.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t485eb35eefc645c3b0e73b1f8df612dc)"></g><g class="toyplot-coordinates-Axis" id="t8afdfc23add7409f9f7cf0b5cacc64fe" transform="translate(30.0,295.04155954888523)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t6930696a56b8473aabae23c047b0f01f"><clipPath id="tc0d498fa1dfa4bc6ae0f0ec8511e7da9"><rect x="20.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#tc0d498fa1dfa4bc6ae0f0ec8511e7da9)"><g class="toytree-mark-Toytree" id="t0e023f4ffc6f4f2890d2a4ff521a5c2d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 204.5 256.4 L 204.5 271.6 L 262.3 271.6" id="8,0" style=""></path><path d="M 204.5 256.4 L 204.5 241.2 L 262.3 241.2" id="8,1" style=""></path><path d="M 204.5 195.5 L 204.5 210.7 L 262.3 210.7" id="9,2" style=""></path><path d="M 204.5 195.5 L 204.5 180.2 L 262.3 180.2" id="9,3" style=""></path><path d="M 204.5 134.5 L 204.5 149.8 L 262.3 149.8" id="11,4" style=""></path><path d="M 204.5 134.5 L 204.5 119.3 L 262.3 119.3" id="11,5" style=""></path><path d="M 146.7 73.6 L 146.7 88.8 L 262.3 88.8" id="12,6" style=""></path><path d="M 146.7 73.6 L 146.7 58.4 L 262.3 58.4" id="12,7" style=""></path><path d="M 146.7 225.9 L 146.7 256.4 L 204.5 256.4" id="10,8" style=""></path><path d="M 146.7 225.9 L 146.7 195.5 L 204.5 195.5" id="10,9" style=""></path><path d="M 31.0 165.0 L 31.0 225.9 L 146.7 225.9" id="14,10" style=""></path><path d="M 88.8 104.1 L 88.8 134.5 L 204.5 134.5" id="13,11" style=""></path><path d="M 88.8 104.1 L 88.8 73.6 L 146.7 73.6" id="13,12" style=""></path><path d="M 31.0 165.0 L 31.0 104.1 L 88.8 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-43.561" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Known times</text></g></g><g class="toyplot-coordinates-Cartesian" id="tba4116cebf39431eb9006db4ea6ca420"><clipPath id="t5efa28b9e7ac4ad883410f777017b38c"><rect x="320.0" y="65.04155954888523" width="250.0" height="230.0"></rect></clipPath><g clip-path="url(#t5efa28b9e7ac4ad883410f777017b38c)"></g><g class="toyplot-coordinates-Axis" id="t370b3955518b4a88ad7606a9690752c7" transform="translate(320.0,295.04155954888523)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t334c1b54f9e64632b22fca2189e0edcf"><clipPath id="t8a0a98034c6d4e5ea23980fddb35c3d4"><rect x="310.0" y="40.0" width="270.0" height="250.0"></rect></clipPath><g clip-path="url(#t8a0a98034c6d4e5ea23980fddb35c3d4)"><g class="toytree-mark-Toytree" id="te865c1bf36ce4ed88632fe939bb510bf"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 486.4 256.4 L 486.4 271.6 L 552.3 271.6" id="8,0" style=""></path><path d="M 486.4 256.4 L 486.4 241.2 L 552.3 241.2" id="8,1" style=""></path><path d="M 482.2 195.5 L 482.2 210.7 L 552.3 210.7" id="9,2" style=""></path><path d="M 482.2 195.5 L 482.2 180.2 L 552.3 180.2" id="9,3" style=""></path><path d="M 539.0 134.5 L 539.0 149.8 L 552.3 149.8" id="11,4" style=""></path><path d="M 539.0 134.5 L 539.0 119.3 L 552.3 119.3" id="11,5" style=""></path><path d="M 409.3 73.6 L 409.3 88.8 L 552.3 88.8" id="12,6" style=""></path><path d="M 409.3 73.6 L 409.3 58.4 L 552.3 58.4" id="12,7" style=""></path><path d="M 419.1 225.9 L 419.1 256.4 L 486.4 256.4" id="10,8" style=""></path><path d="M 419.1 225.9 L 419.1 195.5 L 482.2 195.5" id="10,9" style=""></path><path d="M 321.0 165.0 L 321.0 225.9 L 419.1 225.9" id="14,10" style=""></path><path d="M 395.4 104.1 L 395.4 134.5 L 539.0 134.5" id="13,11" style=""></path><path d="M 395.4 104.1 L 395.4 73.6 L 409.3 73.6" id="13,12" style=""></path><path d="M 321.0 165.0 L 321.0 104.1 L 395.4 104.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,271.642)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,241.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,210.704)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,180.235)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,149.765)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,119.296)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,88.8275)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3584)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-53.683" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated times</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t417407e5031f482b99bcbcf9da33bf83";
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
        })(modules["toyplot.coordinates.Axis"],"t8afdfc23add7409f9f7cf0b5cacc64fe",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t370b3955518b4a88ad7606a9690752c7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## When categories collapse

Requesting two categories does not force the fitted rates to differ. To see this edge case, reuse the same generating times but give branches modest continuous lognormal rate variation. This deliberately differs from the discrete-rate construction above and reproduces the shared variable-rate example used in the other dating tutorials.


```python
# Generate modest continuous variation instead of two discrete rate classes.
continuous = toytree.rtree.simulate_branch_rates(
    truth, model="uncorrelated_lognormal",
    mean_rate=2, sigma=0.25, seed=17,
)

# Ask the discrete model whether it can separate two fitted categories.
collapsed = continuous.mod.edges_make_ultrametric_discrete(
    ncategories=2, calibrations={"ROOT": 4}, full=True, seed=12,
)

# Examine the warning alongside the fit and category diagnostics.
pd.Series({key: collapsed[key] for key in [
    "fit_usable", "failure_reasons", "rates", "weights",
    "effective_ncategories", "boundary_reasons",
]})
```

    ⚠️ toytree | discrete:edges_make_ultrametric_discrete | Discrete mixture reached a numerical boundary (coincident_rates); requested K=2, effective K=1.





    fit_usable                                                   True
    failure_reasons                                                []
    rates                    [1.8047950036412865, 1.8047967286260242]
    weights                  [0.4946130974541238, 0.5053869025458761]
    effective_ncategories                                           1
    boundary_reasons                               [coincident_rates]
    dtype: object



The warning is expected here: both fitted rates are about **1.805**, so the requested two-component mixture is effectively one category. The weights are both substantial, but cannot distinguish components whose rates coincide. `fit_usable=True` means the numerical checks passed; it does not mean two distinct categories were recovered.

The generating rates vary continuously, so this collapse is not evidence that the underlying lineages truly share one rate. It means this dataset and fitting objective do not separate two classes. A one-category fit gives essentially the same objective and ages, and doubling the starts with a different seed reproduces the collapse. Keep this diagnostic visible rather than interpreting coincident components as separate biological groups.

## Category count and units

Choose `ncategories` explicitly: larger values allow more flexibility, but can also produce components that the data cannot distinguish. Inspect the effective category count and compare plausible choices when this matters to your analysis; ToyTree does not select the count automatically.

The fitting objective uses the numerical branch lengths, so changing their distance scale can change the mixture fit. Keep those units explicit. There is no supported automatic comparison that selects among this model and the other rate families.

## Validation

Our tests compare the implemented branchwise mixture objective with recorded ape::chronos reference results and exercise boundary cases, optimizer failures, and the returned diagnostics. This validates the stated compatibility workflow with a supplied category count; it does not validate automatic category selection. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood/README-v10.md) for the study design and limitations. These checks do not automatically account for errors in topology, calibrations, or estimated input branch lengths.

## References

[Sanderson (2002)](https://doi.org/10.1093/oxfordjournals.molbev.a003974) develops penalized-likelihood dating. [Paradis (2013)](https://doi.org/10.1016/j.ympev.2013.02.008) describes the chronos models. ToyTree's specific objectives and the comparisons actually performed are documented in the [validation report](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/penalized_pseudolikelihood).
