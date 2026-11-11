<div class="nb-md-page-hook" aria-hidden="true"></div>

# Topology search by likelihood

A starting tree may place taxa in the wrong groups even after its branch lengths have been fitted. `search_sequence_tree` tests nearby arrangements against the alignment and retains verified likelihood improvements. It changes both relationships and lengths, whereas [Tree likelihood and fitting](infer-sequence-tree.md) changes lengths and, optionally, model parameters on a supplied topology.

This first search uses nearest-neighbor interchange (NNI). Around an internal edge, four attached groups can be connected in three ways: the current arrangement and two alternatives. The substitution model and site-rate mixture stay fixed throughout this search. See [Substitution models and simulation](infer-sequence-models.md) for their definitions and [Compare substitution models](infer-sequence-comparison.md) for choosing among fitted model families.


```python
import toytree
import pandas as pd
```

## A known history and an incorrect starting tree

We simulate an alignment on a five-tip history under HKY85, with a transition ratio of three and unequal base frequencies. The starting tree deliberately groups `a` with `c` and `b` with `d`. Simulating the data lets us compare the search with the generating relationships; those relationships would be unknown for real data.


```python
# Specify the generating history and a fixed substitution model.
truth = toytree.tree("((a:.1,b:.15):.12,(c:.12,d:.15):.13,e:.2);")
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3],
)

# Generate observations as an Alignment, preserving taxon names.
alignment = truth.pcm.simulate_sequence_alignment(
    1500, model=model, seed=37, return_type="alignment",
)

# Supply a different set of starting relationships.
start = toytree.tree("((a:.1,c:.15):.12,(b:.12,d:.15):.13,e:.2);")
```


```python
# Compare the known history with the deliberately incorrect start.
toytree.mtree([truth, start]).draw(
    shape=(1, 2), layout="r", width=580, height=280,
    label=["Generating tree", "Starting tree"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t6def9508605241d6b8b8fff0480b83d5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td62efc19d5c54ae5bbd67f82c4ddca04"><g class="toyplot-coordinates-Cartesian" id="t6b13f63ecc8848ecb36fe8a1d1b7a861"><clipPath id="t6f8c9844ec0d44858470d0593b5f34da"><rect x="30.0" y="65.08298201205173" width="250.0" height="160.0"></rect></clipPath><g clip-path="url(#t6f8c9844ec0d44858470d0593b5f34da)"></g><g class="toyplot-coordinates-Axis" id="t8c1ef5fc5dcb42e0ad52a0e0dfa4ecbb" transform="translate(30.0,225.08298201205173)"><line x1="0.994776540011374" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="25.778431983485707" y1="0" x2="25.778431983485707" y2="-5.0" style=""></line><line x1="67.08452438927621" y1="0" x2="67.08452438927621" y2="-5.0" style=""></line><line x1="108.39061679506676" y1="0" x2="108.39061679506676" y2="-5.0" style=""></line><line x1="149.6967092008573" y1="0" x2="149.6967092008573" y2="-5.0" style=""></line><line x1="191.00280160664778" y1="0" x2="191.00280160664778" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(25.778431983485707,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(67.08452438927621,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(108.39061679506676,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(149.6967092008573,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(191.00280160664778,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t4806c8216b2d408a8b236e94a791a789"><clipPath id="tf574d36fa5ba45b4b1976360db53ad54"><rect x="20.0" y="40.0" width="270.0" height="180.0"></rect></clipPath><g clip-path="url(#tf574d36fa5ba45b4b1976360db53ad54)"><g class="toytree-mark-Toytree" id="t219351fee94e402086f5b522d4cdbd9e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 130.1 183.8 L 130.1 201.7 L 212.7 201.7" id="5,0" style=""></path><path d="M 130.1 183.8 L 130.1 165.8 L 254.0 165.8" id="5,1" style=""></path><path d="M 138.4 112.1 L 138.4 130.0 L 237.5 130.0" id="6,2" style=""></path><path d="M 138.4 112.1 L 138.4 94.2 L 262.3 94.2" id="6,3" style=""></path><path d="M 31.0 118.1 L 31.0 58.3 L 196.2 58.3" id="7,4" style=""></path><path d="M 31.0 118.1 L 31.0 183.8 L 130.1 183.8" id="7,5" style=""></path><path d="M 31.0 118.1 L 31.0 112.1 L 138.4 112.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(212.742,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(254.048,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(237.525,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(196.219,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-51.737" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating tree</text></g></g><g class="toyplot-coordinates-Cartesian" id="tfd89597de4964fa9b2b022fefc44da62"><clipPath id="tf972993608fa41d797a9c7d31f59de65"><rect x="320.0" y="65.08298201205173" width="250.0" height="160.0"></rect></clipPath><g clip-path="url(#tf972993608fa41d797a9c7d31f59de65)"></g><g class="toyplot-coordinates-Axis" id="tb32b2e92ee614541ad18b3dc8cb738e8" transform="translate(320.0,225.08298201205173)"><line x1="0.994776540011374" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="25.778431983485707" y1="0" x2="25.778431983485707" y2="-5.0" style=""></line><line x1="67.08452438927621" y1="0" x2="67.08452438927621" y2="-5.0" style=""></line><line x1="108.39061679506676" y1="0" x2="108.39061679506676" y2="-5.0" style=""></line><line x1="149.6967092008573" y1="0" x2="149.6967092008573" y2="-5.0" style=""></line><line x1="191.00280160664778" y1="0" x2="191.00280160664778" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(25.778431983485707,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(67.08452438927621,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(108.39061679506676,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(149.6967092008573,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(191.00280160664778,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tf6356d4c61f84050a89ca1f1e4efa610"><clipPath id="t01a5551e75444a058425bd8dda43e801"><rect x="310.0" y="40.0" width="270.0" height="180.0"></rect></clipPath><g clip-path="url(#t01a5551e75444a058425bd8dda43e801)"><g class="toytree-mark-Toytree" id="t1e14cace5c8e47ca9b3127ad0e48c149"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 420.1 183.8 L 420.1 201.7 L 502.7 201.7" id="5,0" style=""></path><path d="M 420.1 183.8 L 420.1 165.8 L 544.0 165.8" id="5,1" style=""></path><path d="M 428.4 112.1 L 428.4 130.0 L 527.5 130.0" id="6,2" style=""></path><path d="M 428.4 112.1 L 428.4 94.2 L 552.3 94.2" id="6,3" style=""></path><path d="M 321.0 118.1 L 321.0 58.3 L 486.2 58.3" id="7,4" style=""></path><path d="M 321.0 118.1 L 321.0 183.8 L 420.1 183.8" id="7,5" style=""></path><path d="M 321.0 118.1 L 321.0 112.1 L 428.4 112.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(502.742,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(544.048,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(527.525,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(486.219,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-41.23" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Starting tree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "td62efc19d5c54ae5bbd67f82c4ddca04";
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
        })(modules["toyplot.coordinates.Axis"],"t8c1ef5fc5dcb42e0ad52a0e0dfa4ecbb",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.02141464485888, "min": -0.28120415232000007}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb32b2e92ee614541ad18b3dc8cb738e8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.02141464485888, "min": -0.28120415232000007}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The two trees have the same taxa but different internal splits. They are drawn facing right for readability; this orientation does not identify an evolutionary root. Each panel has its own scale in expected substitutions per site.

## Search and inspect the result

The initial step fits the starting tree's lengths. Each scan then evaluates both NNI alternatives around every internal edge, optimizing the five adjacent lengths. Promising candidates are checked using a complete likelihood calculation and a fit of all branch lengths before an improvement is accepted. Cached partial likelihoods avoid repeatedly evaluating unchanged parts of the tree.


```python
# Search relationships while keeping the supplied HKY85 model fixed.
result = toytree.infer.search_sequence_tree(
    start, alignment, model=model,
    max_rounds=10, max_evaluations=1000, full=True,
)

# Inspect the stopping reason before interpreting the tree.
print(result["stop_reason"])
print("Accepted moves:", result["accepted_moves"])
```

    no_improving_nni
    Accepted moves: 3



```python
# Display the score change separately from the inference call.
pd.Series({
    "Fitted starting tree": result["initial_log_likelihood"],
    "Best verified tree": result["log_likelihood"],
}).round(3)
```




    Fitted starting tree   -6964.006
    Best verified tree     -6654.414
    dtype: float64




```python
# Compare fitted lengths and relationships with the generating tree.
toytree.mtree([truth, result["initial_fit"]["tree"], result["tree"]]).draw(
    shape=(1, 3), layout="r", width=680, height=280,
    label=["Generating tree", "Fitted start", "After search"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="tf5ac7faf0ecb43c6a5c9aef70ade1491" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="280.0px" viewBox="0 0 680.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6967b3b338ec4db5add460a514b3e44d"><g class="toyplot-coordinates-Cartesian" id="t34bed111b81f4fdaa3cc85d64c9ab675"><clipPath id="t0939e60b30cd4e23b1180a86bac3753a"><rect x="30.0" y="65.08298201205173" width="186.66666666666666" height="160.0"></rect></clipPath><g clip-path="url(#t0939e60b30cd4e23b1180a86bac3753a)"></g><g class="toyplot-coordinates-Axis" id="t431020f74d0d426f9fb95487bc629b13" transform="translate(30.0,225.08298201205173)"><line x1="0.9908835771186477" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="18.996659600769004" y1="0" x2="18.996659600769004" y2="-5.0" style=""></line><line x1="49.00628630685289" y1="0" x2="49.00628630685289" y2="-5.0" style=""></line><line x1="79.01591301293679" y1="0" x2="79.01591301293679" y2="-5.0" style=""></line><line x1="109.02553971902071" y1="0" x2="109.02553971902071" y2="-5.0" style=""></line><line x1="139.0351664251046" y1="0" x2="139.0351664251046" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(18.996659600769004,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(49.00628630685289,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(79.01591301293679,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(109.02553971902071,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(139.0351664251046,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7940d66cd5834c599ea3d98c72da301f"><clipPath id="tefcebec834d6464aac536302b7962e3f"><rect x="20.0" y="40.0" width="206.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#tefcebec834d6464aac536302b7962e3f)"><g class="toytree-mark-Toytree" id="tb33082e6e950448e8c07d6df4b22b5f7"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 103.0 183.8 L 103.0 201.7 L 163.0 201.7" id="5,0" style=""></path><path d="M 103.0 183.8 L 103.0 165.8 L 193.0 165.8" id="5,1" style=""></path><path d="M 109.0 112.1 L 109.0 130.0 L 181.0 130.0" id="6,2" style=""></path><path d="M 109.0 112.1 L 109.0 94.2 L 199.0 94.2" id="6,3" style=""></path><path d="M 31.0 118.1 L 31.0 58.3 L 151.0 58.3" id="7,4" style=""></path><path d="M 31.0 118.1 L 31.0 183.8 L 103.0 183.8" id="7,5" style=""></path><path d="M 31.0 118.1 L 31.0 112.1 L 109.0 112.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(163.033,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(193.043,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(181.039,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(199.045,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(151.029,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-51.737" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating tree</text></g></g><g class="toyplot-coordinates-Cartesian" id="t21c840692fad4838beae87438bb0f9c7"><clipPath id="t42b9be088972442bba89fd78fd488495"><rect x="256.66666666666663" y="65.08298201205173" width="186.66666666666669" height="160.0"></rect></clipPath><g clip-path="url(#t42b9be088972442bba89fd78fd488495)"></g><g class="toyplot-coordinates-Axis" id="t76eed257fa4f43f18d5015ca53237d2d" transform="translate(256.66666666666663,225.08298201205173)"><line x1="0.9908835771186669" y1="0" x2="169.04479313118858" y2="0" style=""></line><g><line x1="2.8432120395843166" y1="0" x2="2.8432120395843166" y2="-5.0" style=""></line><line x1="36.08352825790516" y1="0" x2="36.08352825790516" y2="-5.0" style=""></line><line x1="69.32384447622603" y1="0" x2="69.32384447622603" y2="-5.0" style=""></line><line x1="102.5641606945469" y1="0" x2="102.5641606945469" y2="-5.0" style=""></line><line x1="135.80447691286773" y1="0" x2="135.80447691286773" y2="-5.0" style=""></line><line x1="169.04479313118858" y1="0" x2="169.04479313118858" y2="-5.0" style=""></line></g><g><g transform="translate(2.8432120395843166,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(36.08352825790516,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(69.32384447622603,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(102.5641606945469,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(135.80447691286773,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.04479313118858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tc8547659c1864a099be2f7cc9405a991"><clipPath id="t28b8fe09fde64702af4260a486aa91ae"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t28b8fe09fde64702af4260a486aa91ae)"><g class="toytree-mark-Toytree" id="t939aa3493ba24614a7e55f07b2153efc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 257.7 141.9 L 257.7 201.7 L 412.1 201.7" id="7,0" style=""></path><path d="M 257.7 147.9 L 257.7 165.8 L 397.1 165.8" id="5,1" style=""></path><path d="M 257.7 147.9 L 257.7 130.0 L 392.5 130.0" id="5,2" style=""></path><path d="M 257.7 76.2 L 257.7 94.2 L 425.7 94.2" id="6,3" style=""></path><path d="M 257.7 76.2 L 257.7 58.3 L 411.5 58.3" id="6,4" style=""></path><path d="M 257.7 141.9 L 257.7 147.9 L 257.7 147.9" id="7,5" style=""></path><path d="M 257.7 141.9 L 257.7 76.2 L 257.7 76.2" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(412.104,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(397.073,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(392.523,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(425.711,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(411.457,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-36.169" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Fitted start</text></g></g><g class="toyplot-coordinates-Cartesian" id="tc1b33f06a49340a9b09edd1d456329b9"><clipPath id="te1c02e6c57144c77941c42ff67125120"><rect x="483.3333333333333" y="65.08298201205173" width="186.66666666666669" height="160.0"></rect></clipPath><g clip-path="url(#te1c02e6c57144c77941c42ff67125120)"></g><g class="toyplot-coordinates-Axis" id="tb5597278f1994cdcad7dbc0c4fd67c80" transform="translate(483.3333333333333,225.08298201205173)"><line x1="0.9908835771186618" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="39.266735562287245" y1="0" x2="39.266735562287245" y2="-5.0" style=""></line><line x1="82.52608808525432" y1="0" x2="82.52608808525432" y2="-5.0" style=""></line><line x1="125.78544060822139" y1="0" x2="125.78544060822139" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(39.266735562287245,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(82.52608808525432,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(125.78544060822139,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7b2d146b337844e1b0eb0c8d5964edac"><clipPath id="t5a15d398c283429393bc5fad2f7b71cb"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t5a15d398c283429393bc5fad2f7b71cb)"><g class="toytree-mark-Toytree" id="t1e913ee4cd3d46a4ae0eb3fe2c10c975"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 484.3 156.9 L 484.3 201.7 L 533.1 201.7" id="7,0" style=""></path><path d="M 484.3 156.9 L 484.3 165.8 L 548.5 165.8" id="7,1" style=""></path><path d="M 532.6 103.1 L 532.6 130.0 L 617.6 130.0" id="6,2" style=""></path><path d="M 586.4 76.2 L 586.4 94.2 L 652.4 94.2" id="5,3" style=""></path><path d="M 586.4 76.2 L 586.4 58.3 L 629.1 58.3" id="5,4" style=""></path><path d="M 532.6 103.1 L 532.6 76.2 L 586.4 76.2" id="6,5" style=""></path><path d="M 484.3 156.9 L 484.3 103.1 L 532.6 103.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(533.11,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(548.487,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(617.624,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(652.378,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(629.09,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-40.845" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">After search</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6967b3b338ec4db5add460a514b3e44d";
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
        })(modules["toyplot.coordinates.Axis"],"t431020f74d0d426f9fb95487bc629b13",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.029360367771428565, "min": -0.28165094285714287}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t76eed257fa4f43f18d5015ca53237d2d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.026506777823259067, "min": -0.25427675239445713}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb5597278f1994cdcad7dbc0c4fd67c80",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.04073540750782727, "min": -0.39077051151294956}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Here the search recovers the generating splits and increases the log likelihood. The arbitrary drawing roots differ, but both trees contain the splits `a,b | c,d,e` and `c,d | a,b,e`. In the fitted starting tree, both internal lengths reach zero, so its unresolved appearance hides the retained starting topology. The estimated lengths differ from the generating lengths because the alignment is a finite random sample. A better likelihood on these observations does not establish that every inferred split is correct.

The returned tree is unrooted and has no root stem. Internal names, support values, and other internal metadata are cleared because the relationships may have changed. Tip names and their copied features are retained; node indices can change. The input tree and alignment are unchanged.


```python
# Select accepted steps from the recorded search history.
accepted = result["history"].loc[result["history"]["accepted"]]

# Show the independently verified improvements.
accepted[["round", "verified_log_likelihood", "refitted_log_likelihood"]].round(3)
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
      <th>round</th>
      <th>verified_log_likelihood</th>
      <th>refitted_log_likelihood</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>1</td>
      <td>-6957.962</td>
      <td>-6957.124</td>
    </tr>
    <tr>
      <th>7</th>
      <td>2</td>
      <td>-6779.470</td>
      <td>-6761.991</td>
    </tr>
    <tr>
      <th>9</th>
      <td>3</td>
      <td>-6654.458</td>
      <td>-6654.414</td>
    </tr>
  </tbody>
</table>
</div>



The two score columns distinguish complete evaluation of the locally optimized candidate from the subsequent fit of all its branches. Every accepted row must improve on the preceding verified tree. Full results also retain the starting and final fitting diagnostics, warnings, and any numerical failures.

## Refit model parameters during search

A fixed substitution model can constrain the inferred relationships as well as branch lengths. `search_sequence_tree_joint` alternates two existing tools: it fits selected model parameters and lengths on the current topology, then searches NNI relationships with that fitted model held fixed. Changing the topology can make another parameter fit worthwhile, so the process can repeat.

Here we use the same simulated alignment but start HKY85 with equal base frequencies and a transition ratio of two. We select both for estimation; the generating values remain available for comparison, but would usually be unknown in an empirical analysis. This is still one selected model family, not model selection.



```python
# Supply starting values for the selected HKY85 parameters.
starting_model = toytree.infer.NucleotideModel(
    "HKY85", kappa=2, base_frequencies=[0.25, 0.25, 0.25, 0.25],
)

# Alternate parameter fitting and topology searches with shared work limits.
joint = toytree.infer.search_sequence_tree_joint(
    start, alignment, model=starting_model,
    fit_parameters=("kappa", "base_frequencies"),
    max_cycles=5, max_evaluations=300, max_refits=60, full=True,
)

# Check completion before interpreting the selected result.
print(joint["stop_reason"])
print("Complete:", joint["complete"])

```

    coordinate_stall
    Complete: True



```python
# Compare the initial parameter fit with the best alternating-search result.
toytree.mtree([joint["initial_fit"]["tree"], joint["tree"]]).draw(
    shape=(1, 2), layout="r", width=580, height=280,
    label=["Initial parameter fit", "After alternation"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);

```


<div class="toyplot" id="t2f815ed716f34f04bc384db5bc1382c5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="280.0px" viewBox="0 0 580.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7c9458510cef48b592ccd78f846e900c"><g class="toyplot-coordinates-Cartesian" id="t61714dbf536c4a34b3115272e8c49f45"><clipPath id="ta5facc1e1179456d91a9580d779d229c"><rect x="30.0" y="65.08298201205173" width="250.0" height="160.0"></rect></clipPath><g clip-path="url(#ta5facc1e1179456d91a9580d779d229c)"></g><g class="toyplot-coordinates-Axis" id="t8d9f6de1450a48bf9ea66df9da615164" transform="translate(30.0,225.08298201205173)"><line x1="0.9947765400113449" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="2.149901828678928" y1="0" x2="2.149901828678928" y2="-5.0" style=""></line><line x1="48.1817002654308" y1="0" x2="48.1817002654308" y2="-5.0" style=""></line><line x1="94.21349870218268" y1="0" x2="94.21349870218268" y2="-5.0" style=""></line><line x1="140.24529713893457" y1="0" x2="140.24529713893457" y2="-5.0" style=""></line><line x1="186.27709557568645" y1="0" x2="186.27709557568645" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(2.149901828678928,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(48.1817002654308,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(94.21349870218268,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(140.24529713893457,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.27709557568645,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t38e6671a9f28450e9a542a8ea0689299"><clipPath id="t3158b44a45b74150b12ec34f25e1d96e"><rect x="20.0" y="40.0" width="270.0" height="180.0"></rect></clipPath><g clip-path="url(#t3158b44a45b74150b12ec34f25e1d96e)"><g class="toytree-mark-Toytree" id="t54c48e617d79493f8fd093b5e4476543"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 31.0 141.9 L 31.0 201.7 L 243.8 201.7" id="7,0" style=""></path><path d="M 31.0 147.9 L 31.0 165.8 L 222.8 165.8" id="5,1" style=""></path><path d="M 31.0 147.9 L 31.0 130.0 L 216.8 130.0" id="5,2" style=""></path><path d="M 31.0 76.2 L 31.0 94.2 L 262.3 94.2" id="6,3" style=""></path><path d="M 31.0 76.2 L 31.0 58.3 L 242.7 58.3" id="6,4" style=""></path><path d="M 31.0 141.9 L 31.0 147.9 L 31.0 147.9" id="7,5" style=""></path><path d="M 31.0 141.9 L 31.0 76.2 L 31.0 76.2" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(243.828,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(222.839,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(216.775,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(242.748,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-62.62900000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Initial parameter fit</text></g></g><g class="toyplot-coordinates-Cartesian" id="t6b4065b25cad41cf87739ca2ca5dd65f"><clipPath id="tfc3594290e9b404d9330e522e0e6e1da"><rect x="320.0" y="65.08298201205173" width="250.0" height="160.0"></rect></clipPath><g clip-path="url(#tfc3594290e9b404d9330e522e0e6e1da)"></g><g class="toyplot-coordinates-Axis" id="t1c6dcc394ee44d46b05852b170f1eea2" transform="translate(320.0,225.08298201205173)"><line x1="0.9947765400113501" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="52.968099076303155" y1="0" x2="52.968099076303155" y2="-5.0" style=""></line><line x1="112.74836405501487" y1="0" x2="112.74836405501487" y2="-5.0" style=""></line><line x1="172.5286290337266" y1="0" x2="172.5286290337266" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(52.968099076303155,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(112.74836405501487,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(172.5286290337266,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t17db3a6896d34bd2947d40f57588d112"><clipPath id="tabbb7e1199b84b3b81c6ffe4004fdfef"><rect x="310.0" y="40.0" width="270.0" height="180.0"></rect></clipPath><g clip-path="url(#tabbb7e1199b84b3b81c6ffe4004fdfef)"><g class="toytree-mark-Toytree" id="t4b4f25ad5e1249769611e525bf357288"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 321.0 156.9 L 321.0 201.7 L 388.2 201.7" id="7,0" style=""></path><path d="M 321.0 156.9 L 321.0 165.8 L 409.3 165.8" id="7,1" style=""></path><path d="M 387.4 103.1 L 387.4 130.0 L 504.4 130.0" id="6,2" style=""></path><path d="M 461.4 76.2 L 461.4 94.2 L 552.3 94.2" id="5,3" style=""></path><path d="M 461.4 76.2 L 461.4 58.3 L 520.1 58.3" id="5,4" style=""></path><path d="M 387.4 103.1 L 387.4 76.2 L 461.4 76.2" id="6,5" style=""></path><path d="M 321.0 156.9 L 321.0 103.1 L 387.4 103.1" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(388.201,201.683)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(409.312,165.841)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(504.382,130)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,94.1585)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(520.148,58.317)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-54.061" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">After alternation</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t7c9458510cef48b592ccd78f846e900c";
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
        })(modules["toyplot.coordinates.Axis"],"t8d9f6de1450a48bf9ea66df9da615164",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.019216179454588797, "min": -0.25233523553466297}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1c6dcc394ee44d46b05852b170f1eea2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.029593555655635928, "min": -0.3886046575657796}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The initial parameter fit retains the incorrect starting splits, but both internal lengths reach zero, so its drawing appears unresolved. After alternation, the tree recovers the generating unrooted splits `a,b | c,d,e` and `c,d | a,b,e`. The panels have independent scales. Here topology search supplies most of the likelihood gain; the following parameter refit adds a smaller improvement. This successful simulation does not establish that higher likelihood always means more accurate relationships.



```python
# Display the stage history separately from the inference call.
joint["history"][[
    "cycle", "stage", "log_likelihood", "accepted", "status",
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
      <th>cycle</th>
      <th>stage</th>
      <th>log_likelihood</th>
      <th>accepted</th>
      <th>status</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>parameters</td>
      <td>-6962.243</td>
      <td>True</td>
      <td>fitted</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>topology</td>
      <td>-6653.209</td>
      <td>True</td>
      <td>no_improving_nni</td>
    </tr>
    <tr>
      <th>2</th>
      <td>1</td>
      <td>parameters</td>
      <td>-6653.144</td>
      <td>True</td>
      <td>fitted</td>
    </tr>
    <tr>
      <th>3</th>
      <td>2</td>
      <td>topology</td>
      <td>-6653.144</td>
      <td>False</td>
      <td>no_improving_nni</td>
    </tr>
    <tr>
      <th>4</th>
      <td>2</td>
      <td>parameters</td>
      <td>-6653.144</td>
      <td>False</td>
      <td>fitted</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Inspect the most recent successful parameter fit in this completed example.
last_parameter_fit = joint["parameter_fits"][-1]
last_parameter_fit["parameters"][["fitted", "estimated", "at_bound"]].round(4)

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
      <th>fitted</th>
      <th>estimated</th>
      <th>at_bound</th>
    </tr>
    <tr>
      <th>parameter</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>kappa</th>
      <td>2.8257</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_A</th>
      <td>0.2921</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_C</th>
      <td>0.1966</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_G</th>
      <td>0.2011</td>
      <td>True</td>
      <td>False</td>
    </tr>
    <tr>
      <th>pi_T</th>
      <td>0.3101</td>
      <td>True</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



The final parameter fit estimates kappa at about 2.83, compared with the generating value of 3. Finite simulated data need not recover the generating parameters exactly.

The history records every attempted stage, including rejected updates. Only an independently rescored improvement replaces the best tree and model together. `parameter_fits` retains the selected-parameter fits, while `searches` retains the intervening fixed-model searches. A later failure can return an earlier verified pair; a failed stage is recorded as `None`. The [Tree likelihood and fitting](infer-sequence-tree.md) explains parameter choices, numerical bounds, and boundary flags.

To reproduce the score, use the returned model and rate mixture together with the tree. The starting HKY85 model is no longer the fitted model.

For numerical failures during joint fitting, `failure_diagnostics` retains the stage, cycle, and structured rejection details in addition to the existing error strings. It can distinguish a derivative-check failure from an unconverged optimizer. An initial failure still raises because there is no verified fallback tree.



```python
# Recompute the selected score with its corresponding model and rate mixture.
joint_score = toytree.infer.sequence_tree_loglikelihood(
    joint["tree"], alignment, model=joint["fitted_model"],
    rate_mixture=joint["rate_mixture"],
)

# Display the independently recomputed score.
print(f"Rescored log-likelihood: {joint_score:.3f}")

```

    Rescored log-likelihood: -6653.144


`max_evaluations` and `max_refits` are totals across the entire alternating run. Full fits include the initial parameter fit, later parameter fits, and all full branch fits within the topology searches, including failed attempts. A full fit can itself try multiple optimizer starts. `max_cycles` limits search/refit cycles after the initial fit; `max_rounds` limits scans within each topology stage. These controls bound work, not elapsed time. A topology search can consume the remaining fit budget before its new topology receives a parameter refit; the best verified tree/model pair is still returned.

`coordinate_stall` means a complete fixed-model topology stage was followed by a parameter fit with no accepted improvement. It is a local stopping condition, not a global optimum. Even `verify_neighbors=True` checks neighbors with parameters fixed: it does not jointly reestimate parameters on every alternative topology. Other stopping reasons report a budget or numerical failure and leave `complete=False`.

For a supplied discrete-gamma mixture, `fit_alpha=True` also reestimates its shape between searches. The number of categories stays fixed. Other parameter options match `fit_sequence_tree`; neither this method nor starting-tree agreement provides branch support. The [alternating-search validation study](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search/joint) compares independent component calls, exhaustive small-tree fits, and bounded simulation runs, including incomplete outcomes.


### Jointly check neighboring topologies

A neighbor rejected under the current model could improve after its parameters change. Enable `verify_joint_neighbors=True` to check this possibility at a coordinate stall. It fits lengths and the selected parameters on every neighboring topology, independently checks their scores, and resumes alternation if one improves. This is an additional check; `verify_neighbors=True` retains its separate fixed-model meaning.



```python
# Continue from the fitted tree and jointly audit its NNI neighbors.
joint_checked = toytree.infer.search_sequence_tree_joint(
    joint["tree"], alignment, model=joint["fitted_model"],
    rate_mixture=joint["rate_mixture"],
    fit_parameters=("kappa", "base_frequencies"),
    verify_joint_neighbors=True,
    max_cycles=5, max_evaluations=100, max_refits=40, full=True,
)

# Distinguish a completed joint check from a coordinate stall alone.
print("Complete:", joint_checked["complete"])
print("Joint neighborhood verified:", joint_checked["joint_neighborhood_verified"])

```

    Complete: True
    Joint neighborhood verified: True



```python
# Display the scores from the joint neighbor fits separately.
joint_checked["history"].query("stage == 'joint_neighbor'")[[
    "log_likelihood", "best_log_likelihood", "accepted", "status",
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
      <th>log_likelihood</th>
      <th>best_log_likelihood</th>
      <th>accepted</th>
      <th>status</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>-6759.95</td>
      <td>-6653.144</td>
      <td>False</td>
      <td>fitted</td>
    </tr>
    <tr>
      <th>4</th>
      <td>-6759.95</td>
      <td>-6653.144</td>
      <td>False</td>
      <td>fitted</td>
    </tr>
    <tr>
      <th>5</th>
      <td>-6733.67</td>
      <td>-6653.144</td>
      <td>False</td>
      <td>fitted</td>
    </tr>
    <tr>
      <th>6</th>
      <td>-6733.67</td>
      <td>-6653.144</td>
      <td>False</td>
      <td>fitted</td>
    </tr>
  </tbody>
</table>
</div>



None of the four NNI neighbors improves this five-tip result after joint fitting. The original comparison figure therefore still describes the selected topology. `joint_neighborhood_verified=True` means that every neighbor was successfully fitted and checked at the final tree; it does not establish a global topology optimum or a global parameter optimum on each neighbor.

The check is optional because every attempted neighbor costs one proposal and one full fit from the shared budgets, including failed attempts and neighbors previously screened with a fixed model. A budget limit or failed fit leaves the check incomplete. Any verified improvement already found is retained, but its new neighborhood still needs checking. Inspect `joint_audits` and the stage history for these outcomes. The [joint-neighbor validation record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search/joint_audit) reports independent neighbor fits, budget and failure checks, and measured costs.

The earlier larger examples exposed numerical verification failures. The joint fitter now uses converged numerical derivative estimates and reports distinct rejection reasons; see the [reliability record](https://github.com/eaton-lab/toytree/tree/master/validation/joint_fit_reliability) for the rechecks. Use the completion flags and error records: a successful fit alone does not establish a completed topology search.


## Check sensitivity to the starting tree

A completed NNI search can still stop at a local optimum. `search_sequence_tree_multistart` repeats the same fixed-model search from supplied trees and, optionally, additional seeded random starts. It returns the highest verified likelihood among those runs. The starting tree affects optimization; it is not an additional observation.

Here we retain the deliberately incorrect starting tree and add three randomly labelled Yule topologies. The integer seed reproduces those alternatives. The branch lengths of generated starts are initialized to 0.1 and then fitted. All four searches use the same alignment, model, and numerical controls.


```python
# Repeat the search from one supplied and three reproducible random starts.
multiple = toytree.infer.search_sequence_tree_multistart(
    [start], alignment, model=model, n_random=3, seed=12,
    max_rounds=10, max_evaluations=1000, full=True,
)

# Check whether every requested search completed.
print("Complete:", multiple["complete"])
print("Selected start:", multiple["best_start"])
```

    Complete: True
    Selected start: 2



```python
# Display per-start scores separately from the search call.
summary = multiple["starts"][[
    "source", "log_likelihood", "log_likelihood_gap", "stop_reason",
]]

summary.round(3)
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
      <th>source</th>
      <th>log_likelihood</th>
      <th>log_likelihood_gap</th>
      <th>stop_reason</th>
    </tr>
    <tr>
      <th>start</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>supplied</td>
      <td>-6654.414</td>
      <td>0.0</td>
      <td>no_improving_nni</td>
    </tr>
    <tr>
      <th>1</th>
      <td>random</td>
      <td>-6654.414</td>
      <td>0.0</td>
      <td>no_improving_nni</td>
    </tr>
    <tr>
      <th>2</th>
      <td>random</td>
      <td>-6654.414</td>
      <td>0.0</td>
      <td>no_improving_nni</td>
    </tr>
    <tr>
      <th>3</th>
      <td>random</td>
      <td>-6654.414</td>
      <td>0.0</td>
      <td>no_improving_nni</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Count distinct endpoint topologies without treating them as support values.
endpoints = multiple["starts"]["topology"].dropna().nunique()
print("Distinct endpoint topologies:", endpoints)
```

    Distinct endpoint topologies: 1


A zero likelihood gap identifies a best-scoring run; small numerical differences can disappear after rounding. Selection uses the unrounded scores, and exact ties retain the first start. In this example the searches reach the same unrooted topology. That agreement is evidence of search consistency on these data, not a confidence value for its branches.

Budgets apply **to each start**. Adding random starts increases the total allowed work. Duplicate starting topologies are retained, and searches run sequentially. A run that reaches a budget or encounters a numerical problem after its initial fit can still contribute its last verified tree. Its stopping reason remains visible even if it wins. A failed initial fit has no eligible result; if every initial fit fails, the method raises.

Use `multiple["tree"]` for the selected tree, `multiple["best_result"]` for its detailed single-start diagnostics, and `multiple["results"]` for every run in order. The overall `complete` flag requires every requested search to finish its local scan; it does not certify a globally optimal topology.

## Check a stalled neighborhood more thoroughly

The five-branch screen can overlook a topology that improves only after other lengths change. Set `verify_neighbors=True` to refit every neighboring topology when that screen stalls. The returned `neighborhood_verified` flag is true only if a complete refitted check finds no improvement at the final tree. These remain numerical branch fits; this flag does not establish a globally optimal tree.



```python
# Fully check the neighbors of the previously selected tree.
audited = toytree.infer.search_sequence_tree(
    multiple["tree"], alignment, model=model,
    verify_neighbors=True, max_refits=50, full=True,
)

# Distinguish a completed refitted check from a local screen.
print(audited["stop_reason"])
print("Neighborhood verified:", audited["neighborhood_verified"])
print("Full fits:", audited["full_refits"])

```

    no_improving_refitted_nni
    Neighborhood verified: True
    Full fits: 5


`max_refits` counts full branch-length fits, including the initial fit and failed attempts. The audit reuses the locally evaluated proposals, so it does not charge them twice against `max_evaluations`. An interrupted audit returns any verified improvement it found but cannot certify the final neighborhood. This more thorough check costs extra fits and still cannot escape a genuine NNI local optimum.

## Perturb relationships and refine again

`search_sequence_tree_perturb` makes seeded NNI walks from the current best tree and searches again from each perturbed arrangement. A walk may temporarily worsen the fit or undo an earlier move. The best tree is replaced only by a verified improvement after refinement. Repeated starting topologies and unsuccessful attempts remain in the report.
Each perturbation step samples uniformly from the same sorted set of NNI neighbors, but constructs only the selected tree. This reduces restart overhead without changing seeded walks or search budgets. Likelihood fitting can still dominate total runtime; see the [perturbation sampling measurements](https://github.com/eaton-lab/toytree/tree/master/validation/perturbation_sampling) for timings and compatibility checks.



```python
# Try two small perturbations, keeping the substitution model fixed.
perturbed = toytree.infer.search_sequence_tree_perturb(
    multiple["tree"], alignment, model=model,
    n_perturbations=2, perturbation_steps=3, seed=17,
    max_evaluations=300, max_evaluations_per_attempt=100,
    max_refits=60, max_refits_per_attempt=20, full=True,
)

# Check whether all requested searches completed their checks.
print("Complete:", perturbed["complete"])
print("Selected attempt:", perturbed["best_attempt"])

```

    Complete: True
    Selected attempt: 0



```python
# Inspect attempted improvements separately from the method call.
perturbation_summary = perturbed["attempts"][[
    "log_likelihood", "accepted", "best_log_likelihood", "stop_reason",
]]

perturbation_summary.round(3)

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
      <th>log_likelihood</th>
      <th>accepted</th>
      <th>best_log_likelihood</th>
      <th>stop_reason</th>
    </tr>
    <tr>
      <th>attempt</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>-6654.414</td>
      <td>True</td>
      <td>-6654.414</td>
      <td>no_improving_refitted_nni</td>
    </tr>
    <tr>
      <th>1</th>
      <td>-6654.414</td>
      <td>False</td>
      <td>-6654.414</td>
      <td>no_improving_refitted_nni</td>
    </tr>
    <tr>
      <th>2</th>
      <td>-6654.414</td>
      <td>False</td>
      <td>-6654.414</td>
      <td>no_improving_refitted_nni</td>
    </tr>
  </tbody>
</table>
</div>



Attempt zero is the initial search. The best-so-far score can only increase; a perturbed run can end with a worse score without replacing it. Here the starting result is already strong, so these extra searches need not improve it. In the saved harder cases, perturbations test escape from poorer optima; they are not a guarantee of improvement.

Unlike independent multi-start searches, **proposal and full-fit budgets are totals across all attempts** here. `max_rounds` still applies to each attempt. Full-neighbor checking is enabled by default in this method. `complete` means every requested attempt finished its local checks; neither completion nor repeated agreement provides branch support.

Per-attempt caps reserve opportunities to explore: here each of the three runs, including the initial run, can use at most 100 proposals and 20 full fits. A run also cannot exceed the remaining total. Without these optional caps, the initial search can spend the entire budget before any perturbation is tried. Unused work remains available to later attempts, but is not spent automatically after the requested attempts finish.

Stopping at an attempt cap leaves that run incomplete, even if every requested attempt was started. The `budget_scope` column distinguishes an attempt cap from the total limit when a run stops for either budget.



```python
# Compare each attempt's allocated work with its actual use.
allocation = perturbed["attempts"][[
    "proposal_limit", "proposals", "refit_limit", "full_refits",
]]

allocation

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
      <th>proposal_limit</th>
      <th>proposals</th>
      <th>refit_limit</th>
      <th>full_refits</th>
    </tr>
    <tr>
      <th>attempt</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>100</td>
      <td>4</td>
      <td>20</td>
      <td>5</td>
    </tr>
    <tr>
      <th>1</th>
      <td>100</td>
      <td>16</td>
      <td>20</td>
      <td>8</td>
    </tr>
    <tr>
      <th>2</th>
      <td>100</td>
      <td>12</td>
      <td>20</td>
      <td>7</td>
    </tr>
  </tbody>
</table>
</div>



The allocation table separates the allowance from work actually used. In our [30–100-tip allocation study](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search/allocation), the best strategy depended on the dataset: reserving work for restarts sometimes improved the likelihood, while other cases benefited from refining one start longer. The study's small budgets left the searches incomplete and topology recovery poor. Use the caps to control exploration, and inspect both score changes and stopping reasons; they are not recommended universal settings.


## Adapt the allowance to search progress

Use `allocation="adaptive"` to continue unfinished work before trying another perturbation. Each new start initially receives an equal share of the total proposal and full-fit budgets. At a round boundary, a run earns a doubled allowance if it accepted topology moves and improved the best score so far. A partial scan or audit also earns continuation so it can finish its pending decision. Every allowance is limited by the remaining total.

Here we deliberately use a small budget to make the decisions visible. Omit `max_evaluations_per_attempt` and `max_refits_per_attempt` with adaptive allocation: those fixed caps belong to the default `allocation="fixed"` mode.



```python
# Continue improving runs while sharing a small total allowance with restarts.
adaptive = toytree.infer.search_sequence_tree_perturb(
    start, alignment, model=model,
    allocation="adaptive", n_perturbations=2, seed=17,
    max_evaluations=30, max_refits=30, full=True,
)
```

    /tmp/ipykernel_1011928/373377235.py:2: RuntimeWarning: Sequence perturbation search has warnings or incomplete attempts; returning the best verified tree. Inspect full=True reports.
      adaptive = toytree.infer.search_sequence_tree_perturb(



```python
# Show each allocation decision separately from the search call.
adaptive_chunks = adaptive["attempts"][[
    "start", "kind", "proposals", "full_refits", "pending_work", "stop_reason",
]]

adaptive_chunks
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
      <th>start</th>
      <th>kind</th>
      <th>proposals</th>
      <th>full_refits</th>
      <th>pending_work</th>
      <th>stop_reason</th>
    </tr>
    <tr>
      <th>attempt</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>initial</td>
      <td>10</td>
      <td>3</td>
      <td>True</td>
      <td>max_evaluations</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>continuation</td>
      <td>6</td>
      <td>5</td>
      <td>False</td>
      <td>no_improving_refitted_nni</td>
    </tr>
    <tr>
      <th>2</th>
      <td>1</td>
      <td>perturbation</td>
      <td>10</td>
      <td>3</td>
      <td>True</td>
      <td>max_evaluations</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1</td>
      <td>continuation</td>
      <td>4</td>
      <td>1</td>
      <td>False</td>
      <td>max_evaluations</td>
    </tr>
  </tbody>
</table>
</div>



The table records newly consumed proposals for each chunk. A continuation retains the current scan, candidate order, and completed refits; it does not refit the initial tree or repeat completed proposals. Between chunks, a paused scan or audit retains its pending decision. At the final proposal limit, an unfinished scan can use the remaining full-fit budget to verify its already evaluated improving candidates, in local-score order. This adds no proposals. The returned tree must pass complete likelihood checks; a promising local score alone is insufficient. The partial scan remains incomplete, even if it produces a better tree. Exhausting the full-fit budget can still leave candidates unverified.

Here all 30 proposals are used before the second perturbation can start, so the warning and incomplete overall result are expected.

The `start` column identifies the initial tree or perturbation; multiple rows can belong to one start. `pending_work` distinguishes a paused decision from a round boundary. `max_rounds` limits newly started rounds per chunk; finishing a pending round does not count again. Continuations make no random draws. `complete` requires every requested start to finish its checks. A completed continuation of the same best fit updates its verification flag. Individual result histories accumulate within a start, while their work counts describe only that chunk.

Retaining unfinished work can spend the budget before reaching useful restarts. Adaptive allocation remains an opt-in heuristic. Before this final-budget improvement, a [comparison of complete search strategies](https://github.com/eaton-lab/toytree/tree/master/validation/search_strategy_comparison), found that adaptive allocation achieved a higher likelihood than fixed-third restarts in 6 of 16 dataset/start pairs, tied in 6, and was lower in 4. One longer search outscored adaptive allocation in 10 pairs. These were eight short simulated alignments with two starts each; the larger searches all exhausted a work budget. Start with one search, inspect whether it finished, and use restarts to assess sensitivity to its endpoint. The results do not establish a universally best allocation.

The [continuation validation record](https://github.com/eaton-lab/toytree/tree/master/validation/resumable_search) compares resumed and uninterrupted decisions and documents the saved work. The [earlier allocation study](https://github.com/eaton-lab/toytree/tree/master/validation/adaptive_search) measured the preceding implementation, which repeated initial fits and partial scans; its allocation results do not directly describe this version. Always inspect stopping reasons as well as scores. Retained state is private to the active call, not a saved checkpoint.

The [final-budget validation record](https://github.com/eaton-lab/toytree/tree/master/validation/search_final_budget) replays two previously unfinished scans and checks the additional fits and unchanged proposal limits.


## Budgets and incomplete searches

`max_evaluations` counts attempted NNI proposals, not the optimizer's likelihood evaluations. `max_rounds` limits neighborhood scans. A partial final scan may still accept an improvement, but exhausting either budget produces a warning and returns the best verified tree so far.

Choose the next action from the stopping reason, not just whether a tree was returned:

| Result | Interpretation | Useful next check |
| --- | --- | --- |
| A work limit was reached | The search is unfinished | Continue with a larger allowance or reserve work for other starts. |
| `no_improving_nni` | The local screen stalled | Audit neighbors with `verify_neighbors=True`. |
| `no_improving_refitted_nni` | Full neighbor fits found no improvement | Compare independent starts or try bounded perturbations. |
| `numerical_failure` | A fit could not be verified | Inspect the recorded error before interpreting completion. |

In our [matched-budget recovery study](https://github.com/eaton-lab/toytree/tree/master/validation/search_recovery), perturbations escaped a verified six-tip local optimum. However, splitting a limited allowance between starts sometimes left larger searches worse than continuing one start. Refitting every neighbor at every round also failed to improve results in the tested comparisons and consumed more of the allowance; that experimental strategy is not exposed. These are dataset-dependent search choices, not confidence measures or guarantees of recovering the generating history.



```python
# Deliberately allow too little work to establish local completion.
limited = toytree.infer.search_sequence_tree(
    start, alignment, model=model, max_evaluations=1, full=True,
)
```

    /home/deren/Documents/tools/toytree/toytree/infer/src/sequence_search.py:157: RuntimeWarning: Sequence topology search stopped: max_evaluations; returning best verified tree.
      return _search_sequence_tree(



```python
# A valid returned tree is not evidence that the search completed.
print(limited["stop_reason"])
print("Complete:", limited["search_complete"])
```

    max_evaluations
    Complete: False


The warning is expected in this deliberately limited run. `no_improving_nni` means that a complete scan found no improvement under this local optimization procedure. `max_rounds`, `max_evaluations`, and `max_refits` mean the allotted work ended. `no_improving_refitted_nni` additionally records a completed full-neighbor check. `numerical_failure` means a proposal could not be verified; inspect `errors` and `history` before continuing. If the initial fit fails, the method raises because there is no verified fallback tree.

## Scope and limitations

Use a binary starting tree with at least four taxa and a matching alignment. Binary drawing roots are suppressed; polytomies and unary chains are rejected. Branch lengths must be finite and nonnegative, and their observable split sums must fit within `max_length` (default 10). A distance tree with negative estimates can first be [Fit branch lengths to distances](infer-distance-fit.md).

NNI explores nearby arrangements and can stop at a local optimum. The locally best proposal need not be the best after every alternative is globally refitted; the standard search checks promising candidates in descending local-score order and accepts the first verified improvement. Use the multi-start method to assess sensitivity to different justified starting trees, or bounded perturbations to explore beyond the best current endpoint. In the screening audit, one neighbor lost about 124 log-likelihood units after local fitting but gained about 12.9 after all its lengths were refitted. Local screening therefore can miss an improving neighbor; it is not an approximation error in the cached likelihood calculation. The optional full-neighbor check addresses this screening limitation at a stalled endpoint, but a sequence of individually unfavorable moves may still be needed to reach a better region. No bootstrap support or confidence values are computed. The fixed-model searches keep substitution parameters and gamma shape unchanged; the alternating method refits selected parameters between topology stages. Supply the corresponding fitted model and rate mixture explicitly when rescoring.

Memory for cached messages grows with the number of edges, distinct site patterns, and rate categories. Model choice, starting topology, and the requested checks also affect runtime.

## Validation

We developed tests for exact likelihood checks, independently repeated searches, seeded starts, and explicit failure handling. The [validation record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search) includes external reference fits, exhaustive six-tip topology comparisons, and 96 harder-start searches. It records incomplete and failed runs, missed improvements from local screening, and completed searches at inferior optima. The [perturbation validation](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_search/ESCAPE.md) also checks full-neighbor audits, total budgets, and reproducible attempts to escape these optima. The [matched-budget recovery record](https://github.com/eaton-lab/toytree/tree/master/validation/search_recovery) adds 137 strategy runs and five exhaustive six-tip references, each fitted from two branch-length starts. It distinguishes incomplete searches from a verified inferior local optimum and records an unsuccessful all-neighbor prototype. These checks establish behavior under tested conditions, not universal recovery of the generating tree.

## References

[Felsenstein (1981)](https://pubmed.ncbi.nlm.nih.gov/7288891/) develops likelihood inference from nucleotide sequences. [Guindon and Gascuel (2003)](https://pubmed.ncbi.nlm.nih.gov/14530136/) describe likelihood hill climbing over topology and branch lengths; this tutorial demonstrates ToyTree's bounded NNI implementation rather than reproducing the full PhyML search.
