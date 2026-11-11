<div class="nb-md-page-hook" aria-hidden="true"></div>

# Rate variation among sites

Some alignment columns change slowly because substitutions are constrained; others change more rapidly. `SiteRateMixture` describes this variation using a fixed set of relative rates and category probabilities. Each site has one category across the entire tree. This differs from [rate variation among branches](mod-discrete.md), where different lineages have different rates.

The categories are unobserved during inference. For each site, the likelihood sums over possible categories **before** taking its logarithm. Averaging branch transition matrices independently would allow a site's rate to change between branches and would describe a different model. Finite category mixtures also provide the foundation for discrete-gamma approximations ([Yang, 1994](https://pubmed.ncbi.nlm.nih.gov/7932792/)); we first supply rates and probabilities explicitly, then estimate a gamma shape on a fixed topology.


```python
import numpy as np
import pandas as pd
import toytree
import toyplot
```

## Simulate slow and fast sites

We use JC69 to keep the substitution model simple. Seventy percent of sites draw the slow category and thirty percent draw the fast category. Input rates are relative: the constructor rescales them to a weighted mean of one. Thus the stored rates below differ from the supplied values, and branch lengths still measure expected substitutions per site, averaged over categories.


```python
# Specify a named generating history and a substitution model.
truth = toytree.tree("((a:0.15,b:0.25):0.15,c:0.30,d:0.20);")
model = toytree.infer.NucleotideModel("JC69")

# Define relative rates and their probabilities across sites.
mixture = toytree.infer.SiteRateMixture([0.1, 3.0], weights=[0.7, 0.3])

# Draw the history whose branch lengths we will try to recover.
truth.draw(
    layout="r", width=500, height=280,
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t857c90c82edb4ddb946611fd6fcc0689" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="500.0px" height="280.0px" viewBox="0 0 500.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfe1d4f7fa12a40e58dd0f80816c72704"><g class="toyplot-coordinates-Cartesian" id="t8874d5f09d834706b7c4791ac45771a3"><clipPath id="ta07b6bf8c8064930bd07258ab9314da0"><rect x="50.0" y="65.06639780609774" width="400.0" height="180.0"></rect></clipPath><g clip-path="url(#ta07b6bf8c8064930bd07258ab9314da0)"></g><g class="toyplot-coordinates-Axis" id="ta86dacb9fbab4ebeb2b83e23da5f8ae5" transform="translate(50.0,245.06639780609774)"><line x1="0.9966740295438867" y1="0" x2="377.29177891087124" y2="0" style=""></line><g><line x1="0.9966740295438867" y1="0" x2="0.9966740295438867" y2="-5.0" style=""></line><line x1="95.07045024987569" y1="0" x2="95.07045024987569" y2="-5.0" style=""></line><line x1="189.14422647020754" y1="0" x2="189.14422647020754" y2="-5.0" style=""></line><line x1="283.2180026905394" y1="0" x2="283.2180026905394" y2="-5.0" style=""></line><line x1="377.29177891087124" y1="0" x2="377.29177891087124" y2="-5.0" style=""></line></g><g><g transform="translate(0.9966740295438867,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(95.07045024987569,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(189.14422647020754,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(283.2180026905394,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(377.29177891087124,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t83fe440202fb4457a71740c485edf108"><clipPath id="td21d64e8a09e48288ca97652c2207c08"><rect x="35.0" y="35.0" width="430.0" height="210.0"></rect></clipPath><g clip-path="url(#td21d64e8a09e48288ca97652c2207c08)"><g class="toytree-mark-Toytree" id="tffd4b822987e4a9b85d70c44c63ae5c8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 192.1 194.4 L 192.1 221.7 L 333.2 221.7" id="4,0" style=""></path><path d="M 192.1 194.4 L 192.1 167.2 L 427.3 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 333.2 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 239.1 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 192.1 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(333.218,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(427.292,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(333.218,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(239.144,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tfe1d4f7fa12a40e58dd0f80816c72704";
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
        })(modules["toyplot.coordinates.Axis"],"ta86dacb9fbab4ebeb2b83e23da5f8ae5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.024138736639999943, "min": -0.40105946}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 400.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Every column evolves along this same history, but its category multiplies the length of every branch. The generating lengths and site categories are known here because we simulate them; an empirical alignment generally supplies neither.


```python
# Simulate an Alignment and retain the generating category of each site.
simulation = truth.pcm.simulate_sequence_alignment(
    nsites=3000, model=model, rate_mixture=mixture, seed=12,
    return_type="alignment", full=True,
)
alignment = simulation["alignment"]

# Count the sampled categories without treating them as inferred assignments.
category_counts = np.bincount(simulation["site_categories"], minlength=2)
```


```python
# Compare the specified probabilities with the realized sample frequencies.
pd.DataFrame({
    "Rate": mixture.rates,
    "Probability": mixture.weights,
    "Simulated fraction": category_counts / alignment.nsites,
}, index=["Slow", "Fast"]).round(4)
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
      <th>Rate</th>
      <th>Probability</th>
      <th>Simulated fraction</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Slow</th>
      <td>0.1031</td>
      <td>0.7</td>
      <td>0.691</td>
    </tr>
    <tr>
      <th>Fast</th>
      <td>3.0928</td>
      <td>0.3</td>
      <td>0.309</td>
    </tr>
  </tbody>
</table>
</div>



The sampled fractions fluctuate around their specified probabilities. These labels are simulation truth. The fitting methods below receive only the alignment and the fixed mixture, not `site_categories` or `site_rates`.

## Fit lengths with and without the mixture

We retain the generating topology and compare two assumptions about site rates. Both calls estimate branch lengths; the second integrates over the two supplied categories. The mixture's rates and probabilities remain fixed. For the meaning of convergence and edge-allocation diagnostics, see [Tree likelihood and fitting](infer-sequence-tree.md).


```python
# Fit the same alignment assuming one rate for every site.
single_fit = toytree.infer.fit_sequence_tree(
    truth, alignment, model=model, full=True,
)

# Fit lengths while accounting for the supplied variation among sites.
mixture_fit = toytree.infer.fit_sequence_tree(
    truth, alignment, model=model, rate_mixture=mixture, full=True,
)
```


```python
# Compare the generating lengths with the two fitted trees.
toytree.mtree([truth, single_fit["tree"], mixture_fit["tree"]]).draw(
    shape=(1, 3), layout="r", width=680, height=300,
    label=["Generating lengths", "Single rate", "Rate mixture"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t14e32a05aded46f8b92fbcc0f8def89f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="300.0px" viewBox="0 0 680.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t73eb67da892f426fa462198384fc2ee7"><g class="toyplot-coordinates-Cartesian" id="t9ad3956ad7574c43a203a54ba19abbc7"><clipPath id="tdce7b67eb2e54eeebb4c7620cebc727d"><rect x="30.0" y="65.06639780609774" width="186.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#tdce7b67eb2e54eeebb4c7620cebc727d)"></g><g class="toyplot-coordinates-Axis" id="t1f7c68bc6fb2450fa36be2069de7c8ae" transform="translate(30.0,245.06639780609774)"><line x1="0.9908835771186477" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="0.9908835771186477" y1="0" x2="0.9908835771186477" y2="-5.0" style=""></line><line x1="43.004360965636096" y1="0" x2="43.004360965636096" y2="-5.0" style=""></line><line x1="85.01783835415357" y1="0" x2="85.01783835415357" y2="-5.0" style=""></line><line x1="127.03131574267105" y1="0" x2="127.03131574267105" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(0.9908835771186477,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(43.004360965636096,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(85.01783835415357,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(127.03131574267105,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb7f57bab87ac438bb56a99f5764ae7d6"><clipPath id="te9c1d88e389c41c6861a5704d3aa189e"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#te9c1d88e389c41c6861a5704d3aa189e)"><g class="toytree-mark-Toytree" id="t07120374909a4c9180c0d03ed6cec5cd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 94.0 194.4 L 94.0 221.7 L 157.0 221.7" id="4,0" style=""></path><path d="M 94.0 194.4 L 94.0 167.2 L 199.0 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 157.0 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 115.0 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 94.0 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(157.031,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(157.031,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(115.018,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-63.791" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating lengths</text></g></g><g class="toyplot-coordinates-Cartesian" id="t832f8be84ef940e4857c26f598fad00e"><clipPath id="tee99ff269f1a48daa84a3dd1619b302b"><rect x="256.66666666666663" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#tee99ff269f1a48daa84a3dd1619b302b)"></g><g class="toyplot-coordinates-Axis" id="t917d52d69dfa42f7baa71105ee83b0ae" transform="translate(256.66666666666663,245.06639780609774)"><line x1="0.9908835771186898" y1="0" x2="169.04479313118856" y2="0" style=""></line><g><line x1="9.767014989139673" y1="0" x2="9.767014989139673" y2="-5.0" style=""></line><line x1="89.40590406016412" y1="0" x2="89.40590406016412" y2="-5.0" style=""></line><line x1="169.04479313118856" y1="0" x2="169.04479313118856" y2="-5.0" style=""></line></g><g><g transform="translate(9.767014989139673,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(89.40590406016412,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.04479313118856,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb705ccb075654149a9516d30641a6010"><clipPath id="tdde2991968b54022be4c40a05cd80496"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#tdde2991968b54022be4c40a05cd80496)"><g class="toytree-mark-Toytree" id="t8e5c504a5d6c47739f7972f0908b6de2"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 312.9 194.4 L 312.9 221.7 L 409.3 221.7" id="4,0" style=""></path><path d="M 312.9 194.4 L 312.9 167.2 L 425.7 167.2" id="4,1" style=""></path><path d="M 257.7 121.9 L 257.7 112.8 L 391.7 112.8" id="5,2" style=""></path><path d="M 257.7 121.9 L 257.7 58.3 L 364.2 58.3" id="5,3" style=""></path><path d="M 257.7 121.9 L 257.7 194.4 L 312.9 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(409.329,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(391.717,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(364.205,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-35.791000000000004" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Single rate</text></g></g><g class="toyplot-coordinates-Cartesian" id="t4cd7fb2926c44aa3ba6b2bd6d0139282"><clipPath id="t1af68740e2da4d089ef6337c86c80abb"><rect x="483.3333333333333" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t1af68740e2da4d089ef6337c86c80abb)"></g><g class="toyplot-coordinates-Axis" id="tc6f66362864047619345f20caa8bbcd3" transform="translate(483.3333333333333,245.06639780609774)"><line x1="0.9908835771186705" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="32.539934453365596" y1="0" x2="32.539934453365596" y2="-5.0" style=""></line><line x1="78.04155401263989" y1="0" x2="78.04155401263989" y2="-5.0" style=""></line><line x1="123.54317357191418" y1="0" x2="123.54317357191418" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(32.539934453365596,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(78.04155401263989,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(123.54317357191418,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb8a9ec3c53f54221a15e483f6ce592d9"><clipPath id="t9cd9ecc67e5e465c8d64e2bc203426d2"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t9cd9ecc67e5e465c8d64e2bc203426d2)"><g class="toytree-mark-Toytree" id="t671fde87bc5f467595ad9b45dad5341e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 546.0 194.4 L 546.0 221.7 L 624.9 221.7" id="4,0" style=""></path><path d="M 546.0 194.4 L 546.0 167.2 L 652.4 167.2" id="4,1" style=""></path><path d="M 484.3 121.9 L 484.3 112.8 L 628.2 112.8" id="5,2" style=""></path><path d="M 484.3 121.9 L 484.3 58.3 L 578.5 58.3" id="5,3" style=""></path><path d="M 484.3 121.9 L 484.3 194.4 L 546.0 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(624.895,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(628.177,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(578.548,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-42.399" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Rate mixture</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t73eb67da892f426fa462198384fc2ee7";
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
        })(modules["toyplot.coordinates.Axis"],"t1f7c68bc6fb2450fa36be2069de7c8ae",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.041943382530612236, "min": -0.4023584897959184}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t917d52d69dfa42f7baa71105ee83b0ae",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.02212722168909511, "min": -0.21226412761788924}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc6f66362864047619345f20caa8bbcd3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.038728013873269795, "min": -0.3715137939452382}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


In this simulation, the single-rate fit shortens the branches, while the mixture fit is closer to the generating history. The independent scale bars are important when comparing the drawings. The mixture accounts for additional changes at fast sites that can be obscured by repeated substitutions. Exact recovery is not expected from finite sequences, and a better fit alone does not validate a biological model. Here we supplied the generating mixture and topology; neither was estimated.


```python
# Display likelihoods after computing both fits.
print(f"Single rate: {single_fit['log_likelihood']:.3f}")
print(f"Rate mixture: {mixture_fit['log_likelihood']:.3f}")

# Rescore with both the returned substitution model and rate mixture.
rescored = toytree.infer.sequence_tree_loglikelihood(
    mixture_fit["tree"], alignment,
    model=mixture_fit["fitted_model"], rate_mixture=mixture_fit["rate_mixture"],
)

# Confirm that the supplied mixture reproduces the fitted likelihood.
print(f"Rescored fit: {rescored:.3f}")
```

    Single rate: -10721.477
    Rate mixture: -10356.250
    Rescored fit: -10356.250


The fitted score and rescored value agree. Omitting `rate_mixture` when rescoring would switch back to the single-rate model. `fit_parameters` can still select the supported [substitution parameter groups](infer-sequence-tree.md#fit-f81-tn93-and-gtr); it does not select category rates or probabilities for estimation.

## Estimate a gamma shape

Instead of specifying unrelated rates, a mean-one gamma distribution describes site-rate variation with one shape parameter, `alpha`. Small alpha gives stronger variation; increasing alpha approaches the single-rate model. `discrete_gamma` approximates this continuous distribution with equally probable bins and uses the **mean rate within each bin**, not its midpoint. Four categories is a chosen approximation, not a number inferred from the alignment.

We simulate another alignment on the same generating tree with alpha = 0.5. We then compare homogeneous fitting, a fit supplied with the generating alpha, and a fit that estimates alpha together with branch lengths. In real data, the generating alpha would be unknown.


```python
# Approximate the generating gamma distribution with four categories.
gamma_rates = toytree.infer.SiteRateMixture.discrete_gamma(
    alpha=0.5, ncategories=4,
)

# Simulate sites while retaining one category per site across all branches.
gamma_alignment = truth.pcm.simulate_sequence_alignment(
    nsites=3000, model=model, rate_mixture=gamma_rates,
    seed=12, return_type="alignment",
)
```


```python
# Fit branch lengths under a homogeneous model.
homogeneous = toytree.infer.fit_sequence_tree(
    truth, gamma_alignment, model=model, full=True,
)

# Supply the generating shape, estimating only branch lengths.
known_shape = toytree.infer.fit_sequence_tree(
    truth, gamma_alignment, model=model, rate_mixture=gamma_rates, full=True,
)

# Start from alpha = 1 and estimate its value with branch lengths.
starting_rates = toytree.infer.SiteRateMixture.discrete_gamma(alpha=1)
estimated_shape = toytree.infer.fit_sequence_tree(
    truth, gamma_alignment, model=model, rate_mixture=starting_rates,
    fit_alpha=True, full=True,
)
```


```python
# Compare the fitted branch lengths with independent scales.
toytree.mtree([
    homogeneous["tree"], known_shape["tree"], estimated_shape["tree"],
]).draw(
    shape=(1, 3), layout="r", width=680, height=300,
    label=["Homogeneous", "Known alpha", "Estimated alpha"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="teb9d6be137c04424925e74066f4710d9" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="300.0px" viewBox="0 0 680.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2f15bc268e954c6b9a13db82ff89bb2e"><g class="toyplot-coordinates-Cartesian" id="tf2401a5120a440beac79ced4d57fa4be"><clipPath id="t868492ff39d1485dbd4501f99be7fdfb"><rect x="30.0" y="65.06639780609774" width="186.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#t868492ff39d1485dbd4501f99be7fdfb)"></g><g class="toyplot-coordinates-Axis" id="tec2d0c45421e441a92606e40689f73e0" transform="translate(30.0,245.06639780609774)"><line x1="0.9908835771186851" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="14.410747996658625" y1="0" x2="14.410747996658625" y2="-5.0" style=""></line><line x1="45.33755702356459" y1="0" x2="45.33755702356459" y2="-5.0" style=""></line><line x1="76.26436605047058" y1="0" x2="76.26436605047058" y2="-5.0" style=""></line><line x1="107.19117507737657" y1="0" x2="107.19117507737657" y2="-5.0" style=""></line><line x1="138.11798410428253" y1="0" x2="138.11798410428253" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(14.410747996658625,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(45.33755702356459,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(76.26436605047058,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(107.19117507737657,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(138.11798410428253,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t125417ae2efd4aedb1befeb5f90baba5"><clipPath id="tc1c549fe48244b56a346d050e5bae11e"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#tc1c549fe48244b56a346d050e5bae11e)"><g class="toytree-mark-Toytree" id="t6f595088f4f6467b9933cfe449cc7b84"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 90.6 194.4 L 90.6 221.7 L 167.8 221.7" id="4,0" style=""></path><path d="M 90.6 194.4 L 90.6 167.2 L 199.0 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 151.0 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 123.3 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 90.6 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(167.756,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(150.955,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(123.322,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-48.615" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Homogeneous</text></g></g><g class="toyplot-coordinates-Cartesian" id="tc59a81fd5cec41dca9cf6c4e74a2d638"><clipPath id="tfde8b8ed85114fe2a31dc49e9d4dbaf8"><rect x="256.66666666666663" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#tfde8b8ed85114fe2a31dc49e9d4dbaf8)"></g><g class="toyplot-coordinates-Axis" id="t93d9874e1af9499196f16ec6b7cd5035" transform="translate(256.66666666666663,245.06639780609774)"><line x1="0.9908835771186835" y1="0" x2="169.04479313118858" y2="0" style=""></line><g><line x1="1.6211284987394627" y1="0" x2="1.6211284987394627" y2="-5.0" style=""></line><line x1="43.47704465685173" y1="0" x2="43.47704465685173" y2="-5.0" style=""></line><line x1="85.33296081496403" y1="0" x2="85.33296081496403" y2="-5.0" style=""></line><line x1="127.1888769730763" y1="0" x2="127.1888769730763" y2="-5.0" style=""></line><line x1="169.04479313118858" y1="0" x2="169.04479313118858" y2="-5.0" style=""></line></g><g><g transform="translate(1.6211284987394627,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(43.47704465685173,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(85.33296081496403,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(127.1888769730763,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.04479313118858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t06db6048948f4c1c98b05d519eeaa415"><clipPath id="tde1c3bdea6c14cfe957c37d456e93b03"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#tde1c3bdea6c14cfe957c37d456e93b03)"><g class="toytree-mark-Toytree" id="tb8ae4f8ba45941228c0e629abdd052ed"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 321.6 194.4 L 321.6 221.7 L 385.2 221.7" id="4,0" style=""></path><path d="M 321.6 194.4 L 321.6 167.2 L 425.7 167.2" id="4,1" style=""></path><path d="M 257.7 121.9 L 257.7 112.8 L 376.1 112.8" id="5,2" style=""></path><path d="M 257.7 121.9 L 257.7 58.3 L 340.6 58.3" id="5,3" style=""></path><path d="M 257.7 121.9 L 257.7 194.4 L 321.6 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(385.186,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(425.711,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(376.098,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(340.632,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-43.561" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Known alpha</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb605dc98a8f848f4821ac2e620c26bb1"><clipPath id="ta4ea689116b349c891ff87dd853e216a"><rect x="483.3333333333333" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#ta4ea689116b349c891ff87dd853e216a)"></g><g class="toyplot-coordinates-Axis" id="ta3cff9711f8947d7ae2e2229071484c3" transform="translate(483.3333333333333,245.06639780609774)"><line x1="0.9908835771186881" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="41.25798914760452" y1="0" x2="41.25798914760452" y2="-5.0" style=""></line><line x1="83.85359047546584" y1="0" x2="83.85359047546584" y2="-5.0" style=""></line><line x1="126.44919180332717" y1="0" x2="126.44919180332717" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(41.25798914760452,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.3</text></g><g transform="translate(83.85359047546584,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(126.44919180332717,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1ea8bfc9272b474d9f9c3ffc26673acb"><clipPath id="tdb27bc46389749eda672a1629967e550"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#tdb27bc46389749eda672a1629967e550)"><g class="toytree-mark-Toytree" id="t11e931decc94482d9ffe0cfbd847a8f9"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 548.0 194.4 L 548.0 221.7 L 612.3 221.7" id="4,0" style=""></path><path d="M 548.0 194.4 L 548.0 167.2 L 652.4 167.2" id="4,1" style=""></path><path d="M 484.3 121.9 L 484.3 112.8 L 602.8 112.8" id="5,2" style=""></path><path d="M 484.3 121.9 L 484.3 58.3 L 567.8 58.3" id="5,3" style=""></path><path d="M 484.3 121.9 L 484.3 194.4 L 548.0 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(612.261,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(602.832,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(567.754,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-53.683" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Estimated alpha</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t2f15bc268e954c6b9a13db82ff89bb2e";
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
        })(modules["toyplot.coordinates.Axis"],"tec2d0c45421e441a92606e40689f73e0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.02848964068706105, "min": -0.27329814883928283}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t93d9874e1af9499196f16ec6b7cd5035",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.042101273016963335, "min": -0.403873116747978}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"ta3cff9711f8947d7ae2e2229071484c3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.04137017200400905, "min": -0.39685974105645067}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The homogeneous fit shortens branches in this simulation. Both gamma fits are closer to the generating lengths shown above. The estimated shape is about 0.526, near the generating value 0.5; finite samples do not guarantee exact recovery. Independent scale bars show that these panels have different fitted lengths, even though their topology is unchanged.


```python
# Inspect the estimated shape and its numerical boundary flags.
estimated_shape["parameters"].loc[["alpha"]]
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
      <th>initial</th>
      <th>fitted</th>
      <th>estimated</th>
      <th>lower</th>
      <th>upper</th>
      <th>at_bound</th>
      <th>locally_flat</th>
    </tr>
    <tr>
      <th>parameter</th>
      <th></th>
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
      <th>alpha</th>
      <td>1.0</td>
      <td>0.526142</td>
      <td>True</td>
      <td>0.05</td>
      <td>100.0</td>
      <td>False</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Rescore using both fitted substitution parameters and the fitted mixture.
gamma_score = toytree.infer.sequence_tree_loglikelihood(
    estimated_shape["tree"], gamma_alignment,
    model=estimated_shape["fitted_model"],
    rate_mixture=estimated_shape["rate_mixture"],
)

# Show the three optimized likelihoods and the independent rescore.
print("Homogeneous:", round(homogeneous["log_likelihood"], 3))
print("Known alpha:", round(known_shape["log_likelihood"], 3))
print("Estimated alpha:", round(estimated_shape["log_likelihood"], 3))
print("Rescored:", round(gamma_score, 3))
```

    Homogeneous: -11411.393
    Known alpha: -11254.978
    Estimated alpha: -11254.785
    Rescored: -11254.785


`fit_alpha=True` requires a gamma mixture with at least two categories. Its default numerical bounds are `alpha_bounds=(0.05, 100)`. These are optimization limits, not a prior or confidence interval. The returned parameter table reports boundary and locally flat estimates. Alpha can be weakly identified, especially near the homogeneous limit; a successful optimization alone does not establish a precise biological estimate. Our small simulation study found particularly variable estimates at generating alpha = 10.

The supported [substitution parameter groups](infer-sequence-tree.md#fit-f81-tn93-and-gtr) can also be selected with `fit_parameters`; unselected parameters stay fixed. The topology and category count always remain fixed. When using the combined workflow, put `fit_alpha=True` and the starting gamma mixture in `fit_kwargs`. Distance estimation and distance bootstrap replicates continue to use their separately supplied, fixed mixture. They do not inherit the primary tree's estimated alpha automatically.

## Examine how well alpha is determined

A converged estimate does not show how strongly the data distinguish it from other shapes. `profile_sequence_tree_alpha` fixes alpha at each supplied value and **refits the branch lengths**. If `fit_parameters` selects substitution parameters, those are also reestimated at every point. Holding all fitted lengths fixed instead would answer a different question and could make alpha look better determined than it is.

We reuse the four-tip simulated alignment above. The returned table reports the likelihood loss relative to the best successful grid fit; smaller values fit better. With `full=True`, the result also retains each fitted tree and model.


```python
# Refit nuisance parameters at each candidate shape on the same topology.
alpha_grid = [0.1, 0.2, 0.3, 0.5, 0.7, 1, 2, 5, 10]
shape_profile = toytree.infer.profile_sequence_tree_alpha(
    truth, gamma_alignment, alpha_grid, model=model, full=True,
)
```


```python
# Plot the likelihood loss; lines connect evaluated grid points only.
profile_table = shape_profile["profile"]
canvas = toyplot.Canvas(width=580, height=320)
axes = canvas.cartesian(
    xlabel="Gamma shape (alpha; log scale)",
    ylabel="Log-likelihood loss from best grid fit", xscale="log",
)
axes.plot(
    profile_table.index, profile_table["delta_log_likelihood"],
    marker="o", color="darkcyan",
);
```


<div class="toyplot" id="t9580fd44291041709a2d877ef56e4c72" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="320.0px" viewBox="0 0 580.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t64d03c32b80242da81a086a45863d01c"><g class="toyplot-coordinates-Cartesian" id="tdcdcbac52fc840f18a660a872c7eb98e"><clipPath id="t751a79ae82894947b3a96d24e4a51a34"><rect x="40.0" y="40.0" width="500.0" height="240.0"></rect></clipPath><g clip-path="url(#t751a79ae82894947b3a96d24e4a51a34)"><g class="toyplot-mark-Plot" style="fill:none" id="ta509a783edc04e41b33f403fa2d46854"><g class="toyplot-Series"><path d="M 50.0 50.0 L 122.2471989593555 223.41821135432107 L 164.50910113271897 251.13079480460414 L 217.7528010406445 270.0 L 252.82352960342163 266.4617980019069 L 290.0 254.44514439397523 L 362.2471989593555 223.36182467019123 L 457.7528010406445 190.88639708238264 L 530.0 176.80836361689526" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2.0"></path><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(50.0, 50.0)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(122.2471989593555, 223.41821135432107)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(164.50910113271897, 251.13079480460414)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(217.7528010406445, 270.0)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(252.82352960342163, 266.4617980019069)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(290.0, 254.44514439397523)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(362.2471989593555, 223.36182467019123)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(457.7528010406445, 190.88639708238264)"><circle r="2.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(530.0, 176.80836361689526)"><circle r="2.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="tbe78942712354f81bc15cdda48517dfe" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="480.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-9.6445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="1.4754999999999985" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> -1</text></g><g transform="translate(240.0,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 0</text></g><g transform="translate(480.0,6)"><text x="-8.479" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text><text x="2.641" y="6.455" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:7.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre"> 1</text></g></g><g transform="translate(240.0,22)"><text x="-91.698" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Gamma shape (alpha; log scale)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t46d88f5fa687443db7617c3ce48ee115" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="220.0" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(69.87612585942284,-6)"><text x="-8.34" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">100</text></g><g transform="translate(139.75225171884568,-6)"><text x="-8.34" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">200</text></g><g transform="translate(209.62837757826847,-6)"><text x="-8.34" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">300</text></g></g><g transform="translate(110.0,-22)"><text x="-104.01600000000002" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Log-likelihood loss from best grid fit</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t9580fd44291041709a2d877ef56e4c72";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t64d03c32b80242da81a086a45863d01c";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta509a783edc04e41b33f403fa2d46854","data","plot data",["x", "y0"],[[0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 2.0, 5.0, 10.0], [314.84286985600374, 66.66338191014256, 27.003794161910264, 0.0, 5.063534869135765, 22.260615359984513, 66.74407711674758, 113.21978994195888, 133.36691929742665]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tbe78942712354f81bc15cdda48517dfe",[{"domain": {"bounds": {"max": 0.1, "min": -Infinity}, "max": 0.1, "min": -9.8}, "range": {"bounds": {"max": 0.0, "min": -Infinity}, "max": 0.0, "min": -480.0}, "scale": "linear"}, {"domain": {"bounds": {"max": Infinity, "min": 0.1}, "max": 10.0, "min": 0.1}, "range": {"bounds": {"max": Infinity, "min": 0.0}, "max": 480.0, "min": 0.0}, "scale": ["log", 10]}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t46d88f5fa687443db7617c3ce48ee115",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 314.84286985600374, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


This profile has its best grid fit at alpha = 0.5, close to the continuous estimate of about 0.526. Both smaller and larger shapes fit less well after allowing branch lengths to adjust. A finer grid can describe the minimum more closely. The curve is a diagnostic, not a calibrated confidence interval: category count, topology, and unselected model parameters are still fixed.

Each grid point starts from the same supplied tree and model, so changing grid order does not introduce a different warm-start path. A maximum at a grid endpoint warns that the chosen range may be too narrow. Failed fits raise by default; `on_error="record"` keeps their rows with NaN scores and a summary warning. Missing points can conceal a better optimum, so an incomplete profile should not be interpreted as a complete curve.

### A flat profile can hide very different lengths

For just two sequences under JC69, gamma shape and evolutionary distance cannot be separately recovered from the mismatch fraction. A smaller alpha can be offset by a longer path, producing the same likelihood. We simulate a two-tip example to make this limitation visible.


```python
# Generate a small alignment with known site-rate variation.
pair_tree = toytree.tree("(a:0.1,b:0.2);")
pair_alignment = pair_tree.pcm.simulate_sequence_alignment(
    nsites=1000, rate_mixture=gamma_rates, seed=12,
    return_type="alignment",
)

# Refit at several shapes; a flat-profile warning is expected here.
pair_profile = toytree.infer.profile_sequence_tree_alpha(
    pair_tree, pair_alignment, [0.1, 0.5, 1, 10], full=True,
)
```

    /tmp/ipykernel_614187/4012533474.py:9: UserWarning: Gamma profile: numerically flat over successful grid points; best grid likelihood reaches a grid boundary.
      pair_profile = toytree.infer.profile_sequence_tree_alpha(



```python
# Show the likelihood losses separately from the fitting call.
pair_profile["profile"][["log_likelihood", "delta_log_likelihood"]].round(6)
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
      <th>delta_log_likelihood</th>
    </tr>
    <tr>
      <th>alpha</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0.1</th>
      <td>-2101.436898</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>0.5</th>
      <td>-2101.436898</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>1.0</th>
      <td>-2101.436898</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>10.0</th>
      <td>-2101.436898</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Compare two equally fitting trees using independent distance scales.
toytree.mtree([
    pair_profile["fits"][0]["tree"], pair_profile["fits"][-1]["tree"],
]).draw(
    shape=(1, 2), layout="r", width=580, height=240,
    label=["Alpha = 0.1", "Alpha = 10"],
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t4466dcd13b8b423aaeef22211e55ffba" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="240.0px" viewBox="0 0 580.0 240.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tcad1447d1e5342f0afb11a5f51f35f56"><g class="toyplot-coordinates-Cartesian" id="t3c973b667a8b470c9077eb722444271d"><clipPath id="tad826a9a20cb48b2aff69275b2826427"><rect x="30.0" y="65.14197999310107" width="250.0" height="120.0"></rect></clipPath><g clip-path="url(#tad826a9a20cb48b2aff69275b2826427)"></g><g class="toyplot-coordinates-Axis" id="t10a053cae8c24c398a4e0f1e32e9f516" transform="translate(30.0,185.14197999310107)"><line x1="0.9947765400113392" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="31.04528651531496" y1="0" x2="31.04528651531496" y2="-5.0" style=""></line><line x1="131.67709026387664" y1="0" x2="131.67709026387664" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(31.04528651531496,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(131.67709026387664,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tbfb31b928dde4fd0aa395a60627b65bd"><clipPath id="t800d7454ed11493388961b1396b79482"><rect x="20.0" y="40.0" width="270.0" height="140.0"></rect></clipPath><g clip-path="url(#t800d7454ed11493388961b1396b79482)"><g class="toytree-mark-Toytree" id="t4ebeaa70f28845c3b024ac6cfccc77f0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 31.0 110.0 L 31.0 161.7 L 146.7 161.7" id="2,0" style=""></path><path d="M 31.0 110.0 L 31.0 58.3 L 262.3 58.3" id="2,1" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(146.652,161.742)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.258)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-37.156" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Alpha = 0.1</text></g></g><g class="toyplot-coordinates-Cartesian" id="te4c8dd4339fb4cfa81dbbeb1ba9556d5"><clipPath id="t874c80c0bb2e4730bfb988a89828f135"><rect x="320.0" y="65.14197999310107" width="250.0" height="120.0"></rect></clipPath><g clip-path="url(#t874c80c0bb2e4730bfb988a89828f135)"></g><g class="toyplot-coordinates-Axis" id="tbf113ed185f94444b2f4b5fa67f53578" transform="translate(320.0,185.14197999310107)"><line x1="0.9947765400113219" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="8.869547707869028" y1="0" x2="8.869547707869028" y2="-5.0" style=""></line><line x1="83.3493298093921" y1="0" x2="83.3493298093921" y2="-5.0" style=""></line><line x1="157.8291119109152" y1="0" x2="157.8291119109152" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(8.869547707869028,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(83.3493298093921,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(157.8291119109152,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t4ca02346700547abb497577f30ccf84c"><clipPath id="td9197aabc5eb47a58761fc19463252d9"><rect x="310.0" y="40.0" width="270.0" height="140.0"></rect></clipPath><g clip-path="url(#td9197aabc5eb47a58761fc19463252d9)"><g class="toytree-mark-Toytree" id="tf81a79e705fe4f66946266c11c2a46f6"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 321.0 110.0 L 321.0 161.7 L 436.7 161.7" id="2,0" style=""></path><path d="M 321.0 110.0 L 321.0 58.3 L 552.3 58.3" id="2,1" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(436.652,161.742)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.258)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-35.21" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Alpha = 10</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tcad1447d1e5342f0afb11a5f51f35f56";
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
        })(modules["toyplot.coordinates.Axis"],"t10a053cae8c24c398a4e0f1e32e9f516",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.035160069339042414, "min": -0.4617007454082501}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tbf113ed185f94444b2f4b5fa67f53578",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.011876448539717135, "min": -0.1559543324762813}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The two trees have the same maximized likelihood, yet the fitted path between tips is about 0.69 at alpha = 0.1 and 0.23 at alpha = 10. The flat-profile warning identifies this numerical ambiguity across the sampled grid. It does not choose one shape as biologically correct. With more tips, a broad but nonflat profile can still indicate limited precision; the numerical flatness flag is deliberately not a general test of statistical identifiability.

Profiling costs roughly one full branch/model fit per grid value, with convergence-dependent runtime. Start with a small scientifically useful range, inspect failures and endpoints, then refine where needed. `full=True` retains all fitted results and uses more memory than the default table-only return.

## Infer distances under the same assumptions

Likelihood distances accept the same `SiteRateMixture`. They optimize the path length between each sequence pair while integrating over categories. Analytical corrections such as JC69 or K80 in `sequence_distance_matrix` do not accept this option; use the likelihood-distance method when a mixture is needed.


```python
# Estimate pairwise evolutionary distances under the fixed mixture.
distances = toytree.infer.sequence_distance_matrix_ml(
    alignment, model="JC69", rate_mixture=mixture,
)
```


```python
# Inspect the fitted distances separately from the estimation call.
distances.round(4)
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
      <th>a</th>
      <th>b</th>
      <th>c</th>
      <th>d</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>0.0000</td>
      <td>0.4158</td>
      <td>0.6440</td>
      <td>0.5189</td>
    </tr>
    <tr>
      <th>b</th>
      <td>0.4158</td>
      <td>0.0000</td>
      <td>0.6837</td>
      <td>0.5935</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.6440</td>
      <td>0.6837</td>
      <td>0.0000</td>
      <td>0.5363</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.5189</td>
      <td>0.5935</td>
      <td>0.5363</td>
      <td>0.0000</td>
    </tr>
  </tbody>
</table>
</div>



These distances can supply [BIONJ](infer-bionj.md). In the [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md), pass `rate_mixture` through `distance_kwargs` with `distance_method="likelihood"`, and through `fit_kwargs` if also requesting likelihood refinement. These are separate stages, so specify the mixture in both when they should agree. Bootstrap replicates reuse the fixed distance mixture; they do not estimate its parameters. Pairwise deletion, ambiguity handling, saturation checks, and explicit failure reporting remain as described in the [Likelihood-based distances](infer-sequence-likelihood.md).

## Zero rates and limitations

A zero-rate category represents sites that never substitute. For example, `SiteRateMixture([0, 1], weights=[0.2, 0.8])` gives 20% invariant sites and rescales the variable category to rate 1.25, retaining weighted mean one. Constant observed columns are not necessarily invariant: a variable site can also show no differences. The likelihood integrates over both possibilities; it does not label every constant column invariant.

All weights must be positive and sum to one; rates must be finite and nonnegative, with at least one positive rate. Supplying `None` retains the original homogeneous behavior and seeded simulations. Rates and probabilities are immutable, and full simulation results report zero-based generating categories in original site order.

This is a fixed mixture with independent sites, stationary base composition, and one substitution process shared by all categories. Arbitrary category rates and probabilities remain supplied. Gamma shape can be fitted as above, but category count and invariant proportion are not estimated. It does not model rate switching along branches, correlations among adjacent sites, indels, or different topologies across sites. Small samples, limited variation, and inappropriate fixed mixtures can give unstable or misleading length estimates. More categories require more likelihood work; the current implementation reuses tree buffers rather than retaining a separate full tree buffer for every category.

## Validation

We checked category-marginalized likelihoods against exhaustive ancestral-state enumeration using independently calculated transition matrices, checked branch and model gradients by finite differences, and tested mixture-aware simulation, fitting, and seeded bootstrapping. Three simulation seeds illustrate recovery under the specified model; they do not establish universal superiority. See the [validation and scaling record](https://github.com/eaton-lab/toytree/tree/master/validation/site_rates) for the cases, measurements, and limits.

We also compared gamma category means and a fitted likelihood, alpha, and path lengths with phangorn, checked shape derivatives independently, and measured shape recovery across simulations. See the [gamma validation record](https://github.com/eaton-lab/toytree/blob/master/validation/gamma_site_rates/README.md) for numerical tolerances, limitations, and full-fit timings.

We validated nuisance-refitted profiles against phangorn and an exactly solvable two-tip case, including failed-fit reporting and grid-order invariance. See the [profile validation record](https://github.com/eaton-lab/toytree/blob/master/validation/gamma_profiles/README.md).

## References

[Yang (1994)](https://pubmed.ncbi.nlm.nih.gov/7932792/) develops category-based approximations for substitution-rate variation across sites. The discrete-gamma example uses conditional means within equal-probability gamma bins.
