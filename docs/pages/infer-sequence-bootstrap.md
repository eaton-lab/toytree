<div class="nb-md-page-hook" aria-hidden="true"></div>

# Bootstrap branch support

An inferred tree can depend on which alignment sites happened to be observed. Toytree uses a **nonparametric site bootstrap** to measure this variation. Each replicate samples the original number of alignment columns with replacement, using the same sampled columns for every taxon, then infers a new tree. **Felsenstein bootstrap proportion (FBP)** records how often each split occurs among the accepted replicate trees ([Felsenstein, 1985](https://doi.org/10.1111/j.1558-5646.1985.tb00420.x)).

For most analyses, request bootstrap support directly through `nreplicates` in [`infer_distance_tree`](infer-distance-trees.md#nreplicates-and-seed-add-bootstrap-support) or [`infer_likelihood_tree`](infer-likelihood-trees.md#nreplicates-and-seed-add-bootstrap-support). These workflows infer a tree from all sites and annotate it with bootstrap support. Alternatively, `bootstrap_distance_tree` and `bootstrap_likelihood_tree` run the same bootstrap inference separately, with additional arguments for controlling the procedure. They accept an `Alignment` and inference settings, and return replicate trees, a consensus, and records for every requested draw. We use these methods below to examine how support is calculated and how excluded replicates affect it.

Sites must be exchangeable for this resampling scheme to be appropriate. Linked sites or separate loci may call for a different resampling unit.

## How support is calculated

An internal branch divides the taxa into two groups, defining a **split**. Bootstrap support measures how consistently that split appears when we resample the alignment and infer another tree. If it appears in 80 of 100 replicate trees, its support is 0.8, or 80%.

This exact-match measure is **Felsenstein bootstrap proportion (FBP)**, the default `support_method="fbp"`. Root placement and branch lengths do not affect the match. Support measures stability under resampling and the chosen inference procedure, rather than the probability that a relationship is correct.

The main inference methods label the tree inferred from all sites with these support values, preserving its topology and lengths. A bootstrap consensus provides a separate summary of recurring, compatible splits. Its `min_freq` threshold selects splits by their frequency; tips and the root receive no split-support labels.



```python
import toytree
```

<a id="an-alignment-with-competing-signals"></a>
## A short internal branch

A short internal branch leaves little time for substitutions that distinguish alternative splits. We simulate an alignment with fewer sites and a shorter internal edge than those in the [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md) guides.


```python
# Simulate homologous sites on a named reference tree.
reference = toytree.tree("((a:0.08,b:0.15):0.005,c:0.20,d:0.10);")

# Specify a fixed model for the generating process.
model = toytree.infer.NucleotideModel("JC69")

# Simulate aligned DNA directly into an Alignment object.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=300, model=model, seed=21, return_type="alignment",
)
```

First infer a BIONJ tree from all columns. Use the same JC69 correction for this tree and every resample.


```python
# Infer a BIONJ tree directly from the alignment using JC69 distances.
original = toytree.infer.infer_distance_tree(alignment)

# Inspect the original relationships before resampling the alignment.
original.draw(
    layout="r", width=480, height=280,
    tip_labels_style={"font-size": 14}, scale_bar=True,
);
```


<div class="toyplot" id="t4d260d6487404a71baa7cd981d34f39c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="480.0px" height="280.0px" viewBox="0 0 480.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td05a007bcd874805bebe5f978d9b7def"><g class="toyplot-coordinates-Cartesian" id="t8a2927145d724dfd8bbecad994a026a0"><clipPath id="t1574054c04ba43f69896a18d28164eca"><rect x="50.0" y="65.06639780609774" width="380.0" height="180.0"></rect></clipPath><g clip-path="url(#t1574054c04ba43f69896a18d28164eca)"></g><g class="toyplot-coordinates-Axis" id="tb7c83fd015474101b06b0b237ba817de" transform="translate(50.0,245.06639780609774)"><line x1="0.9965575360026798" y1="0" x2="358.07573420794046" y2="0" style=""></line><g><line x1="54.20653486757609" y1="0" x2="54.20653486757609" y2="-5.0" style=""></line><line x1="155.49626798103088" y1="0" x2="155.49626798103088" y2="-5.0" style=""></line><line x1="256.78600109448564" y1="0" x2="256.78600109448564" y2="-5.0" style=""></line><line x1="358.07573420794046" y1="0" x2="358.07573420794046" y2="-5.0" style=""></line></g><g><g transform="translate(54.20653486757609,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(155.49626798103088,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(256.78600109448564,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(358.07573420794046,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="ta3c2cd3c0c084c35b4dc4a69675e9315"><clipPath id="taefb9d9ae08e4b4da184227782cfe182"><rect x="35.0" y="35.0" width="410.0" height="210.0"></rect></clipPath><g clip-path="url(#taefb9d9ae08e4b4da184227782cfe182)"><g class="toytree-mark-Toytree" id="t26d387c867744b519f2658c08d168e1a"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 71.6 194.4 L 71.6 221.7 L 400.2 221.7" id="4,0" style=""></path><path d="M 71.6 194.4 L 71.6 167.2 L 232.7 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 408.1 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 260.1 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 71.6 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(400.24,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(232.699,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(408.076,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(260.14,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "td05a007bcd874805bebe5f978d9b7def";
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
        })(modules["toyplot.coordinates.Axis"],"tb7c83fd015474101b06b0b237ba817de",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.010822550873691267, "min": -0.17675815860175054}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 380.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Bootstrap replicates measure how consistently the inferred split reappears as the sampled columns change. With a short internal edge and only 300 sites, alternative splits may receive appreciable support.


```python
# Resample columns together across taxa and infer one tree per draw.
bootstrap = toytree.infer.bootstrap_distance_tree(
    alignment, nreplicates=100, method="bionj", seed=12,
    distance_kwargs={"model": "JC69"}, min_freq=0.5,
)
```


```python
# Check the denominator before interpreting support values.
print("Requested:", bootstrap["n_requested"])
print("Successful:", bootstrap["n_successful"])
print("Failed:", bootstrap["n_failed"])
print("Support denominator:", bootstrap["support_denominator"])
```

    Requested: 100
    Successful: 100
    Failed: 0
    Support denominator: 100



```python
# Draw the consensus topology, then add readable split-support labels.
consensus = bootstrap["consensus"]

# Draw the consensus before adding edge annotations.
canvas, axes, mark = consensus.draw(
    layout="r", width=480, height=280, use_edge_lengths=False,
    node_labels=False, tip_labels_style={"font-size": 14},
)

# Place support labels above the internal branches.
consensus.annotate.add_edge_labels(
    axes, labels="support", mask=(False, True, False),
    font_size=14, color="black", yshift=-12,
);
```


<div class="toyplot" id="t41d931f2d0934609b964a4159f414098" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="480.0px" height="280.0px" viewBox="0 0 480.0 280.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t836cc69ed19d4064ba3845072546ef29"><g class="toyplot-coordinates-Cartesian" id="t055a802203c84d59992d46a2305d078d"><clipPath id="t0b7749441fc445808bc3d08c2d093619"><rect x="35.0" y="35.0" width="410.0" height="210.0"></rect></clipPath><g clip-path="url(#t0b7749441fc445808bc3d08c2d093619)"><g class="toytree-mark-Toytree" id="t35f538c509564885a4a191dfc4820a7c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 229.1 194.4 L 229.1 221.7 L 407.3 221.7" id="4,0" style=""></path><path d="M 229.1 194.4 L 229.1 167.2 L 407.3 167.2" id="4,1" style=""></path><path d="M 51.0 121.9 L 51.0 112.8 L 407.3 112.8" id="5,2" style=""></path><path d="M 51.0 121.9 L 51.0 58.3 L 407.3 58.3" id="5,3" style=""></path><path d="M 51.0 121.9 L 51.0 194.4 L 229.1 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(407.3,221.666)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(407.3,167.222)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(407.3,112.778)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(407.3,58.3336)"><text x="15.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toyplot-mark-Text" id="t0e700dfb026b45648c406f5976e17299"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(140.0721674107423,194.44426520406518)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.53</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


All 100 resamples succeeded. The retained split appears in 53 of them, giving support 0.53. More replicates would reduce Monte Carlo variation in this proportion, but would not add information to the alignment.

The consensus has unit drawing lengths and is shown without a distance scale. Its lengths do not represent average substitutions. The replicate trees retain their estimated lengths in `bootstrap["trees"]`, while `original` is the tree inferred from all sites. The high-level workflows map support onto that primary topology and retain the consensus separately. See [Consensus trees](infer-consensus.md) for frequency thresholds and conflicting splits.



## Give partial credit with TBE

FBP counts only exact matches. **Transfer bootstrap expectation (TBE)** also gives credit when a replicate contains a similar split. It finds the fewest taxa that must move between sides to match a split in the replicate, then normalizes that transfer count by one less than the number of taxa on the smaller side of the reference split. Exact matches contribute 1; more transfers reduce the contribution. TBE averages these contributions across replicates ([Lemoine et al., 2018](https://doi.org/10.1038/s41586-018-0043-0)).

For a split with only two taxa on its smaller side, TBE equals FBP. We therefore simulate eight taxa to compare the measures on larger splits. Request `support_method="tbe"` in either main inference method or either standalone bootstrap method. Use `support_method="fbp,tbe"` to compute both measures from one set of bootstrap trees. The returned tree stores them as named features `fbp` and `tbe`, with FBP also stored in `support`.


```python
# Simulate an alignment containing several weak internal splits.
reference_tbe = toytree.tree(
    "(((a:0.08,b:0.1):0.02,c:0.12):0.015,"
    "((d:0.1,e:0.08):0.03,f:0.12):0.015,g:0.15,h:0.15);"
)
alignment_tbe = reference_tbe.pcm.simulate_sequence_alignment(
    nsites=300, model=model, seed=21, return_type="alignment",
)

# Calculate both support measures from the same 100 bootstrap trees.
both_result = toytree.infer.infer_distance_tree(
    alignment_tbe, nreplicates=100, seed=12,
    support_method="fbp,tbe", full=True,
)
```


```python
# Compare support on the same topology using equal drawing lengths.
comparison = toytree.mtree([both_result["tree"], both_result["tree"]])
canvas, axes, marks = comparison.draw(
    shape=(1, 2), layout="r", width=580, height=350,
    tip_labels_style={"font-size": 14}, use_edge_lengths=False, label=["FBP", "TBE"],
)

# Add the selected support measure above each internal branch.
for tree, axis, feature in zip(comparison, axes, ["fbp", "tbe"]):
    tree.annotate.add_edge_labels(
        axis, labels=feature, mask=(False, True, False),
        font_size=14, color="black", yshift=-12,
    );
```


<div class="toyplot" id="t22edd97d90f646da850e585103f0f998" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="350.0px" viewBox="0 0 580.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te34e5713c232429b8a670b21ed3a3a5c"><g class="toyplot-coordinates-Cartesian" id="tc1e115f9c8684582bd5c003861690291"><clipPath id="t67d92da13ee64e7cafa09fb10f7b47a4"><rect x="20.0" y="40.0" width="270.0" height="270.0"></rect></clipPath><g clip-path="url(#t67d92da13ee64e7cafa09fb10f7b47a4)"><g class="toytree-mark-Toytree" id="t0cc0577b72244c5b9c0a35c4fca092a8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 108.1 266.6 L 108.1 291.6 L 262.3 291.6" id="9,0" style=""></path><path d="M 185.2 241.6 L 185.2 258.3 L 262.3 258.3" id="8,1" style=""></path><path d="M 185.2 241.6 L 185.2 225.0 L 262.3 225.0" id="8,2" style=""></path><path d="M 185.2 175.0 L 185.2 191.7 L 262.3 191.7" id="10,3" style=""></path><path d="M 185.2 175.0 L 185.2 158.3 L 262.3 158.3" id="10,4" style=""></path><path d="M 185.2 108.4 L 185.2 125.0 L 262.3 125.0" id="11,5" style=""></path><path d="M 185.2 108.4 L 185.2 91.7 L 262.3 91.7" id="11,6" style=""></path><path d="M 31.0 155.6 L 31.0 58.4 L 262.3 58.4" id="13,7" style=""></path><path d="M 108.1 266.6 L 108.1 241.6 L 185.2 241.6" id="9,8" style=""></path><path d="M 31.0 155.6 L 31.0 266.6 L 108.1 266.6" id="13,9" style=""></path><path d="M 108.1 141.7 L 108.1 175.0 L 185.2 175.0" id="12,10" style=""></path><path d="M 108.1 141.7 L 108.1 108.4 L 185.2 108.4" id="12,11" style=""></path><path d="M 31.0 155.6 L 31.0 141.7 L 108.1 141.7" id="13,12" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,291.635)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,258.311)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,224.987)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,191.662)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(262.309,158.338)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(262.309,125.013)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(262.309,91.689)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3646)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g><g class="toyplot-mark-Text" id="td6a4bd4f99e64d3c8148f4cdb990728e"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(146.65183527622486,241.6487969689535)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.99</text></g><g class="toyplot-Datum" transform="translate(69.54712945208253,266.64209583231104)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.76</text></g><g class="toyplot-Datum" transform="translate(146.65183527622486,174.99999999999997)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.64</text></g><g class="toyplot-Datum" transform="translate(146.65183527622486,108.35120303104648)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g class="toyplot-Datum" transform="translate(69.54712945208253,141.67560151552323)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.51</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-14.0" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">FBP</text></g></g><g class="toyplot-coordinates-Cartesian" id="t6bd248a8a1a24c50b568b871af4f42ed"><clipPath id="t69ec0138e07a4f2ea2cd9f9b29daf3f0"><rect x="310.0" y="40.0" width="270.0" height="270.0"></rect></clipPath><g clip-path="url(#t69ec0138e07a4f2ea2cd9f9b29daf3f0)"><g class="toytree-mark-Toytree" id="ta0fb5f71d13d42708b0ae99e8bfee1a0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 398.1 266.6 L 398.1 291.6 L 552.3 291.6" id="9,0" style=""></path><path d="M 475.2 241.6 L 475.2 258.3 L 552.3 258.3" id="8,1" style=""></path><path d="M 475.2 241.6 L 475.2 225.0 L 552.3 225.0" id="8,2" style=""></path><path d="M 475.2 175.0 L 475.2 191.7 L 552.3 191.7" id="10,3" style=""></path><path d="M 475.2 175.0 L 475.2 158.3 L 552.3 158.3" id="10,4" style=""></path><path d="M 475.2 108.4 L 475.2 125.0 L 552.3 125.0" id="11,5" style=""></path><path d="M 475.2 108.4 L 475.2 91.7 L 552.3 91.7" id="11,6" style=""></path><path d="M 321.0 155.6 L 321.0 58.4 L 552.3 58.4" id="13,7" style=""></path><path d="M 398.1 266.6 L 398.1 241.6 L 475.2 241.6" id="9,8" style=""></path><path d="M 321.0 155.6 L 321.0 266.6 L 398.1 266.6" id="13,9" style=""></path><path d="M 398.1 141.7 L 398.1 175.0 L 475.2 175.0" id="12,10" style=""></path><path d="M 398.1 141.7 L 398.1 108.4 L 475.2 108.4" id="12,11" style=""></path><path d="M 321.0 155.6 L 321.0 141.7 L 398.1 141.7" id="13,12" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,291.635)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,258.311)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,224.987)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,191.662)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">g</text></g><g class="toytree-TipLabel" transform="translate(552.309,158.338)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">f</text></g><g class="toytree-TipLabel" transform="translate(552.309,125.013)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(552.309,91.689)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3646)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">h</text></g></g></g><g class="toyplot-mark-Text" id="tbca48cbe27e54200a6f71ce2c57eaae9"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(436.6518352762248,241.6487969689535)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.99</text></g><g class="toyplot-Datum" transform="translate(359.54712945208246,266.64209583231104)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.88</text></g><g class="toyplot-Datum" transform="translate(436.6518352762248,174.99999999999997)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.64</text></g><g class="toyplot-Datum" transform="translate(436.6518352762248,108.35120303104648)"><text x="-3.892000000000001" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g class="toyplot-Datum" transform="translate(359.54712945208246,141.67560151552323)"><text x="-13.622" y="-8.423" style="fill:rgb(0%,0%,0%);fill-opacity:1.0;font-family:Helvetica;font-size:14.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0.79</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-14.0" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">TBE</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


The split separating `{a, b, c}` from the other taxa has FBP 0.76 and TBE 0.88. Some replicates lack the exact split but contain a close match, so they contribute to TBE. The two-tip groups have identical scores under both measures. The inferred topology, branch lengths, and bootstrap trees are unchanged. Equal drawing lengths keep the support labels readable; the figure does not display estimated branch lengths.

A higher TBE value reflects partial credit, not stronger evidence under the exact-match definition. Interpret and report the selected measure explicitly. In a full result, `support_method` in the bootstrap report records that choice. Consensus topology selection still uses exact split frequencies and `min_freq`; selecting TBE changes its support labels, not which splits it contains.

## Change the distance procedure

For analytical corrections, `distance_kwargs` selects the model and observation policies. Empirical base frequencies are reestimated within each draw when the correction uses them; explicitly supplied frequencies stay fixed. Use `method="nj"` to select NJ instead of BIONJ.

With `distance_method="likelihood"`, each replicate first builds a preliminary JC69/BIONJ tree and fits its lengths and a shared substitution model. It then estimates pairwise ML distances under that fitted model and infers an NJ or BIONJ tree. The shared model is estimated again for every replicate from the original starting values.

Supply the ML model through the top-level `model` argument. Supported parameters are estimated by default, including gamma shape for specifications such as `"K80+G"`. Use `fixed_parameters` to hold selected groups fixed. Observation policies remain in `distance_kwargs`, and `fit_kwargs` controls the preliminary fit. Complete deletion uses the same retained columns for that fit and the pairwise distances. Pairwise deletion uses the alignment for the shared fit and pair-specific comparable sites for distances.


```python
# Infer distance trees from pairwise ML distances within each resample.
likelihood_bootstrap = toytree.infer.bootstrap_distance_tree(
    alignment, nreplicates=20, seed=12,
    distance_method="likelihood", model="JC69",
    on_failure="report",
)
```


```python
# Summarize outcomes without printing every replicate.
likelihood_bootstrap["replicates"].groupby(
    ["success", "negative_edges"]
).size()
```




    success  negative_edges
    True     0                 20
    dtype: int64



JC69 has no free substitution parameters, although the preliminary tree's lengths are fitted. Twenty replicates keep this example short; use a pilot to choose the workload for your analysis and enough replicates to assess support stability.

Signed NJ/BIONJ branch estimates remain in replicate trees, and `negative_edges` records their counts. Negative estimates do not automatically invalidate a replicate's topology. The consensus is calculated from separate copies with unit lengths, so negative estimates are neither clipped nor used to exclude selected replicates. Preliminary fits and their observation policies are retained in `model_estimations`.

<a id="bootstrap-the-likelihood-search"></a>
## Bootstrap the likelihood search

Likelihood distances followed by joining still produce distance-inferred topologies. `bootstrap_likelihood_tree` instead rebuilds a distance starting tree and searches its topology by likelihood for every column resample.

Pass the model name through `model`, as in the main likelihood workflow. Each replicate estimates the supported model parameters from its own sampled alignment, starting from the original values. A `NucleotideModel` supplies custom starting values, and `fixed_parameters` holds selected groups fixed. Gamma shape is estimated when a gamma mixture is specified. Estimates from the all-site fit or another replicate are never substituted for the original starting values.

`search_kwargs` controls search budgets and numerical fitting options. The call below uses the default search settings.


```python
# Run a small pilot of independent likelihood searches.
ml_bootstrap = toytree.infer.bootstrap_likelihood_tree(
    alignment, model="JC69", nreplicates=10, seed=12,
    on_failure="report",
)
```


```python
# Check the denominator and stopping reasons before interpreting support.
print("Accepted searches:", ml_bootstrap["support_denominator"])
print("Excluded searches:", ml_bootstrap["n_failed"])

ml_bootstrap["replicates"][["success", "search_complete", "stop_reason"]]

```

    Accepted searches: 10
    Excluded searches: 0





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
      <th>search_complete</th>
      <th>stop_reason</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>1</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>2</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>3</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>4</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>5</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>6</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>7</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>8</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
    <tr>
      <th>9</th>
      <td>True</td>
      <td>True</td>
      <td>coordinate_stall</td>
    </tr>
  </tbody>
</table>
</div>



Each of these ten draws has its own search budget. By default, incomplete searches and failed fits are excluded from support. With `on_failure="report"`, their records remain available. Exclusion can bias the accepted set, so inspect how often it occurs and why. No draws are replaced.

`on_incomplete="include"` permits verified endpoints from searches that exhausted their budgets. Numerical-failure endpoints remain excluded. The result flags `includes_incomplete` when an accepted search is unfinished; report that policy with the support values. If all draws are excluded, the denominator is zero and `consensus` is `None`. With the default `on_failure="raise"`, the exception retains the likelihood-bootstrap report in `diagnostics`.

To annotate the all-site likelihood tree, use `infer_likelihood_tree(..., nreplicates=..., full=True)`, as in [Likelihood trees](infer-likelihood-trees.md#nreplicates-and-seed-add-bootstrap-support). The primary tree and bootstrap consensus remain separate. Likelihood refinement of a primary distance tree leaves its bootstrap support based on distance-inferred topologies.

Both high-level inference methods accept `json_file="result.json"` to save the full result, including the primary tree, diagnostics, fitted models, and replicate trees. This saves the full report even when `full=False` returns only a ToyTree. Use `full=True` when you also want to inspect that report in Python or request `on_failure="report"`.

<a id="failed-replicates-change-what-support-means"></a>
## Sparse observations and failed resamples

Both FBP and TBE average over accepted replicate trees. When every replicate succeeds, the denominator equals the requested count. If failures or incomplete searches are excluded, support is conditional on the accepted subset. Inspect `support_denominator`, `support_conditional_on_success`, and the replicate records. A zero denominator leaves support undefined.

Resampling can leave some pairs with no comparable sites or produce undefined corrected distances. ML workflows can also fail during preliminary model fitting, pairwise distance estimation, or tree fitting. The default raises if any replicate fails. With `on_failure="report"`, the result records every draw and warns about excluded replicates without drawing replacements.

The sparse alignment below can lose the few columns that allow a pair to be compared.


```python
# Parse sparse observations that can yield unsuccessful resamples.
sparse = toytree.Alignment.from_string(
    """>a
ACGT
>b
ACGN
>c
ANGT
""",
    format="fasta",
)

# Preserve failed draws so their effect on the denominator is visible.
failed_example = toytree.infer.bootstrap_distance_tree(
    sparse, nreplicates=100, seed=2, on_failure="report",
)
```

    /tmp/ipykernel_1511134/3009065335.py:14: UserWarning: Bootstrap: 94/100 successful replicates; 6 failed, 0 with negative edges. Split support uses successful replicates; inspect replicates.
      failed_example = toytree.infer.bootstrap_distance_tree(



```python
# Inspect the denominator and one recorded failure.
print("Successful:", failed_example["n_successful"])
print("Failed:", failed_example["n_failed"])
print("Conditional support:",
      failed_example["support_conditional_on_success"])
```

    Successful: 94
    Failed: 6
    Conditional support: True



```python
# Keep failure reasons separate from the inference call.
records = failed_example["replicates"]
first_failure = records.loc[~records["success"]].iloc[0]

# Print the complete reason without truncating it in a table.
print("Replicate:", first_failure["replicate"])
print(first_failure["error"].replace("; first:", "\nFirst pair:"))
```

    Replicate: 12
    1 invalid sequence-distance pair(s)
    First pair: ('b', 'c', 'no_comparable_sites').


Support from these resamples is conditional on the successful replicates. Failures cannot be counted as evidence against every split, and discarding them may select a biased subset of draws. Inspect the failure fraction and reasons before interpreting such a consensus. If every replicate fails, `consensus` is `None` and the records are still returned.

## Planning the resampling workload

Try a modest pilot run with the intended model and alignment before scheduling many replicates. Analytical distance bootstraps reuse alignment preparation across draws, but every replicate still calculates distances and infers its own tree. ML distance bootstraps also refit the shared model, and likelihood-search bootstraps repeat model fitting and topology search. Numerical likelihood distances can be substantially more expensive than analytical corrections; neither speed nor a larger correction establishes a better biological model.

In a single-threaded benchmark on an Intel i7-1365U, 100 taxa, 2,000 sites, and 100 JC69/BIONJ replicates took a median 7.15 seconds in the recorded optimized implementation, compared with 20.63 seconds beforehand. At 300 taxa with the same site and replicate counts, the optimized median was 65.92 seconds. All replicates succeeded in both versions. This synthetic example has no missing observations; use a pilot run to estimate costs for your data.

See the [performance and compatibility record](https://github.com/eaton-lab/toytree/blob/master/validation/inference_performance/README.md) for measured runtimes and memory at different sizes. These are serial measurements, and runtime depends on taxon count, site count, missingness, and model. For those analytical-distance benchmarks, the optimizations preserved seeded draws, failed-replicate records, and support denominators. The measurements do not include the shared-model estimation now used for ML distances.

For likelihood topology-search bootstraps, the distance-workflow timings above do not apply. First assess the primary search using the [budget and starting-tree guidance](infer-likelihood-trees.md#read-completion-and-full-results), then run a pilot with the same intended search settings. Record the distribution of stopping reasons, work counts and elapsed times across **all** draws. A larger budget may finish a truncated search. A numerical failure requires inspecting the failed fit before deciding whether more work will help. Do not redraw failed replicates or silently increase effort only for favorable outcomes. Report the accepted denominator and any policy allowing incomplete searches.

## Validation and limitations

The [TBE validation record](https://github.com/eaton-lab/toytree/blob/master/validation/transfer_support/README.md) documents hand-calculated examples, independent transfer-distance enumeration, and checks that choosing TBE preserves the bootstrap draws and consensus topology.

We checked seeded draws against an independently reconstructed resampling loop, verified support counts, and tested partial failure, total failure, and negative-edge reporting. The [distance-bootstrap validation record](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_likelihood/README.md) describes these checks and the underlying distance validation. The [automatic-model validation record](https://github.com/eaton-lab/toytree/blob/master/validation/automatic_model/README.md) covers replicate-specific model estimation, explicit resampling comparisons, preliminary-fit failures, and incomplete likelihood searches.

This is a serial, site-wise bootstrap. It does not provide block or locus resampling, model selection, confidence intervals for branch lengths, or protection against systematic errors in alignment and evolutionary assumptions. Storing all successful trees also has a memory cost for large analyses.

## References

[Felsenstein (1985)](https://doi.org/10.1111/j.1558-5646.1985.tb00420.x) introduces the site bootstrap and exact-split support. [Lemoine et al. (2018)](https://doi.org/10.1038/s41586-018-0043-0) defines TBE and contrasts it with FBP. See [Likelihood-based distances](infer-sequence-likelihood.md) for model and ambiguity assumptions, and [Consensus trees](infer-consensus.md) for split filtering.
