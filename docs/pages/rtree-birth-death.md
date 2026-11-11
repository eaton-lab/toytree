<div class="nb-md-page-hook" aria-hidden="true"></div>

# Birth–death trees

Birth–death models describe diversification through speciation and extinction. Every living lineage can split at a specified birth rate or disappear at a specified death rate. Simulated trees are useful for exploring how diversification shapes phylogenies and for supplying time trees to comparative-method simulations.

ToyTree offers two ways to generate them:

| Your goal | Method | What is fixed? |
| --- | --- | --- |
| An extant-only tree with a chosen size and age | `birth_death_conditioned_tree` | Extant tip count and crown or origin age |
| A history that retains extinct lineages | `birth_death_process` | Observation time **or** a target number of living tips |

The first samples directly from a conditioned distribution. The second follows events forward until a stopping rule is met. Choosing between them is part of specifying the experiment. [Hartmann, Wong, and Stadler (2010)](https://doi.org/10.1093/sysbio/syq026) explain why sampling rules can change tree distributions; [Stadler (2011)](https://doi.org/10.1093/sysbio/syr029) develops methods for simulating trees with a fixed number of extant species, including models with rate shifts and mass extinction. Those extensions are beyond the constant-rate generators illustrated here.

## Extant species trees

Use `birth_death_conditioned_tree` when a simulation needs a particular number of living species and a particular age. `ntips` fixes the number of extant tips, and `crown_age` fixes the age of their most recent common ancestor (MRCA).

`birth_rate` and `death_rate` are constant per-lineage rates in reciprocal time units. In the example, ages are in millions of years (Myr), so rates are events per lineage per Myr. The generator currently requires a positive birth rate and `0 <= death_rate <= birth_rate`; `death_rate=0` gives a pure-birth model. The time sampling follows the conditioned reconstructed process described by [Gernhard (2008)](#references).


```python
import toytree
```


```python
# Fix the number of living species and the age of their MRCA.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=12, birth_rate=0.8, death_rate=0.2,
    crown_age=5, seed=123,
)
tree.draw(scale_bar=True);
```


<div class="toyplot" id="t197ac173a56240b08179e0d340bd787e" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="298.71999999999997px" viewBox="0 0 300.0 298.71999999999997" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t2beb21d0758c4424bf5ba47f222b0715"><g class="toyplot-coordinates-Cartesian" id="tee85dfb1a7f2483b9b3f3d931ef08f63"><clipPath id="t4f24facef0d341458576cfa3580dd9ba"><rect x="50.0" y="65.00254119560424" width="200.0" height="198.71999999999997"></rect></clipPath><g clip-path="url(#t4f24facef0d341458576cfa3580dd9ba)"></g><g class="toyplot-coordinates-Axis" id="t79b78c2022474902ac81210aa854e1b5" transform="translate(50.0,263.7225411956042)"><line x1="0.9961368312189436" y1="0" x2="167.78493487837963" y2="0" style=""></line><g><line x1="0.9961368312189436" y1="0" x2="0.9961368312189436" y2="-5.0" style=""></line><line x1="34.353896440651084" y1="0" x2="34.353896440651084" y2="-5.0" style=""></line><line x1="67.71165605008322" y1="0" x2="67.71165605008322" y2="-5.0" style=""></line><line x1="101.06941565951534" y1="0" x2="101.06941565951534" y2="-5.0" style=""></line><line x1="134.4271752689475" y1="0" x2="134.4271752689475" y2="-5.0" style=""></line><line x1="167.78493487837963" y1="0" x2="167.78493487837963" y2="-5.0" style=""></line></g><g><g transform="translate(0.9961368312189436,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(34.353896440651084,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(67.71165605008322,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(101.06941565951534,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(134.4271752689475,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.78493487837963,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t80e14e5fc4db4ce5b86757445a5e746f"><clipPath id="t859eff8314944bffae1b95478b289baa"><rect x="35.0" y="35.0" width="230.0" height="228.71999999999997"></rect></clipPath><g clip-path="url(#t859eff8314944bffae1b95478b289baa)"><g class="toytree-mark-Toytree" id="t3ad741c2d7e440118460d9213a4b2bbb"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 209.9 229.0 L 209.9 241.5 L 217.8 241.5" id="13,0" style=""></path><path d="M 215.6 216.4 L 215.6 224.8 L 217.8 224.8" id="12,1" style=""></path><path d="M 215.6 216.4 L 215.6 208.0 L 217.8 208.0" id="12,2" style=""></path><path d="M 145.3 210.1 L 145.3 191.3 L 217.8 191.3" id="14,3" style=""></path><path d="M 204.4 166.1 L 204.4 174.5 L 217.8 174.5" id="15,4" style=""></path><path d="M 204.4 166.1 L 204.4 157.7 L 217.8 157.7" id="15,5" style=""></path><path d="M 143.6 132.6 L 143.6 141.0 L 217.8 141.0" id="17,6" style=""></path><path d="M 143.6 132.6 L 143.6 124.2 L 217.8 124.2" id="17,7" style=""></path><path d="M 209.4 99.1 L 209.4 107.5 L 217.8 107.5" id="18,8" style=""></path><path d="M 209.4 99.1 L 209.4 90.7 L 217.8 90.7" id="18,9" style=""></path><path d="M 207.6 65.6 L 207.6 74.0 L 217.8 74.0" id="19,10" style=""></path><path d="M 207.6 65.6 L 207.6 57.2 L 217.8 57.2" id="19,11" style=""></path><path d="M 209.9 229.0 L 209.9 216.4 L 215.6 216.4" id="13,12" style=""></path><path d="M 145.3 210.1 L 145.3 229.0 L 209.9 229.0" id="14,13" style=""></path><path d="M 109.8 188.1 L 109.8 210.1 L 145.3 210.1" id="16,14" style=""></path><path d="M 109.8 188.1 L 109.8 166.1 L 204.4 166.1" id="16,15" style=""></path><path d="M 51.0 147.8 L 51.0 188.1 L 109.8 188.1" id="22,16" style=""></path><path d="M 123.3 107.5 L 123.3 132.6 L 143.6 132.6" id="21,17" style=""></path><path d="M 168.3 82.3 L 168.3 99.1 L 209.4 99.1" id="20,18" style=""></path><path d="M 168.3 82.3 L 168.3 65.6 L 207.6 65.6" id="20,19" style=""></path><path d="M 123.3 107.5 L 123.3 82.3 L 168.3 82.3" id="21,20" style=""></path><path d="M 51.0 147.8 L 51.0 107.5 L 123.3 107.5" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(217.785,241.523)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(217.785,224.766)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(217.785,208.009)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(217.785,191.252)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(217.785,174.495)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(217.785,157.738)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(217.785,140.982)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(217.785,124.225)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(217.785,107.468)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(217.785,90.7111)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(217.785,73.9543)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(217.785,57.1975)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t2beb21d0758c4424bf5ba47f222b0715";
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
        })(modules["toyplot.coordinates.Axis"],"t79b78c2022474902ac81210aa854e1b5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.965744267564999, "min": -5.02986222225}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The tree has 12 living tips and a root age of 5 Myr. All tips represent the present, so their distances from the root are equal. Although extinction is part of the generating model, extinct lineages do not appear: this is a **reconstructed tree** connecting the living species. It assumes all extant species have been sampled.

The requested tip count is guaranteed by conditioning. It is not a prediction that these rates usually produce 12 species in five million years. You can use this tree directly in a [trait simulation](pcm-simulate-traits.md), provided the trait model uses compatible time units.

## Crown and origin ages

Use `origin_age` instead of `crown_age` when you want to fix when diversification began from one lineage. The MRCA of the surviving species can be younger than that origin. Supply exactly one of the two age arguments.


```python
# Fix the origin age instead of the crown age.
origin_tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=12, birth_rate=0.8, death_rate=0.2,
    origin_age=5, seed=123,
)

# The root stores the sampled crown age and the preceding stem duration.
root = origin_tree.treenode
print(f"Crown age: {root.height:.2f} Myr")
print(f"Stem duration: {root.dist:.2f} Myr")
print(f"Origin age: {root.origin_age:.2f} Myr")
```

    Crown age: 3.24 Myr
    Stem duration: 1.76 Myr
    Origin age: 5.00 Myr


The crown age and stem duration add to the specified origin age. Here the root's `dist` records the origin-to-crown stem, while `height` records the age of the sampled MRCA. A standard tree drawing shows the crown tree; its root height alone does not give the origin age.

## Complete histories

Use `birth_death_process` to study the history that produces the extant tree, including lineages that go extinct before observation. `stop_time` fixes how long the process runs, leaving the number of survivors random. `start="crown"` begins with two lineages at an initial split; the default `start="stem"` begins with one lineage.

The return value contains both `complete_tree` and `reconstructed_tree`. The following small run makes it possible to compare them directly.


```python
# Follow speciation and extinction for three million years.
history = toytree.rtree.birth_death_process(
    birth_rate=0.8, death_rate=0.3,
    stop_time=3, start="crown", seed=123,
)
complete = history.complete_tree
extant = history.reconstructed_tree

# Inspect the number of tips represented in each history.
print(f"Living tips: {history.extant_tips}")
print(f"Extinct tips: {history.extinct_tips}")
```

    Living tips: 7
    Extinct tips: 4



```python
# Extinct tips retain their extinction times and explicit names.
complete.draw(
    layout="r", scale_bar=True, width=560,
    tip_labels_colors=[
        "#b35806" if n.extinct else "#262626"
        for n in complete[:complete.ntips]
    ],
);
```


<div class="toyplot" id="tcc319f32c76043d29da75feabee4aaf8" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="282.15999999999997px" viewBox="0 0 560.0 282.15999999999997" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8dc20bafaa8a4149b522f14f1b3c4cdf"><g class="toyplot-coordinates-Cartesian" id="t120a0eb10e32402db1d78383f319387b"><clipPath id="t65011405f8954cd4bb25c200eb47d962"><rect x="50.0" y="65.04145734068436" width="460.0" height="182.15999999999997"></rect></clipPath><g clip-path="url(#t65011405f8954cd4bb25c200eb47d962)"></g><g class="toyplot-coordinates-Axis" id="t3ef979bb3aa4458585389493ebf0843d" transform="translate(50.0,247.20145734068433)"><line x1="0.9968332572190609" y1="0" x2="434.41328395370084" y2="0" style=""></line><g><line x1="0.9968332572190609" y1="0" x2="0.9968332572190609" y2="-5.0" style=""></line><line x1="145.46898348937967" y1="0" x2="145.46898348937967" y2="-5.0" style=""></line><line x1="289.94113372154027" y1="0" x2="289.94113372154027" y2="-5.0" style=""></line><line x1="434.41328395370084" y1="0" x2="434.41328395370084" y2="-5.0" style=""></line></g><g><g transform="translate(0.9968332572190609,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(145.46898348937967,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(289.94113372154027,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(434.41328395370084,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t5c51e89340f94bc68c1e4414a8cf8c2a"><clipPath id="tfa78303251244f1ca884bae0545ef7c9"><rect x="35.0" y="35.0" width="490.0" height="212.15999999999997"></rect></clipPath><g clip-path="url(#tfa78303251244f1ca884bae0545ef7c9)"><g class="toytree-mark-Toytree" id="ta9cd587dcc2b44c69e3f2692da691f9b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 103.7 216.6 L 103.7 225.0 L 243.7 225.0" id="11,0" style=""></path><path d="M 103.7 216.6 L 103.7 208.2 L 484.4 208.2" id="11,1" style=""></path><path d="M 180.9 183.0 L 180.9 191.4 L 223.2 191.4" id="12,2" style=""></path><path d="M 180.9 183.0 L 180.9 174.6 L 194.0 174.6" id="12,3" style=""></path><path d="M 360.7 149.5 L 360.7 157.9 L 361.4 157.9" id="13,4" style=""></path><path d="M 360.7 149.5 L 360.7 141.1 L 484.4 141.1" id="13,5" style=""></path><path d="M 331.3 136.9 L 331.3 124.3 L 484.4 124.3" id="14,6" style=""></path><path d="M 386.4 99.1 L 386.4 107.5 L 484.4 107.5" id="15,7" style=""></path><path d="M 386.4 99.1 L 386.4 90.7 L 484.4 90.7" id="15,8" style=""></path><path d="M 465.2 65.6 L 465.2 73.9 L 484.4 73.9" id="16,9" style=""></path><path d="M 465.2 65.6 L 465.2 57.2 L 484.4 57.2" id="16,10" style=""></path><path d="M 51.0 181.5 L 51.0 216.6 L 103.7 216.6" id="20,11" style=""></path><path d="M 90.2 146.3 L 90.2 183.0 L 180.9 183.0" id="19,12" style=""></path><path d="M 331.3 136.9 L 331.3 149.5 L 360.7 149.5" id="14,13" style=""></path><path d="M 296.8 109.6 L 296.8 136.9 L 331.3 136.9" id="18,14" style=""></path><path d="M 318.9 82.3 L 318.9 99.1 L 386.4 99.1" id="17,15" style=""></path><path d="M 318.9 82.3 L 318.9 65.6 L 465.2 65.6" id="17,16" style=""></path><path d="M 296.8 109.6 L 296.8 82.3 L 318.9 82.3" id="18,17" style=""></path><path d="M 90.2 146.3 L 90.2 109.6 L 296.8 109.6" id="19,18" style=""></path><path d="M 51.0 181.5 L 51.0 146.3 L 90.2 146.3" id="20,19" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(243.671,225.001)"><text x="15.0" y="3.066" style="fill:rgb(70.2%,34.5%,2.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">extinct0</text></g><g class="toytree-TipLabel" transform="translate(484.413,208.217)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(223.172,191.433)"><text x="15.0" y="3.066" style="fill:rgb(70.2%,34.5%,2.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">extinct1</text></g><g class="toytree-TipLabel" transform="translate(193.97,174.649)"><text x="15.0" y="3.066" style="fill:rgb(70.2%,34.5%,2.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">extinct2</text></g><g class="toytree-TipLabel" transform="translate(361.436,157.864)"><text x="15.0" y="3.066" style="fill:rgb(70.2%,34.5%,2.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">extinct3</text></g><g class="toytree-TipLabel" transform="translate(484.413,141.08)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(484.413,124.296)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(484.413,107.511)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(484.413,90.7271)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(484.413,73.9428)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(484.413,57.1585)"><text x="15.0" y="3.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8dc20bafaa8a4149b522f14f1b3c4cdf";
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
        })(modules["toyplot.coordinates.Axis"],"t3ef979bb3aa4458585389493ebf0843d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.17710483304347852, "min": -3.006899829867675}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 460.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


This run has seven living tips and four extinct tips. The orange labels beginning with `extinct` identify lineages that ended before the present. The example was chosen to show both outcomes; other seeds can produce very different numbers of survivors and extinctions.


```python
# View the same run using only the surviving species.
extant.draw(layout="r", scale_bar=True, width=560);
```


<div class="toyplot" id="t3c13e6b531d6472fb77a0f478ae4b111" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="275.0px" viewBox="0 0 560.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc879e84fe36e4f9ba710f43676f98dbf"><g class="toyplot-coordinates-Cartesian" id="tc056ea3283774127ba08950db99630c1"><clipPath id="tf9183951e43e43c3876eb93c2e5efaf9"><rect x="50.0" y="65.04476420858973" width="460.0" height="175.0"></rect></clipPath><g clip-path="url(#tf9183951e43e43c3876eb93c2e5efaf9)"></g><g class="toyplot-coordinates-Axis" id="t1fed73f3efe54a96b418dd2c14d722dd" transform="translate(50.0,240.04476420858973)"><line x1="0.9968332572190609" y1="0" x2="434.41328395370084" y2="0" style=""></line><g><line x1="0.9968332572190609" y1="0" x2="0.9968332572190609" y2="-5.0" style=""></line><line x1="145.46898348937967" y1="0" x2="145.46898348937967" y2="-5.0" style=""></line><line x1="289.94113372154027" y1="0" x2="289.94113372154027" y2="-5.0" style=""></line><line x1="434.41328395370084" y1="0" x2="434.41328395370084" y2="-5.0" style=""></line></g><g><g transform="translate(0.9968332572190609,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(145.46898348937967,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(289.94113372154027,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(434.41328395370084,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0a587740cfac4e36823de1695d069ccc"><clipPath id="t7e2070e4e1654abcb59d294ffaac7cc2"><rect x="35.0" y="35.0" width="490.0" height="205.0"></rect></clipPath><g clip-path="url(#t7e2070e4e1654abcb59d294ffaac7cc2)"><g class="toytree-mark-Toytree" id="t516bdf3a66ad48e0b099d6f2c61808a7"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 177.7 L 51.0 217.8 L 484.4 217.8" id="12,0" style=""></path><path d="M 331.3 177.7 L 331.3 191.1 L 484.4 191.1" id="7,1" style=""></path><path d="M 331.3 177.7 L 331.3 164.3 L 484.4 164.3" id="7,2" style=""></path><path d="M 386.4 124.1 L 386.4 137.5 L 484.4 137.5" id="8,3" style=""></path><path d="M 386.4 124.1 L 386.4 110.7 L 484.4 110.7" id="8,4" style=""></path><path d="M 465.2 70.5 L 465.2 83.9 L 484.4 83.9" id="9,5" style=""></path><path d="M 465.2 70.5 L 465.2 57.2 L 484.4 57.2" id="9,6" style=""></path><path d="M 296.8 137.5 L 296.8 177.7 L 331.3 177.7" id="11,7" style=""></path><path d="M 318.9 97.3 L 318.9 124.1 L 386.4 124.1" id="10,8" style=""></path><path d="M 318.9 97.3 L 318.9 70.5 L 465.2 70.5" id="10,9" style=""></path><path d="M 296.8 137.5 L 296.8 97.3 L 318.9 97.3" id="11,10" style=""></path><path d="M 51.0 177.7 L 51.0 137.5 L 296.8 137.5" id="12,11" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(484.413,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(484.413,191.063)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(484.413,164.282)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(484.413,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(484.413,110.718)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(484.413,83.9368)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(484.413,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc879e84fe36e4f9ba710f43676f98dbf";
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
        })(modules["toyplot.coordinates.Axis"],"t1fed73f3efe54a96b418dd2c14d722dd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.17710483304347852, "min": -3.006899829867675}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 460.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The reconstructed tree removes extinct lineages and joins paths through ancestors that no longer represent a split among living descendants. Relationships and elapsed distances among surviving tips are preserved. If an entire side of the initial split dies out, the surviving species can also have a younger crown than the initial history.

By default, `condition_on_survival=True` restarts a run after total extinction. To study extinction outcomes themselves, set it to `False`; a completely extinct history then has `reconstructed_tree=None`. Check for that outcome before drawing the reconstructed tree. The default therefore samples surviving histories, not all possible outcomes.

## Stop at a tip count

Use `stop_ntips` when the experiment should end as soon as a chosen number of living lineages is first reached. The time required is random. This differs from fixing both tip count and age with the conditioned generator. It also differs from sampling trees conditional only on their observed number of extant species: a process can reach that number, leave it, and return to it later. First-reaching stopping selects only the first such occasion. [Hartmann, Wong, and Stadler (2010)](https://doi.org/10.1093/sysbio/syq026) explain the resulting sampling bias when first-reaching simulations are used to represent a broader size-conditioned distribution. Here, `stop_ntips` deliberately implements the first-reaching experiment; it does not implement their general sampling approach.


```python
# Stop at the first event that brings the living tip count to ten.
richness = toytree.rtree.birth_death_process(
    birth_rate=0.8, death_rate=0.3,
    stop_ntips=10, seed=123,
)
print(f"Living tips: {richness.extant_tips}")
print(f"Elapsed time: {richness.elapsed_time:.2f} Myr")
```

    Living tips: 10
    Elapsed time: 8.76 Myr


The target is reached at a birth event. Its two newborn tips have zero-length terminal branches because no time has passed since their split. Those lengths reflect the stopping rule; they are not missing data. Supply either `stop_time` or `stop_ntips`, never both. If a downstream analysis requires strictly positive branches, choose an observation design that allows time after births rather than silently changing these lengths.

For repeated experiments and naming options, see [seeds and labels](random-trees.md#reproducibility-and-labels). Full docstrings describe the event and restart limits used to bound expensive simulations.

## Validation

The conditioned generator has been checked against the analytic branching-time distribution and an independent pure-birth mean. The forward generator has been checked for the expected proportion of birth versus death events, exact time stopping, and first-reaching tip-count stopping. These checks address the distributions and stopping rules illustrated here, not incomplete sampling or fossilized birth–death models. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rtree).

## References

- Gernhard, T. (2008). [The conditioned reconstructed process](https://doi.org/10.1016/j.jtbi.2008.04.005). *Journal of Theoretical Biology*, 253, 769–778.

- Hartmann, K., Wong, D., and Stadler, T. (2010). [Sampling trees from evolutionary models](https://doi.org/10.1093/sysbio/syq026). *Systematic Biology*, 59, 465–476. Sampling schemes and bias when stopping rules do not match the intended tree distribution.
- Stadler, T. (2011). [Simulating trees with a fixed number of extant species](https://doi.org/10.1093/sysbio/syr029). *Systematic Biology*, 60, 676–684. Fixed-size tree simulation and extensions to rate shifts and mass extinction.
