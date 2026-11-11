<div class="nb-md-page-hook" aria-hidden="true"></div>

# Choose a tree generator

Tree generators are useful for making drawing examples, testing methods on trees with known properties, and supplying phylogenies for evolutionary simulations. The `toytree.rtree` subpackage offers simple tree shapes as well as models of species diversification and population ancestry.

Choose a generator according to what the tips represent and what the branch lengths should mean. A topology describes relationships; a time tree also describes when ancestors lived. Applying evolutionary rates to a time tree produces a **phylogram**, whose branch lengths measure evolutionary distance.

| What do you want to generate? | Method | Branch lengths |
| --- | --- | --- |
| A convenient tree for an example | [`unittree`](rtree-topologies.md#example-shapes) | Constructed lengths scaled to a chosen height |
| Balanced or highly imbalanced test trees | [`baltree`, `imbtree`](rtree-topologies.md#example-shapes) | Constructed lengths scaled to a chosen height |
| Random relationships under a chosen distribution | [`random_topology`](rtree-topologies.md#random-topologies) | Unit placeholders, not biological time |
| An extant species tree with a fixed size and age | [`birth_death_conditioned_tree`](rtree-birth-death.md#extant-species-trees) | Elapsed time |
| A diversification history including extinction | [`birth_death_process`](rtree-birth-death.md#complete-histories) | Elapsed time |
| Ancestry of sampled gene copies | [`coalescent_tree`](rtree-coalescent.md) | Generations |
| Evolutionary distances on an existing time tree | [`simulate_branch_rates`](rtree-branch-rates.md) | Time multiplied by evolutionary rate |

## A quick example

For a drawing or a small worked example, `unittree` is a convenient starting point. Choose the number of tips with `ntips` and the distance from the root to the tips with `treeheight`.


```python
import toytree
```


```python
# Make a reproducible example tree and draw its branch lengths.
tree = toytree.rtree.unittree(ntips=8, treeheight=5, seed=123)
tree.draw(scale_bar=True);
```


<div class="toyplot" id="t42cd0163f9254987881f39edabecfd73" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tad645193bbdc410e8e17532072c3cf0f"><g class="toyplot-coordinates-Cartesian" id="td7a9f00767b341e4909bc052081ed8ba"><clipPath id="t74358fce3c9c4c2e8ee21764fda0755c"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#t74358fce3c9c4c2e8ee21764fda0755c)"></g><g class="toyplot-coordinates-Axis" id="ta5e6d802a2b94f54b9bdd8fdc8996e77" transform="translate(50.0,240.04476420858973)"><line x1="0.9845545534227763" y1="0" x2="174.72845372274378" y2="0" style=""></line><g><line x1="0.9845545534227763" y1="0" x2="0.9845545534227763" y2="-5.0" style=""></line><line x1="35.73333438728698" y1="0" x2="35.73333438728698" y2="-5.0" style=""></line><line x1="70.48211422115118" y1="0" x2="70.48211422115118" y2="-5.0" style=""></line><line x1="105.23089405501538" y1="0" x2="105.23089405501538" y2="-5.0" style=""></line><line x1="139.9796738888796" y1="0" x2="139.9796738888796" y2="-5.0" style=""></line><line x1="174.72845372274378" y1="0" x2="174.72845372274378" y2="-5.0" style=""></line></g><g><g transform="translate(0.9845545534227763,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(35.73333438728698,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(70.48211422115118,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(105.23089405501538,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(139.9796738888796,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(174.72845372274378,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t41148836249f4a4eaa040d79fbef978b"><clipPath id="t3e13f0da72a14c518bb6bfcf7104ecdb"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t3e13f0da72a14c518bb6bfcf7104ecdb)"><g class="toytree-mark-Toytree" id="tbdebc317351343a2843bd10fd9c1d65f"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 137.9 206.4 L 137.9 217.8 L 224.7 217.8" id="8,0" style=""></path><path d="M 137.9 206.4 L 137.9 194.9 L 224.7 194.9" id="8,1" style=""></path><path d="M 181.3 160.5 L 181.3 171.9 L 224.7 171.9" id="9,2" style=""></path><path d="M 181.3 160.5 L 181.3 149.0 L 224.7 149.0" id="9,3" style=""></path><path d="M 137.9 143.2 L 137.9 126.0 L 224.7 126.0" id="10,4" style=""></path><path d="M 94.4 85.8 L 94.4 103.1 L 224.7 103.1" id="13,5" style=""></path><path d="M 137.9 68.6 L 137.9 80.1 L 224.7 80.1" id="12,6" style=""></path><path d="M 137.9 68.6 L 137.9 57.2 L 224.7 57.2" id="12,7" style=""></path><path d="M 94.4 174.8 L 94.4 206.4 L 137.9 206.4" id="11,8" style=""></path><path d="M 137.9 143.2 L 137.9 160.5 L 181.3 160.5" id="10,9" style=""></path><path d="M 94.4 174.8 L 94.4 143.2 L 137.9 143.2" id="11,10" style=""></path><path d="M 51.0 130.3 L 51.0 174.8 L 94.4 174.8" id="14,11" style=""></path><path d="M 94.4 85.8 L 94.4 68.6 L 137.9 68.6" id="13,12" style=""></path><path d="M 51.0 130.3 L 51.0 85.8 L 94.4 85.8" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.728,194.889)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,171.933)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,148.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,126.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,103.067)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.728,80.1109)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tad645193bbdc410e8e17532072c3cf0f";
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
        })(modules["toyplot.coordinates.Axis"],"ta5e6d802a2b94f54b9bdd8fdc8996e77",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.7272642779999996, "min": -5.0283335}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Every tip is five units from the root, so this tree is **ultrametric**. Those units are arbitrary: the shape is random, but the branch lengths were constructed rather than simulated through time. See [drawing basics](drawing-basics.md) for styling, or choose a biological generator below before [simulating traits](pcm-simulate-traits.md).

## Fixed example shapes

Use `unittree` for a random example, `baltree` for a balanced tree, and `imbtree` for a ladder-shaped tree. Keeping tip count and height equal makes them useful for exploring how tree shape affects a drawing or method. See [tree shapes and topologies](rtree-topologies.md#example-shapes).

## Random topology distributions

Use `random_topology` when the relationships themselves are the object of study. Choose between Yule–Harding and uniform/PDA sampling; these assign different probabilities to rooted, labeled trees. See [random topologies](rtree-topologies.md#random-topologies).

## Conditioned reconstructed birth–death trees

Use `birth_death_conditioned_tree` when you need a species tree with a particular number of living tips and a specified crown or origin age. The result contains extant lineages and their ancestors, with extinct lineages omitted. See [extant species trees](rtree-birth-death.md#extant-species-trees).

## Complete forward birth–death histories

Use `birth_death_process` to follow speciation and extinction events forward through time. It returns both the complete history and the tree connecting surviving tips, along with a summary of the run. See [complete histories](rtree-birth-death.md#complete-histories).

## Kingman coalescent genealogies

Use `coalescent_tree` for ancestry within a constant-size population. Its tips are sampled gene copies, and its branching times describe their common ancestors. See [coalescent genealogies](rtree-coalescent.md).

## Simulating branch rates

Use `simulate_branch_rates` to turn branch durations into evolutionary distances under a strict or relaxed clock. It preserves the input tree and stores the simulated rates on the returned tree. See [branch rates](rtree-branch-rates.md).

## Reproducibility and labels

An integer `seed` reproduces a stochastic example when the other inputs and implementation are unchanged. For a series of different replicates, create a NumPy generator once and pass it to successive calls. Reusing the same integer in every call would repeat the same draw.


```python
import numpy as np
```


```python
# One generator supplies successive, reproducible random draws.
rng = np.random.default_rng(123)
first = toytree.rtree.unittree(8, seed=rng)
second = toytree.rtree.unittree(8, seed=rng)

toytree.mtree([first, second]).draw(
    shape=(1, 2), layout="d", width=560,
    label=["First draw", "Second draw"],
);
```


<div class="toyplot" id="td88c4de603b248c2b719e664b74e51c5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="250.0px" viewBox="0 0 560.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t60df295d245d4520a3cf7e282f727ff4"><g class="toyplot-coordinates-Cartesian" id="t4fbeee8919e349ceb8e9f31d1ceb68e8"><clipPath id="t5cbbbb7385e54e94ad7fc9abcd3f8ece"><rect x="20.0" y="40.0" width="260.0" height="170.0"></rect></clipPath><g clip-path="url(#t5cbbbb7385e54e94ad7fc9abcd3f8ece)"><g class="toytree-mark-Toytree" id="t4f37297786794af6a199e2a5e90d8915"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 52.3 116.2 L 36.0 116.2 L 36.0 181.4" id="8,0" style=""></path><path d="M 52.3 116.2 L 68.6 116.2 L 68.6 181.4" id="8,1" style=""></path><path d="M 117.4 148.8 L 101.1 148.8 L 101.1 181.4" id="9,2" style=""></path><path d="M 117.4 148.8 L 133.7 148.8 L 133.7 181.4" id="9,3" style=""></path><path d="M 141.9 116.2 L 166.3 116.2 L 166.3 181.4" id="10,4" style=""></path><path d="M 223.3 83.6 L 198.9 83.6 L 198.9 181.4" id="13,5" style=""></path><path d="M 247.7 116.2 L 231.4 116.2 L 231.4 181.4" id="12,6" style=""></path><path d="M 247.7 116.2 L 264.0 116.2 L 264.0 181.4" id="12,7" style=""></path><path d="M 97.1 83.6 L 52.3 83.6 L 52.3 116.2" id="11,8" style=""></path><path d="M 141.9 116.2 L 117.4 116.2 L 117.4 148.8" id="10,9" style=""></path><path d="M 97.1 83.6 L 141.9 83.6 L 141.9 116.2" id="11,10" style=""></path><path d="M 160.2 51.0 L 97.1 51.0 L 97.1 83.6" id="14,11" style=""></path><path d="M 223.3 83.6 L 247.7 83.6 L 247.7 116.2" id="13,12" style=""></path><path d="M 160.2 51.0 L 223.3 51.0 L 223.3 83.6" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(35.9857,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(68.5612,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(101.137,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(133.712,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(166.288,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(198.863,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(231.439,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(264.014,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g></g></g></g><g transform="translate(150.0,42.0)"><text x="-33.452999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">First draw</text></g></g><g class="toyplot-coordinates-Cartesian" id="t11c2327c7c9e44f1ae9ad6df5b3bc0bb"><clipPath id="t3567c74cc82642959af5a92d02d977d2"><rect x="300.0" y="40.0" width="260.0" height="170.0"></rect></clipPath><g clip-path="url(#t3567c74cc82642959af5a92d02d977d2)"><g class="toytree-mark-Toytree" id="t25d3b62e6e3f4d79b00f799335782229"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 332.3 116.2 L 316.0 116.2 L 316.0 181.4" id="8,0" style=""></path><path d="M 332.3 116.2 L 348.6 116.2 L 348.6 181.4" id="8,1" style=""></path><path d="M 397.4 116.2 L 381.1 116.2 L 381.1 181.4" id="9,2" style=""></path><path d="M 397.4 116.2 L 413.7 116.2 L 413.7 181.4" id="9,3" style=""></path><path d="M 462.6 148.8 L 446.3 148.8 L 446.3 181.4" id="11,4" style=""></path><path d="M 462.6 148.8 L 478.9 148.8 L 478.9 181.4" id="11,5" style=""></path><path d="M 487.0 116.2 L 511.4 116.2 L 511.4 181.4" id="12,6" style=""></path><path d="M 515.5 83.6 L 544.0 83.6 L 544.0 181.4" id="13,7" style=""></path><path d="M 364.8 83.6 L 332.3 83.6 L 332.3 116.2" id="10,8" style=""></path><path d="M 364.8 83.6 L 397.4 83.6 L 397.4 116.2" id="10,9" style=""></path><path d="M 440.2 51.0 L 364.8 51.0 L 364.8 83.6" id="14,10" style=""></path><path d="M 487.0 116.2 L 462.6 116.2 L 462.6 148.8" id="12,11" style=""></path><path d="M 515.5 83.6 L 487.0 83.6 L 487.0 116.2" id="13,12" style=""></path><path d="M 440.2 51.0 L 515.5 51.0 L 515.5 83.6" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(315.986,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(348.561,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(381.137,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(413.712,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(446.288,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(478.863,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(511.439,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(544.014,181.399)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g></g></g></g><g transform="translate(430.0,42.0)"><text x="-43.568000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second draw</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


These are two draws from one random stream. Recreating `rng` with the same seed reproduces the sequence. The [simulation study tutorial](pcm-simulation-study.md) explains how to use replicates to evaluate a method; the [seed guide](pcm-simulate-traits.md#reproducibility-and-independent-replicates) covers independent streams.

Tree generators label tips `r0`, `r1`, and so on by default. Pass `names` to supply your own unique labels. `randomize_labels=False` places them in tip-index order; `True` permutes their placement. The shape constructors default to index order, while the biological and random-topology generators default to randomized labels.

Explicit names must be nonempty and unique. Simulation results are checked for
finite lengths and geometry; unusable overflow or underflow raises an error.
Invalid deterministic inputs do not consume a supplied random generator, but a
numerical failure after sampling may consume draws.



```python
# Assign meaningful labels in a predictable order.
named = toytree.rtree.baltree(
    4, names=["A", "B", "C", "D"], randomize_labels=False,
)
named.get_tip_labels()
```




    ['A', 'B', 'C', 'D']



## Command-line simulations

The same methods are available as nested CLI commands. Run `toytree rtree`
for a grouped overview and add `--help` after a method for its own options.
Sample sizes and stopping conditions must be explicit; defaults otherwise
match the Python API. Use `toytree rtree --list --json` for a portable method
index, or `toytree rtree METHOD --schema` for defaults, units, and restrictions
without running a simulation.

```bash
toytree rtree unittree -n 20 --treeheight 5 --seed 123 | toytree view
toytree rtree coalescent-tree -n 16 --Ne 500 --seed 7 -o genealogy.nwk
toytree rtree bd-process --stop-ntips 25 -b 1 -d 0.2 --seed 7 --stats
```

`bd-process` simulates forward to a stopping condition; `bd-conditioned`
samples a reconstructed tree with fixed tip count and crown or origin age.
Use `--shuffle` or `--no-shuffle` for tip-label placement. These CLI spellings
do not change the Python API names or defaults.

The former `rtree --method NAME` syntax is replaced by `rtree NAME`.
See the [CLI guide](cli-trees.md#generate-trees-and-rates) for shell workflows and
[branch rates](rtree-branch-rates.md#command-line-pipeline) for a simulation-to-figure pipeline.



The returned list follows the supplied order. With `birth_death_process`, custom names apply to extant tips and require `stop_ntips`, because time stopping leaves the final tip count unknown. Branch-rate simulation keeps the existing labels.

!!! note "Older examples"

    Replace the former `rtree` function with `random_topology`, `coaltree` with `coalescent_tree`, and `random_names` with `randomize_labels`. For former `bdtree` calls, choose between the two [birth–death generators](rtree-birth-death.md) according to the stopping or conditioning assumptions; they are not interchangeable distributions.

## Validation

The generators have been checked against known topology probabilities, branching-time distributions, coalescent expectations, and branch-rate distributions. Each tutorial summarizes the checks relevant to its examples. The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rtree) contains the study design and saved results.
