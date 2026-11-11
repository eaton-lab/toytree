<div class="nb-md-page-hook" aria-hidden="true"></div>

# Modify trees

Tree modification lets you retain selected taxa, edit relationships, change branch lengths, or reroot trees. Choose an operation according to what should change—and what should stay the same.


```python
import toytree
```


```python
# Create a tree with five named tips.
tree = toytree.tree("((a:1,b:1)AB:2,(c:1,d:1)CD:2,e:3)R;")

# This mod function returns a modified copy of the tree.
pruned = tree.mod.prune("a", "b", "c")

# Draw the two trees side-by-side.
toytree.mtree([tree, pruned]).draw(
    shape=(1, 2), layout="r",
    tip_labels_style={"font-size": 14},
    label=["Original", "Selected tips"],
    scale_bar=True,
);
```


<div class="toyplot" id="tef2cac7e42304a01b0ae2fb56a4ca518" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="250.0px" viewBox="0 0 450.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6c9922fa17c640efbeb794cd241764ce"><g class="toyplot-coordinates-Cartesian" id="ta97cf2d2f0344ffda872a0a25826cc42"><clipPath id="t789aa7fd391e4c6e98e63d8edf2683e4"><rect x="30.0" y="65.1224200464313" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t789aa7fd391e4c6e98e63d8edf2683e4)"></g><g class="toyplot-coordinates-Axis" id="t2520c5a970194cd7bd293751496b9912" transform="translate(30.0,195.1224200464313)"><line x1="0.9907276750547729" y1="0" x2="167.38089902682606" y2="0" style=""></line><g><line x1="0.9907276750547729" y1="0" x2="0.9907276750547729" y2="-5.0" style=""></line><line x1="56.454118125645195" y1="0" x2="56.454118125645195" y2="-5.0" style=""></line><line x1="111.91750857623562" y1="0" x2="111.91750857623562" y2="-5.0" style=""></line><line x1="167.38089902682606" y1="0" x2="167.38089902682606" y2="-5.0" style=""></line></g><g><g transform="translate(0.9907276750547729,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(56.454118125645195,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(111.91750857623562,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.38089902682606,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t341243c1353f48948a4636ee957f1749"><clipPath id="t51df2ce97b1f4831a1a231e88d3bd32a"><rect x="20.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t51df2ce97b1f4831a1a231e88d3bd32a)"><g class="toytree-mark-Toytree" id="t06b37a5d54484c7eba026df6952b1a57"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 141.9 157.5 L 141.9 171.7 L 197.4 171.7" id="5,0" style=""></path><path d="M 141.9 157.5 L 141.9 143.4 L 197.4 143.4" id="5,1" style=""></path><path d="M 141.9 100.8 L 141.9 115.0 L 197.4 115.0" id="6,2" style=""></path><path d="M 141.9 100.8 L 141.9 86.6 L 197.4 86.6" id="6,3" style=""></path><path d="M 31.0 105.5 L 31.0 58.3 L 197.4 58.3" id="7,4" style=""></path><path d="M 31.0 105.5 L 31.0 157.5 L 141.9 157.5" id="7,5" style=""></path><path d="M 31.0 105.5 L 31.0 100.8 L 141.9 100.8" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(197.381,171.722)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(197.381,143.361)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(197.381,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(197.381,86.6388)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(197.381,58.2776)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(122.5,42.0)"><text x="-26.453" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original</text></g></g><g class="toyplot-coordinates-Cartesian" id="tee43dd85f2004b669b09698c317104dd"><clipPath id="t5a876a8cef964cffb535aa46d1eca4fb"><rect x="255.0" y="65.1224200464313" width="185.0" height="130.0"></rect></clipPath><g clip-path="url(#t5a876a8cef964cffb535aa46d1eca4fb)"></g><g class="toyplot-coordinates-Axis" id="tdb0d123c13c849b7a79aa848abbf50af" transform="translate(255.0,195.1224200464313)"><line x1="0.9907276750547729" y1="0" x2="167.38089902682606" y2="0" style=""></line><g><line x1="0.9907276750547729" y1="0" x2="0.9907276750547729" y2="-5.0" style=""></line><line x1="56.454118125645195" y1="0" x2="56.454118125645195" y2="-5.0" style=""></line><line x1="111.91750857623562" y1="0" x2="111.91750857623562" y2="-5.0" style=""></line><line x1="167.38089902682606" y1="0" x2="167.38089902682606" y2="-5.0" style=""></line></g><g><g transform="translate(0.9907276750547729,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(56.454118125645195,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(111.91750857623562,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(167.38089902682606,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t586892cced75475da138d3be5fb05daa"><clipPath id="t3b1429b2528843dfa2a030f19cbc6cc8"><rect x="245.0" y="40.0" width="205.0" height="150.0"></rect></clipPath><g clip-path="url(#t3b1429b2528843dfa2a030f19cbc6cc8)"><g class="toytree-mark-Toytree" id="tf066d177f8284468940a264c62e45878"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 366.9 143.4 L 366.9 171.7 L 422.4 171.7" id="3,0" style=""></path><path d="M 366.9 143.4 L 366.9 115.0 L 422.4 115.0" id="3,1" style=""></path><path d="M 256.0 100.8 L 256.0 58.3 L 422.4 58.3" id="4,2" style=""></path><path d="M 256.0 100.8 L 256.0 143.4 L 366.9 143.4" id="4,3" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(422.381,171.722)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(422.381,115)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(422.381,58.2776)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g><g transform="translate(347.5,42.0)"><text x="-43.183" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Selected tips</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t6c9922fa17c640efbeb794cd241764ce";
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
        })(modules["toyplot.coordinates.Axis"],"t2520c5a970194cd7bd293751496b9912",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3176708244850258, "min": -3.0178627319211104}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tdb0d123c13c849b7a79aa848abbf50af",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3176708244850258, "min": -3.0178627319211104}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 185.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The pruned tree contains only `a`, `b`, and `c`. By default, `prune` preserves distances between the retained tips. Most modification methods have additional arguments that control their behavior; for example, `preserve_dists=False` changes how pruning handles branch lengths.

## Choose an operation

| What do you want to change? | Tutorial |
|---|---|
| Ancestral direction | [Rooting trees](rooting.md) |
| Left-to-right branch order | [Order branches](mod-order.md) |
| Which taxa or clades are retained | [Prune and extract](mod-prune.md) |
| Unnecessary nodes or weakly supported splits | [Collapse and simplify](mod-collapse.md) |
| Unresolved relationships | [Resolve polytomies](mod-resolve.md) |
| Add a taxon or graft a clade | [Add nodes and subtrees](mod-add.md) |
| Explore alternative topologies | [Rearrange trees](mod-rearrange.md) |
| Branch lengths or node heights | [Change branch lengths](mod-edges.md) |
| Random changes to supplied lengths | [Perturb branch lengths](mod-perturb.md) |
| Transform branch lengths into time | [Make trees ultrametric](make-ultrametric.md) |

## Select nodes

Most editing methods accept tip names, internal-node names, indices, or Node objects. Several names may select their common ancestor or a collection of nodes, depending on the method. Each tutorial makes that distinction explicit. See [node queries](core-query.md) for regular expressions and other selectors.

## Copies and in-place edits

Most methods return a modified copy. Use `inplace=True` to replace the contents of the existing ToyTree.


```python
# Modify a working copy so the original remains available.
working = tree.copy()
working.mod.drop_tips("e", inplace=True)
print(working.get_tip_labels())
```

    ['a', 'b', 'c', 'd']


The working tree contains `a,b,c,d`. Refresh saved Node references or indices after a structural edit. Composite in-place edits can replace underlying nodes while retaining the ToyTree object.

## Calling methods

`tree.mod.prune("a", "c")` and `toytree.mod.prune(tree, "a", "c")` are equivalent. These tutorials use the object interface where available and the module interface for single NNI/SPR moves. `extract_subtree()` and `bisect()` always return independent trees. Iterators yield independent alternatives.

## Branch data

An edit can remove the split to which support refers, or create a branch with no estimated support. Retained features are not automatically recomputed as biological evidence. See [rooting and branch data](mod-rooting-data.md) for node versus edge annotations. Use [annotations](annotate-intro.md) to label results without changing the tree.

## Validation

Tests check named tip sets, retained distances where promised, valid parent–child links, and failed in-place edits. See the [modification validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/mod) for the checks and their limits.
