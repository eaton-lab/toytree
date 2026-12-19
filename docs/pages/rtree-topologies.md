<div class="nb-md-page-hook" aria-hidden="true"></div>

# Tree shapes and topologies

A small example tree is often all you need to learn a drawing method or test a calculation. `unittree`, `baltree`, and `imbtree` provide trees with a chosen tip count and height. If you instead want to sample relationships from a particular probability distribution, use `random_topology`.

This tutorial compares the three constructed shapes, then draws random topologies under two different models. All methods return a `ToyTree`; [seeds and tip labels](random-trees.md#reproducibility-and-labels) work as described in the overview.

## Example shapes

Tree shape determines how tips are grouped and how unevenly descendants are divided among clades. Comparing shapes while holding size and height fixed can reveal whether a method or drawing behaves differently on balanced and strongly imbalanced trees.

- `unittree` samples a Yule–Harding topology, then constructs branch lengths so all tips are equally distant from the root.
- `baltree` divides tips as evenly as possible at each split. Odd tip counts are allowed.
- `imbtree` makes a ladder-shaped tree, with successive splits separating one tip from the remaining tips.

`ntips` controls the number of leaves. `treeheight` sets the root-to-tip distance in arbitrary units.


```python
import toytree
```


```python
# Hold tip count and height fixed while changing tree shape.
unit = toytree.rtree.unittree(ntips=8, treeheight=5, seed=123)
balanced = toytree.rtree.baltree(ntips=8, treeheight=5)
imbalanced = toytree.rtree.imbtree(ntips=8, treeheight=5)

# Draw the shapes on one common depth scale.
toytree.mtree([unit, balanced, imbalanced]).draw(
    shape=(1, 3), layout="d", shared_axes=True, tip_labels=False,
    width=600, height=300, scale_bar=True,
    label=["unittree", "baltree", "imbtree"],
);
```


<div class="toyplot" id="t580523cbe7c5492d86abdcfe542347e6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="600.0px" height="300.0px" viewBox="0 0 600.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf72c0477b67243e1b44fb0516801817c"><g class="toyplot-coordinates-Cartesian" id="t9f018a00c75d44cc86fc44bc0177442e"><clipPath id="t3b929308d2244d7eb13afb79d73c2bdc"><rect x="35.0" y="50.0" width="140.0" height="200.0"></rect></clipPath><g clip-path="url(#t3b929308d2244d7eb13afb79d73c2bdc)"></g><g class="toyplot-coordinates-Axis" id="t9a245fdfd7fe4741a9205c8bbfa35ab6" transform="translate(35.0,250.0)rotate(-90.0)"><line x1="0" y1="0" x2="200.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="40.0" y1="0" x2="40.0" y2="5.0" style=""></line><line x1="80.0" y1="0" x2="80.0" y2="5.0" style=""></line><line x1="120.0" y1="0" x2="120.0" y2="5.0" style=""></line><line x1="160.0" y1="0" x2="160.0" y2="5.0" style=""></line><line x1="200.0" y1="0" x2="200.0" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(40.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(80.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(120.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(160.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(200.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t45fd15ff74a74c628e071018a19fb5f4"><clipPath id="tf2e2c68309244feea7d1dab843a74edd"><rect x="40.0" y="40.0" width="160.0" height="220.0"></rect></clipPath><g clip-path="url(#tf2e2c68309244feea7d1dab843a74edd)"><g class="toytree-mark-Toytree" id="t24e7aaaab4bc4b05a27016f481e6ce23"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 60.9 150.0 L 51.0 150.0 L 51.0 250.0" id="8,0" style=""></path><path d="M 60.9 150.0 L 70.7 150.0 L 70.7 250.0" id="8,1" style=""></path><path d="M 100.3 200.0 L 90.4 200.0 L 90.4 250.0" id="9,2" style=""></path><path d="M 100.3 200.0 L 110.1 200.0 L 110.1 250.0" id="9,3" style=""></path><path d="M 115.1 150.0 L 129.9 150.0 L 129.9 250.0" id="10,4" style=""></path><path d="M 164.4 100.0 L 149.6 100.0 L 149.6 250.0" id="13,5" style=""></path><path d="M 179.1 150.0 L 169.3 150.0 L 169.3 250.0" id="12,6" style=""></path><path d="M 179.1 150.0 L 189.0 150.0 L 189.0 250.0" id="12,7" style=""></path><path d="M 88.0 100.0 L 60.9 100.0 L 60.9 150.0" id="11,8" style=""></path><path d="M 115.1 150.0 L 100.3 150.0 L 100.3 200.0" id="10,9" style=""></path><path d="M 88.0 100.0 L 115.1 100.0 L 115.1 150.0" id="11,10" style=""></path><path d="M 126.2 50.0 L 88.0 50.0 L 88.0 100.0" id="14,11" style=""></path><path d="M 164.4 100.0 L 179.1 100.0 L 179.1 150.0" id="13,12" style=""></path><path d="M 126.2 50.0 L 164.4 50.0 L 164.4 100.0" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(120.0,42.0)"><text x="-25.669" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">unittree</text></g></g><g class="toyplot-coordinates-Cartesian" id="td040566193bb48f488110255c2980717"><clipPath id="t7da532bc626043b2bf5f77d3665a873f"><rect x="235.0" y="50.0" width="140.0" height="200.0"></rect></clipPath><g clip-path="url(#t7da532bc626043b2bf5f77d3665a873f)"></g><g class="toyplot-coordinates-Axis" id="t6f6548395e8445b3a381e3a6fdc8b45e" transform="translate(235.0,250.0)rotate(-90.0)"><line x1="0" y1="0" x2="200.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="40.0" y1="0" x2="40.0" y2="5.0" style=""></line><line x1="80.0" y1="0" x2="80.0" y2="5.0" style=""></line><line x1="120.0" y1="0" x2="120.0" y2="5.0" style=""></line><line x1="160.0" y1="0" x2="160.0" y2="5.0" style=""></line><line x1="200.0" y1="0" x2="200.0" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(40.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(80.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(120.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(160.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(200.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t59c30ec3ec554c65b0f36531672098b0"><clipPath id="t6ea5ac2e029b4a92937dcda40b56a48c"><rect x="240.0" y="40.0" width="160.0" height="220.0"></rect></clipPath><g clip-path="url(#t6ea5ac2e029b4a92937dcda40b56a48c)"><g class="toytree-mark-Toytree" id="tc6a16e39d0404b2591114f9fc362899d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 260.9 183.3 L 251.0 183.3 L 251.0 250.0" id="8,0" style=""></path><path d="M 260.9 183.3 L 270.7 183.3 L 270.7 250.0" id="8,1" style=""></path><path d="M 300.3 183.3 L 290.4 183.3 L 290.4 250.0" id="9,2" style=""></path><path d="M 300.3 183.3 L 310.1 183.3 L 310.1 250.0" id="9,3" style=""></path><path d="M 339.7 183.3 L 329.9 183.3 L 329.9 250.0" id="11,4" style=""></path><path d="M 339.7 183.3 L 349.6 183.3 L 349.6 250.0" id="11,5" style=""></path><path d="M 379.1 183.3 L 369.3 183.3 L 369.3 250.0" id="12,6" style=""></path><path d="M 379.1 183.3 L 389.0 183.3 L 389.0 250.0" id="12,7" style=""></path><path d="M 280.6 116.7 L 260.9 116.7 L 260.9 183.3" id="10,8" style=""></path><path d="M 280.6 116.7 L 300.3 116.7 L 300.3 183.3" id="10,9" style=""></path><path d="M 320.0 50.0 L 280.6 50.0 L 280.6 116.7" id="14,10" style=""></path><path d="M 359.4 116.7 L 339.7 116.7 L 339.7 183.3" id="13,11" style=""></path><path d="M 359.4 116.7 L 379.1 116.7 L 379.1 183.3" id="13,12" style=""></path><path d="M 320.0 50.0 L 359.4 50.0 L 359.4 116.7" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(320.0,42.0)"><text x="-22.953" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">baltree</text></g></g><g class="toyplot-coordinates-Cartesian" id="t2663f0ea0f794491a7facb93969456df"><clipPath id="t98e760deed4d43eebaac00cbfeeaddf4"><rect x="435.0000000000001" y="50.0" width="140.0" height="200.0"></rect></clipPath><g clip-path="url(#t98e760deed4d43eebaac00cbfeeaddf4)"></g><g class="toyplot-coordinates-Axis" id="tce7c5b3f8f054ac5b6e77af6bcf128c2" transform="translate(435.0000000000001,250.0)rotate(-90.0)"><line x1="0" y1="0" x2="200.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="40.0" y1="0" x2="40.0" y2="5.0" style=""></line><line x1="80.0" y1="0" x2="80.0" y2="5.0" style=""></line><line x1="120.0" y1="0" x2="120.0" y2="5.0" style=""></line><line x1="160.0" y1="0" x2="160.0" y2="5.0" style=""></line><line x1="200.0" y1="0" x2="200.0" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(40.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(80.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(120.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(160.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(200.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te63b259edf1b442a9e08ed6d3597245a"><clipPath id="tfb28c165a302444ba8e39f418d3dda0b"><rect x="440.0" y="40.0" width="160.0" height="220.0"></rect></clipPath><g clip-path="url(#tfb28c165a302444ba8e39f418d3dda0b)"><g class="toytree-mark-Toytree" id="t98ce2219f3cb4c48a834782115c3102d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 460.9 221.4 L 451.0 221.4 L 451.0 250.0" id="8,0" style=""></path><path d="M 460.9 221.4 L 470.7 221.4 L 470.7 250.0" id="8,1" style=""></path><path d="M 475.6 192.9 L 490.4 192.9 L 490.4 250.0" id="9,2" style=""></path><path d="M 492.9 164.3 L 510.1 164.3 L 510.1 250.0" id="10,3" style=""></path><path d="M 511.4 135.7 L 529.9 135.7 L 529.9 250.0" id="11,4" style=""></path><path d="M 530.5 107.1 L 549.6 107.1 L 549.6 250.0" id="12,5" style=""></path><path d="M 549.9 78.6 L 569.3 78.6 L 569.3 250.0" id="13,6" style=""></path><path d="M 569.4 50.0 L 589.0 50.0 L 589.0 250.0" id="14,7" style=""></path><path d="M 475.6 192.9 L 460.9 192.9 L 460.9 221.4" id="9,8" style=""></path><path d="M 492.9 164.3 L 475.6 164.3 L 475.6 192.9" id="10,9" style=""></path><path d="M 511.4 135.7 L 492.9 135.7 L 492.9 164.3" id="11,10" style=""></path><path d="M 530.5 107.1 L 511.4 107.1 L 511.4 135.7" id="12,11" style=""></path><path d="M 549.9 78.6 L 530.5 78.6 L 530.5 107.1" id="13,12" style=""></path><path d="M 569.4 50.0 L 549.9 50.0 L 549.9 78.6" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(520.0,42.0)"><text x="-25.284000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">imbtree</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf72c0477b67243e1b44fb0516801817c";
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
        })(modules["toyplot.coordinates.Axis"],"t9a245fdfd7fe4741a9205c8bbfa35ab6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t6f6548395e8445b3a381e3a6fdc8b45e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tce7c5b3f8f054ac5b6e77af6bcf128c2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The roots have the same height and the tips reach the same present, but the distribution of branching points differs. `unittree` is still random: another seed can change its topology. Its internal edges are assigned equal construction lengths before terminal branches are extended and the whole tree is rescaled. The three functions are useful controlled examples, but their branch lengths are not draws from a diversification process.

For time trees intended for biological simulations, use a [birth–death generator](rtree-birth-death.md). For more ways to compare drawings, see [tree grids](drawing-tree-grids.md).

## Random topologies

A “random tree” needs a specified distribution. `random_topology` returns a rooted binary tree with `ntips` labeled leaves, and `model` determines how likely different relationships are.

With `model="yule"`, each currently existing lineage is equally likely to split next. This gives the Yule–Harding topology distribution associated with a pure-birth process. With `model="pda"`, every rooted, binary, labeled topology is equally likely. PDA means *proportional to distinguishable arrangements*. Uniform probabilities for labeled topologies do not imply uniform probabilities for unlabeled tree shapes.

Both models assign length one to every edge as a placeholder. We draw them as cladograms here, emphasizing relationships rather than elapsed time.


```python
# Change the distribution from which relationships are sampled.
yule = toytree.rtree.random_topology(12, model="yule", seed=123)
pda = toytree.rtree.random_topology(12, model="pda", seed=123)

# Ignore the placeholder lengths when drawing the relationships.
toytree.mtree([yule, pda]).draw(
    shape=(1, 2), layout="d", use_edge_lengths=False,
    scale_bar=False, width=560, height=330,
    label=["Yule–Harding", "Uniform / PDA"],
);
```


<div class="toyplot" id="t3b00618db70b4f39ae40e65e44f49e59" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="330.0px" viewBox="0 0 560.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t364efba4198d44c7ae98772084559f99"><g class="toyplot-coordinates-Cartesian" id="t8ba7f2a336504649b4e4e80f4d71bf29"><clipPath id="t290e3ee7627a43788ddf2def9253d6c5"><rect x="20.0" y="40.0" width="260.0" height="250.0"></rect></clipPath><g clip-path="url(#t290e3ee7627a43788ddf2def9253d6c5)"><g class="toytree-mark-Toytree" id="t702362948e8342dca2d07c75937b8d94"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 46.4 214.9 L 36.0 214.9 L 36.0 255.8" id="12,0" style=""></path><path d="M 46.4 214.9 L 56.7 214.9 L 56.7 255.8" id="12,1" style=""></path><path d="M 87.8 214.9 L 77.4 214.9 L 77.4 255.8" id="13,2" style=""></path><path d="M 87.8 214.9 L 98.2 214.9 L 98.2 255.8" id="13,3" style=""></path><path d="M 103.4 173.9 L 118.9 173.9 L 118.9 255.8" id="14,4" style=""></path><path d="M 155.2 173.9 L 139.6 173.9 L 139.6 255.8" id="16,5" style=""></path><path d="M 170.7 214.9 L 160.4 214.9 L 160.4 255.8" id="15,6" style=""></path><path d="M 170.7 214.9 L 181.1 214.9 L 181.1 255.8" id="15,7" style=""></path><path d="M 220.0 132.9 L 201.8 132.9 L 201.8 255.8" id="21,8" style=""></path><path d="M 238.1 173.9 L 222.6 173.9 L 222.6 255.8" id="20,9" style=""></path><path d="M 253.6 214.9 L 243.3 214.9 L 243.3 255.8" id="19,10" style=""></path><path d="M 253.6 214.9 L 264.0 214.9 L 264.0 255.8" id="19,11" style=""></path><path d="M 87.8 92.0 L 46.4 92.0 L 46.4 214.9" id="18,12" style=""></path><path d="M 103.4 173.9 L 87.8 173.9 L 87.8 214.9" id="14,13" style=""></path><path d="M 129.3 132.9 L 103.4 132.9 L 103.4 173.9" id="17,14" style=""></path><path d="M 155.2 173.9 L 170.7 173.9 L 170.7 214.9" id="16,15" style=""></path><path d="M 129.3 132.9 L 155.2 132.9 L 155.2 173.9" id="17,16" style=""></path><path d="M 87.8 92.0 L 129.3 92.0 L 129.3 132.9" id="18,17" style=""></path><path d="M 153.9 51.0 L 87.8 51.0 L 87.8 92.0" id="22,18" style=""></path><path d="M 238.1 173.9 L 253.6 173.9 L 253.6 214.9" id="20,19" style=""></path><path d="M 220.0 132.9 L 238.1 132.9 L 238.1 173.9" id="21,20" style=""></path><path d="M 153.9 51.0 L 220.0 51.0 L 220.0 132.9" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(35.9857,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(56.7156,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(77.4455,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(98.1753,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(118.905,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(139.635,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(160.365,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(181.095,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(201.825,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(222.555,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(243.284,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(264.014,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g></g><g transform="translate(150.0,42.0)"><text x="-45.12199999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Yule–Harding</text></g></g><g class="toyplot-coordinates-Cartesian" id="t815663754d784660adcc5ae04db70586"><clipPath id="t561e2b6275dc494fa0665385e3073173"><rect x="300.0" y="40.0" width="260.0" height="250.0"></rect></clipPath><g clip-path="url(#t561e2b6275dc494fa0665385e3073173)"><g class="toytree-mark-Toytree" id="t8a6d3832774d4c8f80d55879b1480bfd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 399.5 51.0 L 316.0 51.0 L 316.0 255.8" id="22,0" style=""></path><path d="M 352.3 210.3 L 336.7 210.3 L 336.7 255.8" id="13,1" style=""></path><path d="M 367.8 233.1 L 357.4 233.1 L 357.4 255.8" id="12,2" style=""></path><path d="M 367.8 233.1 L 378.2 233.1 L 378.2 255.8" id="12,3" style=""></path><path d="M 418.3 164.8 L 398.9 164.8 L 398.9 255.8" id="17,4" style=""></path><path d="M 437.8 187.5 L 419.6 187.5 L 419.6 255.8" id="16,5" style=""></path><path d="M 455.9 210.3 L 440.4 210.3 L 440.4 255.8" id="15,6" style=""></path><path d="M 471.5 233.1 L 461.1 233.1 L 461.1 255.8" id="14,7" style=""></path><path d="M 471.5 233.1 L 481.8 233.1 L 481.8 255.8" id="14,8" style=""></path><path d="M 460.4 142.0 L 502.6 142.0 L 502.6 255.8" id="18,9" style=""></path><path d="M 491.9 119.3 L 523.3 119.3 L 523.3 255.8" id="19,10" style=""></path><path d="M 483.0 73.7 L 544.0 73.7 L 544.0 255.8" id="21,11" style=""></path><path d="M 352.3 210.3 L 367.8 210.3 L 367.8 233.1" id="13,12" style=""></path><path d="M 422.1 96.5 L 352.3 96.5 L 352.3 210.3" id="20,13" style=""></path><path d="M 455.9 210.3 L 471.5 210.3 L 471.5 233.1" id="15,14" style=""></path><path d="M 437.8 187.5 L 455.9 187.5 L 455.9 210.3" id="16,15" style=""></path><path d="M 418.3 164.8 L 437.8 164.8 L 437.8 187.5" id="17,16" style=""></path><path d="M 460.4 142.0 L 418.3 142.0 L 418.3 164.8" id="18,17" style=""></path><path d="M 491.9 119.3 L 460.4 119.3 L 460.4 142.0" id="19,18" style=""></path><path d="M 422.1 96.5 L 491.9 96.5 L 491.9 119.3" id="20,19" style=""></path><path d="M 483.0 73.7 L 422.1 73.7 L 422.1 96.5" id="21,20" style=""></path><path d="M 399.5 51.0 L 483.0 51.0 L 483.0 73.7" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(315.986,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(336.716,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(357.445,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(378.175,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(398.905,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(419.635,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(440.365,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(461.095,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(481.825,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(502.555,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(523.284,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(544.014,255.817)rotate(90)"><text x="10.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g></g></g></g><g transform="translate(430.0,42.0)"><text x="-47.446000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Uniform / PDA</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Each panel is one draw, not a summary of its distribution. Across many draws, PDA gives more weight to highly imbalanced shapes than Yule–Harding. Choose the model to match the null hypothesis or benchmark you intend to study, and use repeated draws to assess its consequences. [Steel and McKenzie (2001)](#references) discuss properties of Yule-type tree distributions.

For drawing experiments, either model supplies relationships you can style with [annotations](annotate-intro.md). For trait evolution in elapsed time, use a time-tree generator rather than treating the placeholder edges as inferred or simulated ages.

## Validation

The topology checks compare simulated four-tip shape frequencies with their exact Yule–Harding and PDA probabilities. Structural tests also check tip counts, labels, and the requested heights of constructed trees. These checks establish that the generators produce their specified shapes and distributions; a single illustrated tree cannot establish those probabilities. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rtree).

## References

- Steel, M. and McKenzie, A. (2001). [Properties of phylogenetic trees generated by Yule-type speciation models](https://doi.org/10.1016/S0025-5564(00)00061-4). *Mathematical Biosciences*, 170, 91–112.
