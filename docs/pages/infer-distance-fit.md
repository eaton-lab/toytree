<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit branch lengths to distances

A topology specifies which tips share branches. Its branch lengths determine the distances along the paths between them. `fit_distance_tree` holds a supplied topology fixed and estimates lengths that minimize the sum of squared differences between those path distances and an observed matrix, counting each unordered tip pair once.

The default requires nonnegative fitted lengths. This is useful after distance-based inference or when comparing fixed candidate topologies. A small residual means that the tree represents the input distances well; it does not establish that the topology or sequence model is biologically correct.


```python
import toytree
import pandas as pd
```

## Recover known branch lengths

First use a controlled example in which we know the answer. The reference tree supplies exact tip-to-tip distances. We deliberately change its lengths without changing its topology, then ask the fitter to recover lengths that reproduce those distances. The drawing root has three children, so no pair of basal edges represents an unidentified root placement.


```python
# Generate exact distances from a small reference tree.
reference = toytree.tree("((a:1,b:2)AB:1,c:2,d:3);")

# Measure the exact tip-to-tip distances to fit below.
reference_distances = reference.distance.get_tip_distance_matrix(df=True)

# Change several lengths while retaining the reference topology.
altered = reference.set_node_data(
    "dist", {"a": 3, "b": 0.5, "AB": 2, "c": 1, "d": 1},
)

# Estimate lengths on that fixed topology.
recovered = toytree.infer.fit_distance_tree(altered, reference_distances)
```


```python
# Compare reference, altered, and recovered lengths.
toytree.mtree([reference, altered, recovered]).draw(
    shape=(1, 3), layout="r", width=680, height=300,
    tip_labels_style={"font-size": 14},
    label=["Reference lengths", "Altered lengths", "Refitted lengths"],
    scale_bar=True,
);
```


<div class="toyplot" id="t129dd41ad06b488db70fbdc3c5939a6a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="680.0px" height="300.0px" viewBox="0 0 680.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf0c1a9a569474fa0bc5dde34c9b62259"><g class="toyplot-coordinates-Cartesian" id="t3bb850e02560435394bf067ed1be8b16"><clipPath id="t779e09c3aa014f7684d6bcf0fe0eb66c"><rect x="30.0" y="65.06639780609774" width="186.66666666666666" height="180.0"></rect></clipPath><g clip-path="url(#t779e09c3aa014f7684d6bcf0fe0eb66c)"></g><g class="toyplot-coordinates-Axis" id="ta18369e2e7aa43dd8391aec57031f28e" transform="translate(30.0,245.06639780609774)"><line x1="0.9908835771186415" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="0.9908835771186415" y1="0" x2="0.9908835771186415" y2="-5.0" style=""></line><line x1="57.008853428475255" y1="0" x2="57.008853428475255" y2="-5.0" style=""></line><line x1="113.02682327983187" y1="0" x2="113.02682327983187" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(0.9908835771186415,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(57.008853428475255,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(113.02682327983187,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t46eed6223af347319b29ff333881842c"><clipPath id="t28820d76d13b4b90b5781ad79685b472"><rect x="20.0" y="40.0" width="206.66666666666666" height="200.0"></rect></clipPath><g clip-path="url(#t28820d76d13b4b90b5781ad79685b472)"><g class="toytree-mark-Toytree" id="tee13715ba348446eaccb8fe61b1acc75"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 87.0 194.4 L 87.0 221.7 L 143.0 221.7" id="4,0" style=""></path><path d="M 87.0 194.4 L 87.0 167.2 L 199.0 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 143.0 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 199.0 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 87.0 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(143.027,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(199.045,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(143.027,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(199.045,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(123.33333333333333,42.0)"><text x="-60.683" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Reference lengths</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb8ae15c01c7e40cbb5e108412986bf05"><clipPath id="t164d6390a8e34bb3800841c70c84fd70"><rect x="256.66666666666663" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#t164d6390a8e34bb3800841c70c84fd70)"></g><g class="toyplot-coordinates-Axis" id="t1757195261434570bc8038a29872c0e3" transform="translate(256.66666666666663,245.06639780609774)"><line x1="0.9908835771186817" y1="0" x2="169.04479313118858" y2="0" style=""></line><g><line x1="0.9908835771186817" y1="0" x2="0.9908835771186817" y2="-5.0" style=""></line><line x1="34.601665487932664" y1="0" x2="34.601665487932664" y2="-5.0" style=""></line><line x1="68.21244739874663" y1="0" x2="68.21244739874663" y2="-5.0" style=""></line><line x1="101.82322930956062" y1="0" x2="101.82322930956062" y2="-5.0" style=""></line><line x1="135.4340112203746" y1="0" x2="135.4340112203746" y2="-5.0" style=""></line><line x1="169.04479313118858" y1="0" x2="169.04479313118858" y2="-5.0" style=""></line></g><g><g transform="translate(0.9908835771186817,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(34.601665487932664,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(68.21244739874663,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(101.82322930956062,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(135.4340112203746,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(169.04479313118858,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t3d7322f74c194c89900c11ea067f3aa7"><clipPath id="t10727eabd44a42a48193f5b770eb8a0f"><rect x="246.66666666666663" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t10727eabd44a42a48193f5b770eb8a0f)"><g class="toytree-mark-Toytree" id="t26f4dd1c912d4671b938504d0ca6adba"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 324.9 194.4 L 324.9 221.7 L 425.7 221.7" id="4,0" style=""></path><path d="M 324.9 194.4 L 324.9 167.2 L 341.7 167.2" id="4,1" style=""></path><path d="M 257.7 121.9 L 257.7 112.8 L 291.3 112.8" id="5,2" style=""></path><path d="M 257.7 121.9 L 257.7 58.3 L 291.3 58.3" id="5,3" style=""></path><path d="M 257.7 121.9 L 257.7 194.4 L 324.9 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(425.711,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(341.685,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(291.268,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(291.268,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(350.0,42.0)"><text x="-50.953" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Altered lengths</text></g></g><g class="toyplot-coordinates-Cartesian" id="t203aa5b79a194d7598b7082be936a66b"><clipPath id="td9cba39fac6746bba9132b53f69fdc49"><rect x="483.3333333333333" y="65.06639780609774" width="186.66666666666669" height="180.0"></rect></clipPath><g clip-path="url(#td9cba39fac6746bba9132b53f69fdc49)"></g><g class="toyplot-coordinates-Axis" id="t4d76e2a3b00449bbb55e7b5566727a08" transform="translate(483.3333333333333,245.06639780609774)"><line x1="0.9908835771186485" y1="0" x2="169.0447931311885" y2="0" style=""></line><g><line x1="0.9908835771216836" y1="0" x2="0.9908835771216836" y2="-5.0" style=""></line><line x1="57.00885342847729" y1="0" x2="57.00885342847729" y2="-5.0" style=""></line><line x1="113.02682327983288" y1="0" x2="113.02682327983288" y2="-5.0" style=""></line><line x1="169.0447931311885" y1="0" x2="169.0447931311885" y2="-5.0" style=""></line></g><g><g transform="translate(0.9908835771216836,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(57.00885342847729,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(113.02682327983288,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(169.0447931311885,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2d42442e18c4438faaef1fab8cdcbef0"><clipPath id="t98d4c6ca392a4023affa63f573636a7b"><rect x="473.3333333333333" y="40.0" width="206.66666666666669" height="200.0"></rect></clipPath><g clip-path="url(#t98d4c6ca392a4023affa63f573636a7b)"><g class="toytree-mark-Toytree" id="t79eb8f2eb5db404bac6819b1bc5bb0ec"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 540.3 194.4 L 540.3 221.7 L 596.4 221.7" id="4,0" style=""></path><path d="M 540.3 194.4 L 540.3 167.2 L 652.4 167.2" id="4,1" style=""></path><path d="M 484.3 121.9 L 484.3 112.8 L 596.4 112.8" id="5,2" style=""></path><path d="M 484.3 121.9 L 484.3 58.3 L 652.4 58.3" id="5,3" style=""></path><path d="M 484.3 121.9 L 484.3 194.4 L 540.3 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(596.36,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(652.378,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(596.36,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(652.378,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(576.6666666666666,42.0)"><text x="-52.891999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Refitted lengths</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf0c1a9a569474fa0bc5dde34c9b62259";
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
        })(modules["toyplot.coordinates.Axis"],"ta18369e2e7aa43dd8391aec57031f28e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.31457536897959176, "min": -3.0176886734693875}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666666, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1757195261434570bc8038a29872c0e3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.5242922816326517, "min": -5.02948112244898}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4d76e2a3b00449bbb55e7b5566727a08",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3145753689795982, "min": -3.017688673469442}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 186.66666666666669, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The refitted tree recovers the reference lengths to numerical precision. This is expected because the supplied distances are exactly additive on the same topology, with identifiable edges. It demonstrates what fitting does, not how accurately it will recover evolution from noisy empirical data. The panels use independent scales; compare their scale bars as well as the branches.


```python
# Check path-distance recovery independently of the drawing.
altered_diagnostics = toytree.infer.distance_tree_diagnostics(
    altered, reference_distances,
)

# Measure the remaining error after refitting.
recovered_diagnostics = toytree.infer.distance_tree_diagnostics(
    recovered, reference_distances,
)
```


```python
# Display the largest absolute path-distance error.
print(f"Altered maximum error: {altered_diagnostics['max_abs_error']:.6f}")
print(f"Refitted maximum error: {recovered_diagnostics['max_abs_error']:.6f}")
```

    Altered maximum error: 3.000000
    Refitted maximum error: 0.000000


## From an alignment to fitted lengths

Use the shared simulation from [Distance trees](infer-distance-trees.md) and [Likelihood trees](infer-likelihood-trees.md). BIONJ supplies a topology and initial lengths; least squares then adjusts lengths jointly against the complete distance matrix.


```python
# Simulate homologous sites on a named reference tree.
reference = toytree.tree("((a:0.08,b:0.15):0.12,c:0.20,d:0.10);")

# Specify a fixed model for the generating process.
model = toytree.infer.NucleotideModel("JC69")

# Simulate aligned DNA directly into an Alignment object.
alignment = reference.pcm.simulate_sequence_alignment(
    nsites=2000, model=model, seed=21, return_type="alignment",
)
```


```python
# Estimate corrected distances and infer a starting tree.
distances = toytree.infer.sequence_distance_matrix(alignment, model="JC69")

# Infer relationships from the distance matrix.
inferred = toytree.infer.matrix_to_bionj(distances)

# Fit nonnegative lengths, retaining diagnostics and allocation details.
fit = toytree.infer.fit_distance_tree(inferred, distances, full=True)

# Retrieve the fitted copy for the comparison figure.
refitted = fit["tree"]
```


```python
# Compare the original and refitted trees with independent scales.
toytree.mtree([inferred, refitted]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14},
    label=["BIONJ", "Refitted lengths"], scale_bar=True,
);
```


<div class="toyplot" id="tb674ff973fd44763b9c766d97f7b0c7a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t52985f375a8b40dc9a71cf41ea30a9e4"><g class="toyplot-coordinates-Cartesian" id="tfeae59d1234d47cbb303578822daa62e"><clipPath id="t64de1439bdb64828a1bce12ae6d0d5b8"><rect x="30.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t64de1439bdb64828a1bce12ae6d0d5b8)"></g><g class="toyplot-coordinates-Axis" id="t9815f05b1df9449e9ac594361538b219" transform="translate(30.0,245.06639780609774)"><line x1="0.9947765400113091" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="3.389306971886987" y1="0" x2="3.389306971886987" y2="-5.0" style=""></line><line x1="49.173224379997244" y1="0" x2="49.173224379997244" y2="-5.0" style=""></line><line x1="94.95714178810752" y1="0" x2="94.95714178810752" y2="-5.0" style=""></line><line x1="140.7410591962178" y1="0" x2="140.7410591962178" y2="-5.0" style=""></line><line x1="186.52497660432803" y1="0" x2="186.52497660432803" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(3.389306971886987,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(49.173224379997244,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(94.95714178810752,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(140.7410591962178,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.52497660432803,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t38af1128f6f445df8a3746e3ced3aa85"><clipPath id="t3270587b57314abdb03896450338542e"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t3270587b57314abdb03896450338542e)"><g class="toytree-mark-Toytree" id="tf8e98169fd3940ef93409e361ad0cf2d"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 143.7 194.4 L 143.7 221.7 L 262.3 221.7" id="4,0" style=""></path><path d="M 143.7 194.4 L 143.7 167.2 L 230.6 167.2" id="4,1" style=""></path><path d="M 31.0 121.9 L 31.0 112.8 L 195.9 112.8" id="5,2" style=""></path><path d="M 31.0 121.9 L 31.0 58.3 L 115.0 58.3" id="5,3" style=""></path><path d="M 31.0 121.9 L 31.0 194.4 L 143.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(230.581,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(195.92,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(114.955,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-21.392" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">BIONJ</text></g></g><g class="toyplot-coordinates-Cartesian" id="t7b0cbe3c6a5a48549267533e174c5ca1"><clipPath id="t7c4d748d9baf472aa92f66395512705b"><rect x="320.0" y="65.06639780609774" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t7c4d748d9baf472aa92f66395512705b)"></g><g class="toyplot-coordinates-Axis" id="t30218f5bf77d462990b6e312bddf2526" transform="translate(320.0,245.06639780609774)"><line x1="0.9947765400113089" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="3.3893069718870374" y1="0" x2="3.3893069718870374" y2="-5.0" style=""></line><line x1="49.173224379997286" y1="0" x2="49.173224379997286" y2="-5.0" style=""></line><line x1="94.95714178810755" y1="0" x2="94.95714178810755" y2="-5.0" style=""></line><line x1="140.74105919621783" y1="0" x2="140.74105919621783" y2="-5.0" style=""></line><line x1="186.52497660432806" y1="0" x2="186.52497660432806" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(3.3893069718870374,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.25</text></g><g transform="translate(49.173224379997286,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(94.95714178810755,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.15</text></g><g transform="translate(140.74105919621783,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.1</text></g><g transform="translate(186.52497660432806,6.0)"><text x="-9.729999999999999" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.05</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t5378169db73b4f9e8d491329d4ca68cc"><clipPath id="tdc416bb741964d2490931b42685ab8cc"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tdc416bb741964d2490931b42685ab8cc)"><g class="toytree-mark-Toytree" id="t9f02da51aa9945bebe8d9c8a12aaea81"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 433.7 194.4 L 433.7 221.7 L 552.3 221.7" id="4,0" style=""></path><path d="M 433.7 194.4 L 433.7 167.2 L 520.6 167.2" id="4,1" style=""></path><path d="M 321.0 121.9 L 321.0 112.8 L 485.7 112.8" id="5,2" style=""></path><path d="M 321.0 121.9 L 321.0 58.3 L 405.1 58.3" id="5,3" style=""></path><path d="M 321.0 121.9 L 321.0 194.4 L 433.7 194.4" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(520.581,167.222)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(485.745,112.778)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(405.13,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-52.891999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Refitted lengths</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t52985f375a8b40dc9a71cf41ea30a9e4";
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
        })(modules["toyplot.coordinates.Axis"],"t9815f05b1df9449e9ac594361538b219",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0193202187461004, "min": -0.25370141652763706}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t30218f5bf77d462990b6e312bddf2526",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.019320218746100404, "min": -0.2537014165276371}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The topology and tip names are unchanged. The adjustments in this example are modest, so inspect numerical residuals as well as the drawing. The input tree is retained; without `full=True`, the function returns only the fitted copy.


```python
# Measure the initial fit using the same diagnostic definition.
before = toytree.infer.distance_tree_diagnostics(inferred, distances)
```


```python
# Compare residual errors, in substitutions per site.
print(f"BIONJ RMSE: {before['rmse']:.6f}")
print(f"Refitted RMSE: {fit['diagnostics']['rmse']:.6f}")
print("Converged:", fit["solver"]["success"])
```

    BIONJ RMSE: 0.001021
    Refitted RMSE: 0.001009
    Converged: True


## Nonnegative and signed estimates

Ordinary least squares can assign negative lengths when distances cannot be represented exactly on the supplied topology. `nonnegative=False` permits these values and issues a warning. The default fits nonnegative lengths jointly; it does not merely replace negative estimates with zero.

The three-tip example below has distances 1, 1, and 4, which violate the triangle inequality. An unconstrained fit reproduces them with lengths −1, 2, and 2. A nonnegative fit cannot reproduce them exactly, so its residual is larger. This tradeoff can also occur when refitting a signed NJ/BIONJ result.


```python
# Specify a deliberately inconsistent distance matrix.
observed = pd.DataFrame(
    [[0, 1, 1], [1, 0, 4], [1, 4, 0]],
    index=["a", "b", "c"], columns=["a", "b", "c"],
)

# Supply a fixed topology for both fits.
starting = toytree.tree("(a:1,b:1,c:1);")

# Compare unconstrained and nonnegative fits to the same topology.
signed = toytree.infer.fit_distance_tree(
    starting, observed, nonnegative=False, full=True,
)

# Enforce nonnegative lengths in a separate fit.
constrained = toytree.infer.fit_distance_tree(starting, observed, full=True)
```

    /tmp/ipykernel_1378823/3560983816.py:11: UserWarning: Least-squares result contains negative edge lengths; estimates are not clipped.
      signed = toytree.infer.fit_distance_tree(



```python
# Display rounded lengths and residuals separately from fitting.
print("Signed lengths:", [round(node.dist, 4) for node in signed["tree"][:3]])
print("Nonnegative lengths:", [round(node.dist, 4) for node in constrained["tree"][:3]])
print(f"Signed RMSE: {signed['diagnostics']['rmse']:.4f}")
print(f"Nonnegative RMSE: {constrained['diagnostics']['rmse']:.4f}")
```

    Signed lengths: [-1.0, 2.0, 2.0]
    Nonnegative lengths: [0.0, 1.6667, 1.6667]
    Signed RMSE: 0.0000
    Nonnegative RMSE: 0.6667


The constrained fit assigns approximately 0, 1.6667, and 1.6667 to the three edges. Both remaining edges adjust; simply clipping −1 to zero would leave lengths 0, 2, and 2 and produce a worse least-squares fit. A tiny positive value at the boundary is displayed as zero here after rounding. The warning above is expected for the deliberately signed fit.

## Roots, stems, and indistinguishable edges

Tip-to-tip distances cannot determine a root position. At a binary drawing root, its two descendant edges have the same observable split: only their sum is identifiable. Unary chains can create the same issue. The fitter estimates each identifiable sum, then allocates it in proportion to existing nonnegative lengths. If all those lengths are zero or any are negative, it divides the total equally.

The root stem and any edge traversed by no tip-to-tip path are preserved and marked unfitted. No nodes are removed, including when a fitted length is zero. Very small positive values can represent a numerical boundary solution. The `edges` table records the fitted groups, allocation fractions, and original and fitted lengths.


```python
# Give the two basal edges different proportions and retain a root stem.
rooted = toytree.tree("((a:1,b:1)AB:1,(c:1,d:1)CD:3)R;")
# Set a positive stem explicitly; it lies outside tip-to-tip paths.
rooted = rooted.set_node_data("dist", {"R": 2})

rooted_distances = rooted.distance.get_tip_distance_matrix(df=True)

# Double the observed distances and fit the existing rooted representation.
basal_fit = toytree.infer.fit_distance_tree(rooted, rooted_distances * 2, full=True)
```


```python
# Label the internal nodes because their basal edges are the subject here.
toytree.mtree([rooted, basal_fit["tree"]]).draw(
    shape=(1, 2), layout="r", ts="r", width=580, height=300,
    tip_labels_style={"font-size": 14},
    label=["Original allocation", "Refitted allocation"], scale_bar=True,
);
```


<div class="toyplot" id="t4b835b4521d2482bb599f5d7c32e7ac7" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t359e93b253a14e118bfb63f8dd263e78"><g class="toyplot-coordinates-Cartesian" id="t74bf5952984d421ab40f56fde53383eb"><clipPath id="t0583208e45c6468ba88feff3d43d333f"><rect x="30.0" y="65.09478731931125" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t0583208e45c6468ba88feff3d43d333f)"></g><g class="toyplot-coordinates-Axis" id="tcb5db4033abe4ea8a0cd2c9eeb0a3a78" transform="translate(30.0,245.09478731931125)"><line x1="0.9947765400113537" y1="0" x2="232.30889401243837" y2="0" style=""></line><g><line x1="0.9947765400113537" y1="0" x2="0.9947765400113537" y2="-5.0" style=""></line><line x1="78.09948236415369" y1="0" x2="78.09948236415369" y2="-5.0" style=""></line><line x1="155.20418818829603" y1="0" x2="155.20418818829603" y2="-5.0" style=""></line><line x1="232.30889401243837" y1="0" x2="232.30889401243837" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113537,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g transform="translate(78.09948236415369,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(155.20418818829603,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(232.30889401243837,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t7d1ee89d983f4d9eb4e43c84fb34ac80"><clipPath id="t20385a04c5b74ceda030ae81497e7753"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t20385a04c5b74ceda030ae81497e7753)"><g class="toytree-mark-Toytree" id="t745f5da30f13411daee236be0fea0e4e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 193.7 L 146.7 220.6 L 185.2 220.6" id="4,0" style=""></path><path d="M 146.7 193.7 L 146.7 166.9 L 185.2 166.9" id="4,1" style=""></path><path d="M 223.8 86.3 L 223.8 113.1 L 262.3 113.1" id="5,2" style=""></path><path d="M 223.8 86.3 L 223.8 59.4 L 262.3 59.4" id="5,3" style=""></path><path d="M 108.1 140.0 L 108.1 193.7 L 146.7 193.7" id="6,4" style=""></path><path d="M 108.1 140.0 L 108.1 86.3 L 223.8 86.3" id="6,5" style=""></path><path d="M 30.994777 140.000000 L 108.099482 140.000000" id="stem,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-4" transform="translate(146.652,193.73)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-5" transform="translate(223.757,86.2701)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(108.099,140)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(146.652,193.73)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(223.757,86.2701)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(108.099,140)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(185.204,220.595)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(185.204,166.865)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,113.135)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,59.4052)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-61.074999999999996" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Original allocation</text></g></g><g class="toyplot-coordinates-Cartesian" id="tbd57e9bfd0124972a7f5adde06666058"><clipPath id="t98084f59bd524da1b92d67890033ab61"><rect x="320.0" y="65.09478731931125" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t98084f59bd524da1b92d67890033ab61)"></g><g class="toyplot-coordinates-Axis" id="t758357dcce0343b3b21a0846d5ef8f20" transform="translate(320.0,245.09478731931125)"><line x1="0.9947765400113776" y1="0" x2="232.30889401243834" y2="0" style=""></line><g><line x1="0.9947765400121172" y1="0" x2="0.9947765400121172" y2="-5.0" style=""></line><line x1="116.65183527622521" y1="0" x2="116.65183527622521" y2="-5.0" style=""></line><line x1="232.30889401243834" y1="0" x2="232.30889401243834" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400121172,6.0)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">10</text></g><g transform="translate(116.65183527622521,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(232.30889401243834,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td1bc739e51aa44b8b38d23697a6b0071"><clipPath id="tcce48372a45a42e6a32d6f41415ef3c1"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#tcce48372a45a42e6a32d6f41415ef3c1)"><g class="toytree-mark-Toytree" id="t545cd2b731a84d33a7866f9935de2b60"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 413.5 193.7 L 413.5 220.6 L 459.8 220.6" id="4,0" style=""></path><path d="M 413.5 193.7 L 413.5 166.9 L 459.8 166.9" id="4,1" style=""></path><path d="M 506.0 86.3 L 506.0 113.1 L 552.3 113.1" id="5,2" style=""></path><path d="M 506.0 86.3 L 506.0 59.4 L 552.3 59.4" id="5,3" style=""></path><path d="M 367.3 140.0 L 367.3 193.7 L 413.5 193.7" id="6,4" style=""></path><path d="M 367.3 140.0 L 367.3 86.3 L 506.0 86.3" id="6,5" style=""></path><path d="M 320.994777 140.000000 L 367.257600 140.000000" id="stem,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(82.7%,82.7%,82.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-4" transform="translate(413.52,193.73)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-5" transform="translate(506.046,86.2701)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g><g id="Node-6" transform="translate(367.258,140)"><rect x="-16.0" y="-8.0" width="32.0" height="16.0"></rect></g></g><g class="toytree-NodeLabels" style="font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-NodeLabel" transform="translate(413.52,193.73)"><text x="-6.003" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">AB</text></g><g class="toytree-NodeLabel" transform="translate(506.046,86.2701)"><text x="-6.498" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">CD</text></g><g class="toytree-NodeLabel" transform="translate(367.258,140)"><text x="-3.249" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">R</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(459.783,220.595)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(459.783,166.865)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,113.135)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,59.4052)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-60.67600000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Refitted allocation</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t359e93b253a14e118bfb63f8dd263e78";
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
        })(modules["toyplot.coordinates.Axis"],"tcb5db4033abe4ea8a0cd2c9eeb0a3a78",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.4588852469759985, "min": -6.025803264}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t758357dcce0343b3b21a0846d5ef8f20",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.7648087449600023, "min": -10.043005440000034}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The edges from `R` to `AB` and `CD` originally sum to 4. The fitted total is 8, allocated as 2 and 6 to preserve the original 1:3 ratio. Tip distances would be identical for other allocations of that same total; the ratio comes from the input tree, not from the fit. The root stem stays at 2 because it lies outside every tip-to-tip path.


```python
# Select the two basal edges and the root stem for inspection.
basal_indices = [node.idx for node in rooted.treenode.children]
selected_indices = basal_indices + [rooted.treenode.idx]

# Select these rows from the returned allocation table.
basal_edges = basal_fit["edges"].loc[
    selected_indices,
    ["fitted", "original_length", "fitted_length", "allocation"],
].copy()
basal_edges.index = [rooted[idx].name for idx in selected_indices]
```


```python
# Display the identifiable allocation and the unchanged stem.
basal_edges.round(4)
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
      <th>original_length</th>
      <th>fitted_length</th>
      <th>allocation</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AB</th>
      <td>True</td>
      <td>1.0</td>
      <td>2.0</td>
      <td>0.25</td>
    </tr>
    <tr>
      <th>CD</th>
      <td>True</td>
      <td>3.0</td>
      <td>6.0</td>
      <td>0.75</td>
    </tr>
    <tr>
      <th>R</th>
      <td>False</td>
      <td>2.0</td>
      <td>2.0</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



## Inputs and interpretation

Follow the [shared matrix requirements](infer-neighbor-joining.md#distance-matrices), with at least two taxa and an exact match to the tree tips. All starting lengths, including preserved stems, must be finite.

Every pair has equal weight; comparable-site counts and uncertainties are not used as weights. The routine checks convergence and least-squares optimality and raises on failure. Read [distance diagnostics](infer-distance-fit.md#distance-diagnostics) for residual definitions. Fitting lengths does not validate or search the topology.

<a id="distance-diagnostics"></a>
## Read distance diagnostics

`distance_tree_diagnostics(tree, data)` compares each unordered tip pair once. Its residual matrix is **fitted path length minus observed distance**. RMSE, mean absolute error, and maximum absolute error summarize discrepancies in the input distance units. Negative-edge counts and the minimum edge length help identify downstream compatibility problems. Root stems are excluded from paths between tips.

These are descriptive measures, not confidence estimates or an automatic method selector. A small residual does not establish that the topology, alignment, or evolutionary model is correct. NJ/BIONJ can estimate negative edges; `fit_distance_tree` optimizes all observable edge lengths jointly rather than clipping them.

## Validation

We developed tests that recover exact additive distances, verify signed path sums and unchanged topology, and compare small constrained fits with an independent enumeration of zero-edge constraints. Benchmarks cover 30–200 tips. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/master/validation/sequence_distance_fit/README.md) for numerical checks and measured costs.

## References

[SciPy's bounded least-squares documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.lsq_linear.html) describes the numerical solver. This tutorial fits lengths conditional on a topology; it does not perform minimum-evolution topology search.
