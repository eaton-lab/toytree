<div class="nb-md-page-hook" aria-hidden="true"></div>

# Add a mark scale bar

`annotate.add_axes_scale_bar_to_mark` adds a ruler for values encoded by a supported annotation. For tip bars, the ruler reports the original quantitative values even though bar lengths are fitted into a specified pixel depth.

Use a [tree scale bar](anno-add-axes-scale-bar-to-tree.md) for branch lengths. Keeping those two scales separate lets readers distinguish trait values from evolutionary distance.


```python
import toytree

```


```python
# Illustrative measurements in tip-index order.
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=6, seed=123, crown_age=1.0,
)
values = [2, 5, 3, 8, 4, 6]

```

## Example

Keep the mark returned by `add_tip_bars` and pass it to the scale method. The scale uses the bars' data values, not their pixel lengths. For details on bar placement and normalization, see [tip bars](anno-add-tip-bars.md).


```python
c, a, m = tree.draw(width=700, height=400)
bars = tree.annotate.add_tip_bars(
    a, data=values, depth=120, color="darkcyan",
)
tree.annotate.add_axes_scale_bar_to_mark(
    a, bars, label="Illustrative measurement", padding=15,
);
```


<div class="toyplot" id="t7e6fd52920b44fae9de4d8b84c9f5a5c" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="400.0px" viewBox="0 0 700.0 400.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t55ea00d966a34158986f1f148c0d0e31"><g class="toyplot-coordinates-Cartesian" id="t4583d78b9a654baf8e29e87a0067d465"><clipPath id="td06a5a46c4e84609b1f3bdce4312b836"><rect x="530.1396561567462" y="65.00000000000001" width="120.0" height="299.99999999999994"></rect></clipPath><g clip-path="url(#td06a5a46c4e84609b1f3bdce4312b836)"></g><g class="toyplot-coordinates-Axis" id="t1f8d8817d43542c9b8a5dca890043298" transform="translate(530.1396561567462,364.99999999999994)"><line x1="0" y1="0" x2="120.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="37.5" y1="0" x2="37.5" y2="-5.0" style=""></line><line x1="75.0" y1="0" x2="75.0" y2="-5.0" style=""></line><line x1="112.5" y1="0" x2="112.5" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(37.5,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(75.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(112.5,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g></g><g transform="translate(60.0,22)"><text x="-70.692" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Illustrative measurement</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t60c37433ebf54eb79a2ec80b4f687463"><clipPath id="ta35ea0b9953a42f1bcce323a27108dff"><rect x="35.0" y="35.0" width="630.0" height="330.0"></rect></clipPath><g clip-path="url(#ta35ea0b9953a42f1bcce323a27108dff)"><g class="toytree-Annotation-TipBars" id="t923b510200984670b4459d6ed844eb4c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 530.13966 308.62069 L 560.13966 308.62069 L 560.13966 350 L 530.13966 350 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 2</title></path><path id="TipBar-1" d="M 530.13966 256.89655 L 605.13966 256.89655 L 605.13966 298.27586 L 530.13966 298.27586 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 5</title></path><path id="TipBar-2" d="M 530.13966 205.17241 L 575.13966 205.17241 L 575.13966 246.55172 L 530.13966 246.55172 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 3</title></path><path id="TipBar-3" d="M 530.13966 153.44828 L 650.13966 153.44828 L 650.13966 194.82759 L 530.13966 194.82759 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 8</title></path><path id="TipBar-4" d="M 530.13966 101.72414 L 590.13966 101.72414 L 590.13966 143.10345 L 530.13966 143.10345 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 4</title></path><path id="TipBar-5" d="M 530.13966 50 L 620.13966 50 L 620.13966 91.37931 L 530.13966 91.37931 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 6</title></path></g><g class="toytree-mark-Toytree" id="t35f6c4911da844f7bf25bcd08390a0b8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 439.5 303.4 L 439.5 329.3 L 494.5 329.3" id="6,0" style=""></path><path d="M 439.5 303.4 L 439.5 277.6 L 494.5 277.6" id="6,1" style=""></path><path d="M 244.2 264.7 L 244.2 225.9 L 494.5 225.9" id="7,2" style=""></path><path d="M 479.1 148.3 L 479.1 174.1 L 494.5 174.1" id="8,3" style=""></path><path d="M 479.1 148.3 L 479.1 122.4 L 494.5 122.4" id="8,4" style=""></path><path d="M 427.9 109.5 L 427.9 70.7 L 494.5 70.7" id="9,5" style=""></path><path d="M 244.2 264.7 L 244.2 303.4 L 439.5 303.4" id="7,6" style=""></path><path d="M 51.0 187.1 L 51.0 264.7 L 244.2 264.7" id="10,7" style=""></path><path d="M 427.9 109.5 L 427.9 148.3 L 479.1 148.3" id="9,8" style=""></path><path d="M 51.0 187.1 L 51.0 109.5 L 427.9 109.5" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(494.472,329.31)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(494.472,277.586)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(494.472,225.862)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(494.472,174.138)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(494.472,122.414)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(494.472,70.6897)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t55ea00d966a34158986f1f148c0d0e31";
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
        })(modules["toyplot.coordinates.Axis"],"t1f8d8817d43542c9b8a5dca890043298",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 120.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Show both kinds of scale

Tree and annotation rulers align automatically. Horizontal rulers share a baseline, and vertical rulers share a column. Their common position is far enough from the content to preserve each ruler's requested `padding`.

Each ruler keeps its own units and numeric domain. Here the tree ruler shows branch lengths while the bar ruler shows measurements. `expand_margin=20` reserves room for the labels. You can add these rulers in either order.


```python
c, a, m = tree.draw(width=700, height=440, scale_bar=False)
bars = tree.annotate.add_tip_bars(
    a, data=values, depth=120, color="darkcyan",
)
tree.annotate.add_axes_scale_bar_to_tree(
    a, label="Branch-length units", expand_margin=20,
)
tree.annotate.add_axes_scale_bar_to_mark(a, bars, label="Measurement");
```


<div class="toyplot" id="taaa8bf8573d3492f8a3d75cc67386178" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="440.0px" viewBox="0 0 700.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t18ece195a5704151b4e4f71104207490"><g class="toyplot-coordinates-Cartesian" id="t5cb815394ef74b8b98c02c8561acaabb"><clipPath id="tfee15dd2a974430bbb7bf88c858ac550"><rect x="70.0" y="85.00000000000006" width="560.0" height="300.0"></rect></clipPath><g clip-path="url(#tfee15dd2a974430bbb7bf88c858ac550)"></g><g class="toyplot-coordinates-Axis" id="te644589e9b4a48b28ce69ac17da8e475" transform="translate(70.0,385.00000000000006)"><line x1="0.9987650644528144" y1="0" x2="404.5242399467759" y2="0" style=""></line><g><line x1="0.9987650644528144" y1="0" x2="0.9987650644528144" y2="-5.0" style=""></line><line x1="81.7038600409174" y1="0" x2="81.7038600409174" y2="-5.0" style=""></line><line x1="162.40895501738206" y1="0" x2="162.40895501738206" y2="-5.0" style=""></line><line x1="243.1140499938467" y1="0" x2="243.1140499938467" y2="-5.0" style=""></line><line x1="323.8191449703113" y1="0" x2="323.8191449703113" y2="-5.0" style=""></line><line x1="404.5242399467759" y1="0" x2="404.5242399467759" y2="-5.0" style=""></line></g><g><g transform="translate(0.9987650644528144,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(81.7038600409174,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(162.40895501738206,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g><g transform="translate(243.1140499938467,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(323.8191449703113,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(404.5242399467759,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g><g transform="translate(202.76150250561435,22)"><text x="-56.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch-length units</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="tc75804bcab08446b86f3cc7264db61a1"><clipPath id="t68dfedc57bb1493caf9cb7dcf7991ff9"><rect x="510.1922399467759" y="85.00000000000001" width="120.0" height="300.00000000000006"></rect></clipPath><g clip-path="url(#t68dfedc57bb1493caf9cb7dcf7991ff9)"></g><g class="toyplot-coordinates-Axis" id="t9495582ed097419080d5d775957083d8" transform="translate(510.1922399467759,385.00000000000006)"><line x1="0" y1="0" x2="120.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="37.5" y1="0" x2="37.5" y2="-5.0" style=""></line><line x1="75.0" y1="0" x2="75.0" y2="-5.0" style=""></line><line x1="112.5" y1="0" x2="112.5" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(37.5,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(75.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(112.5,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g></g><g transform="translate(60.0,22)"><text x="-38.675999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Measurement</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="taabee2bfa20a48f9a3241f0c65764098"><clipPath id="td7875bbdd8444862b9c735be7ac2f802"><rect x="55.0" y="55.0" width="590.0" height="330.0"></rect></clipPath><g clip-path="url(#td7875bbdd8444862b9c735be7ac2f802)"><g class="toytree-Annotation-TipBars" id="t69fee5efc1fb494385c59412b3b7528c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 510.19224 328.62069 L 540.19224 328.62069 L 540.19224 370 L 510.19224 370 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 2</title></path><path id="TipBar-1" d="M 510.19224 276.89655 L 585.19224 276.89655 L 585.19224 318.27586 L 510.19224 318.27586 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 5</title></path><path id="TipBar-2" d="M 510.19224 225.17241 L 555.19224 225.17241 L 555.19224 266.55172 L 510.19224 266.55172 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 3</title></path><path id="TipBar-3" d="M 510.19224 173.44828 L 630.19224 173.44828 L 630.19224 214.82759 L 510.19224 214.82759 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 8</title></path><path id="TipBar-4" d="M 510.19224 121.72414 L 570.19224 121.72414 L 570.19224 163.10345 L 510.19224 163.10345 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 4</title></path><path id="TipBar-5" d="M 510.19224 70 L 600.19224 70 L 600.19224 111.37931 L 510.19224 111.37931 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 6</title></path></g><g class="toytree-mark-Toytree" id="t91a0f1e8edb8426ca80e00c4fd346d1a"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 424.5 323.4 L 424.5 349.3 L 474.5 349.3" id="6,0" style=""></path><path d="M 424.5 323.4 L 424.5 297.6 L 474.5 297.6" id="6,1" style=""></path><path d="M 246.8 284.7 L 246.8 245.9 L 474.5 245.9" id="7,2" style=""></path><path d="M 460.6 168.3 L 460.6 194.1 L 474.5 194.1" id="8,3" style=""></path><path d="M 460.6 168.3 L 460.6 142.4 L 474.5 142.4" id="8,4" style=""></path><path d="M 414.0 129.5 L 414.0 90.7 L 474.5 90.7" id="9,5" style=""></path><path d="M 246.8 284.7 L 246.8 323.4 L 424.5 323.4" id="7,6" style=""></path><path d="M 71.0 207.1 L 71.0 284.7 L 246.8 284.7" id="10,7" style=""></path><path d="M 414.0 129.5 L 414.0 168.3 L 460.6 168.3" id="9,8" style=""></path><path d="M 71.0 207.1 L 71.0 129.5 L 414.0 129.5" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(474.524,349.31)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(474.524,297.586)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(474.524,245.862)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(474.524,194.138)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(474.524,142.414)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(474.524,90.6897)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t18ece195a5704151b4e4f71104207490";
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
        })(modules["toyplot.coordinates.Axis"],"te644589e9b4a48b28ce69ac17da8e475",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3852935433594726, "min": -1.0024750979222417}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 560.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t9495582ed097419080d5d775957083d8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 120.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Position rulers independently

Set `align=False` when you want a ruler to use its own local gap instead of joining the shared baseline. The example turns alignment off for both rulers and sets different pixel gaps with `padding`.

This provides manual control without editing axes coordinates. Opting out one ruler does not prevent the remaining rulers from aligning with each other. Calling the scale method again with `align=True` returns it to the group.


```python
c, a, m = tree.draw(width=700, height=440, scale_bar=False)
bars = tree.annotate.add_tip_bars(
    a, data=values, depth=120, color="darkcyan",
)

# Choose a separate gap for each ruler.
tree.annotate.add_axes_scale_bar_to_tree(
    a, label="Branch-length units", padding=10,
    align=False, expand_margin=20,
)
tree.annotate.add_axes_scale_bar_to_mark(
    a, bars, label="Measurement", padding=30, align=False,
);
```


<div class="toyplot" id="t1b7ce41016604996b2b8a5aa62ec095a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="440.0px" viewBox="0 0 700.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc44b03c894a14998a2bb5b625e7e19d6"><g class="toyplot-coordinates-Cartesian" id="t08dccf6ff61b4315b405c4e07c24b313"><clipPath id="t05bbcafebf0e405f819cd9c421f80c54"><rect x="70.0" y="66.51034482758621" width="560.0" height="300.0"></rect></clipPath><g clip-path="url(#t05bbcafebf0e405f819cd9c421f80c54)"></g><g class="toyplot-coordinates-Axis" id="td9f7413f16af4d6287312746c06bcedc" transform="translate(70.0,366.5103448275862)"><line x1="0.9987650644528144" y1="0" x2="404.5242399467759" y2="0" style=""></line><g><line x1="0.9987650644528144" y1="0" x2="0.9987650644528144" y2="-5.0" style=""></line><line x1="81.7038600409174" y1="0" x2="81.7038600409174" y2="-5.0" style=""></line><line x1="162.40895501738206" y1="0" x2="162.40895501738206" y2="-5.0" style=""></line><line x1="243.1140499938467" y1="0" x2="243.1140499938467" y2="-5.0" style=""></line><line x1="323.8191449703113" y1="0" x2="323.8191449703113" y2="-5.0" style=""></line><line x1="404.5242399467759" y1="0" x2="404.5242399467759" y2="-5.0" style=""></line></g><g><g transform="translate(0.9987650644528144,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(81.7038600409174,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.8</text></g><g transform="translate(162.40895501738206,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g><g transform="translate(243.1140499938467,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.4</text></g><g transform="translate(323.8191449703113,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(404.5242399467759,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g><g transform="translate(202.76150250561435,22)"><text x="-56.669999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch-length units</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t199dd97241844e4c871f293fbcef43a3"><clipPath id="t14b3050f7baa449ca8b0a4fdfc589751"><rect x="510.1922399467759" y="100.00000000000001" width="120.0" height="300.00000000000006"></rect></clipPath><g clip-path="url(#t14b3050f7baa449ca8b0a4fdfc589751)"></g><g class="toyplot-coordinates-Axis" id="t7604cf5710974191b54ecdd756a28887" transform="translate(510.1922399467759,400.00000000000006)"><line x1="0" y1="0" x2="120.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="-5.0" style=""></line><line x1="37.5" y1="0" x2="37.5" y2="-5.0" style=""></line><line x1="75.0" y1="0" x2="75.0" y2="-5.0" style=""></line><line x1="112.5" y1="0" x2="112.5" y2="-5.0" style=""></line></g><g><g transform="translate(0.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(37.5,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(75.0,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(112.5,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">7.5</text></g></g><g transform="translate(60.0,22)"><text x="-38.675999999999995" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Measurement</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1270e6ef8a2e4b17b5307a8caa6303c7"><clipPath id="t1114f352ba1140838d4ab91236c00141"><rect x="55.0" y="55.0" width="590.0" height="330.0"></rect></clipPath><g clip-path="url(#t1114f352ba1140838d4ab91236c00141)"><g class="toytree-Annotation-TipBars" id="taa108d921a87473fbcb6abef096ed7f4" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 510.19224 328.62069 L 540.19224 328.62069 L 540.19224 370 L 510.19224 370 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 2</title></path><path id="TipBar-1" d="M 510.19224 276.89655 L 585.19224 276.89655 L 585.19224 318.27586 L 510.19224 318.27586 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 5</title></path><path id="TipBar-2" d="M 510.19224 225.17241 L 555.19224 225.17241 L 555.19224 266.55172 L 510.19224 266.55172 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 3</title></path><path id="TipBar-3" d="M 510.19224 173.44828 L 630.19224 173.44828 L 630.19224 214.82759 L 510.19224 214.82759 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 8</title></path><path id="TipBar-4" d="M 510.19224 121.72414 L 570.19224 121.72414 L 570.19224 163.10345 L 510.19224 163.10345 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 4</title></path><path id="TipBar-5" d="M 510.19224 70 L 600.19224 70 L 600.19224 111.37931 L 510.19224 111.37931 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 6</title></path></g><g class="toytree-mark-Toytree" id="tc29a3917f85a4e8d8a6b67ca9681be9b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 424.5 323.4 L 424.5 349.3 L 474.5 349.3" id="6,0" style=""></path><path d="M 424.5 323.4 L 424.5 297.6 L 474.5 297.6" id="6,1" style=""></path><path d="M 246.8 284.7 L 246.8 245.9 L 474.5 245.9" id="7,2" style=""></path><path d="M 460.6 168.3 L 460.6 194.1 L 474.5 194.1" id="8,3" style=""></path><path d="M 460.6 168.3 L 460.6 142.4 L 474.5 142.4" id="8,4" style=""></path><path d="M 414.0 129.5 L 414.0 90.7 L 474.5 90.7" id="9,5" style=""></path><path d="M 246.8 284.7 L 246.8 323.4 L 424.5 323.4" id="7,6" style=""></path><path d="M 71.0 207.1 L 71.0 284.7 L 246.8 284.7" id="10,7" style=""></path><path d="M 414.0 129.5 L 414.0 168.3 L 460.6 168.3" id="9,8" style=""></path><path d="M 71.0 207.1 L 71.0 129.5 L 414.0 129.5" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(474.524,349.31)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(474.524,297.586)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(474.524,245.862)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(474.524,194.138)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(474.524,142.414)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(474.524,90.6897)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc44b03c894a14998a2bb5b625e7e19d6";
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
        })(modules["toyplot.coordinates.Axis"],"td9f7413f16af4d6287312746c06bcedc",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3852935433594726, "min": -1.0024750979222417}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 560.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t7604cf5710974191b54ecdd756a28887",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 120.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Tick labels and orientation

Ticks are specified in the mark's original value units. `scale`, `formatter`, and styling controls follow the [tree-scale options](anno-add-axes-scale-bar-to-tree.md#display-units-and-tick-positions), but mark rulers preserve the sign of quantitative values.

Linear tip-bar layouts (`r`, `l`, `u`, and `d`) are supported. Circular tip bars, tip paths, and arbitrary marker sizes do not currently provide this kind of ruler.


```python
c, a, m = tree.draw(layout="d", width=650, height=500)
bars = tree.annotate.add_tip_bars(
    a, data=values, depth=90, color="darkcyan",
)
tree.annotate.add_axes_scale_bar_to_mark(
    a, bars, tick_locations=[0, 4, 8], label="Measurement",
);
```


<div class="toyplot" id="t713f18aff15f459ca2293c0715f654a1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="500.0px" viewBox="0 0 650.0 500.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb70eead1db1c4adcb06a25e2128d25ee"><g class="toyplot-coordinates-Cartesian" id="t8e63f7c40cc04057b0e538029dc6983c"><clipPath id="t4d744e8453c94607b204ab634a4e0e50"><rect x="35.0" y="360.2737335147479" width="550.0" height="90.0"></rect></clipPath><g clip-path="url(#t4d744e8453c94607b204ab634a4e0e50)"></g><g class="toyplot-coordinates-Axis" id="ta88e3391ed23430eb72919b775974c0a" transform="translate(35.0,450.2737335147479)rotate(-90.0)"><line x1="0" y1="0" x2="90.0" y2="0" style=""></line><g><line x1="90.0" y1="0" x2="90.0" y2="5.0" style=""></line><line x1="45.0" y1="0" x2="45.0" y2="5.0" style=""></line><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line></g><g><g transform="translate(90.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(45.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(45.0,-22)"><text x="-38.675999999999995" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Measurement</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="td1260eadaef74592a66a117a19181a0d"><clipPath id="t415e4cb49a8a45f08dbfbe7d747a5dad"><rect x="35.0" y="35.0" width="580.0" height="430.0"></rect></clipPath><g clip-path="url(#t415e4cb49a8a45f08dbfbe7d747a5dad)"><g class="toytree-Annotation-TipBars" id="t8b021d98051448509fe6d08ddf8a13dd" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipBar-0" d="M 50 360.27373 L 125.86207 360.27373 L 125.86207 382.77373 L 50 382.77373 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r2: 2</title></path><path id="TipBar-1" d="M 144.82759 360.27373 L 220.68966 360.27373 L 220.68966 416.52373 L 144.82759 416.52373 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r3: 5</title></path><path id="TipBar-2" d="M 239.65517 360.27373 L 315.51724 360.27373 L 315.51724 394.02373 L 239.65517 394.02373 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r4: 3</title></path><path id="TipBar-3" d="M 334.48276 360.27373 L 410.34483 360.27373 L 410.34483 450.27373 L 334.48276 450.27373 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r1: 8</title></path><path id="TipBar-4" d="M 429.31034 360.27373 L 505.17241 360.27373 L 505.17241 405.27373 L 429.31034 405.27373 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r5: 4</title></path><path id="TipBar-5" d="M 524.13793 360.27373 L 600 360.27373 L 600 427.77373 L 524.13793 427.77373 Z" style="fill:rgb(0.0%,54.5%,54.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><title>r0: 6</title></path></g><g class="toytree-mark-Toytree" id="tdedadbb646fe4fd58bfaf42a3564403c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 135.3 290.7 L 87.9 290.7 L 87.9 324.6" id="6,0" style=""></path><path d="M 135.3 290.7 L 182.8 290.7 L 182.8 324.6" id="6,1" style=""></path><path d="M 206.5 170.2 L 277.6 170.2 L 277.6 324.6" id="7,2" style=""></path><path d="M 419.8 315.1 L 372.4 315.1 L 372.4 324.6" id="8,3" style=""></path><path d="M 419.8 315.1 L 467.2 315.1 L 467.2 324.6" id="8,4" style=""></path><path d="M 490.9 283.6 L 562.1 283.6 L 562.1 324.6" id="9,5" style=""></path><path d="M 206.5 170.2 L 135.3 170.2 L 135.3 290.7" id="7,6" style=""></path><path d="M 348.7 51.0 L 206.5 51.0 L 206.5 170.2" id="10,7" style=""></path><path d="M 490.9 283.6 L 419.8 283.6 L 419.8 315.1" id="9,8" style=""></path><path d="M 348.7 51.0 L 490.9 51.0 L 490.9 283.6" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(87.931,324.606)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(182.759,324.606)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(277.586,324.606)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(372.414,324.606)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(467.241,324.606)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(562.069,324.606)rotate(90)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tb70eead1db1c4adcb06a25e2128d25ee";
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
        })(modules["toyplot.coordinates.Axis"],"ta88e3391ed23430eb72919b775974c0a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.0, "min": -8.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 90.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Reuse the returned mark

The mark must belong to the supplied tree and already be drawn on the supplied axes. Keep its returned reference instead of recreating a mark just for the scale. Repeated calls update that mark's ruler.

A rendered tree mark is also accepted, which lets you target a particular tree drawing when several share an axes. The method returns the host axes, not a new annotation mark.
