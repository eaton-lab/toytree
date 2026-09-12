<div class="nb-md-page-hook" aria-hidden="true"></div>

# Ancestral state reconstruction

An ancestral reconstruction asks what unobserved states are plausible at internal nodes, given a tree, observations, and an evolutionary model. This is useful for describing historical change or investigating where a character may have been present. The inferred state is not an observation, and a single best state can conceal considerable uncertainty.

We begin with a discrete character for which simulation supplies the true history at nodes. We then hide the internal states and reconstruct them from the tips, as we would with empirical data. Pie charts display how support is distributed among alternatives. Smaller examples add an observed internal state, reconstruct a continuous trait, and condition reconstruction on a regression.

Likelihood-based ancestral inference builds on the pruning and comparative-method framework discussed by [Felsenstein (1981, 1985) and Schluter et al. (1997)](#references). The probabilities and variances here condition on the fitted model parameters and the supplied tree. They do not integrate over uncertainty in rates, covariance parameters, model choice, or phylogeny.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
from IPython.display import display

np.set_printoptions(precision=5, suppress=True)
```

## Simulate a character and first look at the truth

We use three states, A, B, and C, and an equal-rates CTMC on a 24-tip tree. The branch units are arbitrary time units. An off-diagonal rate of 0.45 means that a lineage in A has instantaneous rate 0.45 of changing to B and another 0.45 of changing to C. The total rate of leaving A is therefore 0.9. See [discrete fitting](pcm-fit-discrete.md) for the distinction between rates, transition probabilities, and stationary frequencies.

Unlike the usual tip-only simulation, `tips_only=False` retains simulated states at internal nodes. This makes the first plot a useful teaching reference. Those states will not be passed to the initial fitter.


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=80)
state_names = ['A', 'B', 'C']
state_colors = {'A': '#66c2a5', 'B': '#fc8d62', 'C': '#8da0cb'}
truth = tree.pcm.simulate_discrete_trait(nstates=3, model='ER', rate_scalar=0.45,
    state_names=state_names, tips_only=False, name='state', seed=82)
tree.set_node_data('truth', truth, inplace=True)
canvas, axes, mark = tree.draw(width=820, height=440, layout='d', tip_labels=False,
    node_colors=[state_colors[node.truth] for node in tree], node_sizes=13,
    node_mask=False, scale_bar=True, label='Simulated truth: A green, B orange, C blue')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="tb546107e76264da0a1dc26af5737091a" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="440.0px" viewBox="0 0 820.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8b363318a7fc4b7ab26ff13df57b24de"><g class="toyplot-coordinates-Cartesian" id="t21452cbf08b8468181e92c2100aa67a6"><clipPath id="t89bfb0755a074d16b46f51c238e6a2bd"><rect x="34.826086956521735" y="50.0" width="720.0" height="340.0"></rect></clipPath><g clip-path="url(#t89bfb0755a074d16b46f51c238e6a2bd)"></g><g class="toyplot-coordinates-Axis" id="t729ca38113d34a3f85e3973b16c6f5e3" transform="translate(34.826086956521735,390.0)rotate(-90.0)"><line x1="7.640449438202248" y1="0" x2="332.3595505617978" y2="0" style=""></line><g><line x1="7.640449438202248" y1="0" x2="7.640449438202248" y2="5.0" style=""></line><line x1="88.82022471910115" y1="0" x2="88.82022471910115" y2="5.0" style=""></line><line x1="170.00000000000003" y1="0" x2="170.00000000000003" y2="5.0" style=""></line><line x1="251.17977528089895" y1="0" x2="251.17977528089895" y2="5.0" style=""></line><line x1="332.3595505617978" y1="0" x2="332.3595505617978" y2="5.0" style=""></line></g><g><g transform="translate(7.640449438202248,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(88.82022471910115,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(170.00000000000003,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(251.17977528089895,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(332.3595505617978,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t36001746111b436294a9b6677c202638"><clipPath id="tddc3fd879d994bcba6c93e690d52bd2d"><rect x="35.0" y="35.0" width="750.0" height="370.0"></rect></clipPath><g clip-path="url(#tddc3fd879d994bcba6c93e690d52bd2d)"><g class="toytree-mark-Toytree" id="te63ed6019075455593220550c52e16e8"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 73.1 150.4 L 57.8 150.4 L 57.8 382.4" id="24,0" style=""></path><path d="M 73.1 150.4 L 88.4 150.4 L 88.4 382.4" id="24,1" style=""></path><path d="M 142.0 196.8 L 119.1 196.8 L 119.1 382.4" id="26,2" style=""></path><path d="M 165.0 243.2 L 149.7 243.2 L 149.7 382.4" id="25,3" style=""></path><path d="M 165.0 243.2 L 180.3 243.2 L 180.3 382.4" id="25,4" style=""></path><path d="M 226.3 196.8 L 210.9 196.8 L 210.9 382.4" id="27,5" style=""></path><path d="M 226.3 196.8 L 241.6 196.8 L 241.6 382.4" id="27,6" style=""></path><path d="M 287.5 150.4 L 272.2 150.4 L 272.2 382.4" id="30,7" style=""></path><path d="M 287.5 150.4 L 302.8 150.4 L 302.8 382.4" id="30,8" style=""></path><path d="M 348.8 289.6 L 333.4 289.6 L 333.4 382.4" id="31,9" style=""></path><path d="M 348.8 289.6 L 364.1 289.6 L 364.1 382.4" id="31,10" style=""></path><path d="M 410.0 289.6 L 394.7 289.6 L 394.7 382.4" id="32,11" style=""></path><path d="M 410.0 289.6 L 425.3 289.6 L 425.3 382.4" id="32,12" style=""></path><path d="M 417.7 196.8 L 455.9 196.8 L 455.9 382.4" id="34,13" style=""></path><path d="M 509.5 289.6 L 486.6 289.6 L 486.6 382.4" id="36,14" style=""></path><path d="M 532.5 336.0 L 517.2 336.0 L 517.2 382.4" id="35,15" style=""></path><path d="M 532.5 336.0 L 547.8 336.0 L 547.8 382.4" id="35,16" style=""></path><path d="M 593.7 336.0 L 578.4 336.0 L 578.4 382.4" id="37,17" style=""></path><path d="M 593.7 336.0 L 609.1 336.0 L 609.1 382.4" id="37,18" style=""></path><path d="M 616.7 289.6 L 639.7 289.6 L 639.7 382.4" id="38,19" style=""></path><path d="M 704.8 243.2 L 670.3 243.2 L 670.3 382.4" id="42,20" style=""></path><path d="M 716.2 336.0 L 700.9 336.0 L 700.9 382.4" id="40,21" style=""></path><path d="M 716.2 336.0 L 731.6 336.0 L 731.6 382.4" id="40,22" style=""></path><path d="M 739.2 289.6 L 762.2 289.6 L 762.2 382.4" id="41,23" style=""></path><path d="M 128.6 104.0 L 73.1 104.0 L 73.1 150.4" id="29,24" style=""></path><path d="M 142.0 196.8 L 165.0 196.8 L 165.0 243.2" id="26,25" style=""></path><path d="M 184.1 150.4 L 142.0 150.4 L 142.0 196.8" id="28,26" style=""></path><path d="M 184.1 150.4 L 226.3 150.4 L 226.3 196.8" id="28,27" style=""></path><path d="M 128.6 104.0 L 184.1 104.0 L 184.1 150.4" id="29,28" style=""></path><path d="M 267.6 57.6 L 128.6 57.6 L 128.6 104.0" id="46,29" style=""></path><path d="M 406.7 104.0 L 287.5 104.0 L 287.5 150.4" id="45,30" style=""></path><path d="M 379.4 243.2 L 348.8 243.2 L 348.8 289.6" id="33,31" style=""></path><path d="M 379.4 243.2 L 410.0 243.2 L 410.0 289.6" id="33,32" style=""></path><path d="M 417.7 196.8 L 379.4 196.8 L 379.4 243.2" id="34,33" style=""></path><path d="M 525.8 150.4 L 417.7 150.4 L 417.7 196.8" id="44,34" style=""></path><path d="M 509.5 289.6 L 532.5 289.6 L 532.5 336.0" id="36,35" style=""></path><path d="M 563.1 243.2 L 509.5 243.2 L 509.5 289.6" id="39,36" style=""></path><path d="M 616.7 289.6 L 593.7 289.6 L 593.7 336.0" id="38,37" style=""></path><path d="M 563.1 243.2 L 616.7 243.2 L 616.7 289.6" id="39,38" style=""></path><path d="M 633.9 196.8 L 563.1 196.8 L 563.1 243.2" id="43,39" style=""></path><path d="M 739.2 289.6 L 716.2 289.6 L 716.2 336.0" id="41,40" style=""></path><path d="M 704.8 243.2 L 739.2 243.2 L 739.2 289.6" id="42,41" style=""></path><path d="M 633.9 196.8 L 704.8 196.8 L 704.8 243.2" id="43,42" style=""></path><path d="M 525.8 150.4 L 633.9 150.4 L 633.9 196.8" id="44,43" style=""></path><path d="M 406.7 104.0 L 525.8 104.0 L 525.8 150.4" id="45,44" style=""></path><path d="M 267.6 57.6 L 406.7 57.6 L 406.7 104.0" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(57.8261,382.36)"><circle r="6.5"></circle></g><g id="Node-1" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(88.4499,382.36)"><circle r="6.5"></circle></g><g id="Node-2" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(119.074,382.36)"><circle r="6.5"></circle></g><g id="Node-3" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(149.698,382.36)"><circle r="6.5"></circle></g><g id="Node-4" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(180.321,382.36)"><circle r="6.5"></circle></g><g id="Node-5" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(210.945,382.36)"><circle r="6.5"></circle></g><g id="Node-6" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(241.569,382.36)"><circle r="6.5"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(272.193,382.36)"><circle r="6.5"></circle></g><g id="Node-8" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(302.817,382.36)"><circle r="6.5"></circle></g><g id="Node-9" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(333.44,382.36)"><circle r="6.5"></circle></g><g id="Node-10" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(364.064,382.36)"><circle r="6.5"></circle></g><g id="Node-11" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(394.688,382.36)"><circle r="6.5"></circle></g><g id="Node-12" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(425.312,382.36)"><circle r="6.5"></circle></g><g id="Node-13" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(455.936,382.36)"><circle r="6.5"></circle></g><g id="Node-14" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(486.56,382.36)"><circle r="6.5"></circle></g><g id="Node-15" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(517.183,382.36)"><circle r="6.5"></circle></g><g id="Node-16" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(547.807,382.36)"><circle r="6.5"></circle></g><g id="Node-17" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(578.431,382.36)"><circle r="6.5"></circle></g><g id="Node-18" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(609.055,382.36)"><circle r="6.5"></circle></g><g id="Node-19" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(639.679,382.36)"><circle r="6.5"></circle></g><g id="Node-20" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(670.302,382.36)"><circle r="6.5"></circle></g><g id="Node-21" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(700.926,382.36)"><circle r="6.5"></circle></g><g id="Node-22" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(731.55,382.36)"><circle r="6.5"></circle></g><g id="Node-23" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(762.174,382.36)"><circle r="6.5"></circle></g><g id="Node-24" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(73.138,150.417)"><circle r="6.5"></circle></g><g id="Node-25" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(165.009,243.194)"><circle r="6.5"></circle></g><g id="Node-26" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(142.042,196.806)"><circle r="6.5"></circle></g><g id="Node-27" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(226.257,196.806)"><circle r="6.5"></circle></g><g id="Node-28" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(184.149,150.417)"><circle r="6.5"></circle></g><g id="Node-29" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(128.644,104.029)"><circle r="6.5"></circle></g><g id="Node-30" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(287.505,150.417)"><circle r="6.5"></circle></g><g id="Node-31" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(348.752,289.583)"><circle r="6.5"></circle></g><g id="Node-32" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(410,289.583)"><circle r="6.5"></circle></g><g id="Node-33" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(379.376,243.194)"><circle r="6.5"></circle></g><g id="Node-34" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(417.656,196.806)"><circle r="6.5"></circle></g><g id="Node-35" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(532.495,335.971)"><circle r="6.5"></circle></g><g id="Node-36" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(509.527,289.583)"><circle r="6.5"></circle></g><g id="Node-37" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(593.743,335.971)"><circle r="6.5"></circle></g><g id="Node-38" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(616.711,289.583)"><circle r="6.5"></circle></g><g id="Node-39" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(563.119,243.194)"><circle r="6.5"></circle></g><g id="Node-40" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(716.238,335.971)"><circle r="6.5"></circle></g><g id="Node-41" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(739.206,289.583)"><circle r="6.5"></circle></g><g id="Node-42" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(704.754,243.194)"><circle r="6.5"></circle></g><g id="Node-43" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(633.937,196.806)"><circle r="6.5"></circle></g><g id="Node-44" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(525.796,150.417)"><circle r="6.5"></circle></g><g id="Node-45" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(406.651,104.029)"><circle r="6.5"></circle></g><g id="Node-46" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(267.647,57.6404)"><circle r="6.5"></circle></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-141.19000000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Simulated truth: A green, B orange, C blue</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8b363318a7fc4b7ab26ff13df57b24de";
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
        })(modules["toyplot.coordinates.Axis"],"t729ca38113d34a3f85e3973b16c6f5e3",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0470588235294116, "min": -0.047058823529411764}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Next we retain only the tip values. This is the information available to the reconstruction, and the gray internal nodes mark what is unknown. Keeping this plot separate from the truth makes it easier to avoid unconsciously interpreting simulated ancestors as evidence.


```python
observed = truth.iloc[:tree.ntips].copy()
tree.set_node_data('state', observed, inplace=True)
canvas, axes, mark = tree.draw(width=820, height=440, layout='d', tip_labels=False,
    node_colors=[state_colors.get(getattr(node, 'state', None), '#dddddd') for node in tree],
    node_sizes=13, node_mask=False, scale_bar=True,
    label='Observed tips only; internal states hidden before fitting')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t4b2b49e623cc4143a116f74ccb8ecab0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="440.0px" viewBox="0 0 820.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1d3442fa86184fd78ed43e50da4aed5f"><g class="toyplot-coordinates-Cartesian" id="t065cd76a2f7f4bca8d390cd767bd1698"><clipPath id="t753fc12942dd4d45881e6079fd6d23c4"><rect x="34.826086956521735" y="50.0" width="720.0" height="340.0"></rect></clipPath><g clip-path="url(#t753fc12942dd4d45881e6079fd6d23c4)"></g><g class="toyplot-coordinates-Axis" id="t9f69ce4e9c3e4744a6cf5af23dd4469d" transform="translate(34.826086956521735,390.0)rotate(-90.0)"><line x1="7.640449438202248" y1="0" x2="332.3595505617978" y2="0" style=""></line><g><line x1="7.640449438202248" y1="0" x2="7.640449438202248" y2="5.0" style=""></line><line x1="88.82022471910115" y1="0" x2="88.82022471910115" y2="5.0" style=""></line><line x1="170.00000000000003" y1="0" x2="170.00000000000003" y2="5.0" style=""></line><line x1="251.17977528089895" y1="0" x2="251.17977528089895" y2="5.0" style=""></line><line x1="332.3595505617978" y1="0" x2="332.3595505617978" y2="5.0" style=""></line></g><g><g transform="translate(7.640449438202248,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(88.82022471910115,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(170.00000000000003,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(251.17977528089895,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(332.3595505617978,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tafd4ed1c95b24946be673c3dc14f74cc"><clipPath id="t7539407e460e4f3c99245935f9a891d8"><rect x="35.0" y="35.0" width="750.0" height="370.0"></rect></clipPath><g clip-path="url(#t7539407e460e4f3c99245935f9a891d8)"><g class="toytree-mark-Toytree" id="t80187c31015e436e9cf24fe5f5827d38"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 73.1 150.4 L 57.8 150.4 L 57.8 382.4" id="24,0" style=""></path><path d="M 73.1 150.4 L 88.4 150.4 L 88.4 382.4" id="24,1" style=""></path><path d="M 142.0 196.8 L 119.1 196.8 L 119.1 382.4" id="26,2" style=""></path><path d="M 165.0 243.2 L 149.7 243.2 L 149.7 382.4" id="25,3" style=""></path><path d="M 165.0 243.2 L 180.3 243.2 L 180.3 382.4" id="25,4" style=""></path><path d="M 226.3 196.8 L 210.9 196.8 L 210.9 382.4" id="27,5" style=""></path><path d="M 226.3 196.8 L 241.6 196.8 L 241.6 382.4" id="27,6" style=""></path><path d="M 287.5 150.4 L 272.2 150.4 L 272.2 382.4" id="30,7" style=""></path><path d="M 287.5 150.4 L 302.8 150.4 L 302.8 382.4" id="30,8" style=""></path><path d="M 348.8 289.6 L 333.4 289.6 L 333.4 382.4" id="31,9" style=""></path><path d="M 348.8 289.6 L 364.1 289.6 L 364.1 382.4" id="31,10" style=""></path><path d="M 410.0 289.6 L 394.7 289.6 L 394.7 382.4" id="32,11" style=""></path><path d="M 410.0 289.6 L 425.3 289.6 L 425.3 382.4" id="32,12" style=""></path><path d="M 417.7 196.8 L 455.9 196.8 L 455.9 382.4" id="34,13" style=""></path><path d="M 509.5 289.6 L 486.6 289.6 L 486.6 382.4" id="36,14" style=""></path><path d="M 532.5 336.0 L 517.2 336.0 L 517.2 382.4" id="35,15" style=""></path><path d="M 532.5 336.0 L 547.8 336.0 L 547.8 382.4" id="35,16" style=""></path><path d="M 593.7 336.0 L 578.4 336.0 L 578.4 382.4" id="37,17" style=""></path><path d="M 593.7 336.0 L 609.1 336.0 L 609.1 382.4" id="37,18" style=""></path><path d="M 616.7 289.6 L 639.7 289.6 L 639.7 382.4" id="38,19" style=""></path><path d="M 704.8 243.2 L 670.3 243.2 L 670.3 382.4" id="42,20" style=""></path><path d="M 716.2 336.0 L 700.9 336.0 L 700.9 382.4" id="40,21" style=""></path><path d="M 716.2 336.0 L 731.6 336.0 L 731.6 382.4" id="40,22" style=""></path><path d="M 739.2 289.6 L 762.2 289.6 L 762.2 382.4" id="41,23" style=""></path><path d="M 128.6 104.0 L 73.1 104.0 L 73.1 150.4" id="29,24" style=""></path><path d="M 142.0 196.8 L 165.0 196.8 L 165.0 243.2" id="26,25" style=""></path><path d="M 184.1 150.4 L 142.0 150.4 L 142.0 196.8" id="28,26" style=""></path><path d="M 184.1 150.4 L 226.3 150.4 L 226.3 196.8" id="28,27" style=""></path><path d="M 128.6 104.0 L 184.1 104.0 L 184.1 150.4" id="29,28" style=""></path><path d="M 267.6 57.6 L 128.6 57.6 L 128.6 104.0" id="46,29" style=""></path><path d="M 406.7 104.0 L 287.5 104.0 L 287.5 150.4" id="45,30" style=""></path><path d="M 379.4 243.2 L 348.8 243.2 L 348.8 289.6" id="33,31" style=""></path><path d="M 379.4 243.2 L 410.0 243.2 L 410.0 289.6" id="33,32" style=""></path><path d="M 417.7 196.8 L 379.4 196.8 L 379.4 243.2" id="34,33" style=""></path><path d="M 525.8 150.4 L 417.7 150.4 L 417.7 196.8" id="44,34" style=""></path><path d="M 509.5 289.6 L 532.5 289.6 L 532.5 336.0" id="36,35" style=""></path><path d="M 563.1 243.2 L 509.5 243.2 L 509.5 289.6" id="39,36" style=""></path><path d="M 616.7 289.6 L 593.7 289.6 L 593.7 336.0" id="38,37" style=""></path><path d="M 563.1 243.2 L 616.7 243.2 L 616.7 289.6" id="39,38" style=""></path><path d="M 633.9 196.8 L 563.1 196.8 L 563.1 243.2" id="43,39" style=""></path><path d="M 739.2 289.6 L 716.2 289.6 L 716.2 336.0" id="41,40" style=""></path><path d="M 704.8 243.2 L 739.2 243.2 L 739.2 289.6" id="42,41" style=""></path><path d="M 633.9 196.8 L 704.8 196.8 L 704.8 243.2" id="43,42" style=""></path><path d="M 525.8 150.4 L 633.9 150.4 L 633.9 196.8" id="44,43" style=""></path><path d="M 406.7 104.0 L 525.8 104.0 L 525.8 150.4" id="45,44" style=""></path><path d="M 267.6 57.6 L 406.7 57.6 L 406.7 104.0" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(57.8261,382.36)"><circle r="6.5"></circle></g><g id="Node-1" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(88.4499,382.36)"><circle r="6.5"></circle></g><g id="Node-2" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(119.074,382.36)"><circle r="6.5"></circle></g><g id="Node-3" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(149.698,382.36)"><circle r="6.5"></circle></g><g id="Node-4" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(180.321,382.36)"><circle r="6.5"></circle></g><g id="Node-5" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(210.945,382.36)"><circle r="6.5"></circle></g><g id="Node-6" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(241.569,382.36)"><circle r="6.5"></circle></g><g id="Node-7" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(272.193,382.36)"><circle r="6.5"></circle></g><g id="Node-8" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(302.817,382.36)"><circle r="6.5"></circle></g><g id="Node-9" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(333.44,382.36)"><circle r="6.5"></circle></g><g id="Node-10" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(364.064,382.36)"><circle r="6.5"></circle></g><g id="Node-11" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(394.688,382.36)"><circle r="6.5"></circle></g><g id="Node-12" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(425.312,382.36)"><circle r="6.5"></circle></g><g id="Node-13" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(455.936,382.36)"><circle r="6.5"></circle></g><g id="Node-14" style="fill:rgb(40.0%,76.1%,64.7%)" transform="translate(486.56,382.36)"><circle r="6.5"></circle></g><g id="Node-15" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(517.183,382.36)"><circle r="6.5"></circle></g><g id="Node-16" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(547.807,382.36)"><circle r="6.5"></circle></g><g id="Node-17" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(578.431,382.36)"><circle r="6.5"></circle></g><g id="Node-18" style="fill:rgb(98.8%,55.3%,38.4%)" transform="translate(609.055,382.36)"><circle r="6.5"></circle></g><g id="Node-19" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(639.679,382.36)"><circle r="6.5"></circle></g><g id="Node-20" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(670.302,382.36)"><circle r="6.5"></circle></g><g id="Node-21" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(700.926,382.36)"><circle r="6.5"></circle></g><g id="Node-22" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(731.55,382.36)"><circle r="6.5"></circle></g><g id="Node-23" style="fill:rgb(55.3%,62.7%,79.6%)" transform="translate(762.174,382.36)"><circle r="6.5"></circle></g><g id="Node-24" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(73.138,150.417)"><circle r="6.5"></circle></g><g id="Node-25" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(165.009,243.194)"><circle r="6.5"></circle></g><g id="Node-26" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(142.042,196.806)"><circle r="6.5"></circle></g><g id="Node-27" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(226.257,196.806)"><circle r="6.5"></circle></g><g id="Node-28" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(184.149,150.417)"><circle r="6.5"></circle></g><g id="Node-29" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(128.644,104.029)"><circle r="6.5"></circle></g><g id="Node-30" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(287.505,150.417)"><circle r="6.5"></circle></g><g id="Node-31" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(348.752,289.583)"><circle r="6.5"></circle></g><g id="Node-32" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(410,289.583)"><circle r="6.5"></circle></g><g id="Node-33" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(379.376,243.194)"><circle r="6.5"></circle></g><g id="Node-34" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(417.656,196.806)"><circle r="6.5"></circle></g><g id="Node-35" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(532.495,335.971)"><circle r="6.5"></circle></g><g id="Node-36" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(509.527,289.583)"><circle r="6.5"></circle></g><g id="Node-37" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(593.743,335.971)"><circle r="6.5"></circle></g><g id="Node-38" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(616.711,289.583)"><circle r="6.5"></circle></g><g id="Node-39" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(563.119,243.194)"><circle r="6.5"></circle></g><g id="Node-40" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(716.238,335.971)"><circle r="6.5"></circle></g><g id="Node-41" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(739.206,289.583)"><circle r="6.5"></circle></g><g id="Node-42" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(704.754,243.194)"><circle r="6.5"></circle></g><g id="Node-43" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(633.937,196.806)"><circle r="6.5"></circle></g><g id="Node-44" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(525.796,150.417)"><circle r="6.5"></circle></g><g id="Node-45" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(406.651,104.029)"><circle r="6.5"></circle></g><g id="Node-46" style="fill:rgb(86.7%,86.7%,86.7%)" transform="translate(267.647,57.6404)"><circle r="6.5"></circle></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-184.37300000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed tips only; internal states hidden before fitting</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1d3442fa86184fd78ed43e50da4aed5f";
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
        })(modules["toyplot.coordinates.Axis"],"t9f69ce4e9c3e4744a6cf5af23dd4469d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0470588235294116, "min": -0.047058823529411764}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Fit the model and display ancestral probabilities

`infer_ancestral_states_discrete_ctmc` fits the requested model and returns both `model_fit` and a node-data table. With `inplace=True`, it also stores the reconstructed features on the tree for plotting. `state_names` fixes the order of states in Q and in each posterior tuple.

We fit ER first because it matches the generating model. In empirical work, that agreement would be an assumption to investigate. Missing observations are marginalized; entered internal states are fixed constraints. The default root prior is resolved from the model, so it should be examined alongside the rate matrix.


```python
discrete = tree.pcm.infer_ancestral_states_discrete_ctmc('state', nstates=3,
    state_names=state_names, model='ER', inplace=True)
pd.Series({'converged': discrete['model_fit'].converged,
           'boundary': discrete['model_fit'].boundary,
           'state_order': discrete['model_fit'].state_labels,
           'root_prior': discrete['model_fit'].root_prior})
```




    converged                                                   True
    boundary                                                   False
    state_order                                            (A, B, C)
    root_prior     [0.3333333333333334, 0.3333333333333333, 0.333...
    dtype: object




```python
canvas, axes, mark = tree.draw(width=820, height=440, layout='d',
    tip_labels=False, scale_bar=True, label='ER ancestral probabilities: A green, B orange, C blue')
tree.annotate.add_node_pie_markers(axes, 'state_anc_posterior', size=15,
    colors=[toytree.color.ToyColor(i) for i in state_colors.values()],
    mask=False, istroke_width=0.5)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t7515a97e09f64612b50200bb4b2322dd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="440.0px" viewBox="0 0 820.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf49ae90636394a1d8dcae82c98618811"><g class="toyplot-coordinates-Cartesian" id="td813b5a409e14b878c44ebad76f4663e"><clipPath id="t253752998ec04758ba9acb7b3e516f5f"><rect x="37.71134020618557" y="50.0" width="720.0" height="340.0"></rect></clipPath><g clip-path="url(#t253752998ec04758ba9acb7b3e516f5f)"></g><g class="toyplot-coordinates-Axis" id="t21f010dac4074116a51d804f3a07e2bd" transform="translate(37.71134020618557,390.0)rotate(-90.0)"><line x1="3.6690647482014396" y1="0" x2="336.33093525179856" y2="0" style=""></line><g><line x1="3.6690647482014396" y1="0" x2="3.6690647482014396" y2="5.0" style=""></line><line x1="86.83453237410073" y1="0" x2="86.83453237410073" y2="5.0" style=""></line><line x1="170.0" y1="0" x2="170.0" y2="5.0" style=""></line><line x1="253.16546762589928" y1="0" x2="253.16546762589928" y2="5.0" style=""></line><line x1="336.33093525179856" y1="0" x2="336.33093525179856" y2="5.0" style=""></line></g><g><g transform="translate(3.6690647482014396,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(86.83453237410073,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(170.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(253.16546762589928,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(336.33093525179856,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tcfdb506939cb401bade01ac491f03bc1"><clipPath id="td1db9a0c3b7a4ddc8fe7c9487ad2ada8"><rect x="35.0" y="35.0" width="750.0" height="370.0"></rect></clipPath><g clip-path="url(#td1db9a0c3b7a4ddc8fe7c9487ad2ada8)"><g class="toytree-mark-Toytree" id="t350386b53eb747949abb42133dfff795"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 69.2 148.7 L 53.7 148.7 L 53.7 386.3" id="24,0" style=""></path><path d="M 69.2 148.7 L 84.7 148.7 L 84.7 386.3" id="24,1" style=""></path><path d="M 138.9 196.2 L 115.7 196.2 L 115.7 386.3" id="26,2" style=""></path><path d="M 162.1 243.8 L 146.7 243.8 L 146.7 386.3" id="25,3" style=""></path><path d="M 162.1 243.8 L 177.6 243.8 L 177.6 386.3" id="25,4" style=""></path><path d="M 224.1 196.2 L 208.6 196.2 L 208.6 386.3" id="27,5" style=""></path><path d="M 224.1 196.2 L 239.6 196.2 L 239.6 386.3" id="27,6" style=""></path><path d="M 286.1 148.7 L 270.6 148.7 L 270.6 386.3" id="30,7" style=""></path><path d="M 286.1 148.7 L 301.6 148.7 L 301.6 386.3" id="30,8" style=""></path><path d="M 348.0 291.3 L 332.5 291.3 L 332.5 386.3" id="31,9" style=""></path><path d="M 348.0 291.3 L 363.5 291.3 L 363.5 386.3" id="31,10" style=""></path><path d="M 410.0 291.3 L 394.5 291.3 L 394.5 386.3" id="32,11" style=""></path><path d="M 410.0 291.3 L 425.5 291.3 L 425.5 386.3" id="32,12" style=""></path><path d="M 417.7 196.2 L 456.5 196.2 L 456.5 386.3" id="34,13" style=""></path><path d="M 510.7 291.3 L 487.5 291.3 L 487.5 386.3" id="36,14" style=""></path><path d="M 533.9 338.8 L 518.4 338.8 L 518.4 386.3" id="35,15" style=""></path><path d="M 533.9 338.8 L 549.4 338.8 L 549.4 386.3" id="35,16" style=""></path><path d="M 595.9 338.8 L 580.4 338.8 L 580.4 386.3" id="37,17" style=""></path><path d="M 595.9 338.8 L 611.4 338.8 L 611.4 386.3" id="37,18" style=""></path><path d="M 619.1 291.3 L 642.4 291.3 L 642.4 386.3" id="38,19" style=""></path><path d="M 708.2 243.8 L 673.3 243.8 L 673.3 386.3" id="42,20" style=""></path><path d="M 719.8 338.8 L 704.3 338.8 L 704.3 386.3" id="40,21" style=""></path><path d="M 719.8 338.8 L 735.3 338.8 L 735.3 386.3" id="40,22" style=""></path><path d="M 743.1 291.3 L 766.3 291.3 L 766.3 386.3" id="41,23" style=""></path><path d="M 125.4 101.2 L 69.2 101.2 L 69.2 148.7" id="29,24" style=""></path><path d="M 138.9 196.2 L 162.1 196.2 L 162.1 243.8" id="26,25" style=""></path><path d="M 181.5 148.7 L 138.9 148.7 L 138.9 196.2" id="28,26" style=""></path><path d="M 181.5 148.7 L 224.1 148.7 L 224.1 196.2" id="28,27" style=""></path><path d="M 125.4 101.2 L 181.5 101.2 L 181.5 148.7" id="29,28" style=""></path><path d="M 266.0 53.7 L 125.4 53.7 L 125.4 101.2" id="46,29" style=""></path><path d="M 406.6 101.2 L 286.1 101.2 L 286.1 148.7" id="45,30" style=""></path><path d="M 379.0 243.8 L 348.0 243.8 L 348.0 291.3" id="33,31" style=""></path><path d="M 379.0 243.8 L 410.0 243.8 L 410.0 291.3" id="33,32" style=""></path><path d="M 417.7 196.2 L 379.0 196.2 L 379.0 243.8" id="34,33" style=""></path><path d="M 527.1 148.7 L 417.7 148.7 L 417.7 196.2" id="44,34" style=""></path><path d="M 510.7 291.3 L 533.9 291.3 L 533.9 338.8" id="36,35" style=""></path><path d="M 564.9 243.8 L 510.7 243.8 L 510.7 291.3" id="39,36" style=""></path><path d="M 619.1 291.3 L 595.9 291.3 L 595.9 338.8" id="38,37" style=""></path><path d="M 564.9 243.8 L 619.1 243.8 L 619.1 291.3" id="39,38" style=""></path><path d="M 636.6 196.2 L 564.9 196.2 L 564.9 243.8" id="43,39" style=""></path><path d="M 743.1 291.3 L 719.8 291.3 L 719.8 338.8" id="41,40" style=""></path><path d="M 708.2 243.8 L 743.1 243.8 L 743.1 291.3" id="42,41" style=""></path><path d="M 636.6 196.2 L 708.2 196.2 L 708.2 243.8" id="43,42" style=""></path><path d="M 527.1 148.7 L 636.6 148.7 L 636.6 196.2" id="44,43" style=""></path><path d="M 406.6 101.2 L 527.1 101.2 L 527.1 148.7" id="45,44" style=""></path><path d="M 266.0 53.7 L 406.6 53.7 L 406.6 101.2" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="t199b8f8b05144caca4b375d59db068b7"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(53.7113,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(84.6930,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(115.6746,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(146.6562,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(177.6378,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(208.6195,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(239.6011,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(270.5827,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(301.5643,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(332.5459,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(363.5276,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(394.5092,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(425.4908,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(456.4724,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(487.4541,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(518.4357,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(549.4173,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(580.3989,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(611.3805,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(642.3622,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(673.3438,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(704.3254,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(735.3070,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(766.2887,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(69.2022,148.7153) rotate(-45)"><title>0.275718, 0.475988, 0.248295</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -1.2066569999999999 7.40229525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -1.2066569999999999 7.40229525 A 7.5 7.5 0 0 1 0.08036625 -7.4995695 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.08036625 -7.4995695 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(162.1470,243.7616) rotate(-45)"><title>0.433071, 0.23007, 0.336858</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -6.8465595 3.0618015 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.8465595 3.0618015 A 7.5 7.5 0 0 1 -3.8929267500000004 -6.41054775 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -3.8929267500000004 -6.41054775 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(138.9108,196.2384) rotate(-45)"><title>0.422206, 0.301067, 0.276727</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -6.62175225 3.52170375 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.62175225 3.52170375 A 7.5 7.5 0 0 1 -1.25358 -7.39449375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.25358 -7.39449375 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(224.1103,196.2384) rotate(-45)"><title>0.264325, 0.513813, 0.221863</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -0.67412925 7.46964225 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.67412925 7.46964225 A 7.5 7.5 0 1 1 1.3190430000000002 -7.3830975 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.3190430000000002 -7.3830975 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(181.5105,148.7153) rotate(-45)"><title>0.328709, 0.422398, 0.248893</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.559743 6.601380750000001 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.559743 6.601380750000001 A 7.5 7.5 0 0 1 0.05218125 -7.4998185 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.05218125 -7.4998185 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(125.3563,101.1922) rotate(-45)"><title>0.305396, 0.437306, 0.257299</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.55806475 7.05027 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.55806475 7.05027 A 7.5 7.5 0 0 1 -0.34382775 -7.4921145 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.34382775 -7.4921145 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(286.0735,148.7153) rotate(-45)"><title>0.34488, 0.375589, 0.279531</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -4.210953 6.206277 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.210953 6.206277 A 7.5 7.5 0 0 1 -1.3836585000000001 -7.3712610000000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.3836585000000001 -7.3712610000000005 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(348.0368,291.2847) rotate(-45)"><title>0.564154, 0.328221, 0.107625</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.89889975 -2.9419695 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.89889975 -2.9419695 A 7.5 7.5 0 0 1 5.849529749999999 -4.693932 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.849529749999999 -4.693932 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(410.0000,291.2847) rotate(-45)"><title>0.798553, 0.121716, 0.0797311</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 2.2526955 -7.15369575 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.2526955 -7.15369575 A 7.5 7.5 0 0 1 6.5783955 -3.602043 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.5783955 -3.602043 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(379.0184,243.7616) rotate(-45)"><title>0.609144, 0.260447, 0.130408</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -5.804463 -4.74954825 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -5.804463 -4.74954825 A 7.5 7.5 0 0 1 5.120067000000001 -5.48041125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.120067000000001 -5.48041125 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(417.7454,196.2384) rotate(-45)"><title>0.418667, 0.350259, 0.231073</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -6.54181425 3.66806025 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.54181425 3.66806025 A 7.5 7.5 0 0 1 0.8897925 -7.44703125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.8897925 -7.44703125 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(533.9265,338.8078) rotate(-45)"><title>0.10647, 0.432759, 0.46077</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.88343875 4.6513605 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.88343875 4.6513605 A 7.5 7.5 0 0 1 -7.2733125 -1.83000675 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.2733125 -1.83000675 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(510.6903,291.2847) rotate(-45)"><title>0.266854, 0.346381, 0.386765</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -0.7927507500000001 7.457985 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.7927507500000001 7.457985 A 7.5 7.5 0 0 1 -5.680475250000001 -4.897162499999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.680475250000001 -4.897162499999999 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(595.8897,338.8078) rotate(-45)"><title>0.0273358, 0.911547, 0.0611172</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.3896465 1.28184525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.3896465 1.28184525 A 7.5 7.5 0 1 1 6.953772000000001 -2.8098135 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.953772000000001 -2.8098135 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(619.1260,291.2847) rotate(-45)"><title>0.109558, 0.493009, 0.397433</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.792092500000001 4.764627 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.792092500000001 4.764627 A 7.5 7.5 0 0 1 -5.99573475 -4.50568125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.99573475 -4.50568125 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(564.9081,243.7616) rotate(-45)"><title>0.184455, 0.374338, 0.441207</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 3.00216 6.8729205 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.00216 6.8729205 A 7.5 7.5 0 0 1 -6.99405525 -2.7079867500000003 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -6.99405525 -2.7079867500000003 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(719.8162,338.8078) rotate(-45)"><title>0.0119334, 0.0127108, 0.975356</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.47892725 0.5618235 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.47892725 0.5618235 A 7.5 7.5 0 0 1 7.410267 1.1566972500000001 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 7.410267 1.1566972500000001 A 7.5 7.5 0 1 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(743.0524,291.2847) rotate(-45)"><title>0.0450729, 0.0516973, 0.90323</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.2012434999999995 2.0957325 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.2012434999999995 2.0957325 A 7.5 7.5 0 0 1 6.15583425 4.284355499999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.15583425 4.284355499999999 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(708.1981,243.7616) rotate(-45)"><title>0.107761, 0.136446, 0.755793</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.84553075 4.69891125 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.84553075 4.69891125 A 7.5 7.5 0 0 1 0.2729415 7.495032 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 0.2729415 7.495032 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(636.5531,196.2384) rotate(-45)"><title>0.196073, 0.282798, 0.521129</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 2.4928905 7.07357775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.4928905 7.07357775 A 7.5 7.5 0 0 1 -7.43400525 0.992757 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.43400525 0.992757 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(527.1493,148.7153) rotate(-45)"><title>0.313294, 0.338771, 0.347935</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.90464125 6.9146985 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.90464125 6.9146985 A 7.5 7.5 0 0 1 -4.3293105 -6.124301249999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -4.3293105 -6.124301249999999 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(406.6114,101.1922) rotate(-45)"><title>0.324717, 0.372725, 0.302557</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.393057 6.6885847499999995 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.393057 6.6885847499999995 A 7.5 7.5 0 0 1 -2.43193425 -7.09476525 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.43193425 -7.09476525 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(265.9839,53.6691) rotate(-45)"><title>0.316945, 0.397565, 0.285489</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -3.06251475 6.84624 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -3.06251475 6.84624 A 7.5 7.5 0 0 1 -1.6585679999999998 -7.31431125 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.6585679999999998 -7.31431125 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g><g transform="translate(410.0,42.0)"><text x="-175.82600000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">ER ancestral probabilities: A green, B orange, C blue</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf49ae90636394a1d8dcae82c98618811";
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
        })(modules["toyplot.coordinates.Axis"],"t21f010dac4074116a51d804f3a07e2bd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0220588235294117, "min": -0.022058823529411766}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


A solid pie at an observed tip simply reproduces its known state. An internal pie split among colors expresses uncertainty: its largest wedge is the most probable state **under this fitted model**, not a verified ancestral observation. A sharply concentrated pie can still be wrong if the model, tree, or tip data are wrong.

The root pie need not equal the root prior. The prior enters before the tip evidence; the root posterior incorporates that evidence. With an explicitly fixed root state, the posterior would instead be constrained to that state.


```python
discrete['data'].tail()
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
      <th>state_anc</th>
      <th>state_anc_posterior</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>42</th>
      <td>C</td>
      <td>(0.10776097551912737, 0.1364457497249523, 0.75...</td>
    </tr>
    <tr>
      <th>43</th>
      <td>C</td>
      <td>(0.19607327575501132, 0.2827977634758542, 0.52...</td>
    </tr>
    <tr>
      <th>44</th>
      <td>C</td>
      <td>(0.3132936083890074, 0.3387709713453174, 0.347...</td>
    </tr>
    <tr>
      <th>45</th>
      <td>B</td>
      <td>(0.3247173876883593, 0.37272532385854207, 0.30...</td>
    </tr>
    <tr>
      <th>46</th>
      <td>B</td>
      <td>(0.31694528657942983, 0.3975654276026605, 0.28...</td>
    </tr>
  </tbody>
</table>
</div>



### Compare a more flexible model

ARD allows a separate rate in each direction for each state pair. With three states it has six off-diagonal rate parameters, compared with one for ER. More freedom can improve the likelihood while increasing uncertainty and the risk of weakly identified rates. The AIC table compares both models on the same tips; convergence and boundary flags still need inspection. A more complicated reconstruction is not automatically a more accurate history.


```python
ard = tree.pcm.infer_ancestral_states_discrete_ctmc('state', nstates=3,
    state_names=state_names, model='ARD')
toytree.pcm.aic_table([discrete['model_fit'], ard['model_fit']], nobs=tree.ntips, rank_by='AIC')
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
      <th>model</th>
      <th>loglik</th>
      <th>k</th>
      <th>AIC</th>
      <th>converged</th>
      <th>nobs</th>
      <th>AICc_defined</th>
      <th>AICc</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>evidence_ratio_vs_best_AIC</th>
      <th>dAICc</th>
      <th>weight_AICc</th>
      <th>evidence_ratio_vs_best_AICc</th>
      <th>weight</th>
      <th>evidence_ratio_vs_best</th>
      <th>rank_by</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>ER</td>
      <td>-25.591719</td>
      <td>1</td>
      <td>53.183438</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>53.365256</td>
      <td>0.000000</td>
      <td>0.983328</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.998433</td>
      <td>1.000000</td>
      <td>0.983328</td>
      <td>1.000000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>ARD</td>
      <td>-24.668914</td>
      <td>6</td>
      <td>61.337827</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>66.279004</td>
      <td>8.154389</td>
      <td>0.016672</td>
      <td>58.979778</td>
      <td>12.913748</td>
      <td>0.001567</td>
      <td>637.066328</td>
      <td>0.016672</td>
      <td>58.979778</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>



### Add an observed internal state

A fossil observation can change support in neighboring lineages and deeper ancestors. Here we reveal one simulated internal state, so the constraint is known to be correct in this demonstration. In empirical data, an uncertain fossil assignment should not be encoded as a certain state without justification.

The input below contains all node indices, with unknown entries left missing. We also mark one tip as missing to demonstrate marginalization. This changes the observed dataset, so an AIC difference from the previous fit is not a model comparison on identical evidence.


```python
fossil_idx = tree.treenode.children[0].idx
with_fossil = tree.get_node_data('state').astype(object)
with_fossil.iloc[0] = np.nan
with_fossil.loc[fossil_idx] = truth.loc[fossil_idx]
fossil = tree.pcm.infer_ancestral_states_discrete_ctmc(with_fossil, nstates=3,
    state_names=state_names, model='ER')
posterior_column = next(i for i in fossil['data'].columns if i.endswith('_anc_posterior'))
posterior = np.array(fossil['data'][posterior_column].tolist())
canvas, axes, mark = tree.draw(width=820, height=440, layout='d', tip_labels=False,
    scale_bar=True, label=f'One missing tip; internal node {fossil_idx} fixed to {truth.loc[fossil_idx]}')
tree.annotate.add_node_pie_markers(axes, posterior, size=15,
    colors=[toytree.color.ToyColor(i) for i in state_colors.values()], mask=False, istroke_width=0.5)
tree.annotate.add_node_labels(axes, labels=[str(node.idx) if node.idx == fossil_idx else '' for node in tree],
    mask=False, yshift=-16)
display(canvas, include=["text/html"])
```

    warning: infer_ancestral_states_discrete_ctmc() received 1 non-missing internal node state(s); these are treated as fixed constraints and will not be inferred.



<div class="toyplot" id="ta94d77bc69b242148016321f78fc9b31" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="440.0px" viewBox="0 0 820.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t45000710a43042b9b6405ec4dbffe944"><g class="toyplot-coordinates-Cartesian" id="t6900392106ed425ba45aafdcce600175"><clipPath id="tea6b9c93c13a4db39e6a2ca66921d9b0"><rect x="37.71134020618557" y="50.0" width="720.0" height="340.0"></rect></clipPath><g clip-path="url(#tea6b9c93c13a4db39e6a2ca66921d9b0)"></g><g class="toyplot-coordinates-Axis" id="tbfffccd8343242c699e93c4546755784" transform="translate(37.71134020618557,390.0)rotate(-90.0)"><line x1="3.6690647482014396" y1="0" x2="336.33093525179856" y2="0" style=""></line><g><line x1="3.6690647482014396" y1="0" x2="3.6690647482014396" y2="5.0" style=""></line><line x1="86.83453237410073" y1="0" x2="86.83453237410073" y2="5.0" style=""></line><line x1="170.0" y1="0" x2="170.0" y2="5.0" style=""></line><line x1="253.16546762589928" y1="0" x2="253.16546762589928" y2="5.0" style=""></line><line x1="336.33093525179856" y1="0" x2="336.33093525179856" y2="5.0" style=""></line></g><g><g transform="translate(3.6690647482014396,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(86.83453237410073,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(170.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(253.16546762589928,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(336.33093525179856,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t82f127ef387047eb92d6c9ca2d1703ff"><clipPath id="tb4c7294620c7438593c7d7319dabd780"><rect x="35.0" y="35.0" width="750.0" height="370.0"></rect></clipPath><g clip-path="url(#tb4c7294620c7438593c7d7319dabd780)"><g class="toytree-mark-Toytree" id="tf439a80922234adb9a673f8c00bbe077"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 69.2 148.7 L 53.7 148.7 L 53.7 386.3" id="24,0" style=""></path><path d="M 69.2 148.7 L 84.7 148.7 L 84.7 386.3" id="24,1" style=""></path><path d="M 138.9 196.2 L 115.7 196.2 L 115.7 386.3" id="26,2" style=""></path><path d="M 162.1 243.8 L 146.7 243.8 L 146.7 386.3" id="25,3" style=""></path><path d="M 162.1 243.8 L 177.6 243.8 L 177.6 386.3" id="25,4" style=""></path><path d="M 224.1 196.2 L 208.6 196.2 L 208.6 386.3" id="27,5" style=""></path><path d="M 224.1 196.2 L 239.6 196.2 L 239.6 386.3" id="27,6" style=""></path><path d="M 286.1 148.7 L 270.6 148.7 L 270.6 386.3" id="30,7" style=""></path><path d="M 286.1 148.7 L 301.6 148.7 L 301.6 386.3" id="30,8" style=""></path><path d="M 348.0 291.3 L 332.5 291.3 L 332.5 386.3" id="31,9" style=""></path><path d="M 348.0 291.3 L 363.5 291.3 L 363.5 386.3" id="31,10" style=""></path><path d="M 410.0 291.3 L 394.5 291.3 L 394.5 386.3" id="32,11" style=""></path><path d="M 410.0 291.3 L 425.5 291.3 L 425.5 386.3" id="32,12" style=""></path><path d="M 417.7 196.2 L 456.5 196.2 L 456.5 386.3" id="34,13" style=""></path><path d="M 510.7 291.3 L 487.5 291.3 L 487.5 386.3" id="36,14" style=""></path><path d="M 533.9 338.8 L 518.4 338.8 L 518.4 386.3" id="35,15" style=""></path><path d="M 533.9 338.8 L 549.4 338.8 L 549.4 386.3" id="35,16" style=""></path><path d="M 595.9 338.8 L 580.4 338.8 L 580.4 386.3" id="37,17" style=""></path><path d="M 595.9 338.8 L 611.4 338.8 L 611.4 386.3" id="37,18" style=""></path><path d="M 619.1 291.3 L 642.4 291.3 L 642.4 386.3" id="38,19" style=""></path><path d="M 708.2 243.8 L 673.3 243.8 L 673.3 386.3" id="42,20" style=""></path><path d="M 719.8 338.8 L 704.3 338.8 L 704.3 386.3" id="40,21" style=""></path><path d="M 719.8 338.8 L 735.3 338.8 L 735.3 386.3" id="40,22" style=""></path><path d="M 743.1 291.3 L 766.3 291.3 L 766.3 386.3" id="41,23" style=""></path><path d="M 125.4 101.2 L 69.2 101.2 L 69.2 148.7" id="29,24" style=""></path><path d="M 138.9 196.2 L 162.1 196.2 L 162.1 243.8" id="26,25" style=""></path><path d="M 181.5 148.7 L 138.9 148.7 L 138.9 196.2" id="28,26" style=""></path><path d="M 181.5 148.7 L 224.1 148.7 L 224.1 196.2" id="28,27" style=""></path><path d="M 125.4 101.2 L 181.5 101.2 L 181.5 148.7" id="29,28" style=""></path><path d="M 266.0 53.7 L 125.4 53.7 L 125.4 101.2" id="46,29" style=""></path><path d="M 406.6 101.2 L 286.1 101.2 L 286.1 148.7" id="45,30" style=""></path><path d="M 379.0 243.8 L 348.0 243.8 L 348.0 291.3" id="33,31" style=""></path><path d="M 379.0 243.8 L 410.0 243.8 L 410.0 291.3" id="33,32" style=""></path><path d="M 417.7 196.2 L 379.0 196.2 L 379.0 243.8" id="34,33" style=""></path><path d="M 527.1 148.7 L 417.7 148.7 L 417.7 196.2" id="44,34" style=""></path><path d="M 510.7 291.3 L 533.9 291.3 L 533.9 338.8" id="36,35" style=""></path><path d="M 564.9 243.8 L 510.7 243.8 L 510.7 291.3" id="39,36" style=""></path><path d="M 619.1 291.3 L 595.9 291.3 L 595.9 338.8" id="38,37" style=""></path><path d="M 564.9 243.8 L 619.1 243.8 L 619.1 291.3" id="39,38" style=""></path><path d="M 636.6 196.2 L 564.9 196.2 L 564.9 243.8" id="43,39" style=""></path><path d="M 743.1 291.3 L 719.8 291.3 L 719.8 338.8" id="41,40" style=""></path><path d="M 708.2 243.8 L 743.1 243.8 L 743.1 291.3" id="42,41" style=""></path><path d="M 636.6 196.2 L 708.2 196.2 L 708.2 243.8" id="43,42" style=""></path><path d="M 527.1 148.7 L 636.6 148.7 L 636.6 196.2" id="44,43" style=""></path><path d="M 406.6 101.2 L 527.1 101.2 L 527.1 148.7" id="45,44" style=""></path><path d="M 266.0 53.7 L 406.6 53.7 L 406.6 101.2" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g><g class="toytree-mark-PieCharts" id="t2349b132aafd49d581b832ca6e94e3e0"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(53.7113,386.3309) rotate(-45)"><title>0.302319, 0.395362, 0.302319</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.42130375 7.0984005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.42130375 7.0984005 A 7.5 7.5 0 0 1 -2.42130375 -7.0984005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -2.42130375 -7.0984005 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(84.6930,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(115.6746,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(146.6562,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(177.6378,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(208.6195,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(239.6011,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-7" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(270.5827,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-8" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(301.5643,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-9" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(332.5459,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-10" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(363.5276,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-11" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(394.5092,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-12" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(425.4908,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-13" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(456.4724,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-14" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(487.4541,386.3309) rotate(-45)"><title>1, 0, 0</title><circle r="7.5" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-15" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(518.4357,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-16" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(549.4173,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-17" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(580.3989,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-18" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(611.3805,386.3309) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-19" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(642.3622,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-20" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(673.3438,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-21" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(704.3254,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-22" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(735.3070,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-23" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(766.2887,386.3309) rotate(-45)"><title>0, 0, 1</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-24" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(69.2022,148.7153) rotate(-45)"><title>0.0851935, 0.829613, 0.0851935</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.4509187500000005 3.8256569999999996 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.4509187500000005 3.8256569999999996 A 7.5 7.5 0 1 1 6.4509187500000005 -3.8256569999999996 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.4509187500000005 -3.8256569999999996 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-25" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(162.1470,243.7616) rotate(-45)"><title>0.379093, 0.332531, 0.288376</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -5.4379237499999995 5.1651705 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -5.4379237499999995 5.1651705 A 7.5 7.5 0 0 1 -1.7909385 -7.283031 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -1.7909385 -7.283031 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-26" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(138.9108,196.2384) rotate(-45)"><title>0.312902, 0.503167, 0.183931</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -2.887614 6.9218265 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -2.887614 6.9218265 A 7.5 7.5 0 1 1 3.02476425 -6.8630024999999995 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.02476425 -6.8630024999999995 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-27" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(224.1103,196.2384) rotate(-45)"><title>0.115981, 0.78686, 0.0971589</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.59515225 4.994424 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.59515225 4.994424 A 7.5 7.5 0 1 1 6.1453515 -4.29937875 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.1453515 -4.29937875 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-28" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(181.5105,148.7153) rotate(-45)"><title>0.112266, 0.810126, 0.077608</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.710187250000001 4.8624855 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.710187250000001 4.8624855 A 7.5 7.5 0 1 1 6.6258592499999995 -3.5139705 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.6258592499999995 -3.5139705 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-29" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(125.3563,101.1922) rotate(-45)"><title>0, 1, 0</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></circle><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-30" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(286.0735,148.7153) rotate(-45)"><title>0.253642, 0.550083, 0.196275</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -0.17160224999999998 7.4980365 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -0.17160224999999998 7.4980365 A 7.5 7.5 0 1 1 2.4839070000000003 -7.07673675 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.4839070000000003 -7.07673675 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-31" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(348.0368,291.2847) rotate(-45)"><title>0.561052, 0.355493, 0.0834546</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.9549195 -2.80697175 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.9549195 -2.80697175 A 7.5 7.5 0 0 1 6.4923322500000005 -3.754947 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.4923322500000005 -3.754947 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-32" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(410.0000,291.2847) rotate(-45)"><title>0.815693, 0.124489, 0.0598175</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 3.00855075 -6.87012525 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 3.00855075 -6.87012525 A 7.5 7.5 0 0 1 6.97648425 -2.75293725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.97648425 -2.75293725 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-33" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(379.0184,243.7616) rotate(-45)"><title>0.59423, 0.307324, 0.0984458</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 1 1 -6.22342875 -4.18556325 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -6.22342875 -4.18556325 A 7.5 7.5 0 0 1 6.1103879999999995 -4.348926 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.1103879999999995 -4.348926 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-34" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(417.7454,196.2384) rotate(-45)"><title>0.361952, 0.45804, 0.180008</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -4.8511995 5.71977825 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -4.8511995 5.71977825 A 7.5 7.5 0 0 1 3.19302375 -6.786353999999999 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.19302375 -6.786353999999999 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-35" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(533.9265,338.8078) rotate(-45)"><title>0.0926844, 0.455654, 0.451662</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.26378025 4.12493175 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.26378025 4.12493175 A 7.5 7.5 0 0 1 -7.1567377500000005 -2.24301225 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.1567377500000005 -2.24301225 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-36" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(510.6903,291.2847) rotate(-45)"><title>0.235822, 0.384821, 0.379357</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.6672202500000001 7.4702625000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.6672202500000001 7.4702625000000005 A 7.5 7.5 0 0 1 -5.44646325 -5.1561645 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.44646325 -5.1561645 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-37" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(595.8897,338.8078) rotate(-45)"><title>0.0196127, 0.928608, 0.0517794</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.4431252500000005 0.921891 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.4431252500000005 0.921891 A 7.5 7.5 0 1 1 7.1065672499999994 -2.3972279999999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 7.1065672499999994 -2.3972279999999997 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-38" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(619.1260,291.2847) rotate(-45)"><title>0.0863165, 0.52717, 0.386514</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.4237635 3.8710800000000005 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.4237635 3.8710800000000005 A 7.5 7.5 0 1 1 -5.6727472500000005 -4.9061122500000005 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -5.6727472500000005 -4.9061122500000005 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-39" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(564.9081,243.7616) rotate(-45)"><title>0.146093, 0.431211, 0.422696</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 4.5560025 5.95758675 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5560025 5.95758675 A 7.5 7.5 0 0 1 -6.63255525 -3.501315 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -6.63255525 -3.501315 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-40" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(719.8162,338.8078) rotate(-45)"><title>0.00762997, 0.00919954, 0.98317</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.49138325 0.35941649999999997 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.49138325 0.35941649999999997 A 7.5 7.5 0 0 1 7.458108 0.791595 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 7.458108 0.791595 A 7.5 7.5 0 1 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-41" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(743.0524,291.2847) rotate(-45)"><title>0.030998, 0.0456461, 0.923356</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 7.35819675 1.4515305 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 7.35819675 1.4515305 A 7.5 7.5 0 0 1 6.647019 3.4737787499999997 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 6.647019 3.4737787499999997 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-42" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(708.1981,243.7616) rotate(-45)"><title>0.0793141, 0.147976, 0.77271</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 6.5878095 3.5847967499999998 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 6.5878095 3.5847967499999998 A 7.5 7.5 0 0 1 1.0665375 7.423779 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 1.0665375 7.423779 A 7.5 7.5 0 1 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-43" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(636.5531,196.2384) rotate(-45)"><title>0.146397, 0.367343, 0.48626</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 4.5445905 5.9662965 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 4.5445905 5.9662965 A 7.5 7.5 0 0 1 -7.472067 -0.64669725 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -7.472067 -0.64669725 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-44" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(527.1493,148.7153) rotate(-45)"><title>0.229273, 0.500954, 0.269773</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 0.9739889999999999 7.43648775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 0.9739889999999999 7.43648775 A 7.5 7.5 0 1 1 -0.92939625 -7.44219225 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L -0.92939625 -7.44219225 A 7.5 7.5 0 0 1 7.5 0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-45" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(406.6114,101.1922) rotate(-45)"><title>0.191342, 0.625384, 0.183274</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 2.70202425 6.99636075 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 2.70202425 6.99636075 A 7.5 7.5 0 1 1 3.05308875 -6.850449 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 3.05308875 -6.850449 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-46" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.5" transform="translate(265.9839,53.6691) rotate(-45)"><title>0.11456, 0.774087, 0.111353</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 5.639514 4.9442775 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L 5.639514 4.9442775 A 7.5 7.5 0 1 1 5.7379965 -4.829637 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 5.7379965 -4.829637 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g><g class="toyplot-mark-Text" id="t592ddae4217e4e829ef03dbd653763dc"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(125.35634244733303,101.19218910585815)"><text x="-6.672000000000001" y="-12.934000000000001" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">29</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-144.31199999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">One missing tip; internal node 29 fixed to B</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t45000710a43042b9b6405ec4dbffe944";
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
        })(modules["toyplot.coordinates.Axis"],"tbfffccd8343242c699e93c4546755784",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0220588235294117, "min": -0.022058823529411766}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 340.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


A fixed internal observation propagates evidence both toward the root and toward descendants. The missing tip can now have a nontrivial posterior instead of a solid observed-state pie. Inspect the probability table when differences are visually subtle.

For irreversible evolution, the [discrete fitting notebook](pcm-fit-discrete.md) demonstrates a model in which a state present at the root cannot be regained after loss. For complete branch histories, use [stochastic mapping](pcm-stochastic-mapping.md): node marginals alone do not specify the timing or number of changes along branches. Impossible observations have no posterior and produce an explicit diagnostic.

## Continuous reconstruction: means and conditional uncertainty

A continuous reconstruction returns a conditional mean and variance rather than a probability for each category. We simulate a BM trait on the same tree and plot its observed tips before fitting. The diffusion rate is 0.7 trait² per time unit, and the root starts at 0.4. As before, the fitter sees only the tip observations.


```python
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, root_state=0.4,
    tips_only=True, name='trait', seed=81)
tree.set_node_data('trait', y, inplace=True)
trait_map = toyplot.color.brewer.map('BlueRed', domain_min=y.min(), domain_max=y.max())
# Reserve space to the right for the trait color scale.
canvas = toyplot.Canvas(width=820, height=420)
axes = canvas.cartesian(bounds=(50, 700, 50, 365))
_, axes, mark = tree.draw(axes=axes, width=820, height=420, layout='d', tip_labels=False,
    node_colors=('trait', trait_map), node_sizes=12, node_mask=(True, False, False),
    scale_bar=True, label='Continuous observations before reconstruction')
canvas.color_scale(trait_map, x1=785, y1=80, x2=785, y2=280, label='Trait')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="teca14c89f10a45949ada74404da7d9c0" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="420.0px" viewBox="0 0 820.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t212e2eccb2674a65824897f0f9eeaadc"><g class="toyplot-coordinates-Cartesian" id="tc7b5544082c24ca4bc321dbcb2c92ab9"><clipPath id="t832e6d9e8ac34b24ae64d0ca4fb20db7"><rect x="34.83082706766917" y="50.0" width="650.0" height="315.0"></rect></clipPath><g clip-path="url(#t832e6d9e8ac34b24ae64d0ca4fb20db7)"></g><g class="toyplot-coordinates-Axis" id="t0a7594a5daec40019530ae20ecd2ccd2" transform="translate(34.83082706766917,365.0)rotate(-90.0)"><line x1="7.15909090909091" y1="0" x2="307.8409090909091" y2="0" style=""></line><g><line x1="7.15909090909091" y1="0" x2="7.15909090909091" y2="5.0" style=""></line><line x1="82.32954545454547" y1="0" x2="82.32954545454547" y2="5.0" style=""></line><line x1="157.50000000000003" y1="0" x2="157.50000000000003" y2="5.0" style=""></line><line x1="232.6704545454546" y1="0" x2="232.6704545454546" y2="5.0" style=""></line><line x1="307.8409090909091" y1="0" x2="307.8409090909091" y2="5.0" style=""></line></g><g><g transform="translate(7.15909090909091,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(82.32954545454547,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(157.50000000000003,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.6704545454546,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(307.8409090909091,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t601de0513d9a481ba814821decd4c0cb"><clipPath id="tab7ff887f17b43adb89dcb68da6916e7"><rect x="40.0" y="40.0" width="670.0" height="335.0"></rect></clipPath><g clip-path="url(#tab7ff887f17b43adb89dcb68da6916e7)"><g class="toytree-mark-Toytree" id="td90b92d7be59467287b3a5aff48274ca"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 71.1 143.1 L 57.3 143.1 L 57.3 357.8" id="24,0" style=""></path><path d="M 71.1 143.1 L 85.0 143.1 L 85.0 357.8" id="24,1" style=""></path><path d="M 133.3 186.0 L 112.6 186.0 L 112.6 357.8" id="26,2" style=""></path><path d="M 154.0 229.0 L 140.2 229.0 L 140.2 357.8" id="25,3" style=""></path><path d="M 154.0 229.0 L 167.8 229.0 L 167.8 357.8" id="25,4" style=""></path><path d="M 209.3 186.0 L 195.4 186.0 L 195.4 357.8" id="27,5" style=""></path><path d="M 209.3 186.0 L 223.1 186.0 L 223.1 357.8" id="27,6" style=""></path><path d="M 264.5 143.1 L 250.7 143.1 L 250.7 357.8" id="30,7" style=""></path><path d="M 264.5 143.1 L 278.3 143.1 L 278.3 357.8" id="30,8" style=""></path><path d="M 319.8 271.9 L 305.9 271.9 L 305.9 357.8" id="31,9" style=""></path><path d="M 319.8 271.9 L 333.6 271.9 L 333.6 357.8" id="31,10" style=""></path><path d="M 375.0 271.9 L 361.2 271.9 L 361.2 357.8" id="32,11" style=""></path><path d="M 375.0 271.9 L 388.8 271.9 L 388.8 357.8" id="32,12" style=""></path><path d="M 381.9 186.0 L 416.4 186.0 L 416.4 357.8" id="34,13" style=""></path><path d="M 464.8 271.9 L 444.1 271.9 L 444.1 357.8" id="36,14" style=""></path><path d="M 485.5 314.9 L 471.7 314.9 L 471.7 357.8" id="35,15" style=""></path><path d="M 485.5 314.9 L 499.3 314.9 L 499.3 357.8" id="35,16" style=""></path><path d="M 540.7 314.9 L 526.9 314.9 L 526.9 357.8" id="37,17" style=""></path><path d="M 540.7 314.9 L 554.6 314.9 L 554.6 357.8" id="37,18" style=""></path><path d="M 561.5 271.9 L 582.2 271.9 L 582.2 357.8" id="38,19" style=""></path><path d="M 640.9 229.0 L 609.8 229.0 L 609.8 357.8" id="42,20" style=""></path><path d="M 651.2 314.9 L 637.4 314.9 L 637.4 357.8" id="40,21" style=""></path><path d="M 651.2 314.9 L 665.0 314.9 L 665.0 357.8" id="40,22" style=""></path><path d="M 672.0 271.9 L 692.7 271.9 L 692.7 357.8" id="41,23" style=""></path><path d="M 121.2 100.1 L 71.1 100.1 L 71.1 143.1" id="29,24" style=""></path><path d="M 133.3 186.0 L 154.0 186.0 L 154.0 229.0" id="26,25" style=""></path><path d="M 171.3 143.1 L 133.3 143.1 L 133.3 186.0" id="28,26" style=""></path><path d="M 171.3 143.1 L 209.3 143.1 L 209.3 186.0" id="28,27" style=""></path><path d="M 121.2 100.1 L 171.3 100.1 L 171.3 143.1" id="29,28" style=""></path><path d="M 246.6 57.2 L 121.2 57.2 L 121.2 100.1" id="46,29" style=""></path><path d="M 372.0 100.1 L 264.5 100.1 L 264.5 143.1" id="45,30" style=""></path><path d="M 347.4 229.0 L 319.8 229.0 L 319.8 271.9" id="33,31" style=""></path><path d="M 347.4 229.0 L 375.0 229.0 L 375.0 271.9" id="33,32" style=""></path><path d="M 381.9 186.0 L 347.4 186.0 L 347.4 229.0" id="34,33" style=""></path><path d="M 479.5 143.1 L 381.9 143.1 L 381.9 186.0" id="44,34" style=""></path><path d="M 464.8 271.9 L 485.5 271.9 L 485.5 314.9" id="36,35" style=""></path><path d="M 513.1 229.0 L 464.8 229.0 L 464.8 271.9" id="39,36" style=""></path><path d="M 561.5 271.9 L 540.7 271.9 L 540.7 314.9" id="38,37" style=""></path><path d="M 513.1 229.0 L 561.5 229.0 L 561.5 271.9" id="39,38" style=""></path><path d="M 577.0 186.0 L 513.1 186.0 L 513.1 229.0" id="43,39" style=""></path><path d="M 672.0 271.9 L 651.2 271.9 L 651.2 314.9" id="41,40" style=""></path><path d="M 640.9 229.0 L 672.0 229.0 L 672.0 271.9" id="42,41" style=""></path><path d="M 577.0 186.0 L 640.9 186.0 L 640.9 229.0" id="43,42" style=""></path><path d="M 479.5 143.1 L 577.0 143.1 L 577.0 186.0" id="44,43" style=""></path><path d="M 372.0 100.1 L 479.5 100.1 L 479.5 143.1" id="45,44" style=""></path><path d="M 246.6 57.2 L 372.0 57.2 L 372.0 100.1" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(34.2%,62.7%,79.2%)" transform="translate(57.3308,357.841)"><circle r="6.0"></circle></g><g id="Node-1" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(84.9542,357.841)"><circle r="6.0"></circle></g><g id="Node-2" style="fill:rgb(98.0%,78.7%,68.8%)" transform="translate(112.578,357.841)"><circle r="6.0"></circle></g><g id="Node-3" style="fill:rgb(93.9%,95.5%,96.3%)" transform="translate(140.201,357.841)"><circle r="6.0"></circle></g><g id="Node-4" style="fill:rgb(97.1%,73.2%,61.8%)" transform="translate(167.824,357.841)"><circle r="6.0"></circle></g><g id="Node-5" style="fill:rgb(97.1%,95.6%,94.8%)" transform="translate(195.448,357.841)"><circle r="6.0"></circle></g><g id="Node-6" style="fill:rgb(97.8%,92.3%,89.0%)" transform="translate(223.071,357.841)"><circle r="6.0"></circle></g><g id="Node-7" style="fill:rgb(91.3%,54.7%,43.3%)" transform="translate(250.695,357.841)"><circle r="6.0"></circle></g><g id="Node-8" style="fill:rgb(97.5%,75.3%,64.6%)" transform="translate(278.318,357.841)"><circle r="6.0"></circle></g><g id="Node-9" style="fill:rgb(77.8%,25.4%,24.4%)" transform="translate(305.941,357.841)"><circle r="6.0"></circle></g><g id="Node-10" style="fill:rgb(97.5%,94.0%,91.9%)" transform="translate(333.565,357.841)"><circle r="6.0"></circle></g><g id="Node-11" style="fill:rgb(98.7%,88.2%,82.0%)" transform="translate(361.188,357.841)"><circle r="6.0"></circle></g><g id="Node-12" style="fill:rgb(91.7%,94.4%,95.9%)" transform="translate(388.812,357.841)"><circle r="6.0"></circle></g><g id="Node-13" style="fill:rgb(97.9%,91.8%,88.2%)" transform="translate(416.435,357.841)"><circle r="6.0"></circle></g><g id="Node-14" style="fill:rgb(76.1%,22.0%,22.8%)" transform="translate(444.059,357.841)"><circle r="6.0"></circle></g><g id="Node-15" style="fill:rgb(94.2%,61.2%,48.3%)" transform="translate(471.682,357.841)"><circle r="6.0"></circle></g><g id="Node-16" style="fill:rgb(98.3%,80.3%,70.9%)" transform="translate(499.305,357.841)"><circle r="6.0"></circle></g><g id="Node-17" style="fill:rgb(98.1%,79.0%,69.2%)" transform="translate(526.929,357.841)"><circle r="6.0"></circle></g><g id="Node-18" style="fill:rgb(98.1%,78.9%,69.1%)" transform="translate(554.552,357.841)"><circle r="6.0"></circle></g><g id="Node-19" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(582.176,357.841)"><circle r="6.0"></circle></g><g id="Node-20" style="fill:rgb(79.7%,88.7%,93.5%)" transform="translate(609.799,357.841)"><circle r="6.0"></circle></g><g id="Node-21" style="fill:rgb(96.0%,66.4%,53.1%)" transform="translate(637.422,357.841)"><circle r="6.0"></circle></g><g id="Node-22" style="fill:rgb(98.2%,79.9%,70.4%)" transform="translate(665.046,357.841)"><circle r="6.0"></circle></g><g id="Node-23" style="fill:rgb(98.0%,91.6%,87.9%)" transform="translate(692.669,357.841)"><circle r="6.0"></circle></g></g></g></g><g transform="translate(375.0,42.0)"><text x="-158.69000000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Continuous observations before reconstruction</text></g></g><g class="toyplot-coordinates-Numberline" id="t682ea38ae0b14142a226e7fb1c654ceb"><clipPath id="tde9c346f6768447788b4735c73cf06f0"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#tde9c346f6768447788b4735c73cf06f0)" transform="translate(785.0,80.0)rotate(90.0)"><g class="toyplot-color-Map" id="t0c4556dbdd4e4ad0a0050add451c6194"><defs><linearGradient id="tb974ff49402042cd9529183b57f9bd4e" x1="0.0" x2="200.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015883"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031765"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.0476190476190476"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206349"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507936"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809526"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111112"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.126984126984127"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015872"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317462"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619052"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920637"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222224"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238104"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.4285714285714286"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174603"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904762"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349215"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206349"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666667"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396826"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047621"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777779"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238096"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698414"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428572"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.873015873015873"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349206"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539684"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269843"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="0.0" y="-5.0" width="200.0" height="10" style="fill:url(#tb974ff49402042cd9529183b57f9bd4e);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t793911ab261e455b91134a81eb3b5fb5" transform="translate(785.0,80.0)rotate(90.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(200.0)" y2="0" style=""></line><g><g transform="translate(9.959000596189552,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(57.114776280769895,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(104.27055196535025,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(151.42632764993058,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(198.58210333451092,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(100.0,22)"><text x="-13.002000000000002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t212e2eccb2674a65824897f0f9eeaadc";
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
        })(modules["toyplot.coordinates.Axis"],"t0a7594a5daec40019530ae20ecd2ccd2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0476190476190474, "min": -0.047619047619047616}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 315.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t793911ab261e455b91134a81eb3b5fb5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0300683563127717, "min": -1.2111936544699038}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
continuous = tree.pcm.infer_ancestral_states_continuous_ml('trait', model='BM', inplace=True)
continuous['data'].tail()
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
      <th>trait_anc</th>
      <th>trait_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>42</th>
      <td>1.249381</td>
      <td>0.099557</td>
    </tr>
    <tr>
      <th>43</th>
      <td>1.444232</td>
      <td>0.092423</td>
    </tr>
    <tr>
      <th>44</th>
      <td>1.323315</td>
      <td>0.092108</td>
    </tr>
    <tr>
      <th>45</th>
      <td>1.226618</td>
      <td>0.077556</td>
    </tr>
    <tr>
      <th>46</th>
      <td>0.986232</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



The reconstructed means below use the same color scale as the observed traits. The following interval plot provides another view: error bars are the conditional Gaussian mean plus or minus 1.96 standard deviations. They summarize uncertainty in the unobserved node state while holding fitted parameters fixed. They do not include uncertainty in those estimated parameters.

The root is conditioned at its fitted mean, so its reported conditional variance is zero. This is a modeling convention, not proof that the ancestral root state is known. The OU default similarly conditions the root at the fitted optimum; complete finite tip observations are required for these continuous fits.


```python
# Reserve space to the right for the trait color scale.
canvas = toyplot.Canvas(width=820, height=420)
axes = canvas.cartesian(bounds=(50, 700, 50, 365))
_, axes, mark = tree.draw(axes=axes, width=820, height=420, layout='d', tip_labels=False,
    node_colors=('trait_anc', trait_map), node_sizes=12, node_mask=False,
    scale_bar=True, label='Conditional ancestral means on the original trait scale')
canvas.color_scale(trait_map, x1=785, y1=80, x2=785, y2=280, label='Trait')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="teb0a6934e5d941fb87b2313170b07c79" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="420.0px" viewBox="0 0 820.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb91cadc7de844f70b2b193566a728b25"><g class="toyplot-coordinates-Cartesian" id="tce93d16c2f374ed39cb8d156e1ed1a03"><clipPath id="t1e49b1dd564b40cbb5820c2851eed3cd"><rect x="34.83082706766917" y="50.0" width="650.0" height="315.0"></rect></clipPath><g clip-path="url(#t1e49b1dd564b40cbb5820c2851eed3cd)"></g><g class="toyplot-coordinates-Axis" id="tf317e37aa7b2419993fef59e44628b03" transform="translate(34.83082706766917,365.0)rotate(-90.0)"><line x1="7.15909090909091" y1="0" x2="307.8409090909091" y2="0" style=""></line><g><line x1="7.15909090909091" y1="0" x2="7.15909090909091" y2="5.0" style=""></line><line x1="82.32954545454547" y1="0" x2="82.32954545454547" y2="5.0" style=""></line><line x1="157.50000000000003" y1="0" x2="157.50000000000003" y2="5.0" style=""></line><line x1="232.6704545454546" y1="0" x2="232.6704545454546" y2="5.0" style=""></line><line x1="307.8409090909091" y1="0" x2="307.8409090909091" y2="5.0" style=""></line></g><g><g transform="translate(7.15909090909091,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(82.32954545454547,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(157.50000000000003,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.6704545454546,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(307.8409090909091,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb0be04e3a6e64dc1ade9040363002ebd"><clipPath id="ta7a69316f5a04b81abce09870be10c50"><rect x="40.0" y="40.0" width="670.0" height="335.0"></rect></clipPath><g clip-path="url(#ta7a69316f5a04b81abce09870be10c50)"><g class="toytree-mark-Toytree" id="t3dce72cfcfd240ee902e5dcf8bb66d18"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 71.1 143.1 L 57.3 143.1 L 57.3 357.8" id="24,0" style=""></path><path d="M 71.1 143.1 L 85.0 143.1 L 85.0 357.8" id="24,1" style=""></path><path d="M 133.3 186.0 L 112.6 186.0 L 112.6 357.8" id="26,2" style=""></path><path d="M 154.0 229.0 L 140.2 229.0 L 140.2 357.8" id="25,3" style=""></path><path d="M 154.0 229.0 L 167.8 229.0 L 167.8 357.8" id="25,4" style=""></path><path d="M 209.3 186.0 L 195.4 186.0 L 195.4 357.8" id="27,5" style=""></path><path d="M 209.3 186.0 L 223.1 186.0 L 223.1 357.8" id="27,6" style=""></path><path d="M 264.5 143.1 L 250.7 143.1 L 250.7 357.8" id="30,7" style=""></path><path d="M 264.5 143.1 L 278.3 143.1 L 278.3 357.8" id="30,8" style=""></path><path d="M 319.8 271.9 L 305.9 271.9 L 305.9 357.8" id="31,9" style=""></path><path d="M 319.8 271.9 L 333.6 271.9 L 333.6 357.8" id="31,10" style=""></path><path d="M 375.0 271.9 L 361.2 271.9 L 361.2 357.8" id="32,11" style=""></path><path d="M 375.0 271.9 L 388.8 271.9 L 388.8 357.8" id="32,12" style=""></path><path d="M 381.9 186.0 L 416.4 186.0 L 416.4 357.8" id="34,13" style=""></path><path d="M 464.8 271.9 L 444.1 271.9 L 444.1 357.8" id="36,14" style=""></path><path d="M 485.5 314.9 L 471.7 314.9 L 471.7 357.8" id="35,15" style=""></path><path d="M 485.5 314.9 L 499.3 314.9 L 499.3 357.8" id="35,16" style=""></path><path d="M 540.7 314.9 L 526.9 314.9 L 526.9 357.8" id="37,17" style=""></path><path d="M 540.7 314.9 L 554.6 314.9 L 554.6 357.8" id="37,18" style=""></path><path d="M 561.5 271.9 L 582.2 271.9 L 582.2 357.8" id="38,19" style=""></path><path d="M 640.9 229.0 L 609.8 229.0 L 609.8 357.8" id="42,20" style=""></path><path d="M 651.2 314.9 L 637.4 314.9 L 637.4 357.8" id="40,21" style=""></path><path d="M 651.2 314.9 L 665.0 314.9 L 665.0 357.8" id="40,22" style=""></path><path d="M 672.0 271.9 L 692.7 271.9 L 692.7 357.8" id="41,23" style=""></path><path d="M 121.2 100.1 L 71.1 100.1 L 71.1 143.1" id="29,24" style=""></path><path d="M 133.3 186.0 L 154.0 186.0 L 154.0 229.0" id="26,25" style=""></path><path d="M 171.3 143.1 L 133.3 143.1 L 133.3 186.0" id="28,26" style=""></path><path d="M 171.3 143.1 L 209.3 143.1 L 209.3 186.0" id="28,27" style=""></path><path d="M 121.2 100.1 L 171.3 100.1 L 171.3 143.1" id="29,28" style=""></path><path d="M 246.6 57.2 L 121.2 57.2 L 121.2 100.1" id="46,29" style=""></path><path d="M 372.0 100.1 L 264.5 100.1 L 264.5 143.1" id="45,30" style=""></path><path d="M 347.4 229.0 L 319.8 229.0 L 319.8 271.9" id="33,31" style=""></path><path d="M 347.4 229.0 L 375.0 229.0 L 375.0 271.9" id="33,32" style=""></path><path d="M 381.9 186.0 L 347.4 186.0 L 347.4 229.0" id="34,33" style=""></path><path d="M 479.5 143.1 L 381.9 143.1 L 381.9 186.0" id="44,34" style=""></path><path d="M 464.8 271.9 L 485.5 271.9 L 485.5 314.9" id="36,35" style=""></path><path d="M 513.1 229.0 L 464.8 229.0 L 464.8 271.9" id="39,36" style=""></path><path d="M 561.5 271.9 L 540.7 271.9 L 540.7 314.9" id="38,37" style=""></path><path d="M 513.1 229.0 L 561.5 229.0 L 561.5 271.9" id="39,38" style=""></path><path d="M 577.0 186.0 L 513.1 186.0 L 513.1 229.0" id="43,39" style=""></path><path d="M 672.0 271.9 L 651.2 271.9 L 651.2 314.9" id="41,40" style=""></path><path d="M 640.9 229.0 L 672.0 229.0 L 672.0 271.9" id="42,41" style=""></path><path d="M 577.0 186.0 L 640.9 186.0 L 640.9 229.0" id="43,42" style=""></path><path d="M 479.5 143.1 L 577.0 143.1 L 577.0 186.0" id="44,43" style=""></path><path d="M 372.0 100.1 L 479.5 100.1 L 479.5 143.1" id="45,44" style=""></path><path d="M 246.6 57.2 L 372.0 57.2 L 372.0 100.1" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(34.2%,62.7%,79.2%)" transform="translate(57.3308,357.841)"><circle r="6.0"></circle></g><g id="Node-1" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(84.9542,357.841)"><circle r="6.0"></circle></g><g id="Node-2" style="fill:rgb(98.0%,78.7%,68.8%)" transform="translate(112.578,357.841)"><circle r="6.0"></circle></g><g id="Node-3" style="fill:rgb(93.9%,95.5%,96.3%)" transform="translate(140.201,357.841)"><circle r="6.0"></circle></g><g id="Node-4" style="fill:rgb(97.1%,73.2%,61.8%)" transform="translate(167.824,357.841)"><circle r="6.0"></circle></g><g id="Node-5" style="fill:rgb(97.1%,95.6%,94.8%)" transform="translate(195.448,357.841)"><circle r="6.0"></circle></g><g id="Node-6" style="fill:rgb(97.8%,92.3%,89.0%)" transform="translate(223.071,357.841)"><circle r="6.0"></circle></g><g id="Node-7" style="fill:rgb(91.3%,54.7%,43.3%)" transform="translate(250.695,357.841)"><circle r="6.0"></circle></g><g id="Node-8" style="fill:rgb(97.5%,75.3%,64.6%)" transform="translate(278.318,357.841)"><circle r="6.0"></circle></g><g id="Node-9" style="fill:rgb(77.8%,25.4%,24.4%)" transform="translate(305.941,357.841)"><circle r="6.0"></circle></g><g id="Node-10" style="fill:rgb(97.5%,94.0%,91.9%)" transform="translate(333.565,357.841)"><circle r="6.0"></circle></g><g id="Node-11" style="fill:rgb(98.7%,88.2%,82.0%)" transform="translate(361.188,357.841)"><circle r="6.0"></circle></g><g id="Node-12" style="fill:rgb(91.7%,94.4%,95.9%)" transform="translate(388.812,357.841)"><circle r="6.0"></circle></g><g id="Node-13" style="fill:rgb(97.9%,91.8%,88.2%)" transform="translate(416.435,357.841)"><circle r="6.0"></circle></g><g id="Node-14" style="fill:rgb(76.1%,22.0%,22.8%)" transform="translate(444.059,357.841)"><circle r="6.0"></circle></g><g id="Node-15" style="fill:rgb(94.2%,61.2%,48.3%)" transform="translate(471.682,357.841)"><circle r="6.0"></circle></g><g id="Node-16" style="fill:rgb(98.3%,80.3%,70.9%)" transform="translate(499.305,357.841)"><circle r="6.0"></circle></g><g id="Node-17" style="fill:rgb(98.1%,79.0%,69.2%)" transform="translate(526.929,357.841)"><circle r="6.0"></circle></g><g id="Node-18" style="fill:rgb(98.1%,78.9%,69.1%)" transform="translate(554.552,357.841)"><circle r="6.0"></circle></g><g id="Node-19" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(582.176,357.841)"><circle r="6.0"></circle></g><g id="Node-20" style="fill:rgb(79.7%,88.7%,93.5%)" transform="translate(609.799,357.841)"><circle r="6.0"></circle></g><g id="Node-21" style="fill:rgb(96.0%,66.4%,53.1%)" transform="translate(637.422,357.841)"><circle r="6.0"></circle></g><g id="Node-22" style="fill:rgb(98.2%,79.9%,70.4%)" transform="translate(665.046,357.841)"><circle r="6.0"></circle></g><g id="Node-23" style="fill:rgb(98.0%,91.6%,87.9%)" transform="translate(692.669,357.841)"><circle r="6.0"></circle></g><g id="Node-24" style="fill:rgb(72.5%,85.0%,91.4%)" transform="translate(71.1425,143.068)"><circle r="6.0"></circle></g><g id="Node-25" style="fill:rgb(98.1%,91.2%,87.1%)" transform="translate(154.013,228.977)"><circle r="6.0"></circle></g><g id="Node-26" style="fill:rgb(97.8%,92.5%,89.4%)" transform="translate(133.295,186.023)"><circle r="6.0"></circle></g><g id="Node-27" style="fill:rgb(97.1%,95.6%,94.6%)" transform="translate(209.26,186.023)"><circle r="6.0"></circle></g><g id="Node-28" style="fill:rgb(97.0%,96.4%,96.0%)" transform="translate(171.277,143.068)"><circle r="6.0"></circle></g><g id="Node-29" style="fill:rgb(91.1%,94.1%,95.8%)" transform="translate(121.21,100.114)"><circle r="6.0"></circle></g><g id="Node-30" style="fill:rgb(98.9%,84.0%,75.7%)" transform="translate(264.506,143.068)"><circle r="6.0"></circle></g><g id="Node-31" style="fill:rgb(97.8%,77.1%,66.9%)" transform="translate(319.753,271.932)"><circle r="6.0"></circle></g><g id="Node-32" style="fill:rgb(98.3%,90.3%,85.6%)" transform="translate(375,271.932)"><circle r="6.0"></circle></g><g id="Node-33" style="fill:rgb(99.2%,86.1%,78.5%)" transform="translate(347.377,228.977)"><circle r="6.0"></circle></g><g id="Node-34" style="fill:rgb(99.0%,86.8%,79.6%)" transform="translate(381.906,186.023)"><circle r="6.0"></circle></g><g id="Node-35" style="fill:rgb(96.1%,67.1%,54.0%)" transform="translate(485.494,314.886)"><circle r="6.0"></circle></g><g id="Node-36" style="fill:rgb(92.5%,57.5%,45.4%)" transform="translate(464.776,271.932)"><circle r="6.0"></circle></g><g id="Node-37" style="fill:rgb(96.7%,70.8%,58.7%)" transform="translate(540.74,314.886)"><circle r="6.0"></circle></g><g id="Node-38" style="fill:rgb(89.9%,51.5%,40.8%)" transform="translate(561.458,271.932)"><circle r="6.0"></circle></g><g id="Node-39" style="fill:rgb(95.6%,64.6%,50.9%)" transform="translate(513.117,228.977)"><circle r="6.0"></circle></g><g id="Node-40" style="fill:rgb(97.8%,77.6%,67.4%)" transform="translate(651.234,314.886)"><circle r="6.0"></circle></g><g id="Node-41" style="fill:rgb(99.2%,86.2%,78.5%)" transform="translate(671.952,271.932)"><circle r="6.0"></circle></g><g id="Node-42" style="fill:rgb(98.7%,88.1%,81.8%)" transform="translate(640.875,228.977)"><circle r="6.0"></circle></g><g id="Node-43" style="fill:rgb(98.3%,80.4%,71.0%)" transform="translate(576.996,186.023)"><circle r="6.0"></circle></g><g id="Node-44" style="fill:rgb(99.2%,86.1%,78.5%)" transform="translate(479.451,143.068)"><circle r="6.0"></circle></g><g id="Node-45" style="fill:rgb(98.6%,88.7%,82.8%)" transform="translate(371.979,100.114)"><circle r="6.0"></circle></g><g id="Node-46" style="fill:rgb(97.3%,94.9%,93.5%)" transform="translate(246.594,57.1591)"><circle r="6.0"></circle></g></g></g></g><g transform="translate(375.0,42.0)"><text x="-180.11" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral means on the original trait scale</text></g></g><g class="toyplot-coordinates-Numberline" id="t0591143d55d24d18903042a437847f56"><clipPath id="t6e99f3b0b3724bee8758f95189a075d9"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#t6e99f3b0b3724bee8758f95189a075d9)" transform="translate(785.0,80.0)rotate(90.0)"><g class="toyplot-color-Map" id="ta0d207e2e0c84612b3308074475b0aad"><defs><linearGradient id="td189d4df912e4926a4d7edd89db42b40" x1="0.0" x2="200.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015883"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031765"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.0476190476190476"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206349"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507936"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809526"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111112"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.126984126984127"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015872"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317462"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619052"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920637"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222224"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238104"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.4285714285714286"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174603"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904762"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349215"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206349"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666667"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396826"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047621"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777779"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238096"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698414"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428572"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.873015873015873"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349206"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539684"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269843"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="0.0" y="-5.0" width="200.0" height="10" style="fill:url(#td189d4df912e4926a4d7edd89db42b40);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t57812e2631554fa39554b14b82eff8a7" transform="translate(785.0,80.0)rotate(90.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(200.0)" y2="0" style=""></line><g><g transform="translate(9.959000596189552,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(57.114776280769895,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(104.27055196535025,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(151.42632764993058,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(198.58210333451092,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(100.0,22)"><text x="-13.002000000000002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tb91cadc7de844f70b2b193566a728b25";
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
        })(modules["toyplot.coordinates.Axis"],"tf317e37aa7b2419993fef59e44628b03",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0476190476190474, "min": -0.047619047619047616}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 315.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t57812e2631554fa39554b14b82eff8a7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0300683563127717, "min": -1.2111936544699038}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
ancestral = continuous['data'].iloc[tree.ntips:]
means = ancestral['trait_anc'].to_numpy()
sds = np.sqrt(ancestral['trait_anc_var'].to_numpy())
node_indices = ancestral.index.to_numpy()
canvas = toyplot.Canvas(width=720, height=350)
axes = canvas.cartesian(xlabel='Internal node index', ylabel='Trait value',
                        label='Conditional means and 95% Gaussian intervals')
for node_idx, mean, sd in zip(node_indices, means, sds):
    axes.plot([node_idx, node_idx], [mean - 1.96 * sd, mean + 1.96 * sd], color='#3288bd')
axes.scatterplot(node_indices, means, color='#3288bd', size=6)
display(canvas, include=["text/html"])
```


<div class="toyplot" id="t08691a3457994e23bb658a7be0903713" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="720.0px" height="350.0px" viewBox="0 0 720.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t13affe2ff8744b1aaffff088bafafef4"><g class="toyplot-coordinates-Cartesian" id="t7fd85a4542d947d8b49207634e06e191"><clipPath id="t7cfd162ef3ba4ec1afaac2148febee73"><rect x="40.0" y="40.0" width="640.0" height="270.0"></rect></clipPath><g clip-path="url(#t7cfd162ef3ba4ec1afaac2148febee73)"><g class="toyplot-mark-Plot" style="fill:none" id="t81578370cc854aa69ccf6625684cd1e9"><g class="toyplot-Series"><path d="M 52.97124600638975 300.0 L 52.97124600638975 192.83625073294908" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf7e7dd1ba59744c9873408e08d36f78a"><g class="toyplot-Series"><path d="M 80.88295091489977 238.33058752306053 L 80.88295091489977 136.17617639850656" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t140e6b34f4344e6eadcbdd7045973fd8"><g class="toyplot-Series"><path d="M 108.79465582340978 241.23294781764145 L 108.79465582340978 140.74859937002998" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tdf278a5c78bd45f39e642422c9d72abf"><g class="toyplot-Series"><path d="M 136.7063607319198 253.28135462187578 L 136.7063607319198 146.22119527682864" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t8fbe19d679ec4309992b10a4a142abd6"><g class="toyplot-Series"><path d="M 164.61806564042985 248.9240870802618 L 164.61806564042985 155.18077029524326" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t8c3aef96f2f34653b92cd1edac8cc4fd"><g class="toyplot-Series"><path d="M 192.52977054893984 256.1607520488413 L 192.52977054893984 174.66972299129813" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t050549195eae482eb4902a3df24826d4"><g class="toyplot-Series"><path d="M 220.44147545744988 222.90641511229234 L 220.44147545744988 116.27532099666143" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t991e9a85f58742f7a048fc3c0e593bd7"><g class="toyplot-Series"><path d="M 248.35318036595987 203.15344810228657 L 248.35318036595987 115.72196991436948" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t168304c463ac46ea850d894eec68b7b6"><g class="toyplot-Series"><path d="M 276.2648852744699 228.48274781704677 L 276.2648852744699 141.05126962912973" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t96e3771681e94b278b47daff8741c26f"><g class="toyplot-Series"><path d="M 304.1765901829799 217.47195505033324 L 304.1765901829799 128.5422096816169" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t13a24cf0b11945aeb6ebccc3c3fe2653"><g class="toyplot-Series"><path d="M 332.08829509148995 222.15954507164417 L 332.08829509148995 127.47351366137374" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7601df2e92a9488698ebd76ca8530481"><g class="toyplot-Series"><path d="M 359.99999999999994 178.3426271467328 L 359.99999999999994 111.0338898942438" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tec1f1b25e11441a5898b89b1eda571d9"><g class="toyplot-Series"><path d="M 387.91170490850993 173.98099366776728 L 387.91170490850993 91.69269472439868" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tcc58b4d77cf047c38632d4d8febf919f"><g class="toyplot-Series"><path d="M 415.82340981702 183.7128658779148 L 415.82340981702 116.40412862542581" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t16f08d35faa3461682bab42934438a53"><g class="toyplot-Series"><path d="M 443.73511472552997 167.1239386920208 L 443.73511472552997 84.8356397486522" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="te271f9adaf224346a3a2358f417f5b4e"><g class="toyplot-Series"><path d="M 471.64681963404 183.50949007215664 L 471.64681963404 98.47895013030231" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t6af101fb176441a5bbd987870ae6da92"><g class="toyplot-Series"><path d="M 499.55852454255006 193.82653573759995 L 499.55852454255006 126.34081400656308" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t82b100c105654ac0bbe5b51e1064708a"><g class="toyplot-Series"><path d="M 527.47022945106 214.91795399446215 L 527.47022945106 131.33522320452994" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="td03aa7eb9486417bb57e00211b78f9b1"><g class="toyplot-Series"><path d="M 555.3819343595701 223.84672382378758 L 555.3819343595701 133.0825734669191" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7c6a8b14ef9c4412b54e6681dca00ce7"><g class="toyplot-Series"><path d="M 583.2936392680801 207.89189572290272 L 583.2936392680801 120.44015805163525" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t1e08f65541f2470ca1c2994835632e6e"><g class="toyplot-Series"><path d="M 611.2053441765901 216.6903552369808 L 611.2053441765901 129.38806859346732" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2c935e710beb40a3ba503387463b4c5b"><g class="toyplot-Series"><path d="M 639.1170490851001 220.18999530910298 L 639.1170490851001 140.08016367468565" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2d55ae4ccec64d9ea909d34fcd92c16a"><g class="toyplot-Series"><path d="M 667.0287539936102 197.77515850598198 L 667.0287539936102 197.77515850598198" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tb131d02f42e74f60a02c22e1c033e895"><g class="toyplot-Series"><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.97124600638975, 246.41812536647456)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(80.88295091489977, 187.2533819607835)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(108.79465582340978, 190.9907735938357)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(136.7063607319198, 199.75127494935222)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(164.61806564042985, 202.05242868775252)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(192.52977054893984, 215.41523752006972)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(220.44147545744988, 169.5908680544769)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(248.35318036595987, 159.43770900832806)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.2648852744699, 184.76700872308822)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(304.1765901829799, 173.00708236597507)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(332.08829509148995, 174.81652936650895)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(359.99999999999994, 144.68825852048832)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(387.91170490850993, 132.83684419608298)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(415.82340981702, 150.0584972516703)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(443.73511472552997, 125.9797892203365)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(471.64681963404, 140.99422010122944)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(499.55852454255006, 160.08367487208153)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(527.47022945106, 173.12658859949605)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(555.3819343595701, 178.46464864535335)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(583.2936392680801, 164.166026887269)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(611.2053441765901, 173.0392119152241)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(639.1170490851001, 180.13507949189432)"><circle r="3.0"></circle></g><g style="fill:rgb(19.6%,53.3%,74.1%);fill-opacity:1.0;opacity:1.0;stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(667.0287539936102, 197.77515850598198)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t1cc240337cde42e2968f73a6b5f440ef" transform="translate(50.0,300.0)translate(0,10.0)"><line x1="2.971246006389751" y1="0" x2="617.0287539936102" y2="0" style=""></line><g><g transform="translate(30.88295091489977,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">25</text></g><g transform="translate(170.44147545744985,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30</text></g><g transform="translate(309.99999999999994,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">35</text></g><g transform="translate(449.55852454255,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(589.1170490851001,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">45</text></g></g><g transform="translate(310.0,22)"><text x="-55.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Internal node index</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tca797d22b9f349c6ad1f92b9ba16778f" transform="translate(50.0,300.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="215.1643602513478" y2="0" style=""></line><g><g transform="translate(29.8527547200838,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(103.2351698133892,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(176.6175849066946,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(250.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(125.0,-22)"><text x="-30.012" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(360.0,42.0)"><text x="-157.16400000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional means and 95% Gaussian intervals</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t08691a3457994e23bb658a7be0903713";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t13affe2ff8744b1aaffff088bafafef4";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t81578370cc854aa69ccf6625684cd1e9","data","plot data",["x", "y0"],[[24.0, 24.0], [-0.4068107418122743, 1.0535357067311906]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf7e7dd1ba59744c9873408e08d36f78a","data","plot data",["x", "y0"],[[25.0, 25.0], [0.4335733256584826, 1.8256563062290343]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t140e6b34f4344e6eadcbdd7045973fd8","data","plot data",["x", "y0"],[[26.0, 26.0], [0.39402215674573193, 1.7633467874470532]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdf278a5c78bd45f39e642422c9d72abf","data","plot data",["x", "y0"],[[27.0, 27.0], [0.2298355898561738, 1.6887703933635345]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8fbe19d679ec4309992b10a4a142abd6","data","plot data",["x", "y0"],[[28.0, 28.0], [0.28921313331905507, 1.5666760877043036]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8c3aef96f2f34653b92cd1edac8cc4fd","data","plot data",["x", "y0"],[[29.0, 29.0], [0.19059734151964258, 1.3010953941379397]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t050549195eae482eb4902a3df24826d4","data","plot data",["x", "y0"],[[30.0, 30.0], [0.643762270668761, 2.096850098046069]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t991e9a85f58742f7a048fc3c0e593bd7","data","plot data",["x", "y0"],[[31.0, 31.0], [0.9129407514381652, 2.1043907476906516]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t168304c463ac46ea850d894eec68b7b6","data","plot data",["x", "y0"],[[32.0, 32.0], [0.5677722300348556, 1.7592222262873405]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t96e3771681e94b278b47daff8741c26f","data","plot data",["x", "y0"],[[33.0, 33.0], [0.7178189783288894, 1.929686225483982]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t13a24cf0b11945aeb6ebccc3c3fe2653","data","plot data",["x", "y0"],[[34.0, 34.0], [0.6539400501776331, 1.9442496058099676]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7601df2e92a9488698ebd76ca8530481","data","plot data",["x", "y0"],[[35.0, 35.0], [1.2510438368164123, 2.1682763531748104]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tec1f1b25e11441a5898b89b1eda571d9","data","plot data",["x", "y0"],[[36.0, 36.0], [1.3104808759683637, 2.4318435190312746]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcc58b4d77cf047c38632d4d8febf919f","data","plot data",["x", "y0"],[[37.0, 37.0], [1.1778622888344636, 2.0950948051928617]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t16f08d35faa3461682bab42934438a53","data","plot data",["x", "y0"],[[38.0, 38.0], [1.4039236301626454, 2.5252862732255563]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te271f9adaf224346a3a2358f417f5b4e","data","plot data",["x", "y0"],[[39.0, 39.0], [1.1806337403531906, 2.339365567777218]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6af101fb176441a5bbd987870ae6da92","data","plot data",["x", "y0"],[[40.0, 40.0], [1.0400408523659903, 1.9596851792149919]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t82b100c105654ac0bbe5b51e1064708a","data","plot data",["x", "y0"],[[41.0, 41.0], [0.7526229712558556, 1.8916251515964337]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td03aa7eb9486417bb57e00211b78f9b1","data","plot data",["x", "y0"],[[42.0, 42.0], [0.6309484553929945, 1.8678135850219704]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7c6a8b14ef9c4412b54e6681dca00ce7","data","plot data",["x", "y0"],[[43.0, 43.0], [0.8483687744244462, 2.0400948515789388]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t1e08f65541f2470ca1c2994835632e6e","data","plot data",["x", "y0"],[[44.0, 44.0], [0.7284700288885996, 1.9181595005761833]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2c935e710beb40a3ba503387463b4c5b","data","plot data",["x", "y0"],[[45.0, 45.0], [0.6807795833278689, 1.7724557230754927]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2d55ae4ccec64d9ea909d34fcd92c16a","data","plot data",["x", "y0"],[[46.0, 46.0], [0.9862320105152361, 0.9862320105152361]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb131d02f42e74f60a02c22e1c033e895","data","point",["x", "y0"],[[24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, 31.0, 32.0, 33.0, 34.0, 35.0, 36.0, 37.0, 38.0, 39.0, 40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0], [0.3233624824594582, 1.1296148159437585, 1.0786844720963926, 0.9593029916098541, 0.9279446105116793, 0.7458463678287912, 1.370306184357415, 1.5086657495644085, 1.163497228161098, 1.3237526019064356, 1.2990948279938004, 1.7096600949956113, 1.8711621974998192, 1.6364785470136627, 1.9646049516941009, 1.7599996540652043, 1.499863015790491, 1.3221240614261447, 1.2493810202074824, 1.4442318130016925, 1.3233147647323915, 1.2266176532016808, 0.9862320105152361]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1cc240337cde42e2968f73a6b5f440ef",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 46.10645161290323, "min": 23.893548387096775}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 620.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tca797d22b9f349c6ad1f92b9ba16778f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -0.4068107418122743}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Regression-conditioned reconstruction

Sometimes the response depends on other traits as well as phylogenetic residuals. `infer_node_states_pgls` extends a fitted Gaussian regression to nodes. Internal predictor information is needed to reconstruct its full regression mean; the result flags its documented fallback when predictors are unavailable. The intercept-only example below needs no additional predictor reconstruction.

PGLS normalizes root height to one and applies Pagel’s covariance transform while preserving tip variances. Known response measurement errors enter as absolute SE². These choices should be matched before comparing its variances with another reconstruction method.


```python
frame = pd.DataFrame({'y': y.to_numpy()}, index=tree.get_tip_labels())
pgls_states = tree.pcm.infer_node_states_pgls('y ~ 1', data=frame, lambda_=1)
pgls_states['data'][['mean', 'variance']].tail()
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
      <th>mean</th>
      <th>variance</th>
    </tr>
    <tr>
      <th>idx</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>42</th>
      <td>1.249381</td>
      <td>0.103886</td>
    </tr>
    <tr>
      <th>43</th>
      <td>1.444232</td>
      <td>0.096442</td>
    </tr>
    <tr>
      <th>44</th>
      <td>1.323315</td>
      <td>0.096112</td>
    </tr>
    <tr>
      <th>45</th>
      <td>1.226618</td>
      <td>0.080928</td>
    </tr>
    <tr>
      <th>46</th>
      <td>0.986232</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



For an empirical reconstruction, report the observation set, model, estimated rates or diffusion parameters, root convention, and a representation of uncertainty. The result is conditional on all of them. Comparing reasonable models and root priors is often more informative than displaying only the most probable state from one fit.

## Validation and comparison with R

**Exact checks.** Continuous conditional means and variances are compared with independent dense Gaussian conditioning. Regression-conditioned reconstruction is checked with the documented lambda transformation and absolute observation error. Discrete node probabilities are checked by exhaustive state enumeration on small trees, including observed internal states and missing tips. Large-polytomy tests check numerical stability and probability normalization; impossible evidence produces an explicit diagnostic.

**R comparison.** No direct matched R benchmark of ancestral means, variances, or discrete posterior probabilities is stored in this study. The geiger, phytools, and ape fixtures validate selected related calculations, not every reconstruction output. There is no established equivalence or superiority to an R ancestral-state implementation.

**Uncertainty limits.** The exact gates verify conditioning at fixed model parameters. The recovery studies of fitted parameters do not establish repeated-sampling coverage of ancestral intervals after parameter estimation. These plotted probabilities and intervals also exclude tree and model uncertainty. Matching another package requires the same root treatment, supplied internal evidence, state order, rates or covariance parameters, and distinction between conditional and parameter-integrated uncertainty.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1981). [Evolutionary trees from DNA sequences: a maximum likelihood approach](https://pubmed.ncbi.nlm.nih.gov/7288891/). *Journal of Molecular Evolution*, 17, 368–376. The pruning framework for calculating likelihoods on a tree.

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Schluter, D., Price, T., Mooers, A. Ø., & Ludwig, D. (1997). [Likelihood of ancestor states in adaptive radiation](https://pubmed.ncbi.nlm.nih.gov/28565128/). *Evolution*, 51, 1699–1711. Likelihood-based ancestral inference and uncertainty.
