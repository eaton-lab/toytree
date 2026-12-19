<div class="nb-md-page-hook" aria-hidden="true"></div>

# Coalescent genealogies

A coalescent genealogy traces sampled gene copies backward through time until they share a common ancestor. `coalescent_tree` simulates this ancestry under a neutral, constant-size [Kingman model](#references). It is useful for exploring genealogical variation and how population size affects the time available for genetic differences to accumulate.

The tips represent gene copies sampled at the same time from one population. This model assumes no population structure or recombination within the locus. For a tree whose tips represent diversifying species, use a [birth–death generator](rtree-birth-death.md).

## Simulate a genealogy

`nsample` is the number of sampled gene copies, not the number of individuals. `Ne` is effective population size in individuals, and `ploidy` converts that size to gene copies. The default `ploidy=2` describes a diploid autosomal locus; use `1` for a haploid locus. Branch lengths are measured in generations.


```python
import toytree
```


```python
# Sample the ancestry of eight gene copies from a diploid population.
genealogy = toytree.rtree.coalescent_tree(
    nsample=8, Ne=10_000, ploidy=2, seed=123,
)
genealogy.draw(scale_bar=True);
```


<div class="toyplot" id="tb2d0ebf0ecb04d6a81e8c2faff062be6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf583b8d8c845498fa91325ac026a4f3d"><g class="toyplot-coordinates-Cartesian" id="t6c7434e7fb8a4fafa12b3c3ad6a09a16"><clipPath id="tc6ef4fcd968647e8b776c63660cad8a1"><rect x="50.0" y="65.04476420858973" width="200.0" height="175.0"></rect></clipPath><g clip-path="url(#tc6ef4fcd968647e8b776c63660cad8a1)"></g><g class="toyplot-coordinates-Axis" id="t90555dc6033c48c88885468d2d44ac0c" transform="translate(50.0,240.04476420858973)"><line x1="0.9845545534227846" y1="0" x2="174.72845372274378" y2="0" style=""></line><g><line x1="34.50009633447839" y1="0" x2="34.50009633447839" y2="-5.0" style=""></line><line x1="104.61427502861108" y1="0" x2="104.61427502861108" y2="-5.0" style=""></line><line x1="174.72845372274378" y1="0" x2="174.72845372274378" y2="-5.0" style=""></line></g><g><g transform="translate(34.50009633447839,6.0)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40000</text></g><g transform="translate(104.61427502861108,6.0)"><text x="-13.9" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">20000</text></g><g transform="translate(174.72845372274378,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t4a5dcd6e582342b890faba2f417591bd"><clipPath id="t2d0600fd411a4784841d2a2d7959faa8"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t2d0600fd411a4784841d2a2d7959faa8)"><g class="toytree-mark-Toytree" id="ta33f6dd7e78a40698fab46aa1deb6403"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 165.3 169.8 L 165.3 217.8 L 224.7 217.8" id="13,0" style=""></path><path d="M 222.4 177.7 L 222.4 194.9 L 224.7 194.9" id="9,1" style=""></path><path d="M 223.2 160.5 L 223.2 171.9 L 224.7 171.9" id="8,2" style=""></path><path d="M 223.2 160.5 L 223.2 149.0 L 224.7 149.0" id="8,3" style=""></path><path d="M 191.9 151.8 L 191.9 126.0 L 224.7 126.0" id="10,4" style=""></path><path d="M 222.0 91.6 L 222.0 103.1 L 224.7 103.1" id="11,5" style=""></path><path d="M 222.0 91.6 L 222.0 80.1 L 224.7 80.1" id="11,6" style=""></path><path d="M 51.0 113.5 L 51.0 57.2 L 224.7 57.2" id="14,7" style=""></path><path d="M 222.4 177.7 L 222.4 160.5 L 223.2 160.5" id="9,8" style=""></path><path d="M 191.9 151.8 L 191.9 177.7 L 222.4 177.7" id="10,9" style=""></path><path d="M 186.1 121.7 L 186.1 151.8 L 191.9 151.8" id="12,10" style=""></path><path d="M 186.1 121.7 L 186.1 91.6 L 222.0 91.6" id="12,11" style=""></path><path d="M 165.3 169.8 L 165.3 121.7 L 186.1 121.7" id="13,12" style=""></path><path d="M 51.0 113.5 L 51.0 169.8 L 165.3 169.8" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(224.728,194.889)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,171.933)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.728,148.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,126.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,103.067)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,80.1109)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf583b8d8c845498fa91325ac026a4f3d";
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
        })(modules["toyplot.coordinates.Axis"],"t90555dc6033c48c88885468d2d44ac0c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7208.683535323509, "min": -49841.11829505476}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Each internal node is a coalescence: two ancestral lineages join when traced backward. The root is the MRCA of these eight copies, rather than the time the population originated. All tips have equal root-to-tip distances because they were sampled together. The particular branching times vary from one draw to another under the same population size.

## Population size

Larger populations make coalescence slower on average. Under this constant-size model, changing `Ne` scales the waiting times without changing the distribution of topologies. Using the same seed for both examples isolates that scaling from variation between random draws.


```python
# Reuse the random draw while doubling effective population size.
larger = toytree.rtree.coalescent_tree(
    nsample=8, Ne=20_000, ploidy=2, seed=123,
)

# Compare ages in generations on one shared vertical scale.
toytree.mtree([genealogy, larger]).draw(
    shape=(1, 2), layout="d", shared_axes=True, tip_labels=False,
    width=560, height=350, scale_bar=True,
    label=["Ne = 10,000", "Ne = 20,000"],
);
```


<div class="toyplot" id="te09a9b36410f4e408a954eea4a9d94d4" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="350.0px" viewBox="0 0 560.0 350.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te54b058e98c84aab83da88ea1017200b"><g class="toyplot-coordinates-Cartesian" id="t25789ec7ab274ecb8ce09d63deaa009e"><clipPath id="ta05479e4b4df4050b02e8336ca862dcd"><rect x="35.0" y="50.0" width="220.0" height="250.0"></rect></clipPath><g clip-path="url(#ta05479e4b4df4050b02e8336ca862dcd)"></g><g class="toyplot-coordinates-Axis" id="t7242dd4791ca4a49bdccc31ded6cf2de" transform="translate(35.0,300.0)rotate(-90.0)"><line x1="0" y1="0" x2="125.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="75.66543958092095" y1="0" x2="75.66543958092095" y2="5.0" style=""></line><line x1="151.3308791618419" y1="0" x2="151.3308791618419" y2="5.0" style=""></line><line x1="226.99631874276287" y1="0" x2="226.99631874276287" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(75.66543958092095,-6.0)"><text x="-13.9" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30000</text></g><g transform="translate(151.3308791618419,-6.0)"><text x="-13.9" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">60000</text></g><g transform="translate(226.99631874276287,-6.0)"><text x="-13.9" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">90000</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tfab294b584f54ab5b2ad75b2348a1a16"><clipPath id="t2ab03321db4c464fad3e13e7d66ea80d"><rect x="40.0" y="40.0" width="240.0" height="270.0"></rect></clipPath><g clip-path="url(#t2ab03321db4c464fad3e13e7d66ea80d)"><g class="toytree-mark-Toytree" id="t64d895132bf94e088fc2409926299425"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 116.2 257.2 L 51.0 257.2 L 51.0 300.0" id="13,0" style=""></path><path d="M 105.5 298.3 L 82.1 298.3 L 82.1 300.0" id="9,1" style=""></path><path d="M 128.9 298.9 L 113.3 298.9 L 113.3 300.0" id="8,2" style=""></path><path d="M 128.9 298.9 L 144.4 298.9 L 144.4 300.0" id="8,3" style=""></path><path d="M 140.5 276.4 L 175.6 276.4 L 175.6 300.0" id="10,4" style=""></path><path d="M 222.3 298.0 L 206.7 298.0 L 206.7 300.0" id="11,5" style=""></path><path d="M 222.3 298.0 L 237.9 298.0 L 237.9 300.0" id="11,6" style=""></path><path d="M 192.6 175.0 L 269.0 175.0 L 269.0 300.0" id="14,7" style=""></path><path d="M 105.5 298.3 L 128.9 298.3 L 128.9 298.9" id="9,8" style=""></path><path d="M 140.5 276.4 L 105.5 276.4 L 105.5 298.3" id="10,9" style=""></path><path d="M 181.4 272.2 L 140.5 272.2 L 140.5 276.4" id="12,10" style=""></path><path d="M 181.4 272.2 L 222.3 272.2 L 222.3 298.0" id="12,11" style=""></path><path d="M 116.2 257.2 L 181.4 257.2 L 181.4 272.2" id="13,12" style=""></path><path d="M 192.6 175.0 L 116.2 175.0 L 116.2 257.2" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(160.0,42.0)"><text x="-38.332" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Ne = 10,000</text></g></g><g class="toyplot-coordinates-Cartesian" id="tfe433a0081fe482a887adf514a8cf784"><clipPath id="t55296a67cbd44a8b9b53ab3072dcad65"><rect x="315.0" y="50.0" width="220.0" height="250.0"></rect></clipPath><g clip-path="url(#t55296a67cbd44a8b9b53ab3072dcad65)"></g><g class="toyplot-coordinates-Axis" id="t70e27ab1f15848ccac2e57bd55d10141" transform="translate(315.0,300.0)rotate(-90.0)"><line x1="0" y1="0" x2="250.0" y2="0" style=""></line><g><line x1="0.0" y1="0" x2="0.0" y2="5.0" style=""></line><line x1="75.66543958092095" y1="0" x2="75.66543958092095" y2="5.0" style=""></line><line x1="151.3308791618419" y1="0" x2="151.3308791618419" y2="5.0" style=""></line><line x1="226.99631874276287" y1="0" x2="226.99631874276287" y2="5.0" style=""></line></g><g><g transform="translate(0.0,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(75.66543958092095,-6.0)"><text x="-13.9" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">30000</text></g><g transform="translate(151.3308791618419,-6.0)"><text x="-13.9" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">60000</text></g><g transform="translate(226.99631874276287,-6.0)"><text x="-13.9" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">90000</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tdd837537280c4921a3b40c05b3616cba"><clipPath id="t74b6bb65a676434498c1f0a1493029ad"><rect x="320.0" y="40.0" width="240.0" height="270.0"></rect></clipPath><g clip-path="url(#t74b6bb65a676434498c1f0a1493029ad)"><g class="toytree-mark-Toytree" id="t82ebe25e10924c91972a03fad717abb9"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 396.2 214.5 L 331.0 214.5 L 331.0 300.0" id="13,0" style=""></path><path d="M 385.5 296.6 L 362.1 296.6 L 362.1 300.0" id="9,1" style=""></path><path d="M 408.9 297.8 L 393.3 297.8 L 393.3 300.0" id="8,2" style=""></path><path d="M 408.9 297.8 L 424.4 297.8 L 424.4 300.0" id="8,3" style=""></path><path d="M 420.5 252.8 L 455.6 252.8 L 455.6 300.0" id="10,4" style=""></path><path d="M 502.3 296.0 L 486.7 296.0 L 486.7 300.0" id="11,5" style=""></path><path d="M 502.3 296.0 L 517.9 296.0 L 517.9 300.0" id="11,6" style=""></path><path d="M 472.6 50.0 L 549.0 50.0 L 549.0 300.0" id="14,7" style=""></path><path d="M 385.5 296.6 L 408.9 296.6 L 408.9 297.8" id="9,8" style=""></path><path d="M 420.5 252.8 L 385.5 252.8 L 385.5 296.6" id="10,9" style=""></path><path d="M 461.4 244.4 L 420.5 244.4 L 420.5 252.8" id="12,10" style=""></path><path d="M 461.4 244.4 L 502.3 244.4 L 502.3 296.0" id="12,11" style=""></path><path d="M 396.2 214.5 L 461.4 214.5 L 461.4 244.4" id="13,12" style=""></path><path d="M 472.6 50.0 L 396.2 50.0 L 396.2 214.5" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(440.0,42.0)"><text x="-38.332" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Ne = 20,000</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "te54b058e98c84aab83da88ea1017200b";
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
        })(modules["toyplot.coordinates.Axis"],"t7242dd4791ca4a49bdccc31ded6cf2de",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 99120.55016846985, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t70e27ab1f15848ccac2e57bd55d10141",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 99120.55016846985, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The second genealogy has the same relationships and twice every branch duration. Across independently simulated genealogies, doubling `Ne` doubles the expected times, but individual trees will also differ in topology and random waiting times. This paired example illustrates the scaling relationship; it is not a pair of independent replicates.

<details>
<summary>Expected coalescence times</summary>

With \(k\) ancestral lineages, the next coalescence occurs at rate

\[
\binom{k}{2}/(\mathrm{ploidy}\,N_e).
\]

The expected age of the sample's MRCA is

\[
E[T_{\mathrm{MRCA}}] = 2\,\mathrm{ploidy}\,N_e\left(1-\frac{1}{n_{\mathrm{sample}}}\right).
\]

For this eight-copy diploid sample with <code>Ne=10_000</code>, the expectation is 35,000 generations. One simulated root age need not equal that expectation. The familiar value \(4N_e\) is the large-sample limit for a diploid population, not the exact expectation for every sample size.

</details>

## Use the genealogy

To convert durations into expected molecular distances, apply [branch rates](rtree-branch-rates.md) expressed per generation. A constant rate preserves equal root-to-tip distances; variable rates can produce unequal molecular distances even though the samples are contemporaneous.

You can also compare replicate genealogies with [tree grids](drawing-tree-grids.md). See [seeds and labels](random-trees.md#reproducibility-and-labels) for reproducible replicates and names for the sampled copies.

## Validation

Repeated draws have been compared with independently calculated first-coalescence waiting times and finite-sample MRCA expectations. The saved checks passed for the constant-size model used here. They do not establish support for changing population sizes, migration, or recombination. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rtree).

## References

- Kingman, J. F. C. (1982). [The coalescent](https://doi.org/10.1016/0304-4149(82)90011-4). *Stochastic Processes and their Applications*, 13, 235–248.
