<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic covariance

A phylogenetic covariance matrix translates a tree into the expected resemblance among continuous traits. It is the common foundation of Brownian trait simulation, Gaussian likelihoods, PGLS, and Gaussian ancestral reconstruction. Understanding a few entries makes the assumptions behind those methods much easier to interpret.

Under Brownian motion, independent increments accumulate along branches. Two tips inherit the same increments from the root to their most recent common ancestor (MRCA), then accumulate independent changes. Their covariance is the diffusion rate times that **shared path time**. A tip’s variance uses its entire root-to-tip path. This construction underlies the comparative methods of [Felsenstein (1985) and Grafen (1989)](#references).

We will work through a small non-ultrametric tree, display its covariance and correlation, and then use that covariance to fit a simulated trait. Non-ultrametric branches make the distinction between shared covariance and marginal variance particularly clear. The root is conditioned: its state is a fixed starting value and adds no random covariance.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
from IPython.display import display

np.set_printoptions(precision=5, suppress=True)
```


```python
tree = toytree.tree('((a:1,b:2):1,(c:1,d:3):2);')
canvas, axes, mark = tree.draw(width=650, height=300, scale_bar=True,
    edge_labels='dist', label='Branch labels and axis show time units')
display(canvas, include=["text/html"])
```

    Unrecognized keyword arguments passed to draw() were ignored: edge_labels. Check docs for current argument names.



<div class="toyplot" id="t501a1da4bad94f52b52ff72690cfd3b1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="300.0px" viewBox="0 0 650.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1f573528e0ad428b80c7240e5cb2141e"><g class="toyplot-coordinates-Cartesian" id="t107d1842a18448ed90789c96633cbce6"><clipPath id="tcab3c3e9a7ef4a03b5f76119257aaafa"><rect x="50.0" y="65.03465034757289" width="550.0" height="200.0"></rect></clipPath><g clip-path="url(#tcab3c3e9a7ef4a03b5f76119257aaafa)"></g><g class="toyplot-coordinates-Axis" id="t838032848ab345f2a47d57985304ad02" transform="translate(50.0,265.0346503475729)"><line x1="0.9983706932718652" y1="0" x2="528.3633103354117" y2="0" style=""></line><g><line x1="0.9983706932718652" y1="0" x2="0.9983706932718652" y2="-5.0" style=""></line><line x1="106.47135862169984" y1="0" x2="106.47135862169984" y2="-5.0" style=""></line><line x1="211.94434655012782" y1="0" x2="211.94434655012782" y2="-5.0" style=""></line><line x1="317.41733447855574" y1="0" x2="317.41733447855574" y2="-5.0" style=""></line><line x1="422.8903224069837" y1="0" x2="422.8903224069837" y2="-5.0" style=""></line><line x1="528.3633103354117" y1="0" x2="528.3633103354117" y2="-5.0" style=""></line></g><g><g transform="translate(0.9983706932718652,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(106.47135862169984,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(211.94434655012782,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(317.41733447855574,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(422.8903224069837,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(528.3633103354117,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t268c56446d1549b6bb64d00b341859e2"><clipPath id="t4bef4ee9f49145f0b43f820ad90ba7f4"><rect x="35.0" y="35.0" width="580.0" height="230.0"></rect></clipPath><g clip-path="url(#t4bef4ee9f49145f0b43f820ad90ba7f4)"><g class="toytree-mark-Toytree" id="tb4280d070aef45deb987110af9a61943"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 156.5 211.9 L 156.5 242.8 L 261.9 242.8" id="4,0" style=""></path><path d="M 156.5 211.9 L 156.5 180.9 L 367.4 180.9" id="4,1" style=""></path><path d="M 261.9 88.1 L 261.9 119.1 L 367.4 119.1" id="5,2" style=""></path><path d="M 261.9 88.1 L 261.9 57.2 L 578.4 57.2" id="5,3" style=""></path><path d="M 51.0 150.0 L 51.0 211.9 L 156.5 211.9" id="6,4" style=""></path><path d="M 51.0 150.0 L 51.0 88.1 L 261.9 88.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(261.944,242.835)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(367.417,180.945)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(367.417,119.055)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(578.363,57.1653)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(325.0,42.0)"><text x="-130.711" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch labels and axis show time units</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1f573528e0ad428b80c7240e5cb2141e";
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
        })(modules["toyplot.coordinates.Axis"],"t838032848ab345f2a47d57985304ad02",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.20513962948760397, "min": -5.009465652892562}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Main demonstration: from shared paths to a matrix

Tips a and b share the first unit of time, so their off-diagonal entry is 1. Tips c and d share two units, so theirs is 2. Pairs in opposite root clades share no random increment after the conditioned root and have covariance zero. Diagonal entries are 2, 3, 3, and 5 because these are the four root-to-tip distances.

`df=True` returns a DataFrame whose rows and columns are labeled with tip names. Without it, the result is an array in tree tip order. A labeled matrix is particularly helpful when checking joins to an observation table.


```python
V = tree.pcm.get_vcv_matrix_from_tree(df=True)
V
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
      <td>2.0</td>
      <td>1.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>b</th>
      <td>1.0</td>
      <td>3.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>3.0</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>2.0</td>
      <td>5.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
canvas, table = toyplot.matrix((V.to_numpy(), toyplot.color.brewer.map('Blues')),
    width=470, height=420, tlabel='Shared branch time',
    llocator=toyplot.locator.Explicit(locations=range(len(V)), labels=V.index.tolist()),
    tlocator=toyplot.locator.Explicit(locations=range(len(V)), labels=V.columns.tolist()))
display(canvas, include=["text/html"])
```


<div class="toyplot" id="tae042ec6462c413eba06892a18b8f44d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="470.0px" height="420.0px" viewBox="0 0 470.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4594f22eb62c42e898ca7fa310966958"><g class="toyplot-coordinates-Table" id="tf2bdefeff040478b8ee35a6d0f32db40"><g transform="translate(126.25,80.0)"><text x="-3.3360000000000003" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">a</text></g><g transform="translate(198.75,80.0)"><text x="-3.3360000000000003" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">b</text></g><g transform="translate(271.25,80.0)"><text x="-3.0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">c</text></g><g transform="translate(343.75,80.0)"><text x="-3.3360000000000003" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">d</text></g><g transform="translate(85.0,120.0)"><text x="-6.672000000000001" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">a</text></g><rect x="90.0" y="90.0" width="72.5" height="60.0" style="fill:rgb(29.1%,59.5%,78.9%);fill-opacity:1.0;stroke:none"><title>2.000000</title></rect><rect x="162.5" y="90.0" width="72.5" height="60.0" style="fill:rgb(9%,39.3%,67.1%);fill-opacity:1.0;stroke:none"><title>1.000000</title></rect><rect x="235.0" y="90.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><rect x="307.5" y="90.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><g transform="translate(85.0,180.0)"><text x="-6.672000000000001" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">b</text></g><rect x="90.0" y="150.0" width="72.5" height="60.0" style="fill:rgb(9%,39.3%,67.1%);fill-opacity:1.0;stroke:none"><title>1.000000</title></rect><rect x="162.5" y="150.0" width="72.5" height="60.0" style="fill:rgb(58%,77%,87.4%);fill-opacity:1.0;stroke:none"><title>3.000000</title></rect><rect x="235.0" y="150.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><rect x="307.5" y="150.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><g transform="translate(85.0,240.0)"><text x="-6.0" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">c</text></g><rect x="90.0" y="210.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><rect x="162.5" y="210.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><rect x="235.0" y="210.0" width="72.5" height="60.0" style="fill:rgb(58%,77%,87.4%);fill-opacity:1.0;stroke:none"><title>3.000000</title></rect><rect x="307.5" y="210.0" width="72.5" height="60.0" style="fill:rgb(29.1%,59.5%,78.9%);fill-opacity:1.0;stroke:none"><title>2.000000</title></rect><g transform="translate(85.0,300.0)"><text x="-6.672000000000001" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">d</text></g><rect x="90.0" y="270.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><rect x="162.5" y="270.0" width="72.5" height="60.0" style="fill:rgb(3.1%,18.8%,42%);fill-opacity:1.0;stroke:none"><title>0.000000</title></rect><rect x="235.0" y="270.0" width="72.5" height="60.0" style="fill:rgb(29.1%,59.5%,78.9%);fill-opacity:1.0;stroke:none"><title>2.000000</title></rect><rect x="307.5" y="270.0" width="72.5" height="60.0" style="fill:rgb(96.9%,98.4%,100%);fill-opacity:1.0;stroke:none"><title>5.000000</title></rect><g transform="translate(235.0,60.0)"><text x="-56.016" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Shared branch time</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "tae042ec6462c413eba06892a18b8f44d";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t4594f22eb62c42e898ca7fa310966958";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf2bdefeff040478b8ee35a6d0f32db40","data","table data",[null, null, "Shared branch time", "Shared branch time", "Shared branch time", "Shared branch time", null, null],[[null, null, null, null, null, null, null], [null, "a", "b", "c", "d", null, null], ["a", 2.0, 1.0, 0.0, 0.0, null, null], ["b", 1.0, 3.0, 0.0, 0.0, null, null], ["c", 0.0, 0.0, 3.0, 2.0, null, null], ["d", 0.0, 0.0, 2.0, 5.0, null, null], [null, null, null, null, null, null, null], [null, null, null, null, null, null, null]],"toyplot");
})();</script></div></div>


Actual branches must be finite and nonnegative. Zero lengths are preserved and can yield singular covariance. No trait observations or missing-data filtering are involved. Rows follow tree tip order; labeled tables use tip names. Multiplying V by sigma2 in trait²/time gives covariance in trait² units.

### Smaller demonstration: covariance versus correlation

Correlation divides `V[i, j]` by `sqrt(V[i, i] * V[j, j])`. It removes the scale of each marginal variance and is dimensionless. Thus, a larger shared path does not by itself imply a proportionately larger correlation if the terminal paths are also longer. Multiplying all branches by the same positive constant changes covariance but leaves correlation unchanged.


```python
tree.pcm.get_corr_matrix_from_tree(df=True)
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
      <td>1.000000</td>
      <td>0.408248</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>b</th>
      <td>0.408248</td>
      <td>1.000000</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>1.000000</td>
      <td>0.516398</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.000000</td>
      <td>0.000000</td>
      <td>0.516398</td>
      <td>1.000000</td>
    </tr>
  </tbody>
</table>
</div>



## Simulate and verify shared path times

For a and b, shared time is 1; for c and d, shared time is 2. Pairs crossing the two root children have covariance zero.


```python
assert V.loc['a', 'b'] == 1
assert V.loc['c', 'd'] == 2
assert V.loc['a', 'c'] == 0
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, root_state=0.4,
    tips_only=True, name='X', seed=71)
tree.set_node_data('X', y, inplace=True)
trait_map = toyplot.color.brewer.map('BlueRed', domain_min=y.min(), domain_max=y.max())
# Reserve space to the right for the trait color scale.
canvas = toyplot.Canvas(width=700, height=320)
axes = canvas.cartesian(bounds=(50, 580, 50, 265))
_, axes, mark = tree.draw(axes=axes, width=700, height=320, node_colors=('X', trait_map),
    node_sizes=16, node_mask=(True, False, False), scale_bar=True,
    label='One Brownian trait realization before fitting')
canvas.color_scale(trait_map, x1=665, y1=65, x2=665, y2=225, label='X')
display(canvas, include=["text/html"])
```


<div class="toyplot" id="ted29e654de2b497aa2cdd0b748f80b30" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="700.0px" height="320.0px" viewBox="0 0 700.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4a7a017a9d6944628c6725c7799c16ea"><g class="toyplot-coordinates-Cartesian" id="tc64442ee0c2740d0ade4b0ec8936d697"><clipPath id="t2cb26f088e9241ba9b1e94bcc68ef749"><rect x="50.0" y="65.06768171143256" width="530.0" height="215.0"></rect></clipPath><g clip-path="url(#t2cb26f088e9241ba9b1e94bcc68ef749)"></g><g class="toyplot-coordinates-Axis" id="t2287784c1aea4e68bde4535f373055b0" transform="translate(50.0,280.06768171143256)"><line x1="9.469063974096226" y1="0" x2="508.39857321614613" y2="0" style=""></line><g><line x1="9.469063974096226" y1="0" x2="9.469063974096226" y2="-5.0" style=""></line><line x1="109.25496582250622" y1="0" x2="109.25496582250622" y2="-5.0" style=""></line><line x1="209.04086767091619" y1="0" x2="209.04086767091619" y2="-5.0" style=""></line><line x1="308.8267695193262" y1="0" x2="308.8267695193262" y2="-5.0" style=""></line><line x1="408.6126713677362" y1="0" x2="408.6126713677362" y2="-5.0" style=""></line><line x1="508.39857321614613" y1="0" x2="508.39857321614613" y2="-5.0" style=""></line></g><g><g transform="translate(9.469063974096226,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(109.25496582250622,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(209.04086767091619,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(308.8267695193262,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(408.6126713677362,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(508.39857321614613,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t265af9f33b124591a05c422115f51b5b"><clipPath id="t4d292593304a44d48e7b328d2913e1b6"><rect x="40.0" y="40.0" width="550.0" height="235.0"></rect></clipPath><g clip-path="url(#t4d292593304a44d48e7b328d2913e1b6)"><g class="toytree-mark-Toytree" id="te710b6c738924ed9a22135a97aeae724"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 159.3 222.9 L 159.3 255.6 L 259.0 255.6" id="4,0" style=""></path><path d="M 159.3 222.9 L 159.3 190.2 L 358.8 190.2" id="4,1" style=""></path><path d="M 259.0 92.1 L 259.0 124.8 L 358.8 124.8" id="5,2" style=""></path><path d="M 259.0 92.1 L 259.0 59.4 L 558.4 59.4" id="5,3" style=""></path><path d="M 59.5 157.5 L 59.5 222.9 L 159.3 222.9" id="6,4" style=""></path><path d="M 59.5 157.5 L 59.5 92.1 L 259.0 92.1" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(76.6%,23.0%,23.3%)" transform="translate(259.041,255.568)"><circle r="8.0"></circle></g><g id="Node-1" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(358.827,190.189)"><circle r="8.0"></circle></g><g id="Node-2" style="fill:rgb(10.2%,34.8%,60.2%)" transform="translate(358.827,124.811)"><circle r="8.0"></circle></g><g id="Node-3" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(558.399,59.4323)"><circle r="8.0"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(259.041,255.568)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(358.827,190.189)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(358.827,124.811)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(558.399,59.4323)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(315.0,42.0)"><text x="-143.913" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">One Brownian trait realization before fitting</text></g></g><g class="toyplot-coordinates-Numberline" id="td202daa88dab48b8a4f6926150d6d3d8"><clipPath id="tc3b9f61b7d7a44239da851f46549fa6a"><rect x="0" y="-10.0" width="160.0" height="20.0"></rect></clipPath><g clip-path="url(#tc3b9f61b7d7a44239da851f46549fa6a)" transform="translate(665.0,65.0)rotate(90.0)"><g class="toyplot-color-Map" id="tde5874ecda8a4191a109e3e836ddcd25"><defs><linearGradient id="t5ac3837245504c0e96311a873ff0c85d" x1="12.780512511793322" x2="160.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015886"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.03174603174603175"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904762"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507933"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809527"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.1111111111111111"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.126984126984127"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714282"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015872"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317457"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619044"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920628"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.2222222222222222"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.2539682539682539"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412698"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142857"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873016"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.3333333333333332"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.3492063492063492"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.3809523809523809"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253968"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984128"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.4285714285714286"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444444"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174602"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904762"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.492063492063492"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.523809523809524"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825397"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285713"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015874"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.619047619047619"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206348"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126982"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.73015873015873"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317459"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.761904761904762"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777777"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507936"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238094"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968254"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698412"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.857142857142857"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158728"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619047"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349206"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.984126984126984"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="12.780512511793322" y="-5.0" width="147.21948748820668" height="10" style="fill:url(#t5ac3837245504c0e96311a873ff0c85d);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t24673dfd3e174900b14bd4f78b604546" transform="translate(665.0,65.0)rotate(90.0)translate(0,10.0)"><line x1="12.780512511793322" y1="0" x2="np.float64(160.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.2</text></g><g transform="translate(52.11314602718915,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.6</text></g><g transform="translate(104.22629205437829,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(156.33943808156747,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.4</text></g></g><g transform="translate(80.0,22)"><text x="-4.002" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">X</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t4a7a017a9d6944628c6725c7799c16ea";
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
        })(modules["toyplot.coordinates.Axis"],"t2287784c1aea4e68bde4535f373055b0",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.21647774268422926, "min": -5.094893805624778}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 530.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t24673dfd3e174900b14bd4f78b604546",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.4280970326874738, "min": 0.2}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 160.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The simulation adds normally distributed increments with variance 0.7 times each branch duration, starting from root state 0.4. The trait colors are one realization, not the covariance itself. Repeated realizations would be needed to estimate pairwise covariance empirically. Four tips are sufficient to illustrate the calculation, but provide little information for precise parameter recovery.


```python
fit = tree.pcm.fit_continuous_ml(y, model='BM')
pd.Series({'fitted_root_mean': fit.mu, 'fitted_diffusion': fit.sigma2,
           'log_likelihood': fit.log_likelihood})
```




    fitted_root_mean    0.956271
    fitted_diffusion    0.054369
    log_likelihood     -1.855501
    dtype: float64



### Smaller demonstration: change the branch units

Changing from one time unit to a unit ten times finer multiplies every branch by ten. The same trait covariance then requires a diffusion rate ten times smaller. A likelihood comparison should respect that conversion; otherwise differences in units can be mistaken for differences in evolutionary rate.


```python
rescaled = tree.mod.edges_scale_to_root_height(tree.treenode.height * 10)
scaled_fit = rescaled.pcm.fit_continuous_ml(y, model='BM')
pd.DataFrame({'original_units': [fit.sigma2, fit.log_likelihood],
              'tenfold_branch_units': [scaled_fit.sigma2, scaled_fit.log_likelihood]},
             index=['diffusion rate', 'log likelihood'])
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
      <th>original_units</th>
      <th>tenfold_branch_units</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>diffusion rate</th>
      <td>0.054369</td>
      <td>0.005437</td>
    </tr>
    <tr>
      <th>log likelihood</th>
      <td>-1.855501</td>
      <td>-1.855501</td>
    </tr>
  </tbody>
</table>
</div>



## Diagnose singular models

A singular covariance can describe a valid deterministic simulation but cannot provide an ordinary full-dimensional Gaussian density for arbitrary observations. The fitter reports an actionable error rather than adding hidden jitter.


```python
singular = toytree.tree('((a:0,b:0):1,c:2);')
try:
    singular.pcm.fit_continuous_ml(pd.Series([0., 1., 2.]), model='BM')
except toytree.utils.ToytreeError as exc:
    print(exc)
```

    Singular or non-positive-definite covariance; check zero-length paths and redundant observations, or specify observation error in a model that supports it. No diagonal jitter was added.


PGLS separately normalizes tree root height to one; single-trait BM/OU/EB fitting uses the original branch units. Correlations are undefined for tips with zero marginal variance.

The zero-length example has two tips with exactly the same Brownian history. Arbitrarily different observations at those tips cannot have an ordinary full-dimensional Gaussian density under that model. Adding hidden noise would change the model, so an explicit diagnostic is preferable. If observation error is scientifically justified, use a method with a documented error model instead of editing branch lengths until a fit succeeds.

For other covariance structures, continue to [continuous BM/OU/EB fitting](pcm-fit-continuous.md) and [Pagel’s lambda](phylogenetic_signal.md). For regression covariance, remember the separate root-height normalization explained in [PGLS](pgls.md).

## Validation and comparison with R

**Exact checks.** Covariance is checked against an independently constructed branch-path incidence matrix: tips sharing an edge receive its variance contribution. Dense Gaussian likelihood and conditioning calculations then check how this matrix is used downstream. Tests include balanced, asymmetric, multifurcating, non-ultrametric, zero-edge, and rescaled trees, with explicit singular-model diagnostics.

**R comparison.** The stored ape PIC, phytools signal, and geiger likelihood fixtures provide downstream checks that depend on matched covariance conventions. There is no separate stored comparison of the public covariance-matrix API to an R matrix function, and these downstream checks should not be presented as a comprehensive API benchmark.

**Scope.** This matrix is an exact consequence of the stated fixed-root BM model. Numerical correctness does not establish that BM is suitable for an empirical trait. No speed or statistical-superiority claim over R is established; PGLS’s separate root normalization and any observation-error model must be matched before comparing outputs.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Origin of phylogenetic independent contrasts and the Brownian comparative framework.

- Grafen, A. (1989). [The phylogenetic regression](https://doi.org/10.1098/rstb.1989.0106). *Philosophical Transactions of the Royal Society B*, 326, 119–157. A foundational treatment of regression with phylogenetic dependence.
