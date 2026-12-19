<div class="nb-md-page-hook" aria-hidden="true"></div>

# Save/Export Canvas

ToyTree drawings can be saved as HTML, SVG, PDF, and PNG using `toytree.save()`. HTML and SVG preserve the original vector drawing; PDF and PNG use a conversion backend. The choice of backend matters for features such as gradients and pie wedges.


```python
import toyplot

import toytree
```

To save a tree drawing you must store the `Canvas` object to a named variable.


```python
# Draw an example tree and save the Canvas, axes, and mark
rtre = toytree.rtree.unittree(ntips=8, seed=123)
canvas, axes, mark = rtre.draw()
```


<div class="toyplot" id="te54869db69b542e8ab7958646a0288f6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t41249fc090d74ea8b66bc07bb3bea88b"><g class="toyplot-coordinates-Cartesian" id="t7ab0ca2372cf423ea027adee3bfddfae"><clipPath id="tb92e8d665bed47a2abfe13558c579cb0"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#tb92e8d665bed47a2abfe13558c579cb0)"><g class="toytree-mark-Toytree" id="t4cbcd3e47d96444581d1372e8272566b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 137.9 206.4 L 137.9 217.8 L 224.7 217.8" id="8,0" style=""></path><path d="M 137.9 206.4 L 137.9 194.9 L 224.7 194.9" id="8,1" style=""></path><path d="M 181.3 160.5 L 181.3 171.9 L 224.7 171.9" id="9,2" style=""></path><path d="M 181.3 160.5 L 181.3 149.0 L 224.7 149.0" id="9,3" style=""></path><path d="M 137.9 143.2 L 137.9 126.0 L 224.7 126.0" id="10,4" style=""></path><path d="M 94.4 85.8 L 94.4 103.1 L 224.7 103.1" id="13,5" style=""></path><path d="M 137.9 68.6 L 137.9 80.1 L 224.7 80.1" id="12,6" style=""></path><path d="M 137.9 68.6 L 137.9 57.2 L 224.7 57.2" id="12,7" style=""></path><path d="M 94.4 174.8 L 94.4 206.4 L 137.9 206.4" id="11,8" style=""></path><path d="M 137.9 143.2 L 137.9 160.5 L 181.3 160.5" id="10,9" style=""></path><path d="M 94.4 174.8 L 94.4 143.2 L 137.9 143.2" id="11,10" style=""></path><path d="M 51.0 130.3 L 51.0 174.8 L 94.4 174.8" id="14,11" style=""></path><path d="M 94.4 85.8 L 94.4 68.6 L 137.9 68.6" id="13,12" style=""></path><path d="M 51.0 130.3 L 51.0 85.8 L 94.4 85.8" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.728,194.889)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,171.933)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,148.978)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,126.022)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(224.728,103.067)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(224.728,80.1109)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(224.728,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


### toytree.save
`toytree.save()` is the main entry point for writing a canvas to disk. The output format is inferred from the filename suffix. HTML and SVG are written directly through Toyplot. PDF and PNG are generated from the canonical SVG output, using CairoSVG when it is available and falling back to the older ReportLab backend otherwise.

In most cases you can simply save by suffix. If you need more control over PDF or PNG export, `toytree.save()` also accepts options such as `backend`, `dpi`, `scale`, `background_color`, `output_width`, and `output_height`.



```python
toytree.save(canvas, "/tmp/drawing.html")
toytree.save(canvas, "/tmp/drawing.svg")
toytree.save(canvas, "/tmp/drawing.pdf")
toytree.save(canvas, "/tmp/drawing.png")

toytree.save(canvas, "/tmp/drawing-print.pdf", backend="cairosvg", background_color="white")
toytree.save(canvas, "/tmp/drawing-large.png", output_width=1600, dpi=300)

```

### Backend selection and fallback warnings

For PNG and PDF, `backend="auto"` first tries to import CairoSVG in the **Python environment running the save call**. If available, it converts ToyTree’s canonical SVG drawing. If unavailable, it uses the legacy ReportLab renderer and prints a warning to stderr. CairoSVG is an optional dependency: install `toytree[export]` (or `cairosvg`) in the environment used by your script or notebook kernel. Installing it in a different Conda environment does not make it available to the current interpreter.

If a figure contains linear gradients, filled paths, or elliptical arcs, the fallback warning identifies those features and recommends SVG or HTML. In particular, pie wedges contain filled arc paths. The legacy backend can lose mixed wedges in **both PNG and PDF**, even when solid single-state pies and the surrounding tree remain visible. A nonempty output file is therefore not sufficient to verify the figure.

`backend="cairosvg"` explicitly requires the preferred converter and raises an ImportError if it is unavailable, instead of falling back. `backend="reportlab"` explicitly selects the legacy path; it still warns when the figure contains known unsupported features. HTML and SVG exports do not require either converter.

To diagnose an unexpected fallback, check the running interpreter and try the import in that same process:

```python
import sys
print(sys.executable)
import cairosvg
print(cairosvg.__version__)
```

For a terminal installation, use `python -m pip install 'toytree[export]'` with that interpreter. In a notebook, select the kernel for the intended environment and restart it after installing dependencies.


### Example: preserve pie wedges when saving

These pies contain a mixture of three states. They illustrate an export requirement independent of how the probabilities were estimated. The notebook renders the figure automatically as HTML; the PNG and PDF saves use CairoSVG when it is available. Keep an SVG or HTML copy when you need a format that preserves the original drawing without depending on the conversion backend.


```python
pie_tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
probabilities = [[0.5, 0.3, 0.2] for node in pie_tree]
pie_canvas, pie_axes, mark = pie_tree.draw(width=450, height=320)
pie_tree.annotate.add_node_pie_markers(
    pie_axes, probabilities, colors="Set2", size=15, mask=False,
);

```


<div class="toyplot" id="tfba84155c6ea45a1a2abc7dab6c9eb09" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="450.0px" height="320.0px" viewBox="0 0 450.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfc59e37adc024cfe90e4091f27e3151b"><g class="toyplot-coordinates-Cartesian" id="t0ec50fc9f5414b009e054d2c8e0e10b0"><clipPath id="t81c6ef0fa9964e74b8b9768ac3b353c6"><rect x="35.0" y="35.0" width="380.0" height="250.0"></rect></clipPath><g clip-path="url(#t81c6ef0fa9964e74b8b9768ac3b353c6)"><g class="toytree-mark-Toytree" id="t10930ade38754d6ba5f0a760bbb43c30"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 216.1 228.6 L 216.1 262.8 L 378.4 262.8" id="4,0" style=""></path><path d="M 216.1 228.6 L 216.1 194.3 L 378.4 194.3" id="4,1" style=""></path><path d="M 216.1 91.4 L 216.1 125.7 L 378.4 125.7" id="5,2" style=""></path><path d="M 216.1 91.4 L 216.1 57.2 L 378.4 57.2" id="5,3" style=""></path><path d="M 53.7 160.0 L 53.7 228.6 L 216.1 228.6" id="6,4" style=""></path><path d="M 53.7 160.0 L 53.7 91.4 L 216.1 91.4" id="6,5" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(378.434,262.829)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(378.434,194.276)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(378.434,125.724)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(378.434,57.1712)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g><g class="toytree-mark-PieCharts" id="tee14e5f14e06470aa829326fed926279"><g id="pie-0" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(378.4341,262.8288) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-1" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(378.4341,194.2763) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-2" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(378.4341,125.7237) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-3" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(378.4341,57.1712) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-4" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(216.0829,228.5526) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-5" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(216.0829,91.4474) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g><g id="pie-6" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-linecap:round;stroke-width:0.0" transform="translate(53.7316,160.0000) rotate(-45)"><title>0.5, 0.3, 0.2</title><path d="M 0 0 L 7.5 0.0 A 7.5 7.5 0 0 1 -7.5 0.0 L 0 0" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0"></path><path d="M 0 0 L -7.5 0.0 A 7.5 7.5 0 0 1 2.3176275 -7.13292375 L 0 0" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0"></path><path d="M 0 0 L 2.3176275 -7.13292375 A 7.5 7.5 0 0 1 7.5 -0.0 L 0 0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0"></path><circle r="7.5" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></circle></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# Default PDF/PNG export prefers CairoSVG in the active environment.
toytree.save(pie_canvas, "/tmp/pie-markers.png")
toytree.save(pie_canvas, "/tmp/pie-markers.pdf")

# SVG and HTML preserve the drawing without a PDF/PNG converter.
toytree.save(pie_canvas, "/tmp/pie-markers.svg")
toytree.save(pie_canvas, "/tmp/pie-markers.html")
```

### toyplot.render
Toyplot still exposes the lower-level renderers directly. That can be useful when you are already working at the Toyplot layer. For most tree figures, `toytree.save()` is the simpler public API because it keeps the format dispatch in one place and adds the CairoSVG PDF/PNG conversion path.


Direct `toyplot.pdf.render()` and `toyplot.png.render()` calls use Toyplot’s own backends; they do not pass through `toytree.save()` or its CairoSVG selection and warnings. The same distinction applies when requesting a Canvas’s PNG representation in a notebook. Notebook drawings normally autorender as HTML, preserving their SVG geometry.


```python
# the default option
toyplot.html.render(canvas, "/tmp/tree-plot.html")

```


```python
# to save to SVG
import toyplot.svg

```


```python
toyplot.svg.render(canvas, "/tmp/tree-plot.svg")

```


```python
# to save to PDF
import toyplot.pdf

```


```python
toyplot.pdf.render(canvas, "/tmp/tree-plot.pdf")

```


```python
# to save to PNG
import toyplot.png

```


```python
toyplot.png.render(canvas, "/tmp/tree-plot.png")

```

### Formats

#### HTML
HTML rendering is the default format. This will save the figure as a vector graphic (SVG) wrapped in HTML with additional optional javascript wrapping for interactive features. This is the only format that will retain the interactive hover features. It can be opened in a browser, and can be convenient for viewing very large trees. 

#### SVG
SVG is a vector format that is best for saving and creating publication quality figures. You can further edit the figure in Illustrator or InkScape (recommended). 

#### PDF
The SVG figure can be embedded in a PDF for easier sharing with people who do not know how to view an SVG file.

#### PNG 
PNG is a raster format. Instead of saving the instructions for the drawing it reduces it to pixels. This can be convenient for reducing the size of a drawing, especially if it contains tons of data (millions of points). 

## Notebook display

Toyplot normally renders newly created canvases automatically as HTML in notebooks. `toyplot.config.autoformat` selects the display format, and `toyplot.config.autorender` controls automatic rendering. Use a temporary change when you need an explicit PNG display; restore the configuration afterwards so later cells keep their usual behavior.

```python
import toyplot

# Set notebook-wide display preferences.
toyplot.config.autoformat = "png"
toyplot.config.autorender = False

# With autorender disabled, return the canvas to display it explicitly.
canvas, axes, mark = tree.draw()
canvas
```

After inspecting the output in that cell, restore the defaults in a separate cell:

```python
toyplot.config.autoformat = "html"
toyplot.config.autorender = True
```

These are notebook display preferences. Use `toytree.save()` to choose an exported file's format independently.
