<div class="nb-md-page-hook" aria-hidden="true"></div>

# Style axes and outlines

`add_axes_box_outline` adds a border around a canvas or axes region. `set_axes_ticks_external` styles ticks on existing axes. Use these methods to finish a figure after deciding what its data and annotations should show.

For rulers with biological or measurement units, prefer [tree scale bars](anno-add-axes-scale-bar-to-tree.md) or [mark scale bars](anno-add-axes-scale-bar-to-mark.md).

For direct control of spine positions, tick marks, tick labels, and axis labels, see [Cartesian axes styling](drawing-coordinates.md#cartesian-axes-styling). That guide explains the underlying Cartesian object; this page demonstrates the annotation helpers for outlines and tick placement.


```python
import toytree

```


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=8, seed=123, crown_age=1.0,
)

```

## Outline the canvas

The default outline follows the full canvas boundary and is inset by half the stroke width so the border remains visible. The method returns a separate overlay axes; the original tree axes remains available for further annotations.


```python
c, a, m = tree.draw(width=650, height=380)
outline = tree.annotate.add_axes_box_outline(
    a, style={"stroke": "darkcyan", "stroke-width": 2},
)
c
```




<div class="toyplot" id="td3ec2c8cfe3a4e66b3afdbed59093e0f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="380.0px" viewBox="0 0 650.0 380.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t850ccd6bf6d44b498af223d294b83e78"><g class="toyplot-coordinates-Cartesian" id="td60d3c11987940e1b38921a5067575e4"><clipPath id="t882ad1be9e294d3e8336f997653847f9"><rect x="35.0" y="35.0" width="580.0" height="310.0"></rect></clipPath><g clip-path="url(#t882ad1be9e294d3e8336f997653847f9)"><g class="toytree-mark-Toytree" id="taa989cb5b5554254a855e965ca6ec6bd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 231.5 L 51.0 322.8 L 574.4 322.8" id="14,0" style=""></path><path d="M 509.5 256.4 L 509.5 284.9 L 574.4 284.9" id="9,1" style=""></path><path d="M 512.7 227.9 L 512.7 246.9 L 574.4 246.9" id="8,2" style=""></path><path d="M 512.7 227.9 L 512.7 209.0 L 574.4 209.0" id="8,3" style=""></path><path d="M 556.3 152.1 L 556.3 171.0 L 574.4 171.0" id="10,4" style=""></path><path d="M 556.3 152.1 L 556.3 133.1 L 574.4 133.1" id="10,5" style=""></path><path d="M 279.0 76.2 L 279.0 95.1 L 574.4 95.1" id="12,6" style=""></path><path d="M 279.0 76.2 L 279.0 57.2 L 574.4 57.2" id="12,7" style=""></path><path d="M 509.5 256.4 L 509.5 227.9 L 512.7 227.9" id="9,8" style=""></path><path d="M 495.9 204.2 L 495.9 256.4 L 509.5 256.4" id="11,9" style=""></path><path d="M 495.9 204.2 L 495.9 152.1 L 556.3 152.1" id="11,10" style=""></path><path d="M 197.4 140.2 L 197.4 204.2 L 495.9 204.2" id="13,11" style=""></path><path d="M 197.4 140.2 L 197.4 76.2 L 279.0 76.2" id="13,12" style=""></path><path d="M 51.0 231.5 L 51.0 140.2 L 197.4 140.2" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(574.389,322.818)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(574.389,284.87)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(574.389,246.922)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.389,208.974)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(574.389,171.026)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(574.389,133.078)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(574.389,95.13)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(574.389,57.1819)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="te5a4f8c310e14817bf0643dee43acc44"><clipPath id="t5442357e2f984db78ab6fbd1a3436993"><rect x="0" y="0" width="650.0" height="380.0"></rect></clipPath><g clip-path="url(#t5442357e2f984db78ab6fbd1a3436993)"><g class="toyplot-mark-Range" style="fill:none;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2" id="t50831e531b3042769286aab6d61f2068"><g class="toyplot-Series"><rect class="toyplot-Datum" x="1.0" y="1.000000000000003" width="648.0" height="378.0" style="fill:none;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2"></rect></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



## Outline an axes region

`region="axes"` outlines the axes range including its padding. `expand` adjusts the bounds in pixels, either equally on all sides or as `(left, right, top, bottom)`. Positive values expand and negative values contract the outline.

A filled outline can serve as a panel background when `behind=True`. It is a snapshot of the region at creation time, so add it after making layout changes.


```python
c, a, m = tree.draw(width=650, height=380)
outline = tree.annotate.add_axes_box_outline(
    a, region="axes", expand=5, behind=True,
    style={"fill": "#f4f8f8", "stroke": "darkcyan", "stroke-width": 1},
)
c
```




<div class="toyplot" id="t89b655a58785496582667b424e542408" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="380.0px" viewBox="0 0 650.0 380.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t99131729a8a14fd7812219ed25fb6efb"><g class="toyplot-coordinates-Cartesian" id="ta9aef0f8a8314a2a92e601ac18b67503"><clipPath id="tec718cb565f4424ab28b92579d82b3d5"><rect x="0" y="0" width="650.0" height="380.0"></rect></clipPath><g clip-path="url(#tec718cb565f4424ab28b92579d82b3d5)"><g class="toyplot-mark-Range" style="fill:rgb(95.7%,97.3%,97.3%);fill-opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:1" id="t552bd93cd591440eb7bf2ef5083a98a8"><g class="toyplot-Series"><rect class="toyplot-Datum" x="30.0" y="30.000000000000007" width="590.0" height="320.0" style="fill:rgb(95.7%,97.3%,97.3%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:1"></rect></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0a4f003b10ef412db208d45aec7f5e59"><clipPath id="t3b1b230a62954a24bff039920a277a7c"><rect x="35.0" y="35.0" width="580.0" height="310.0"></rect></clipPath><g clip-path="url(#t3b1b230a62954a24bff039920a277a7c)"><g class="toytree-mark-Toytree" id="te881b15ce0eb4eeda1796d24b3ad2b16"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 231.5 L 51.0 322.8 L 574.4 322.8" id="14,0" style=""></path><path d="M 509.5 256.4 L 509.5 284.9 L 574.4 284.9" id="9,1" style=""></path><path d="M 512.7 227.9 L 512.7 246.9 L 574.4 246.9" id="8,2" style=""></path><path d="M 512.7 227.9 L 512.7 209.0 L 574.4 209.0" id="8,3" style=""></path><path d="M 556.3 152.1 L 556.3 171.0 L 574.4 171.0" id="10,4" style=""></path><path d="M 556.3 152.1 L 556.3 133.1 L 574.4 133.1" id="10,5" style=""></path><path d="M 279.0 76.2 L 279.0 95.1 L 574.4 95.1" id="12,6" style=""></path><path d="M 279.0 76.2 L 279.0 57.2 L 574.4 57.2" id="12,7" style=""></path><path d="M 509.5 256.4 L 509.5 227.9 L 512.7 227.9" id="9,8" style=""></path><path d="M 495.9 204.2 L 495.9 256.4 L 509.5 256.4" id="11,9" style=""></path><path d="M 495.9 204.2 L 495.9 152.1 L 556.3 152.1" id="11,10" style=""></path><path d="M 197.4 140.2 L 197.4 204.2 L 495.9 204.2" id="13,11" style=""></path><path d="M 197.4 140.2 L 197.4 76.2 L 279.0 76.2" id="13,12" style=""></path><path d="M 51.0 231.5 L 51.0 140.2 L 197.4 140.2" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(574.389,322.818)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(574.389,284.87)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(574.389,246.922)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.389,208.974)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(574.389,171.026)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(574.389,133.078)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(574.389,95.13)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(574.389,57.1819)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



## External ticks on ordinary axes

`set_axes_ticks_external` places ticks outside the spine and reserves a small amount of additional space for their labels. It styles existing axes without making hidden axes visible. Repeated calls update the style without repeatedly shrinking the plot.

Below, the axes show drawing coordinates: the horizontal coordinate is tree depth and the vertical coordinate locates tips. These are ordinary axes, not the companion ruler created by a tree-scale annotation.


```python
c, a, m = tree.draw(width=650, height=440, scale_bar=False)

# Reveal the host axes before styling their ticks.
a.show = True
a.x.show = True
a.y.show = True
a.x.label.text = "Drawing depth coordinate"
a.y.label.text = "Tip-position coordinate"
tree.annotate.set_axes_ticks_external(a, show_domain=True)
c
```




<div class="toyplot" id="t1bebc521557242199632a1a1362b4c97" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="440.0px" viewBox="0 0 650.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t635f4e869a3e4a2393b7df6de8ca411a"><g class="toyplot-coordinates-Cartesian" id="t4a02fc8a85164d8286357dd70fa4b396"><clipPath id="tab7767e53fe04c79b259a16a42383476"><rect x="45.0" y="45.0" width="560.0" height="350.0"></rect></clipPath><g clip-path="url(#tab7767e53fe04c79b259a16a42383476)"><g class="toytree-mark-Toytree" id="td10cd716a9df4c3c97b3d3fc7c2d887b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 61.0 272.5 L 61.0 372.8 L 564.4 372.8" id="14,0" style=""></path><path d="M 502.0 299.8 L 502.0 331.1 L 564.4 331.1" id="9,1" style=""></path><path d="M 505.1 268.5 L 505.1 289.4 L 564.4 289.4" id="8,2" style=""></path><path d="M 505.1 268.5 L 505.1 247.7 L 564.4 247.7" id="8,3" style=""></path><path d="M 547.0 185.1 L 547.0 206.0 L 564.4 206.0" id="10,4" style=""></path><path d="M 547.0 185.1 L 547.0 164.3 L 564.4 164.3" id="10,5" style=""></path><path d="M 280.3 101.7 L 280.3 122.6 L 564.4 122.6" id="12,6" style=""></path><path d="M 280.3 101.7 L 280.3 80.9 L 564.4 80.9" id="12,7" style=""></path><path d="M 502.0 299.8 L 502.0 268.5 L 505.1 268.5" id="9,8" style=""></path><path d="M 488.9 242.5 L 488.9 299.8 L 502.0 299.8" id="11,9" style=""></path><path d="M 488.9 242.5 L 488.9 185.1 L 547.0 185.1" id="11,10" style=""></path><path d="M 201.9 172.1 L 201.9 242.5 L 488.9 242.5" id="13,11" style=""></path><path d="M 201.9 172.1 L 201.9 101.7 L 280.3 101.7" id="13,12" style=""></path><path d="M 61.0 272.5 L 61.0 172.1 L 201.9 172.1" id="14,13" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(564.394,372.814)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(564.394,331.105)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(564.394,289.397)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(564.394,247.688)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(564.394,205.98)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(564.394,164.271)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(564.394,122.563)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(564.394,80.8543)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g></g></g></g><g class="toyplot-coordinates-Axis" id="t86839f87dd5f402c802c100c29061219" transform="translate(60.0,380.0)translate(0,15.0)"><line x1="0.9520935279197493" y1="0" x2="505.5616633253573" y2="0" style=""></line><g><line x1="0.9520935279197493" y1="5.0" x2="0.9520935279197493" y2="0" style=""></line><line x1="253.25687842663854" y1="5.0" x2="253.25687842663854" y2="0" style=""></line><line x1="505.5616633253573" y1="5.0" x2="505.5616633253573" y2="0" style=""></line></g><g><g transform="translate(0.9520935279197493,10.0)"><text x="-8.615" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.0</text></g><g transform="translate(253.25687842663854,10.0)"><text x="-8.615" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5</text></g><g transform="translate(505.5616633253573,10.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g></g><g transform="translate(265.0,30.0)"><text x="-74.01" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Drawing depth coordinate</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-5.0" y2="7.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-10.0" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t2b43f2a285fc4b6a819b1da6e5837141" transform="translate(60.0,380.0)rotate(-90.0)translate(0,-15.0)"><line x1="6.581782566111645" y1="0" x2="299.10545217107415" y2="0" style=""></line><g><line x1="6.581782566111645" y1="-5.0" x2="6.581782566111645" y2="0" style=""></line><line x1="111.05452171074108" y1="-5.0" x2="111.05452171074108" y2="0" style=""></line><line x1="215.52726085537057" y1="-5.0" x2="215.52726085537057" y2="0" style=""></line><line x1="320.0" y1="-5.0" x2="320.0" y2="0" style=""></line></g><g><g transform="translate(6.581782566111645,-10.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(111.05452171074108,-10.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(215.52726085537057,-10.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(320.0,-10.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(160.0,-30.0)"><text x="-66.672" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip-position coordinate</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="5.0" y2="-7.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="10.0" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t635f4e869a3e4a2393b7df6de8ca411a";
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
        })(modules["toyplot.coordinates.Axis"],"t86839f87dd5f402c802c100c29061219",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.04843018867924531, "min": -1.0018867924528303}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 530.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2b43f2a285fc4b6a819b1da6e5837141",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.5, "min": -0.15749999999999975}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 320.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



## Use the appropriate axes

External tick styling operates on the Cartesian axes you pass to it. To style a companion scale bar, use that scale method's tick, spine, and label options instead. Outlines and external ticks do not change tree topology, branch lengths, or annotation values.

- [Tree scale bars](anno-add-axes-scale-bar-to-tree.md) show branch-length units and control ruler labels, ticks, and placement.
- [Mark scale bars](anno-add-axes-scale-bar-to-mark.md) show the units of annotation data and can align their rulers with the tree ruler.
- [Coordinates and axes](drawing-coordinates.md#cartesian-axes-styling) explains direct Cartesian styling when combining trees with other plots.
