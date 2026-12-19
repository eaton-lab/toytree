<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate stochastic character maps

`pcm.simulate_stochastic_map` samples complete histories of a discrete character, including the positions of changes within branches. Use it when you have observed states and a fitted CTMC model and want possible evolutionary paths connecting those observations.

This is **conditional simulation**: every map respects the supplied observations. To generate new trait observations from chosen rates instead, use [simulate discrete traits](pcm-simulate-discrete.md). Here we generate a small example dataset, fit an equal-rates model, and examine several histories compatible with the same tips. Stochastic mapping provides a distribution of possible histories rather than a single reconstructed path ([Bollback 2006](https://doi.org/10.1186/1471-2105-7-88)).

## Prepare observations and a model

The simulator needs a tree with branch lengths, discrete observations, and a result from `fit_discrete_ctmc`. Our example has three states, A, B, and C. We retain only the simulated tip states so that the ancestors remain unknown during fitting and mapping.


```python
import pandas as pd
import toytree

```


```python
# Generate tip observations; leave ancestral states unknown.
tree = toytree.rtree.unittree(ntips=12, treeheight=1.0, seed=123)
tree.pcm.simulate_discrete_trait(
    nstates=3, model="ER", state_labels="ABC",
    name="X", tips_only=True, inplace=True, seed=2,
);

```


```python
# Draw the observations before fitting the model.
c, a, m = tree.draw(width=650, height=420, layout="r")
tips = tree.annotate.add_tip_markers(a, color=("X", "Set2"), size=10)
tree.annotate.add_legend_from_annotation_marker(a, tips, label="Observed state");
```


<div class="toyplot" id="t38626126b81a43879e5dfe20226f9b55" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="420.0px" viewBox="0 0 650.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="te4dba7670835417ca83931a19158e4f5"><g class="toyplot-coordinates-Cartesian" id="t034474f03e6b4301ab93f8bd7198c7c8"><clipPath id="t08848b44fe9249069fba20f5b15f14d9"><rect x="35.0" y="35.0" width="580.0" height="350.0"></rect></clipPath><g clip-path="url(#t08848b44fe9249069fba20f5b15f14d9)"><g class="toytree-mark-Toytree" id="ta1eb99c7ede04e45ba619821526f6e66"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 257.7 353.3 L 257.7 362.8 L 567.7 362.8" id="12,0" style=""></path><path d="M 257.7 353.3 L 257.7 343.8 L 567.7 343.8" id="12,1" style=""></path><path d="M 464.3 315.2 L 464.3 324.8 L 567.7 324.8" id="13,2" style=""></path><path d="M 464.3 315.2 L 464.3 305.7 L 567.7 305.7" id="13,3" style=""></path><path d="M 361.0 301.0 L 361.0 286.7 L 567.7 286.7" id="14,4" style=""></path><path d="M 361.0 253.4 L 361.0 267.7 L 567.7 267.7" id="16,5" style=""></path><path d="M 464.3 239.1 L 464.3 248.6 L 567.7 248.6" id="15,6" style=""></path><path d="M 464.3 239.1 L 464.3 229.6 L 567.7 229.6" id="15,7" style=""></path><path d="M 154.3 193.9 L 154.3 210.6 L 567.7 210.6" id="21,8" style=""></path><path d="M 257.7 177.3 L 257.7 191.5 L 567.7 191.5" id="20,9" style=""></path><path d="M 361.0 163.0 L 361.0 172.5 L 567.7 172.5" id="19,10" style=""></path><path d="M 361.0 163.0 L 361.0 153.5 L 567.7 153.5" id="19,11" style=""></path><path d="M 154.3 315.2 L 154.3 353.3 L 257.7 353.3" id="18,12" style=""></path><path d="M 361.0 301.0 L 361.0 315.2 L 464.3 315.2" id="14,13" style=""></path><path d="M 257.7 277.2 L 257.7 301.0 L 361.0 301.0" id="17,14" style=""></path><path d="M 361.0 253.4 L 361.0 239.1 L 464.3 239.1" id="16,15" style=""></path><path d="M 257.7 277.2 L 257.7 253.4 L 361.0 253.4" id="17,16" style=""></path><path d="M 154.3 315.2 L 154.3 277.2 L 257.7 277.2" id="18,17" style=""></path><path d="M 51.0 254.6 L 51.0 315.2 L 154.3 315.2" id="22,18" style=""></path><path d="M 257.7 177.3 L 257.7 163.0 L 361.0 163.0" id="20,19" style=""></path><path d="M 154.3 193.9 L 154.3 177.3 L 257.7 177.3" id="21,20" style=""></path><path d="M 51.0 254.6 L 51.0 193.9 L 154.3 193.9" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(567.66,362.824)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(567.66,343.791)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(567.66,324.757)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(567.66,305.724)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(567.66,286.691)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(567.66,267.658)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(567.66,248.625)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(567.66,229.592)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(567.66,210.558)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(567.66,191.525)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(567.66,172.492)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(567.66,153.459)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Markers" id="tdb25c05e253e493699badff79a7e2d0e" style="stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Mark-0" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(567.66,362.824)"><circle r="5.0"></circle></g><g id="Mark-1" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,343.791)"><circle r="5.0"></circle></g><g id="Mark-2" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,324.757)"><circle r="5.0"></circle></g><g id="Mark-3" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,305.724)"><circle r="5.0"></circle></g><g id="Mark-4" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,286.691)"><circle r="5.0"></circle></g><g id="Mark-5" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,267.658)"><circle r="5.0"></circle></g><g id="Mark-6" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0" transform="translate(567.66,248.625)"><circle r="5.0"></circle></g><g id="Mark-7" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(567.66,229.592)"><circle r="5.0"></circle></g><g id="Mark-8" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,210.558)"><circle r="5.0"></circle></g><g id="Mark-9" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0" transform="translate(567.66,191.525)"><circle r="5.0"></circle></g><g id="Mark-10" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(567.66,172.492)"><circle r="5.0"></circle></g><g id="Mark-11" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0" transform="translate(567.66,153.459)"><circle r="5.0"></circle></g></g><g id="td38c3203b4c041758b81219733875dd9" class="toytree-Annotation-Legend" transform="translate(296.37301204829794,72.0589517333315)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><circle r="5.0"></circle></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(12.957,-15.2)"><text x="-43.35" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed state</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Fit the ER model to these observations. Its shared off-diagonal rate describes changes between any two states. For choosing ER, SYM, or ARD and interpreting estimated rates, see [fitting discrete CTMC models](pcm-fit-discrete.md).

The mapping step uses the fitted rate matrix and root prior. It samples the root and other unknown nodes conditional on all observations, then samples paths connecting those node states along each branch.


```python
# Fit rates, then sample histories conditional on the observed tips.
fit = tree.pcm.fit_discrete_ctmc(data="X", nstates=3, model="ER")
maps = tree.pcm.simulate_stochastic_map(
    data="X", model_fit=fit, nreplicates=200, seed=3,
)
```

These 200 maps share one tree, one dataset, and one set of fitted parameters. Variation among them describes uncertainty about histories under that fitted model. It does not include uncertainty in estimated rates, model choice, or the phylogeny.

## Draw a sampled history

Select one replicate with `map_id=0`. Colored intervals show the state along a branch; boundaries between colors mark sampled changes. Two endpoints with the same state can still be connected by a history that leaves that state and returns.


```python
c, a, m = tree.draw(width=650, height=420, layout="r", edge_type="p")
overlay = tree.annotate.add_edge_stochastic_map(
    a, maps, map_id=0, color="Set2", width=4,
)
tree.annotate.add_legend_from_annotation_marker(a, overlay, label="State");
```


<div class="toyplot" id="t608bc5f12f5a4cfba5d88ba4e618f6d6" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="420.0px" viewBox="0 0 650.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf6e8ba6bc7bf485d8f55e58efaba477e"><g class="toyplot-coordinates-Cartesian" id="t3bb0bd5c6c5a420386265b3b92c4e0bd"><clipPath id="t0469c4f3add74d5aa4afb66a1b86ca97"><rect x="35.0" y="35.0" width="580.0" height="350.0"></rect></clipPath><g clip-path="url(#t0469c4f3add74d5aa4afb66a1b86ca97)"><g class="toytree-mark-Toytree" id="t51e062da99834a87b03e43b7bb08e628"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 257.7 353.3 L 257.7 362.8 L 567.7 362.8" id="12,0" style=""></path><path d="M 257.7 353.3 L 257.7 343.8 L 567.7 343.8" id="12,1" style=""></path><path d="M 464.3 315.2 L 464.3 324.8 L 567.7 324.8" id="13,2" style=""></path><path d="M 464.3 315.2 L 464.3 305.7 L 567.7 305.7" id="13,3" style=""></path><path d="M 361.0 301.0 L 361.0 286.7 L 567.7 286.7" id="14,4" style=""></path><path d="M 361.0 253.4 L 361.0 267.7 L 567.7 267.7" id="16,5" style=""></path><path d="M 464.3 239.1 L 464.3 248.6 L 567.7 248.6" id="15,6" style=""></path><path d="M 464.3 239.1 L 464.3 229.6 L 567.7 229.6" id="15,7" style=""></path><path d="M 154.3 193.9 L 154.3 210.6 L 567.7 210.6" id="21,8" style=""></path><path d="M 257.7 177.3 L 257.7 191.5 L 567.7 191.5" id="20,9" style=""></path><path d="M 361.0 163.0 L 361.0 172.5 L 567.7 172.5" id="19,10" style=""></path><path d="M 361.0 163.0 L 361.0 153.5 L 567.7 153.5" id="19,11" style=""></path><path d="M 154.3 315.2 L 154.3 353.3 L 257.7 353.3" id="18,12" style=""></path><path d="M 361.0 301.0 L 361.0 315.2 L 464.3 315.2" id="14,13" style=""></path><path d="M 257.7 277.2 L 257.7 301.0 L 361.0 301.0" id="17,14" style=""></path><path d="M 361.0 253.4 L 361.0 239.1 L 464.3 239.1" id="16,15" style=""></path><path d="M 257.7 277.2 L 257.7 253.4 L 361.0 253.4" id="17,16" style=""></path><path d="M 154.3 315.2 L 154.3 277.2 L 257.7 277.2" id="18,17" style=""></path><path d="M 51.0 254.6 L 51.0 315.2 L 154.3 315.2" id="22,18" style=""></path><path d="M 257.7 177.3 L 257.7 163.0 L 361.0 163.0" id="20,19" style=""></path><path d="M 154.3 193.9 L 154.3 177.3 L 257.7 177.3" id="21,20" style=""></path><path d="M 51.0 254.6 L 51.0 193.9 L 154.3 193.9" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(567.66,362.824)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(567.66,343.791)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(567.66,324.757)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(567.66,305.724)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(567.66,286.691)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(567.66,267.658)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(567.66,248.625)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(567.66,229.592)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(567.66,210.558)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(567.66,191.525)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(567.66,172.492)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(567.66,153.459)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Lines" id="ta8eeaafcec9241309ae6f6e9b233681a" style="stroke-linecap:butt"><path id="Line-0" d="M 257.66401 362.82366 L 534.09089 362.82366" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-1" d="M 534.09089 362.82366 L 567.66002 362.82366" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-2" d="M 257.66401 362.82366 L 257.66401 353.30708" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-3" d="M 257.66401 343.7905 L 403.76813 343.7905" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-4" d="M 403.76813 343.7905 L 567.66002 343.7905" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-5" d="M 257.66401 343.7905 L 257.66401 353.30708" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-6" d="M 464.32802 324.75735 L 467.46373 324.75735" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-7" d="M 467.46373 324.75735 L 567.66002 324.75735" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-8" d="M 464.32802 324.75735 L 464.32802 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-9" d="M 464.32802 305.72419 L 502.99939 305.72419" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-10" d="M 502.99939 305.72419 L 567.66002 305.72419" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-11" d="M 464.32802 305.72419 L 464.32802 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-12" d="M 360.99601 286.69104 L 497.49761 286.69104" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-13" d="M 497.49761 286.69104 L 567.66002 286.69104" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-14" d="M 360.99601 286.69104 L 360.99601 300.9659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-15" d="M 360.99601 267.65788 L 422.61559 267.65788" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-16" d="M 422.61559 267.65788 L 491.21298 267.65788" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-17" d="M 491.21298 267.65788 L 567.66002 267.65788" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-18" d="M 360.99601 267.65788 L 360.99601 253.38302" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-19" d="M 464.32802 248.62473 L 538.95076 248.62473" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-20" d="M 538.95076 248.62473 L 567.66002 248.62473" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-21" d="M 464.32802 248.62473 L 464.32802 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-22" d="M 464.32802 229.59157 L 567.66002 229.59157" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-23" d="M 464.32802 229.59157 L 464.32802 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-24" d="M 154.332 210.55842 L 436.55193 210.55842" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-25" d="M 436.55193 210.55842 L 493.29229 210.55842" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-26" d="M 493.29229 210.55842 L 567.66002 210.55842" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-27" d="M 154.332 210.55842 L 154.332 193.90441" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-28" d="M 257.66401 191.52526 L 492.85968 191.52526" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-29" d="M 492.85968 191.52526 L 567.66002 191.52526" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-30" d="M 257.66401 191.52526 L 257.66401 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-31" d="M 360.99601 172.49211 L 567.66002 172.49211" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-32" d="M 360.99601 172.49211 L 360.99601 162.97553" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-33" d="M 360.99601 153.45895 L 567.66002 153.45895" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-34" d="M 360.99601 153.45895 L 360.99601 162.97553" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-35" d="M 154.332 353.30708 L 257.66401 353.30708" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-36" d="M 154.332 353.30708 L 154.332 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-37" d="M 360.99601 315.24077 L 464.32802 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-38" d="M 360.99601 315.24077 L 360.99601 300.9659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-39" d="M 257.66401 300.9659 L 360.99601 300.9659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-40" d="M 257.66401 300.9659 L 257.66401 277.17446" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-41" d="M 360.99601 239.10815 L 464.32802 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-42" d="M 360.99601 239.10815 L 360.99601 253.38302" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-43" d="M 257.66401 253.38302 L 360.99601 253.38302" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-44" d="M 257.66401 253.38302 L 257.66401 277.17446" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-45" d="M 154.332 277.17446 L 257.66401 277.17446" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-46" d="M 154.332 277.17446 L 154.332 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-47" d="M 50.999999 315.24077 L 154.332 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-48" d="M 50.999999 315.24077 L 50.999999 254.57259" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-49" d="M 257.66401 162.97553 L 360.99601 162.97553" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-50" d="M 257.66401 162.97553 L 257.66401 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-51" d="M 154.332 177.2504 L 257.66401 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-52" d="M 154.332 177.2504 L 154.332 193.90441" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-53" d="M 50.999999 193.90441 L 154.332 193.90441" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-54" d="M 50.999999 193.90441 L 50.999999 254.57259" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path></g><g id="t1e783d5f77a74ba0a092fa62fdff01f0" class="toytree-Annotation-Legend" transform="translate(296.24801204829794,72.0589517333315)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-linecap:butt;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-linecap:butt;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-linecap:butt;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(13.082,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


A second map shows why one drawing cannot summarize the whole analysis. The observations stay fixed while paths through the ancestors and branches can change. Keep the full result as the plotting input so that the palette stays consistent across replicates.


```python
c, a, m = tree.draw(width=650, height=420, layout="r", edge_type="p")
overlay = tree.annotate.add_edge_stochastic_map(
    a, maps, map_id=1, color="Set2", width=4,
)
tree.annotate.add_legend_from_annotation_marker(a, overlay, label="State");
```


<div class="toyplot" id="tfb61bc1cc5ed4f67b88bfc2ad460d9ba" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="420.0px" viewBox="0 0 650.0 420.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7fd8783020f943b0a03e2d2ba4040fc8"><g class="toyplot-coordinates-Cartesian" id="tc8b5a202286345cc8e532152476a536d"><clipPath id="tbb707353fbbb4484aec1a6d3d4db081c"><rect x="35.0" y="35.0" width="580.0" height="350.0"></rect></clipPath><g clip-path="url(#tbb707353fbbb4484aec1a6d3d4db081c)"><g class="toytree-mark-Toytree" id="tc2d272c588c34e1181151f7d02003417"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 257.7 353.3 L 257.7 362.8 L 567.7 362.8" id="12,0" style=""></path><path d="M 257.7 353.3 L 257.7 343.8 L 567.7 343.8" id="12,1" style=""></path><path d="M 464.3 315.2 L 464.3 324.8 L 567.7 324.8" id="13,2" style=""></path><path d="M 464.3 315.2 L 464.3 305.7 L 567.7 305.7" id="13,3" style=""></path><path d="M 361.0 301.0 L 361.0 286.7 L 567.7 286.7" id="14,4" style=""></path><path d="M 361.0 253.4 L 361.0 267.7 L 567.7 267.7" id="16,5" style=""></path><path d="M 464.3 239.1 L 464.3 248.6 L 567.7 248.6" id="15,6" style=""></path><path d="M 464.3 239.1 L 464.3 229.6 L 567.7 229.6" id="15,7" style=""></path><path d="M 154.3 193.9 L 154.3 210.6 L 567.7 210.6" id="21,8" style=""></path><path d="M 257.7 177.3 L 257.7 191.5 L 567.7 191.5" id="20,9" style=""></path><path d="M 361.0 163.0 L 361.0 172.5 L 567.7 172.5" id="19,10" style=""></path><path d="M 361.0 163.0 L 361.0 153.5 L 567.7 153.5" id="19,11" style=""></path><path d="M 154.3 315.2 L 154.3 353.3 L 257.7 353.3" id="18,12" style=""></path><path d="M 361.0 301.0 L 361.0 315.2 L 464.3 315.2" id="14,13" style=""></path><path d="M 257.7 277.2 L 257.7 301.0 L 361.0 301.0" id="17,14" style=""></path><path d="M 361.0 253.4 L 361.0 239.1 L 464.3 239.1" id="16,15" style=""></path><path d="M 257.7 277.2 L 257.7 253.4 L 361.0 253.4" id="17,16" style=""></path><path d="M 154.3 315.2 L 154.3 277.2 L 257.7 277.2" id="18,17" style=""></path><path d="M 51.0 254.6 L 51.0 315.2 L 154.3 315.2" id="22,18" style=""></path><path d="M 257.7 177.3 L 257.7 163.0 L 361.0 163.0" id="20,19" style=""></path><path d="M 154.3 193.9 L 154.3 177.3 L 257.7 177.3" id="21,20" style=""></path><path d="M 51.0 254.6 L 51.0 193.9 L 154.3 193.9" id="22,21" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(567.66,362.824)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(567.66,343.791)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(567.66,324.757)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(567.66,305.724)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(567.66,286.691)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(567.66,267.658)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(567.66,248.625)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(567.66,229.592)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(567.66,210.558)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(567.66,191.525)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(567.66,172.492)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(567.66,153.459)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g><g class="toytree-Annotation-Lines" id="t445f7dec77f24bb591e1b749c8a0c4a9" style="stroke-linecap:butt"><path id="Line-0" d="M 257.66401 362.82366 L 410.44461 362.82366" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-1" d="M 410.44461 362.82366 L 567.66002 362.82366" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-2" d="M 257.66401 362.82366 L 257.66401 353.30708" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-3" d="M 257.66401 343.7905 L 323.9062 343.7905" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-4" d="M 323.9062 343.7905 L 477.18607 343.7905" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-5" d="M 477.18607 343.7905 L 567.66002 343.7905" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-6" d="M 257.66401 343.7905 L 257.66401 353.30708" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-7" d="M 464.32802 324.75735 L 567.66002 324.75735" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-8" d="M 464.32802 324.75735 L 464.32802 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-9" d="M 464.32802 305.72419 L 567.66002 305.72419" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-10" d="M 464.32802 305.72419 L 464.32802 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-11" d="M 360.99601 286.69104 L 567.66002 286.69104" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-12" d="M 360.99601 286.69104 L 360.99601 300.9659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-13" d="M 360.99601 267.65788 L 567.66002 267.65788" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-14" d="M 360.99601 267.65788 L 360.99601 253.38302" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-15" d="M 464.32802 248.62473 L 567.66002 248.62473" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-16" d="M 464.32802 248.62473 L 464.32802 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-17" d="M 464.32802 229.59157 L 533.51224 229.59157" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-18" d="M 533.51224 229.59157 L 567.66002 229.59157" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-19" d="M 464.32802 229.59157 L 464.32802 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-20" d="M 154.332 210.55842 L 567.66002 210.55842" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-21" d="M 154.332 210.55842 L 154.332 193.90441" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-22" d="M 257.66401 191.52526 L 429.6304 191.52526" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-23" d="M 429.6304 191.52526 L 567.66002 191.52526" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-24" d="M 257.66401 191.52526 L 257.66401 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-25" d="M 360.99601 172.49211 L 567.66002 172.49211" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-26" d="M 360.99601 172.49211 L 360.99601 162.97553" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-27" d="M 360.99601 153.45895 L 567.66002 153.45895" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-28" d="M 360.99601 153.45895 L 360.99601 162.97553" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-29" d="M 154.332 353.30708 L 257.66401 353.30708" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-30" d="M 154.332 353.30708 L 154.332 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-31" d="M 360.99601 315.24077 L 464.32802 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-32" d="M 360.99601 315.24077 L 360.99601 300.9659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-33" d="M 257.66401 300.9659 L 360.99601 300.9659" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-34" d="M 257.66401 300.9659 L 257.66401 277.17446" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-35" d="M 360.99601 239.10815 L 401.67419 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-36" d="M 401.67419 239.10815 L 464.32802 239.10815" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(55.3%,62.7%,79.6%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-37" d="M 360.99601 239.10815 L 360.99601 253.38302" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-38" d="M 257.66401 253.38302 L 360.99601 253.38302" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-39" d="M 257.66401 253.38302 L 257.66401 277.17446" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-40" d="M 154.332 277.17446 L 257.66401 277.17446" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-41" d="M 154.332 277.17446 L 154.332 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-42" d="M 50.999999 315.24077 L 154.332 315.24077" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-43" d="M 50.999999 315.24077 L 50.999999 254.57259" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-44" d="M 257.66401 162.97553 L 360.99601 162.97553" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-45" d="M 257.66401 162.97553 L 257.66401 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-46" d="M 154.332 177.2504 L 193.64706 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-47" d="M 193.64706 177.2504 L 257.66401 177.2504" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(40.0%,76.1%,64.7%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-48" d="M 154.332 177.2504 L 154.332 193.90441" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-49" d="M 50.999999 193.90441 L 154.332 193.90441" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path><path id="Line-50" d="M 50.999999 193.90441 L 50.999999 254.57259" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(98.8%,55.3%,38.4%);stroke-opacity:1.0;stroke-linecap:butt;stroke-width:4.0"></path></g><g id="t8b488c9c15d34f3c88a5d6dc87a97124" class="toytree-Annotation-Legend" transform="translate(296.24801204829794,72.0589517333315)"><g transform="translate(5.0,7.199999999999999)" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-linecap:butt;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,7.199999999999999)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">A</text></g><g transform="translate(5.0,29.599999999999998)" style="fill:rgb(98.8%,55.3%,38.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-linecap:butt;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,29.599999999999998)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">B</text></g><g transform="translate(5.0,52.0)" style="fill:rgb(55.3%,62.7%,79.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;stroke-linecap:butt;stroke-width:1.0"><rect x="-5.0" y="-5.0" width="10.0" height="10.0"></rect></g><g transform="translate(18.0,52.0)"><text x="0" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">C</text></g><g transform="translate(13.082,-15.2)"><text x="-14.67" y="3.0660000000000003" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">State</text></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Use the [overlay annotation tutorial](anno-add-edge-stochastic-map.md) for edge selection, line styling, alternative layouts, and segment-table inputs. The drawings above illustrate possible histories; repeated maps provide the basis for numerical summaries.

## Inspect the sampled paths

The `segments` table has one row for each uninterrupted state interval. `t_start` and `t_end` measure distance **from the parent toward the child**, in branch-length units. `edge_id` indexes rows of `tree.get_edges("idx")`; the `child` and `parent` columns give node indices explicitly.

For each edge and map, segment durations sum to the branch length. The example below inspects a single edge, making the start, any internal changes, and the final endpoint easier to follow.


```python
# Select one branch in the first sampled history.
segments = maps.segments
columns = ["edge_id", "parent", "child", "state", "t_start", "t_end", "duration"]
segments.loc[(segments.map_id == 0) & (segments.edge_id == 1), columns]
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
      <th>edge_id</th>
      <th>parent</th>
      <th>child</th>
      <th>state</th>
      <th>t_start</th>
      <th>t_end</th>
      <th>duration</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>2</th>
      <td>1</td>
      <td>12</td>
      <td>1</td>
      <td>A</td>
      <td>0.000000</td>
      <td>0.282786</td>
      <td>0.282786</td>
    </tr>
    <tr>
      <th>3</th>
      <td>1</td>
      <td>12</td>
      <td>1</td>
      <td>B</td>
      <td>0.282786</td>
      <td>0.600000</td>
      <td>0.317214</td>
    </tr>
  </tbody>
</table>
</div>



The result also stores sampled node states and derived event tables. These distinguish where a state was sampled from where a change occurred; assigning states only to nodes would miss changes within branches.


```python
# Each row records an actual state change within a sampled branch.
maps.events.head()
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
      <th>map_id</th>
      <th>edge_id</th>
      <th>child</th>
      <th>parent</th>
      <th>from_state_idx</th>
      <th>to_state_idx</th>
      <th>from_state</th>
      <th>to_state</th>
      <th>time_from_parent</th>
      <th>time_from_child</th>
      <th>time_abs</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>12</td>
      <td>0</td>
      <td>2</td>
      <td>A</td>
      <td>C</td>
      <td>0.535027</td>
      <td>0.064973</td>
      <td>0.064973</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0</td>
      <td>1</td>
      <td>1</td>
      <td>12</td>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>0.282786</td>
      <td>0.317214</td>
      <td>0.317214</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0</td>
      <td>2</td>
      <td>2</td>
      <td>13</td>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>0.006069</td>
      <td>0.193931</td>
      <td>0.193931</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0</td>
      <td>3</td>
      <td>3</td>
      <td>13</td>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>0.074849</td>
      <td>0.125151</td>
      <td>0.125151</td>
    </tr>
    <tr>
      <th>4</th>
      <td>0</td>
      <td>4</td>
      <td>4</td>
      <td>14</td>
      <td>0</td>
      <td>1</td>
      <td>A</td>
      <td>B</td>
      <td>0.264200</td>
      <td>0.135800</td>
      <td>0.135800</td>
    </tr>
  </tbody>
</table>
</div>



## Summarize repeated maps

Dwell time is total branch time spent in a state, summed over the tree. It uses the same units as the branches. With arbitrary branch-length units, these values have no calendar-time interpretation.


```python
# Summarize time in each state across the 200 histories.
columns = ["state", "mean_total_time", "q025_total_time", "q975_total_time"]
maps.dwell_stats[columns].round(3)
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
      <th>state</th>
      <th>mean_total_time</th>
      <th>q025_total_time</th>
      <th>q975_total_time</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>1.748</td>
      <td>0.457</td>
      <td>4.117</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>4.126</td>
      <td>1.851</td>
      <td>5.815</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1.127</td>
      <td>0.199</td>
      <td>3.311</td>
    </tr>
  </tbody>
</table>
</div>



State B occupies the most total branch time on average in this example. The `q025_total_time` and `q975_total_time` columns bound the central 95% of sampled dwell times, showing how much that quantity varies across compatible histories. These intervals are conditional on the fitted parameters. They are not confidence intervals for the mean dwell time.

Transition summaries count events between pairs of states. Counts and rates answer different questions: counts describe events across the available branches, whereas rates describe the instantaneous process per unit branch length.


```python
# Summarize event counts, including maps with zero events for a state pair.
columns = ["from_state", "to_state", "mean", "q025", "q975", "prob_nonzero"]
maps.transition_stats[columns].round(3)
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
      <th>from_state</th>
      <th>to_state</th>
      <th>mean</th>
      <th>q025</th>
      <th>q975</th>
      <th>prob_nonzero</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>B</td>
      <td>1.880</td>
      <td>0.0</td>
      <td>5.025</td>
      <td>0.800</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>C</td>
      <td>1.020</td>
      <td>0.0</td>
      <td>3.025</td>
      <td>0.630</td>
    </tr>
    <tr>
      <th>2</th>
      <td>B</td>
      <td>A</td>
      <td>2.025</td>
      <td>0.0</td>
      <td>5.000</td>
      <td>0.900</td>
    </tr>
    <tr>
      <th>3</th>
      <td>B</td>
      <td>C</td>
      <td>1.830</td>
      <td>0.0</td>
      <td>4.000</td>
      <td>0.860</td>
    </tr>
    <tr>
      <th>4</th>
      <td>C</td>
      <td>A</td>
      <td>1.085</td>
      <td>0.0</td>
      <td>3.025</td>
      <td>0.670</td>
    </tr>
    <tr>
      <th>5</th>
      <td>C</td>
      <td>B</td>
      <td>1.555</td>
      <td>0.0</td>
      <td>5.025</td>
      <td>0.735</td>
    </tr>
  </tbody>
</table>
</div>



For a question about a particular branch, use `edge_transition_stats` or `transition_probability`. The [stochastic-mapping analysis tutorial](pcm-stochastic-mapping.md#branch-specific-gains) demonstrates a branch-specific gain question and compares conclusions under different fitted models.

## Could the same state have originated repeatedly?

Count entries into state B across each complete history. This sums transitions into B from either alternative state; it excludes an initial B state at the root. Histories with no entries must contribute zero rather than disappear from the calculation.


```python
# Count all origins of B, including zero-event histories.
origins = maps.transitions.query("to_state == 'B'").groupby("map_id")["count"].sum()
pd.Series({
    "Mean entries into B": origins.mean(),
    "Fraction with at least two entries": (origins >= 2).mean(),
}).round(3)
```




    Mean entries into B                   3.435
    Fraction with at least two entries    0.800
    dtype: float64



In this run, 80% of histories contain at least two entries into B, with about 3.44 entries per history on average. These summaries support repeated origins under the fitted ER model, conditional on these observations and rates. They do not identify which branches carried the gains. For a localized question, follow the [branch-specific gains example](pcm-stochastic-mapping.md#branch-specific-gains).

## Choose replicates and reproduce a run

Use a few maps to check inputs and drawings, then increase `nreplicates` for numerical summaries. More maps reduce Monte Carlo error; they do not remove uncertainty about the history. For an estimated event probability based on N independent maps, the Monte Carlo standard error is approximately `sqrt(p * (1 - p) / N)`. At p = 0.5, 200 maps give about 0.035, while 2,000 give about 0.011.

An integer `seed` reproduces a run with unchanged inputs and software. Repeating the same call with that seed repeats its maps; it does not provide additional independent samples. A NumPy `Generator` advances across calls when separate batches are needed.

The default `engine="uniformization"` samples branch paths conditional on their endpoints. `engine="rejection"` is an alternative that simulates paths and accepts those reaching the required endpoint; rare endpoints can make it inefficient. Keep the default for routine work. `max_branch_attempts` limits rejection attempts and fallback behavior.

Pass the original scalar observations as a feature name or pandas Series. Missing values remain unknown, while supplied internal-node states constrain the histories too. For a simulation-and-reconstruction exercise, pass only tip observations unless conditioning on known ancestors is intentional. Marginal ancestral probabilities are not observations to feed back into this sampler.

## Validation

The [stochastic-mapping regression tests](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/tests/pcm/test_sim_stochastic_mapping.py) check branch-duration totals, parent-to-child endpoint consistency, seed reproducibility, summary tables, and irreversible transitions. They also compare conditioned moments from uniformization and rejection sampling. These checks address whether sampled histories follow the specified model; biological conclusions still depend on how well that model represents the character.

## References

- Nielsen, R. (2002). [Mapping mutations on phylogenies](https://doi.org/10.1080/10635150290102393). *Systematic Biology*, 51, 729–739.
- Bollback, J. P. (2006). [SIMMAP: stochastic character mapping of discrete traits on phylogenies](https://doi.org/10.1186/1471-2105-7-88). *BMC Bioinformatics*, 7, 88.
