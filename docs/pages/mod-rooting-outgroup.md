<div class="nb-md-page-hook" aria-hidden="true"></div>

# Outgroup rooting

An outgroup identifies which side of a branch lies outside your focal group. Use `root()` when that assignment is supported by information beyond the unrooted relationships themselves. The method places a root on the separating branch and returns a rooted copy by default.

Start with tip names. They make selections readable and remain useful after rerooting changes node indices. See [rooting basics](rooting.md) for the distinction between root status and drawing layout.

## One tip

A single tip always identifies its terminal branch. Here `out1` is treated as the outgroup.


```python
import toytree
```


```python
# Three clades meet at the top-level node of this unrooted tree.
tree = toytree.tree("((a:1,b:1):2,(c:1,d:1):2,(out1:1,out2:1):3);")
single = tree.root("out1")
single.draw();
```


<div class="toyplot" id="t5c5c0e10018644cfb972e681af1761d1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4a2a92fc067d43f38dfe338e46268669"><g class="toyplot-coordinates-Cartesian" id="ta26d4457d1154838b59fc05f035c7efc"><clipPath id="t3f881108a0cb4ecf99e13d6a72893572"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t3f881108a0cb4ecf99e13d6a72893572)"><g class="toytree-mark-Toytree" id="te49d44ab42734c568259e6401ec97c6e"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 181.7 L 51.0 217.8 L 64.6 217.8" id="10,0" style=""></path><path d="M 64.6 145.5 L 64.6 185.7 L 92.0 185.7" id="9,1" style=""></path><path d="M 201.3 137.5 L 201.3 153.6 L 228.6 153.6" id="6,2" style=""></path><path d="M 201.3 137.5 L 201.3 121.4 L 228.6 121.4" id="6,3" style=""></path><path d="M 201.3 73.2 L 201.3 89.3 L 228.6 89.3" id="7,4" style=""></path><path d="M 201.3 73.2 L 201.3 57.2 L 228.6 57.2" id="7,5" style=""></path><path d="M 146.6 105.4 L 146.6 137.5 L 201.3 137.5" id="8,6" style=""></path><path d="M 146.6 105.4 L 146.6 73.2 L 201.3 73.2" id="8,7" style=""></path><path d="M 64.6 145.5 L 64.6 105.4 L 146.6 105.4" id="9,8" style=""></path><path d="M 51.0 181.7 L 51.0 145.5 L 64.6 145.5" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(64.6491,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out1</text></g><g class="toytree-TipLabel" transform="translate(91.9701,185.707)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out2</text></g><g class="toytree-TipLabel" transform="translate(228.575,153.569)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(228.575,121.431)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(228.575,89.2931)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(228.575,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


This root separates `out1` from all other tips, including `out2`. If both outgroup species should lie outside the ingroup, select their entire clade instead.

## An outgroup clade

Pass the names as separate arguments. The selected tips must form one side of an edge in the unrooted tree. Selecting only some descendants of a larger clade does not automatically make all of that clade the outgroup.


```python
# Reroot directly; an explicit unroot() call is unnecessary.
clade = single.root("out1", "out2")
clade.draw();
```


<div class="toyplot" id="t6ade131cd90b4fa08c1ba704c8562588" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7432db8a34b244f0b4247686e5036e24"><g class="toyplot-coordinates-Cartesian" id="tcf7481e98c3b492eada0071040c87b5b"><clipPath id="t7ba36ca858d349e3932b42e3468acffd"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t7ba36ca858d349e3932b42e3468acffd)"><g class="toytree-mark-Toytree" id="tf553c48a737749609b8fc422e8608587"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 189.1 201.8 L 189.1 217.8 L 228.6 217.8" id="6,0" style=""></path><path d="M 189.1 201.8 L 189.1 185.7 L 228.6 185.7" id="6,1" style=""></path><path d="M 189.1 137.5 L 189.1 153.6 L 228.6 153.6" id="7,2" style=""></path><path d="M 189.1 137.5 L 189.1 121.4 L 228.6 121.4" id="7,3" style=""></path><path d="M 110.2 73.2 L 110.2 89.3 L 149.6 89.3" id="9,4" style=""></path><path d="M 110.2 73.2 L 110.2 57.2 L 149.6 57.2" id="9,5" style=""></path><path d="M 110.2 169.6 L 110.2 201.8 L 189.1 201.8" id="8,6" style=""></path><path d="M 110.2 169.6 L 110.2 137.5 L 189.1 137.5" id="8,7" style=""></path><path d="M 51.0 121.4 L 51.0 169.6 L 110.2 169.6" id="10,8" style=""></path><path d="M 51.0 121.4 L 51.0 73.2 L 110.2 73.2" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(228.575,217.845)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(228.575,185.707)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(228.575,153.569)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(228.575,121.431)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(149.648,89.2931)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out2</text></g><g class="toytree-TipLabel" transform="translate(149.648,57.1552)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out1</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Now `out1` and `out2` lie together on one side of the root. Their relationship to one another is unchanged. Internally, the method can also recognize an outgroup whose complementary ingroup forms the selectable clade under the current orientation.

The following selection cannot be separated from the other tips by cutting one branch.


```python
# Catch an invalid selection so the tutorial can continue.
try:
    tree.root("a", "c")
except toytree.utils.ToytreeError:
    print("a and c do not form one side of a single edge.")
```

    a and c do not form one side of a single edge.


The error means this tree does not contain the requested outgroup split. Revise the biological selection or inspect the tree; silently rooting on a larger MRCA would answer a different question. The rejected call leaves the tree unchanged.

## Root position

Selecting a branch does not identify where the ancestral root lies along it. With `root_dist=None`, the default, a newly selected branch is bisected. `root_dist` instead specifies an absolute distance from the selected clade's node toward the other end. It must be between zero and the full length of the branch, in the same units as the tree.


```python
# The branch separating the outgroup clade is three units long.
near = tree.root("out1", "out2", root_dist=0.5)
far = tree.root("out1", "out2", root_dist=2.5)

# Compare two positions on the same split.
toytree.mtree([near, far]).draw(
    shape=(1, 2), layout="d",
    tip_labels_style={"font-size": 12},
    width=560, height=320,
    label=["0.5 from outgroup clade", "2.5 from outgroup clade"],
    scale_bar=True, shared_axes=True,
);
```


<div class="toyplot" id="te7fddd611f5c4d93b552e1a6ce76d04b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="320.0px" viewBox="0 0 560.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tec360b4beea4451287bad83855328460"><g class="toyplot-coordinates-Cartesian" id="te9178224feec47149f991ece4815547d"><clipPath id="t5d0e597063ec4c6684accbc2e635de50"><rect x="35.0" y="50.0" width="220.0" height="220.0"></rect></clipPath><g clip-path="url(#t5d0e597063ec4c6684accbc2e635de50)"></g><g class="toyplot-coordinates-Axis" id="t65f43e40ce4443dcb8e971e09cc1ad16" transform="translate(35.0,270.0)rotate(-90.0)"><line x1="33.352000000000004" y1="0" x2="220.0" y2="0" style=""></line><g><line x1="33.352000000000004" y1="0" x2="33.352000000000004" y2="5.0" style=""></line><line x1="118.192" y1="0" x2="118.192" y2="5.0" style=""></line><line x1="203.032" y1="0" x2="203.032" y2="5.0" style=""></line></g><g><g transform="translate(33.352000000000004,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(118.192,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(203.032,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0aaa2c40dcb74f8191c8ffb3c0df4833"><clipPath id="t70296bc75fd841bd8366d46aa2605f81"><rect x="40.0" y="40.0" width="240.0" height="240.0"></rect></clipPath><g clip-path="url(#t70296bc75fd841bd8366d46aa2605f81)"><g class="toytree-mark-Toytree" id="t0a277af06f3f400ea24523e4a378cf23"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 77.8 67.0 L 57.2 67.0 L 57.2 100.9" id="6,0" style=""></path><path d="M 77.8 67.0 L 98.3 67.0 L 98.3 100.9" id="6,1" style=""></path><path d="M 160.0 202.7 L 139.4 202.7 L 139.4 236.6" id="7,2" style=""></path><path d="M 160.0 202.7 L 180.6 202.7 L 180.6 236.6" id="7,3" style=""></path><path d="M 242.2 202.7 L 221.7 202.7 L 221.7 236.6" id="8,4" style=""></path><path d="M 242.2 202.7 L 262.8 202.7 L 262.8 236.6" id="8,5" style=""></path><path d="M 139.4 50.0 L 77.8 50.0 L 77.8 67.0" id="10,6" style=""></path><path d="M 201.1 134.8 L 160.0 134.8 L 160.0 202.7" id="9,7" style=""></path><path d="M 201.1 134.8 L 242.2 134.8 L 242.2 202.7" id="9,8" style=""></path><path d="M 139.4 50.0 L 201.1 50.0 L 201.1 134.8" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(57.2,100.904)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out1</text></g><g class="toytree-TipLabel" transform="translate(98.32,100.904)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out2</text></g><g class="toytree-TipLabel" transform="translate(139.44,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(180.56,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(221.68,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.8,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(160.0,42.0)"><text x="-79.73700000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">0.5 from outgroup clade</text></g></g><g class="toyplot-coordinates-Cartesian" id="t730041bd71304811ab1c3b2c8b91d899"><clipPath id="t837248706c9f4320bafe9afa738a72bb"><rect x="314.5576791808874" y="50.0" width="219.99999999999994" height="220.0"></rect></clipPath><g clip-path="url(#t837248706c9f4320bafe9afa738a72bb)"></g><g class="toyplot-coordinates-Axis" id="tef2f9da28e5c4a0ebc43d9768ff02d96" transform="translate(314.5576791808874,270.0)rotate(-90.0)"><line x1="33.352000000000004" y1="0" x2="152.12800000000001" y2="0" style=""></line><g><line x1="33.352000000000004" y1="0" x2="33.352000000000004" y2="5.0" style=""></line><line x1="118.192" y1="0" x2="118.192" y2="5.0" style=""></line><line x1="203.032" y1="0" x2="203.032" y2="5.0" style=""></line></g><g><g transform="translate(33.352000000000004,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(118.192,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(203.032,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t8799411611ee4d8197b27ed1086a170d"><clipPath id="t4094bc378b5c4a868b2ae68f546419c5"><rect x="320.0" y="40.0" width="240.0" height="240.0"></rect></clipPath><g clip-path="url(#t4094bc378b5c4a868b2ae68f546419c5)"><g class="toytree-mark-Toytree" id="t0a6f8125146247e4bcc0cbed68700cf0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 357.4 202.7 L 336.8 202.7 L 336.8 236.6" id="6,0" style=""></path><path d="M 357.4 202.7 L 378.1 202.7 L 378.1 236.6" id="6,1" style=""></path><path d="M 440.0 202.7 L 419.4 202.7 L 419.4 236.6" id="7,2" style=""></path><path d="M 440.0 202.7 L 460.6 202.7 L 460.6 236.6" id="7,3" style=""></path><path d="M 522.6 202.7 L 501.9 202.7 L 501.9 236.6" id="8,4" style=""></path><path d="M 522.6 202.7 L 543.2 202.7 L 543.2 236.6" id="8,5" style=""></path><path d="M 419.4 117.9 L 357.4 117.9 L 357.4 202.7" id="10,6" style=""></path><path d="M 481.3 134.8 L 440.0 134.8 L 440.0 202.7" id="9,7" style=""></path><path d="M 481.3 134.8 L 522.6 134.8 L 522.6 202.7" id="9,8" style=""></path><path d="M 419.4 117.9 L 481.3 117.9 L 481.3 134.8" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(336.758,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out1</text></g><g class="toytree-TipLabel" transform="translate(378.055,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out2</text></g><g class="toytree-TipLabel" transform="translate(419.352,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(460.648,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(501.945,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(543.242,236.648)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(440.0,42.0)"><text x="-79.73700000000001" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">2.5 from outgroup clade</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tec360b4beea4451287bad83855328460";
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
        })(modules["toyplot.coordinates.Axis"],"t65f43e40ce4443dcb8e971e09cc1ad16",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.5, "min": -0.982791136256483}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tef2f9da28e5c4a0ebc43d9768ff02d96",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 5.5, "min": -0.982791136256483}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The root-to-tip distances change, but distances between tips do not: the two new basal branch lengths still sum to three. `root_dist` is not a fraction, a date, or an estimate inferred from the outgroup assignment. Repeating a call on the current root split without `root_dist` preserves its current position; supplying a distance moves it along that split.

You can also select an internal node by its name, a current node index, or a Node object. Those are useful when you already have a node selection, but indices should not be carried from one rooting to another. See [node queries](core-query.md) for selection syntax.

## Several trees

`MultiTree.root()` applies the same query to every tree. Use consistent tip names and check that the selected outgroup split exists in each tree.


```python
# These two trees have the same labels but different ingroup relationships.
other = toytree.tree("((a:1,c:1):2,(b:1,d:1):2,(out1:1,out2:1):3);")
trees = toytree.mtree([tree, other])
rooted_trees = trees.root("out1", "out2")
rooted_trees.draw(shape=(1, 2), layout="d",
    tip_labels_style={"font-size": 12},
    width=560);
```


<div class="toyplot" id="tce3d3c5c8eca4e03a15fd5ddc9ae3705" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="560.0px" height="250.0px" viewBox="0 0 560.0 250.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t7521e29fd35948d4bde4ee56eac0883f"><g class="toyplot-coordinates-Cartesian" id="tab5bf8e92aa14243839f30871ae11fcc"><clipPath id="t43e928b6f60347228b88051c8b536749"><rect x="20.0" y="40.0" width="260.0" height="170.0"></rect></clipPath><g clip-path="url(#t43e928b6f60347228b88051c8b536749)"><g class="toytree-mark-Toytree" id="t24c25e37afe0436d96f5d1c79cb4f5a3"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 59.7 95.2 L 37.2 95.2 L 37.2 124.6" id="6,0" style=""></path><path d="M 59.7 95.2 L 82.3 95.2 L 82.3 124.6" id="6,1" style=""></path><path d="M 150.0 154.1 L 127.4 154.1 L 127.4 183.5" id="7,2" style=""></path><path d="M 150.0 154.1 L 172.6 154.1 L 172.6 183.5" id="7,3" style=""></path><path d="M 240.3 154.1 L 217.7 154.1 L 217.7 183.5" id="8,4" style=""></path><path d="M 240.3 154.1 L 262.8 154.1 L 262.8 183.5" id="8,5" style=""></path><path d="M 127.4 51.0 L 59.7 51.0 L 59.7 95.2" id="10,6" style=""></path><path d="M 195.1 95.2 L 150.0 95.2 L 150.0 154.1" id="9,7" style=""></path><path d="M 195.1 95.2 L 240.3 95.2 L 240.3 154.1" id="9,8" style=""></path><path d="M 127.4 51.0 L 195.1 51.0 L 195.1 95.2" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(37.1756,124.624)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out1</text></g><g class="toytree-TipLabel" transform="translate(82.3054,124.624)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out2</text></g><g class="toytree-TipLabel" transform="translate(127.435,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(172.565,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(217.695,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.824,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t4f76f4f6d5c74d7a967fccb8b6432eae"><clipPath id="t11d08bd79ca24570ac61f689c803c7b3"><rect x="300.0" y="40.0" width="260.0" height="170.0"></rect></clipPath><g clip-path="url(#t11d08bd79ca24570ac61f689c803c7b3)"><g class="toytree-mark-Toytree" id="tefbda6fd5ed349a9b8dbb75a2ef436d5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 339.7 95.2 L 317.2 95.2 L 317.2 124.6" id="6,0" style=""></path><path d="M 339.7 95.2 L 362.3 95.2 L 362.3 124.6" id="6,1" style=""></path><path d="M 430.0 154.1 L 407.4 154.1 L 407.4 183.5" id="7,2" style=""></path><path d="M 430.0 154.1 L 452.6 154.1 L 452.6 183.5" id="7,3" style=""></path><path d="M 520.3 154.1 L 497.7 154.1 L 497.7 183.5" id="8,4" style=""></path><path d="M 520.3 154.1 L 542.8 154.1 L 542.8 183.5" id="8,5" style=""></path><path d="M 407.4 51.0 L 339.7 51.0 L 339.7 95.2" id="10,6" style=""></path><path d="M 475.1 95.2 L 430.0 95.2 L 430.0 154.1" id="9,7" style=""></path><path d="M 475.1 95.2 L 520.3 95.2 L 520.3 154.1" id="9,8" style=""></path><path d="M 407.4 51.0 L 475.1 51.0 L 475.1 95.2" id="10,9" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(317.176,124.624)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out1</text></g><g class="toytree-TipLabel" transform="translate(362.305,124.624)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">out2</text></g><g class="toytree-TipLabel" transform="translate(407.435,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(452.565,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(497.695,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(542.824,183.532)rotate(90)"><text x="10.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Each returned tree separates the same outgroup from its ingroup. With the default copy behavior, the original collection is unchanged if a selection fails. For custom branch features, supply `edge_features` as explained in [rooting and branch data](mod-rooting-data.md).

## Command-line selection

Use `root outgroup` with one or more node queries. Names and `~` regex queries
are convenient across rerootings; integer tokens select current node indices.
The queries must identify a valid outgroup split.

```bash
toytree root outgroup -i TREE.nwk -n out1 out2 --root-dist 0.5 -o ROOTED.nwk
```

`--root-dist` has the same distance and endpoint semantics as Python's
`root_dist`. Omit it to bisect a newly selected edge or preserve an existing
root on that split. Supported features and their ownership are retained in
output. See the [CLI guide](cli-trees.md#root-and-subset).

## Validation

Tests check outgroup selection, root positions at branch interiors and endpoints, rerooting on the current split, and preservation of named tip distances. Invalid distances are rejected before changing tree structure. See the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/rooting).
