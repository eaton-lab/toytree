<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic signal

Species share a history, so traits measured in close relatives may resemble one another. Phylogenetic signal describes this pattern without identifying the evolutionary process that produced it. It can help us describe a trait, assess a covariance assumption, or decide which follow-up models to investigate. A significant signal test alone does not demonstrate stabilizing selection, evolutionary constraint, or a particular rate of evolution.

This notebook returns to a useful visual comparison: a trait simulated by Brownian motion (BM) and a trait assigned to species without reference to their relationships. We first look at both on the tree, then quantify their patterns with **Blomberg’s K** and **Pagel’s lambda**. K compares resemblance with Brownian expectations; lambda estimates the strength of shared covariance while retaining the marginal tip variances. Their origins and interpretations are described by [Blomberg et al. (2003) and Pagel (1999)](#references).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=5, suppress=True)
```


```python
tree = toytree.rtree.unittree(24, treeheight=2, seed=60)
y = tree.pcm.simulate_continuous_trait('BM', params=0.7, tips_only=True, seed=61)
unstructured = pd.Series(
    np.random.default_rng(64).uniform(y.min(), y.max(), tree.ntips),
    index=y.index, name='unstructured',
)
tree.set_node_data('BM', y, inplace=True)
tree.set_node_data('unstructured', unstructured, inplace=True)
trait_map = toyplot.color.brewer.map('BlueRed', domain_min=y.min(), domain_max=y.max())
# Leave space for the trait rows and their common color scale.
canvas = toyplot.Canvas(width=820, height=480)
axes = canvas.cartesian(bounds=(90, 700, 50, 420))
_, axes, mark = tree.draw(
    axes=axes, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Brownian and unstructured traits on the same tree",
)

# Place a tile row beyond the tip names for each trait.
tree.annotate.add_tip_tiles(axes, offset=45, depth=20, color=("BM", trait_map))
tree.annotate.add_tip_tiles(axes, offset=70, depth=20, color=("unstructured", trait_map))

# Label the rows relative to the first tip, using pixel offsets.
label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
axes.text(0, 0, "BM", style={"baseline-shift": -55, **label_style})
axes.text(0, 0, "Random", style={"baseline-shift": -80, **label_style})
canvas.color_scale(trait_map, x1=785, y1=80, x2=785, y2=280, label="Trait value");
```


<div class="toyplot" id="tdb9a51ceac7a425d80e098e9eb6d4896" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="480.0px" viewBox="0 0 820.0 480.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1fd1deddd8e04b2386c0742fa8684b03"><g class="toyplot-coordinates-Cartesian" id="tf169e437c4624800aecf428db5449608"><clipPath id="t3d39e276d7d24be9b60990a5ccaed697"><rect x="129.34380042273554" y="50.0" width="610.0" height="370.0"></rect></clipPath><g clip-path="url(#t3d39e276d7d24be9b60990a5ccaed697)"></g><g class="toyplot-coordinates-Axis" id="tba8e58e03ffc4dd7976ca24cef465952" transform="translate(129.34380042273554,420.0)rotate(-90.0)"><line x1="89.75146093344821" y1="0" x2="369.0027615451838" y2="0" style=""></line><g><line x1="89.75146093344821" y1="0" x2="89.75146093344821" y2="5.0" style=""></line><line x1="159.5642860863821" y1="0" x2="159.5642860863821" y2="5.0" style=""></line><line x1="229.377111239316" y1="0" x2="229.377111239316" y2="5.0" style=""></line><line x1="299.18993639224993" y1="0" x2="299.18993639224993" y2="5.0" style=""></line><line x1="369.0027615451838" y1="0" x2="369.0027615451838" y2="5.0" style=""></line></g><g><g transform="translate(89.75146093344821,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(159.5642860863821,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(229.377111239316,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(299.18993639224993,-6.0)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(369.0027615451838,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tce6938e6418d4e129ab46f561f3f9d75"><clipPath id="tbc2849b894c142f7bb2ecfc6d9e526f4"><rect x="80.0" y="40.0" width="630.0" height="390.0"></rect></clipPath><g clip-path="url(#tbc2849b894c142f7bb2ecfc6d9e526f4)"><g class="toytree-Annotation-TipTiles" id="tb4929db1e4f943d48a7511e6b3a23131" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 138.64899 375.24854 L 162.03861 375.24854 L 162.03861 395.24854 L 138.64899 395.24854 Z" style="fill:rgb(37.2%,64.6%,80.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 162.03861 375.24854 L 185.42824 375.24854 L 185.42824 395.24854 L 162.03861 395.24854 Z" style="fill:rgb(87.5%,46.0%,36.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 185.42824 375.24854 L 208.81786 375.24854 L 208.81786 395.24854 L 185.42824 395.24854 Z" style="fill:rgb(79.0%,27.8%,25.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 208.81786 375.24854 L 232.20749 375.24854 L 232.20749 395.24854 L 208.81786 395.24854 Z" style="fill:rgb(95.7%,65.0%,51.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 232.20749 375.24854 L 255.59712 375.24854 L 255.59712 395.24854 L 232.20749 395.24854 Z" style="fill:rgb(98.9%,87.3%,80.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 255.59712 375.24854 L 278.98674 375.24854 L 278.98674 395.24854 L 255.59712 395.24854 Z" style="fill:rgb(98.7%,82.9%,74.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 278.98674 375.24854 L 302.37637 375.24854 L 302.37637 395.24854 L 278.98674 395.24854 Z" style="fill:rgb(91.5%,55.0%,43.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 302.37637 375.24854 L 325.76599 375.24854 L 325.76599 395.24854 L 302.37637 395.24854 Z" style="fill:rgb(84.9%,39.9%,32.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 325.76599 375.24854 L 349.15562 375.24854 L 349.15562 395.24854 L 325.76599 395.24854 Z" style="fill:rgb(85.1%,40.3%,32.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 349.15562 375.24854 L 372.54524 375.24854 L 372.54524 395.24854 L 349.15562 395.24854 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 372.54524 375.24854 L 395.93487 375.24854 L 395.93487 395.24854 L 372.54524 395.24854 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 395.93487 375.24854 L 419.32449 375.24854 L 419.32449 395.24854 L 395.93487 395.24854 Z" style="fill:rgb(98.1%,79.0%,69.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 419.32449 375.24854 L 442.71412 375.24854 L 442.71412 395.24854 L 419.32449 395.24854 Z" style="fill:rgb(93.5%,59.7%,47.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 442.71412 375.24854 L 466.10374 375.24854 L 466.10374 395.24854 L 442.71412 395.24854 Z" style="fill:rgb(90.6%,52.9%,41.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 466.10374 375.24854 L 489.49337 375.24854 L 489.49337 395.24854 L 466.10374 395.24854 Z" style="fill:rgb(97.8%,92.4%,89.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 489.49337 375.24854 L 512.883 375.24854 L 512.883 395.24854 L 489.49337 395.24854 Z" style="fill:rgb(65.9%,8.2%,16.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 512.883 375.24854 L 536.27262 375.24854 L 536.27262 395.24854 L 512.883 395.24854 Z" style="fill:rgb(96.6%,70.4%,58.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 536.27262 375.24854 L 559.66225 375.24854 L 559.66225 395.24854 L 536.27262 395.24854 Z" style="fill:rgb(64.3%,7.6%,16.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 559.66225 375.24854 L 583.05187 375.24854 L 583.05187 395.24854 L 559.66225 395.24854 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 583.05187 375.24854 L 606.4415 375.24854 L 606.4415 395.24854 L 583.05187 395.24854 Z" style="fill:rgb(97.7%,76.5%,66.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 606.4415 375.24854 L 629.83112 375.24854 L 629.83112 395.24854 L 606.4415 395.24854 Z" style="fill:rgb(63.1%,80.2%,88.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 629.83112 375.24854 L 653.22075 375.24854 L 653.22075 395.24854 L 629.83112 395.24854 Z" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 653.22075 375.24854 L 676.61037 375.24854 L 676.61037 395.24854 L 653.22075 395.24854 Z" style="fill:rgb(81.7%,89.7%,94.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 676.61037 375.24854 L 700 375.24854 L 700 395.24854 L 676.61037 395.24854 Z" style="fill:rgb(88.5%,48.2%,38.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t4b3260cedc0f43faa19223289427c3f3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 138.64899 400.24854 L 162.03861 400.24854 L 162.03861 420.24854 L 138.64899 420.24854 Z" style="fill:rgb(57.0%,5.3%,14.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 162.03861 400.24854 L 185.42824 400.24854 L 185.42824 420.24854 L 162.03861 420.24854 Z" style="fill:rgb(97.4%,94.3%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 185.42824 400.24854 L 208.81786 400.24854 L 208.81786 420.24854 L 185.42824 420.24854 Z" style="fill:rgb(9.2%,32.7%,57.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 208.81786 400.24854 L 232.20749 400.24854 L 232.20749 420.24854 L 208.81786 420.24854 Z" style="fill:rgb(61.8%,79.6%,88.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 232.20749 400.24854 L 255.59712 400.24854 L 255.59712 420.24854 L 232.20749 420.24854 Z" style="fill:rgb(75.7%,21.2%,22.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 255.59712 400.24854 L 278.98674 400.24854 L 278.98674 420.24854 L 255.59712 420.24854 Z" style="fill:rgb(11.2%,36.7%,62.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 278.98674 400.24854 L 302.37637 400.24854 L 302.37637 420.24854 L 278.98674 420.24854 Z" style="fill:rgb(44.7%,1.4%,12.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 302.37637 400.24854 L 325.76599 400.24854 L 325.76599 420.24854 L 302.37637 420.24854 Z" style="fill:rgb(98.3%,80.5%,71.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 325.76599 400.24854 L 349.15562 400.24854 L 349.15562 420.24854 L 325.76599 420.24854 Z" style="fill:rgb(19.7%,48.9%,72.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 349.15562 400.24854 L 372.54524 400.24854 L 372.54524 420.24854 L 349.15562 420.24854 Z" style="fill:rgb(5.7%,26.0%,48.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 372.54524 400.24854 L 395.93487 400.24854 L 395.93487 420.24854 L 372.54524 420.24854 Z" style="fill:rgb(84.7%,91.1%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 395.93487 400.24854 L 419.32449 400.24854 L 419.32449 420.24854 L 395.93487 420.24854 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 419.32449 400.24854 L 442.71412 400.24854 L 442.71412 420.24854 L 419.32449 420.24854 Z" style="fill:rgb(95.9%,66.0%,52.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 442.71412 400.24854 L 466.10374 400.24854 L 466.10374 420.24854 L 442.71412 420.24854 Z" style="fill:rgb(7.1%,28.8%,51.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 466.10374 400.24854 L 489.49337 400.24854 L 489.49337 420.24854 L 466.10374 420.24854 Z" style="fill:rgb(52.2%,3.8%,14.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 489.49337 400.24854 L 512.883 400.24854 L 512.883 420.24854 L 489.49337 420.24854 Z" style="fill:rgb(98.3%,90.4%,85.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 512.883 400.24854 L 536.27262 400.24854 L 536.27262 420.24854 L 512.883 420.24854 Z" style="fill:rgb(97.0%,96.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 536.27262 400.24854 L 559.66225 400.24854 L 559.66225 420.24854 L 536.27262 420.24854 Z" style="fill:rgb(85.8%,41.9%,33.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 559.66225 400.24854 L 583.05187 400.24854 L 583.05187 420.24854 L 559.66225 420.24854 Z" style="fill:rgb(96.1%,67.4%,54.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 583.05187 400.24854 L 606.4415 400.24854 L 606.4415 420.24854 L 583.05187 420.24854 Z" style="fill:rgb(98.4%,89.7%,84.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 606.4415 400.24854 L 629.83112 400.24854 L 629.83112 420.24854 L 606.4415 420.24854 Z" style="fill:rgb(98.4%,89.5%,84.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 629.83112 400.24854 L 653.22075 400.24854 L 653.22075 420.24854 L 629.83112 420.24854 Z" style="fill:rgb(85.6%,41.4%,33.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 653.22075 400.24854 L 676.61037 400.24854 L 676.61037 420.24854 L 653.22075 420.24854 Z" style="fill:rgb(79.9%,29.5%,26.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 676.61037 400.24854 L 700 400.24854 L 700 420.24854 L 676.61037 420.24854 Z" style="fill:rgb(5.2%,25.1%,46.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t78a9c74bf7914f40a6bd166b58e0e10c"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 194.2 134.8 L 150.3 134.8 L 150.3 330.2" id="28,0" style=""></path><path d="M 185.4 218.5 L 173.7 218.5 L 173.7 330.2" id="24,1" style=""></path><path d="M 185.4 218.5 L 197.1 218.5 L 197.1 330.2" id="24,2" style=""></path><path d="M 232.2 218.5 L 220.5 218.5 L 220.5 330.2" id="25,3" style=""></path><path d="M 232.2 218.5 L 243.9 218.5 L 243.9 330.2" id="25,4" style=""></path><path d="M 238.1 162.7 L 267.3 162.7 L 267.3 330.2" id="27,5" style=""></path><path d="M 302.4 190.6 L 290.7 190.6 L 290.7 330.2" id="29,6" style=""></path><path d="M 302.4 190.6 L 314.1 190.6 L 314.1 330.2" id="29,7" style=""></path><path d="M 319.9 162.7 L 337.5 162.7 L 337.5 330.2" id="30,8" style=""></path><path d="M 372.5 190.6 L 360.9 190.6 L 360.9 330.2" id="31,9" style=""></path><path d="M 372.5 190.6 L 384.2 190.6 L 384.2 330.2" id="31,10" style=""></path><path d="M 458.1 190.6 L 407.6 190.6 L 407.6 330.2" id="37,11" style=""></path><path d="M 442.7 274.4 L 431.0 274.4 L 431.0 330.2" id="32,12" style=""></path><path d="M 442.7 274.4 L 454.4 274.4 L 454.4 330.2" id="32,13" style=""></path><path d="M 495.3 274.4 L 477.8 274.4 L 477.8 330.2" id="34,14" style=""></path><path d="M 512.9 302.3 L 501.2 302.3 L 501.2 330.2" id="33,15" style=""></path><path d="M 512.9 302.3 L 524.6 302.3 L 524.6 330.2" id="33,16" style=""></path><path d="M 508.5 218.5 L 548.0 218.5 L 548.0 330.2" id="36,17" style=""></path><path d="M 591.8 106.8 L 571.4 106.8 L 571.4 330.2" id="43,18" style=""></path><path d="M 612.3 134.8 L 594.7 134.8 L 594.7 330.2" id="42,19" style=""></path><path d="M 629.8 162.7 L 618.1 162.7 L 618.1 330.2" id="41,20" style=""></path><path d="M 629.8 162.7 L 641.5 162.7 L 641.5 330.2" id="41,21" style=""></path><path d="M 676.6 78.9 L 664.9 78.9 L 664.9 330.2" id="45,22" style=""></path><path d="M 676.6 78.9 L 688.3 78.9 L 688.3 330.2" id="45,23" style=""></path><path d="M 208.8 190.6 L 185.4 190.6 L 185.4 218.5" id="26,24" style=""></path><path d="M 208.8 190.6 L 232.2 190.6 L 232.2 218.5" id="26,25" style=""></path><path d="M 238.1 162.7 L 208.8 162.7 L 208.8 190.6" id="27,26" style=""></path><path d="M 194.2 134.8 L 238.1 134.8 L 238.1 162.7" id="28,27" style=""></path><path d="M 280.9 106.8 L 194.2 106.8 L 194.2 134.8" id="40,28" style=""></path><path d="M 319.9 162.7 L 302.4 162.7 L 302.4 190.6" id="30,29" style=""></path><path d="M 367.6 134.8 L 319.9 134.8 L 319.9 162.7" id="39,30" style=""></path><path d="M 415.3 162.7 L 372.5 162.7 L 372.5 190.6" id="38,31" style=""></path><path d="M 469.0 246.5 L 442.7 246.5 L 442.7 274.4" id="35,32" style=""></path><path d="M 495.3 274.4 L 512.9 274.4 L 512.9 302.3" id="34,33" style=""></path><path d="M 469.0 246.5 L 495.3 246.5 L 495.3 274.4" id="35,34" style=""></path><path d="M 508.5 218.5 L 469.0 218.5 L 469.0 246.5" id="36,35" style=""></path><path d="M 458.1 190.6 L 508.5 190.6 L 508.5 218.5" id="37,36" style=""></path><path d="M 415.3 162.7 L 458.1 162.7 L 458.1 190.6" id="38,37" style=""></path><path d="M 367.6 134.8 L 415.3 134.8 L 415.3 162.7" id="39,38" style=""></path><path d="M 280.9 106.8 L 367.6 106.8 L 367.6 134.8" id="40,39" style=""></path><path d="M 436.4 78.9 L 280.9 78.9 L 280.9 106.8" id="44,40" style=""></path><path d="M 612.3 134.8 L 629.8 134.8 L 629.8 162.7" id="42,41" style=""></path><path d="M 591.8 106.8 L 612.3 106.8 L 612.3 134.8" id="43,42" style=""></path><path d="M 436.4 78.9 L 591.8 78.9 L 591.8 106.8" id="44,43" style=""></path><path d="M 556.5 51.0 L 436.4 51.0 L 436.4 78.9" id="46,44" style=""></path><path d="M 556.5 51.0 L 676.6 51.0 L 676.6 78.9" id="46,45" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(150.344,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(173.733,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(197.123,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(220.513,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(243.902,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(267.292,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(290.682,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(314.071,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(337.461,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(360.85,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(384.24,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(407.63,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(431.019,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(454.409,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(477.799,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(501.188,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(524.578,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(547.967,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(571.357,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(594.747,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(618.136,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(641.526,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(664.916,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(688.305,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g><g class="toyplot-mark-Text" id="t2644376299a64782a3b535f79746f6a7"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(150.34380042273554,330.24853906655176)"><text x="-33.0" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g></g></g><g class="toyplot-mark-Text" id="tb712733d98bc4a5eb4cc4fb556dae931"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(150.34380042273554,330.24853906655176)"><text x="-60.34799999999999" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Random</text></g></g></g></g><g transform="translate(395.0,42.0)"><text x="-168.035" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Brownian and unstructured traits on the same tree</text></g></g><g class="toyplot-coordinates-Numberline" id="t5ab047ad62274624919a87f593c5471e"><clipPath id="t90037cfd84a4459e8263b7e1ee5c9e61"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#t90037cfd84a4459e8263b7e1ee5c9e61)" transform="translate(785.0,80.0)rotate(90.0)"><g class="toyplot-color-Map" id="t830639c56077446490a9b24ec1e81289"><defs><linearGradient id="t510b18d8811c492c8300868728fbf89f" x1="11.870075798889227" x2="200.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301581"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.03174603174603174"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904755"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206349"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507929"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809522"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111105"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412695"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.1428571428571428"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015872"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317454"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.1904761904761904"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920628"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222218"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523805"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.2539682539682539"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412697"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142857"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873015"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333326"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.349206349206349"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936495"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238076"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539664"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841245"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142844"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444443"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174601"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.476190476190476"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.4920634920634918"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365077"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095236"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825395"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555554"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285712"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015871"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746029"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476187"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206347"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936506"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666665"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126984"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857141"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317458"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047616"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777776"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507934"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238093"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968251"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698411"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428569"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158728"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.8888888888888886"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619045"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349205"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809522"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539679"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.984126984126984"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="11.870075798889227" y="-5.0" width="188.12992420111078" height="10" style="fill:url(#t510b18d8811c492c8300868728fbf89f);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t246a26ebef47427b99dc35a5202b2c25" transform="translate(785.0,80.0)rotate(90.0)translate(0,10.0)"><line x1="11.870075798889227" y1="0" x2="np.float64(200.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-3</text></g><g transform="translate(46.52595913234727,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(93.05191826469454,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(139.5778773970418,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(186.10383652938907,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(100.0,22)"><text x="-30.012" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait value</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1fd1deddd8e04b2386c0742fa8684b03";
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
        })(modules["toyplot.coordinates.Axis"],"tba8e58e03ffc4dd7976ca24cef465952",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0071422296163464, "min": -0.6428006654711094}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 370.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t246a26ebef47427b99dc35a5202b2c25",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.2986754863254304, "min": -3.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The labeled rows use [tip tiles](anno-add-tip-tiles.md), with a shared color scale so the two traits can be read together.

## Main demonstration: quantify the visible pattern

The two strips use one color scale. Contiguous blocks of similar BM colors can reflect shared ancestry; random values can also form blocks by chance. A tree plot therefore motivates a calculation but does not replace it. These are different generating processes, not perfectly matched distributions, and only one realization of each.

Under its Brownian reference, K has expectation one. Values below one indicate less resemblance among relatives than that reference; values above one indicate more. This scale is separate from the permutation test, which asks whether the observed assignment to species has more phylogenetic structure than randomized assignments. Use `nsims=0` for the descriptive statistic alone, or a positive count for the test. We use 199 permutations for a short demonstration; more permutations improve p-value resolution at additional computational cost.


```python
K = tree.pcm.phylogenetic_signal_k(y, nsims=199, seed=62)
random_K = tree.pcm.phylogenetic_signal_k(unstructured, nsims=199, seed=62)
pd.DataFrame([K, random_K], index=['BM realization', 'unstructured realization'])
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
      <th>K</th>
      <th>P-value</th>
      <th>permutations</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>BM realization</th>
      <td>1.032345</td>
      <td>0.01</td>
      <td>199</td>
    </tr>
    <tr>
      <th>unstructured realization</th>
      <td>0.557200</td>
      <td>0.51</td>
      <td>199</td>
    </tr>
  </tbody>
</table>
</div>



K > 1 means relatives are more similar than expected under BM; K < 1 means less similarity. The seed follows the simulator contract: integers, SeedSequence, Generator, or None. A supplied Generator advances in place. The permutation p-value uses `(exceedances + 1)/(nsims + 1)`, so it cannot be zero.

### Smaller demonstration: labels carry the observations

The observation index identifies species. Reordering a labeled Series must leave the result unchanged; a positional array has no such identity information. This matters when a spreadsheet has been sorted independently of the tree. The next check also uses the same permutation seed so any difference could not be attributed to a different randomization.


```python
reordered = tree.pcm.phylogenetic_signal_k(y.iloc[::-1], nsims=199, seed=62)
assert K == reordered
reordered
```




    {'K': np.float64(1.0323446779184229),
     'P-value': np.float64(0.01),
     'permutations': 199}



## Fit covariance lambda with and without error

Pagel’s covariance lambda is not the smoothing lambda used in penalized-likelihood dating. Labeled Series/DataFrames align by exact node identity; arrays are positional. Observations must be complete and finite, errors finite and nonnegative; constant traits are rejected.

Lambda changes off-diagonal Brownian covariance to `lambda * V[i, j]` and leaves the diagonal unchanged. At zero, residuals have no shared phylogenetic covariance. At one, the covariance follows the original BM tree. Depending on the tree, mathematically permissible values can extend above one; inspect the bounds returned by the method instead of assuming that every estimate is restricted to [0, 1]. Lambda describes covariance, not a transition rate or a fraction of trait variation explained.

### Smaller demonstration: uncertainty in tip means

Measurements often summarize several individuals per species. Supply their **standard errors**, in trait units, through `error`; do not supply sample standard deviations unless those actually describe the uncertainty in the tip observations. Here we provide illustrative known errors to show the API. We have not added this measurement process to the simulated trait, so this is a sensitivity comparison, not a recovery test for observation error.


```python
se = pd.Series(np.linspace(0.05, 0.2, tree.ntips), index=y.index)
plain = tree.pcm.phylogenetic_signal_lambda(y, intervals=8)
with_error = tree.pcm.phylogenetic_signal_lambda(y, error=se, intervals=8)
pd.DataFrame([plain, with_error], index=['no_error', 'known_error'])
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
      <th>lambda</th>
      <th>converged</th>
      <th>optimizer_message</th>
      <th>boundary</th>
      <th>P-value</th>
      <th>LR_test</th>
      <th>log-likelihood_λ</th>
      <th>log-likelihood_λ0</th>
      <th>sig2</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>no_error</th>
      <td>0.845414</td>
      <td>True</td>
      <td>Solution found.</td>
      <td>False</td>
      <td>0.030553</td>
      <td>4.677893</td>
      <td>-29.788163</td>
      <td>-32.127109</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>known_error</th>
      <td>0.867540</td>
      <td>True</td>
      <td>CONVERGENCE: NORM OF PROJECTED GRADIENT &lt;= PGTOL</td>
      <td>False</td>
      <td>0.030662</td>
      <td>4.671764</td>
      <td>-29.738338</td>
      <td>-32.074220</td>
      <td>0.453003</td>
    </tr>
  </tbody>
</table>
</div>




```python
tree.pcm.phylogenetic_signal_k(y, error=se, nsims=49, seed=63)
```




    {'K': np.float64(1.070463652906586),
     'P-value': np.float64(0.04),
     'permutations': 49,
     'log-likelihood': np.float64(-30.128545701728747),
     'sig2': np.float64(0.5356856835727073),
     'convergence': True}



Known SE² is added as absolute observation variance, not rescaled by the process variance. Error-aware K retains the conventional n/(n−1) rate correction; its log-likelihood reports the ML optimum before that correction. Trait/error pairs move together in permutations. Lambda endpoints are evaluated explicitly. The likelihood-ratio p-value uses the conventional chi-square(1) reference; boundary and small-sample calibration are not guaranteed. Inspect convergence and boundary diagnostics, especially on star-like trees or weak-signal traits.

### Compare the two signal summaries

A trait may have K below one and still give a significant permutation test. It may also favor a positive lambda without matching every feature of BM. Read the statistic and its test together. In regression, the relevant signal is in the **residuals after accounting for predictors**, so a univariate signal test is not a substitute for fitting [PGLS](pgls.md).

The following plot shows the mechanical effect of lambda for one related pair: covariance changes while each tip variance remains fixed. The values are in branch-time units; multiply by the process variance to obtain trait covariance.


```python
V = tree.pcm.get_vcv_matrix_from_tree()
i, j = np.unravel_index(np.argmax(V - np.diag(np.diag(V))), V.shape)
lambdas = np.linspace(0, 1, 51)
canvas = toyplot.Canvas(width=650, height=320)
axes = canvas.cartesian(xlabel='Covariance lambda', ylabel='Branch-time covariance',
                        label='Shared covariance (blue); tip variance (orange)')
axes.plot(lambdas, lambdas * V[i, j], color='#3288bd')
axes.plot(lambdas, np.full_like(lambdas, V[i, i]), color='#f46d43');
```


<div class="toyplot" id="t956554b59fab4b43968abacc31004396" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="650.0px" height="320.0px" viewBox="0 0 650.0 320.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t76014765d4494162af2acd7e6464c30e"><g class="toyplot-coordinates-Cartesian" id="td8028a2aa9434291a37f22717d2630a2"><clipPath id="t1e4442b277e24ea48c1c48f9ac3d627f"><rect x="40.0" y="40.0" width="570.0" height="240.0"></rect></clipPath><g clip-path="url(#t1e4442b277e24ea48c1c48f9ac3d627f)"><g class="toyplot-mark-Plot" style="fill:none" id="t00a73a44b12e4c11acc6d66d2d59940a"><g class="toyplot-Series"><path d="M 50.0 270.0 L 61.0 266.03999999999996 L 72.0 262.08 L 83.0 258.12 L 94.0 254.16 L 105.0 250.20000000000002 L 116.0 246.24 L 127.00000000000001 242.28 L 138.0 238.32 L 149.0 234.36 L 160.0 230.4 L 171.0 226.44000000000003 L 182.0 222.48000000000002 L 193.0 218.51999999999998 L 204.00000000000003 214.56 L 215.0 210.6 L 226.0 206.64 L 237.00000000000003 202.68 L 248.0 198.72 L 259.0 194.76 L 270.0 190.8 L 281.0 186.84000000000003 L 292.0 182.88 L 303.0 178.92000000000002 L 314.0 174.96 L 325.0 171.0 L 336.0 167.04000000000002 L 347.0 163.08 L 358.00000000000006 159.11999999999998 L 369.0 155.16000000000003 L 380.0 151.20000000000002 L 391.0 147.24 L 402.0 143.28000000000003 L 413.0 139.32 L 424.00000000000006 135.36 L 435.00000000000006 131.4 L 446.0 127.44000000000003 L 457.0 123.48000000000002 L 468.0 119.52000000000001 L 479.0 115.56 L 490.0 111.60000000000001 L 501.00000000000006 107.64000000000001 L 512.0 103.68000000000002 L 523.0 99.72000000000003 L 534.0 95.76000000000002 L 545.0 91.80000000000001 L 556.0 87.84 L 567.0 83.88 L 578.0 79.92000000000003 L 589.0 75.96000000000002 L 600.0 72.00000000000001" style="stroke:rgb(19.6%,53.3%,74.1%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4f65484006c44c99aecc940b87e767a4"><g class="toyplot-Series"><path d="M 50.0 50.00000000000002 L 61.0 50.00000000000002 L 72.0 50.00000000000002 L 83.0 50.00000000000002 L 94.0 50.00000000000002 L 105.0 50.00000000000002 L 116.0 50.00000000000002 L 127.00000000000001 50.00000000000002 L 138.0 50.00000000000002 L 149.0 50.00000000000002 L 160.0 50.00000000000002 L 171.0 50.00000000000002 L 182.0 50.00000000000002 L 193.0 50.00000000000002 L 204.00000000000003 50.00000000000002 L 215.0 50.00000000000002 L 226.0 50.00000000000002 L 237.00000000000003 50.00000000000002 L 248.0 50.00000000000002 L 259.0 50.00000000000002 L 270.0 50.00000000000002 L 281.0 50.00000000000002 L 292.0 50.00000000000002 L 303.0 50.00000000000002 L 314.0 50.00000000000002 L 325.0 50.00000000000002 L 336.0 50.00000000000002 L 347.0 50.00000000000002 L 358.00000000000006 50.00000000000002 L 369.0 50.00000000000002 L 380.0 50.00000000000002 L 391.0 50.00000000000002 L 402.0 50.00000000000002 L 413.0 50.00000000000002 L 424.00000000000006 50.00000000000002 L 435.00000000000006 50.00000000000002 L 446.0 50.00000000000002 L 457.0 50.00000000000002 L 468.0 50.00000000000002 L 479.0 50.00000000000002 L 490.0 50.00000000000002 L 501.00000000000006 50.00000000000002 L 512.0 50.00000000000002 L 523.0 50.00000000000002 L 534.0 50.00000000000002 L 545.0 50.00000000000002 L 556.0 50.00000000000002 L 567.0 50.00000000000002 L 578.0 50.00000000000002 L 589.0 50.00000000000002 L 600.0 50.00000000000002" style="stroke:rgb(95.7%,42.7%,26.3%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="tf709ad14347e4289a3ac5cff0ee0712c" transform="translate(50.0,270.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(550.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(275.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(550.0,6)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g></g><g transform="translate(275.0,22)"><text x="-55.02" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Covariance lambda</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t3e9702b92c8e4cf486ae0461d5411e9a" transform="translate(50.0,270.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="219.99999999999997" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(55.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(110.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.0</text></g><g transform="translate(165.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(220.0,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g></g><g transform="translate(110.0,-22)"><text x="-68.022" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Branch-time covariance</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(325.0,42.0)"><text x="-156.38" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Shared covariance (blue); tip variance (orange)</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t956554b59fab4b43968abacc31004396";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t76014765d4494162af2acd7e6464c30e";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t00a73a44b12e4c11acc6d66d2d59940a","data","plot data",["x", "y0"],[[0.0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.22, 0.24, 0.26, 0.28, 0.3, 0.32, 0.34, 0.36, 0.38, 0.4, 0.42, 0.44, 0.46, 0.48, 0.5, 0.52, 0.54, 0.56, 0.58, 0.6, 0.62, 0.64, 0.66, 0.68, 0.7000000000000001, 0.72, 0.74, 0.76, 0.78, 0.8, 0.8200000000000001, 0.84, 0.86, 0.88, 0.9, 0.92, 0.9400000000000001, 0.96, 0.98, 1.0], [0.0, 0.036, 0.072, 0.10799999999999998, 0.144, 0.18, 0.21599999999999997, 0.252, 0.288, 0.32399999999999995, 0.36, 0.39599999999999996, 0.43199999999999994, 0.46799999999999997, 0.504, 0.5399999999999999, 0.576, 0.612, 0.6479999999999999, 0.6839999999999999, 0.72, 0.7559999999999999, 0.7919999999999999, 0.828, 0.8639999999999999, 0.8999999999999999, 0.9359999999999999, 0.972, 1.008, 1.0439999999999998, 1.0799999999999998, 1.1159999999999999, 1.152, 1.188, 1.224, 1.26, 1.2959999999999998, 1.3319999999999999, 1.3679999999999999, 1.404, 1.44, 1.476, 1.5119999999999998, 1.5479999999999998, 1.5839999999999999, 1.6199999999999999, 1.656, 1.692, 1.7279999999999998, 1.7639999999999998, 1.7999999999999998]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4f65484006c44c99aecc940b87e767a4","data","plot data",["x", "y0"],[[0.0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.22, 0.24, 0.26, 0.28, 0.3, 0.32, 0.34, 0.36, 0.38, 0.4, 0.42, 0.44, 0.46, 0.48, 0.5, 0.52, 0.54, 0.56, 0.58, 0.6, 0.62, 0.64, 0.66, 0.68, 0.7000000000000001, 0.72, 0.74, 0.76, 0.78, 0.8, 0.8200000000000001, 0.84, 0.86, 0.88, 0.9, 0.92, 0.9400000000000001, 0.96, 0.98, 1.0], [1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998, 1.9999999999999998]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tf709ad14347e4289a3ac5cff0ee0712c",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 550.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3e9702b92c8e4cf486ae0461d5411e9a",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 220.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Validation and comparison with R

**Exact checks.** Tests verify labeled-data reordering, deterministic permutations, the finite-permutation correction, absolute observation-error variance, and lambda endpoint handling. Independent Gaussian likelihood calculations supplement the shared simulator/fitter paths.

**R comparison.** Stored phytools 2.4.4 results cover K with and without known SE on two four-tip trees, preserving the conventional n/(n−1) error-aware rate correction. Lambda comparisons evaluate likelihoods at fixed lambda 0, 0.7, and 1, with and without absolute error; the error case fixes diffusion at 0.7. The matched values agree within the recorded numerical tolerances. They do not establish matching optimized lambdas, permutation p-values across software RNGs, or a general advantage over R.

**Recovery and limits.** The confirmation study evaluates generating covariance lambdas 0, 0.5, and 1 over varied shapes and branch units. Its signal fits converged, but K is a descriptive statistic with no artificial target of equality to generating lambda. The study is not a complete Type I error or power calibration of the tests. In particular, a conventional likelihood-ratio reference does not guarantee calibration at a boundary or on a small, weakly informative tree.

The [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) documents the exact gates, study design, known limitations, and reproduction commands. [Confirmation results](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/results-confirmation.json) retain convergence and failed tasks, and the [R fixture directory](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference/fixtures) records package versions and reference values. These notebook examples use fixed seeds for reproducibility; they are teaching demonstrations rather than independent recovery studies.

## References

- Blomberg, S. P., Garland, T., Jr., & Ives, A. R. (2003). [Testing for phylogenetic signal in comparative data: behavioral traits are more labile](https://doi.org/10.1111/j.0014-3820.2003.tb00285.x). *Evolution*, 57, 717–745. Introduces K and a randomization test of phylogenetic signal.

- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Covariance transformations and likelihood-based comparative inference.

- Ives, A. R., Midford, P. E., & Garland, T., Jr. (2007). [Within-species variation and measurement error in phylogenetic comparative methods](https://doi.org/10.1080/10635150701313830). *Systematic Biology*, 56, 252–270. Why uncertainty in species means belongs in a comparative model.

- Revell, L. J. [phytools: `phylosig` documentation](https://rdrr.io/cran/phytools/man/phylosig.html). The R implementation used for the stored K and lambda reference evaluations.
