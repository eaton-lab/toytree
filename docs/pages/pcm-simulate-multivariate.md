<div class="nb-md-page-hook" aria-hidden="true"></div>

# Simulate multivariate continuous traits

Use `simulate_multivariate_continuous_trait` when evolutionary changes in several traits should be correlated. The main example simulates two traits jointly under BM and shows their values on the tree before comparing their tip association. Smaller OU and EB examples then change their dynamics. [Felsenstein (1985), Hansen (1997), and Harmon et al. (2010)](#references) provide background on the underlying comparative models.

See the [simulation overview](pcm-simulate-traits.md) to choose among the five methods and review shared branch, output, and random-stream conventions. This notebook runs independently from the other simulation examples.


```python
import numpy as np
import pandas as pd
import toyplot
import toytree

np.set_printoptions(precision=4, suppress=True)

# Branch lengths represent Myr; every page creates its own example tree.
tree = toytree.rtree.unittree(ntips=28, treeheight=3.0, seed=123)

label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
```

## Multivariate traits: correlated evolutionary increments

`simulate_multivariate_continuous_trait` generates several traits jointly and returns a DataFrame with one column per trait. Under multivariate BM, `params` is a diffusion covariance matrix $R$. Diagonal entries are variance rates; off-diagonal entries describe covariance in evolutionary increments, in trait-i × trait-j units per time. R must be symmetric and positive semidefinite. A singular matrix is allowed by the simulator and represents a deterministic relationship in some direction.

Consider the two-trait diffusion matrix below. Its increment correlation is $0.4/\sqrt{1.0\times0.7}$, about 0.48. This is a correlation of **increments**, not a guarantee that a single tip scatter plot will have that correlation. Shared ancestry and sampling both influence the visible association.

Here `inplace=False` returns the DataFrame first. We then explicitly store its columns for drawing. This shows how to work with simulated data separately from the tree while preserving node identities.


```python
R = np.array([[1.0, 0.4], [0.4, 0.7]])
traits_mv = tree.pcm.simulate_multivariate_continuous_trait(
    model="bm", params=R, root_states=[0.0, 0.0],
    names=["trait1", "trait2"], tips_only=True, inplace=False, seed=12,
)
for name in traits_mv:
    tree.set_node_data(name, traits_mv[name], inplace=True)
canvas, axes, mark = tree.draw(
    width=780, height=470, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 10}, label="Two correlated traits: separate color mappings",
)
tree.annotate.add_tip_tiles(axes, offset=45, depth=20, color=("trait1", "BlueRed"))
tree.annotate.add_tip_tiles(axes, offset=70, depth=20, color=("trait2", "BlueRed"))
axes.text(0, 0, "Trait 1", style={"baseline-shift": -55, **label_style})
axes.text(0, 0, "Trait 2", style={"baseline-shift": -80, **label_style});
```


<div class="toyplot" id="t2b593830a0de464db85fb950cb7a21fb" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="780.0px" height="470.0px" viewBox="0 0 780.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc6671200978246fe936607f9d9337a6c"><g class="toyplot-coordinates-Cartesian" id="t06f52e054b2e4b09b4b2fe41de5f64cb"><clipPath id="t0445dcd133e7462882569701bf12b6f7"><rect x="78.0070603002466" y="50.0" width="680.0" height="370.0"></rect></clipPath><g clip-path="url(#t0445dcd133e7462882569701bf12b6f7)"></g><g class="toyplot-coordinates-Axis" id="t17dd565b437d41d1bc3d6f65592935fa" transform="translate(78.0070603002466,420.0)rotate(-90.0)"><line x1="89.7514609334483" y1="0" x2="369.00276154518394" y2="0" style=""></line><g><line x1="89.7514609334483" y1="0" x2="89.7514609334483" y2="5.0" style=""></line><line x1="182.83522780402689" y1="0" x2="182.83522780402689" y2="5.0" style=""></line><line x1="275.9189946746054" y1="0" x2="275.9189946746054" y2="5.0" style=""></line><line x1="369.00276154518394" y1="0" x2="369.00276154518394" y2="5.0" style=""></line></g><g><g transform="translate(89.7514609334483,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(182.83522780402689,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(275.9189946746054,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(369.00276154518394,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tbc84345e6dce4319995cdba5da77afa7"><clipPath id="tc443c141215f401788bea459bf099808"><rect x="35.0" y="35.0" width="710.0" height="400.0"></rect></clipPath><g clip-path="url(#tc443c141215f401788bea459bf099808)"><g class="toytree-Annotation-TipTiles" id="t9f5099109e6d4d31b458f8f12a27c61a" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 87.534461 375.24854 L 110.47966 375.24854 L 110.47966 395.24854 L 87.534461 395.24854 Z" style="fill:rgb(92.7%,94.9%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 110.47966 375.24854 L 133.42486 375.24854 L 133.42486 395.24854 L 110.47966 395.24854 Z" style="fill:rgb(98.4%,89.8%,84.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 133.42486 375.24854 L 156.37005 375.24854 L 156.37005 395.24854 L 133.42486 395.24854 Z" style="fill:rgb(97.3%,94.7%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 156.37005 375.24854 L 179.31525 375.24854 L 179.31525 395.24854 L 156.37005 395.24854 Z" style="fill:rgb(73.3%,16.4%,20.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 179.31525 375.24854 L 202.26045 375.24854 L 202.26045 395.24854 L 179.31525 395.24854 Z" style="fill:rgb(98.2%,90.4%,85.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.26045 375.24854 L 225.20565 375.24854 L 225.20565 395.24854 L 202.26045 395.24854 Z" style="fill:rgb(50.2%,72.8%,84.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 225.20565 375.24854 L 248.15085 375.24854 L 248.15085 395.24854 L 225.20565 395.24854 Z" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 248.15085 375.24854 L 271.09604 375.24854 L 271.09604 395.24854 L 248.15085 395.24854 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 271.09604 375.24854 L 294.04124 375.24854 L 294.04124 395.24854 L 271.09604 395.24854 Z" style="fill:rgb(34.4%,62.8%,79.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.04124 375.24854 L 316.98644 375.24854 L 316.98644 395.24854 L 294.04124 395.24854 Z" style="fill:rgb(77.5%,87.6%,92.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 316.98644 375.24854 L 339.93164 375.24854 L 339.93164 395.24854 L 316.98644 395.24854 Z" style="fill:rgb(98.0%,91.6%,87.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 339.93164 375.24854 L 362.87684 375.24854 L 362.87684 395.24854 L 339.93164 395.24854 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 362.87684 375.24854 L 385.82203 375.24854 L 385.82203 395.24854 L 362.87684 395.24854 Z" style="fill:rgb(68.7%,83.1%,90.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 385.82203 375.24854 L 408.76723 375.24854 L 408.76723 395.24854 L 385.82203 395.24854 Z" style="fill:rgb(37.4%,64.7%,80.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 408.76723 375.24854 L 431.71243 375.24854 L 431.71243 395.24854 L 408.76723 395.24854 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 431.71243 375.24854 L 454.65763 375.24854 L 454.65763 395.24854 L 431.71243 395.24854 Z" style="fill:rgb(93.7%,95.4%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 454.65763 375.24854 L 477.60282 375.24854 L 477.60282 395.24854 L 454.65763 395.24854 Z" style="fill:rgb(78.4%,88.0%,93.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 477.60282 375.24854 L 500.54802 375.24854 L 500.54802 395.24854 L 477.60282 395.24854 Z" style="fill:rgb(92.5%,94.8%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 500.54802 375.24854 L 523.49322 375.24854 L 523.49322 395.24854 L 500.54802 395.24854 Z" style="fill:rgb(94.3%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 523.49322 375.24854 L 546.43842 375.24854 L 546.43842 395.24854 L 523.49322 395.24854 Z" style="fill:rgb(91.3%,54.5%,43.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 546.43842 375.24854 L 569.38362 375.24854 L 569.38362 395.24854 L 546.43842 395.24854 Z" style="fill:rgb(98.6%,82.2%,73.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 569.38362 375.24854 L 592.32881 375.24854 L 592.32881 395.24854 L 569.38362 395.24854 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 592.32881 375.24854 L 615.27401 375.24854 L 615.27401 395.24854 L 592.32881 395.24854 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 615.27401 375.24854 L 638.21921 375.24854 L 638.21921 395.24854 L 615.27401 395.24854 Z" style="fill:rgb(97.3%,94.9%,93.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 638.21921 375.24854 L 661.16441 375.24854 L 661.16441 395.24854 L 638.21921 395.24854 Z" style="fill:rgb(27.6%,58.5%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 661.16441 375.24854 L 684.1096 375.24854 L 684.1096 395.24854 L 661.16441 395.24854 Z" style="fill:rgb(15.7%,43.7%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 684.1096 375.24854 L 707.0548 375.24854 L 707.0548 395.24854 L 684.1096 395.24854 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 707.0548 375.24854 L 730 375.24854 L 730 395.24854 L 707.0548 395.24854 Z" style="fill:rgb(25.4%,56.5%,75.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="tc585f5bda9f54c0c97aeb0419af049d3" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 87.534461 400.24854 L 110.47966 400.24854 L 110.47966 420.24854 L 87.534461 420.24854 Z" style="fill:rgb(87.3%,45.5%,36.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 110.47966 400.24854 L 133.42486 400.24854 L 133.42486 420.24854 L 110.47966 420.24854 Z" style="fill:rgb(96.1%,67.2%,54.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 133.42486 400.24854 L 156.37005 400.24854 L 156.37005 420.24854 L 133.42486 420.24854 Z" style="fill:rgb(89.9%,93.6%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 156.37005 400.24854 L 179.31525 400.24854 L 179.31525 420.24854 L 156.37005 420.24854 Z" style="fill:rgb(79.4%,28.6%,25.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 179.31525 400.24854 L 202.26045 400.24854 L 202.26045 420.24854 L 179.31525 420.24854 Z" style="fill:rgb(90.3%,52.3%,41.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 202.26045 400.24854 L 225.20565 400.24854 L 225.20565 420.24854 L 202.26045 420.24854 Z" style="fill:rgb(83.4%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 225.20565 400.24854 L 248.15085 400.24854 L 248.15085 420.24854 L 225.20565 420.24854 Z" style="fill:rgb(25.6%,56.7%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 248.15085 400.24854 L 271.09604 400.24854 L 271.09604 420.24854 L 248.15085 420.24854 Z" style="fill:rgb(96.8%,71.1%,59.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 271.09604 400.24854 L 294.04124 400.24854 L 294.04124 420.24854 L 271.09604 420.24854 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 294.04124 400.24854 L 316.98644 400.24854 L 316.98644 420.24854 L 294.04124 420.24854 Z" style="fill:rgb(87.9%,92.6%,95.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 316.98644 400.24854 L 339.93164 400.24854 L 339.93164 420.24854 L 316.98644 420.24854 Z" style="fill:rgb(90.4%,52.5%,41.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 339.93164 400.24854 L 362.87684 400.24854 L 362.87684 420.24854 L 339.93164 420.24854 Z" style="fill:rgb(48.7%,71.8%,84.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 362.87684 400.24854 L 385.82203 400.24854 L 385.82203 420.24854 L 362.87684 420.24854 Z" style="fill:rgb(99.0%,84.7%,76.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 385.82203 400.24854 L 408.76723 400.24854 L 408.76723 420.24854 L 385.82203 420.24854 Z" style="fill:rgb(97.8%,77.4%,67.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 408.76723 400.24854 L 431.71243 400.24854 L 431.71243 420.24854 L 408.76723 420.24854 Z" style="fill:rgb(58.5%,5.8%,15.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 431.71243 400.24854 L 454.65763 400.24854 L 454.65763 420.24854 L 431.71243 420.24854 Z" style="fill:rgb(90.6%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 454.65763 400.24854 L 477.60282 400.24854 L 477.60282 420.24854 L 454.65763 420.24854 Z" style="fill:rgb(72.5%,85.0%,91.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 477.60282 400.24854 L 500.54802 400.24854 L 500.54802 420.24854 L 477.60282 420.24854 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 500.54802 400.24854 L 523.49322 400.24854 L 523.49322 420.24854 L 500.54802 420.24854 Z" style="fill:rgb(88.7%,48.7%,38.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 523.49322 400.24854 L 546.43842 400.24854 L 546.43842 420.24854 L 523.49322 420.24854 Z" style="fill:rgb(92.5%,57.4%,45.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 546.43842 400.24854 L 569.38362 400.24854 L 569.38362 420.24854 L 546.43842 420.24854 Z" style="fill:rgb(78.1%,25.9%,24.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 569.38362 400.24854 L 592.32881 400.24854 L 592.32881 420.24854 L 569.38362 420.24854 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 592.32881 400.24854 L 615.27401 400.24854 L 615.27401 420.24854 L 592.32881 420.24854 Z" style="fill:rgb(83.5%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 615.27401 400.24854 L 638.21921 400.24854 L 638.21921 420.24854 L 615.27401 420.24854 Z" style="fill:rgb(97.7%,76.8%,66.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 638.21921 400.24854 L 661.16441 400.24854 L 661.16441 420.24854 L 638.21921 420.24854 Z" style="fill:rgb(92.0%,56.2%,44.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 661.16441 400.24854 L 684.1096 400.24854 L 684.1096 420.24854 L 661.16441 420.24854 Z" style="fill:rgb(98.0%,91.5%,87.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 684.1096 400.24854 L 707.0548 400.24854 L 707.0548 420.24854 L 684.1096 420.24854 Z" style="fill:rgb(67.7%,82.6%,90.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 707.0548 400.24854 L 730 400.24854 L 730 420.24854 L 707.0548 420.24854 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="tc691e54d2aeb458a8d1a4ee33bbf64a7"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 110.5 260.4 L 99.0 260.4 L 99.0 330.2" id="28,0" style=""></path><path d="M 110.5 260.4 L 122.0 260.4 L 122.0 330.2" id="28,1" style=""></path><path d="M 127.7 225.5 L 144.9 225.5 L 144.9 330.2" id="29,2" style=""></path><path d="M 147.8 190.6 L 167.8 190.6 L 167.8 330.2" id="30,3" style=""></path><path d="M 169.3 155.7 L 190.8 155.7 L 190.8 330.2" id="31,4" style=""></path><path d="M 191.5 120.8 L 213.7 120.8 L 213.7 330.2" id="32,5" style=""></path><path d="M 248.2 190.6 L 236.7 190.6 L 236.7 330.2" id="33,6" style=""></path><path d="M 248.2 190.6 L 259.6 190.6 L 259.6 330.2" id="33,7" style=""></path><path d="M 294.0 190.6 L 282.6 190.6 L 282.6 330.2" id="34,8" style=""></path><path d="M 294.0 190.6 L 305.5 190.6 L 305.5 330.2" id="34,9" style=""></path><path d="M 339.9 260.4 L 328.5 260.4 L 328.5 330.2" id="36,10" style=""></path><path d="M 339.9 260.4 L 351.4 260.4 L 351.4 330.2" id="36,11" style=""></path><path d="M 357.1 225.5 L 374.3 225.5 L 374.3 330.2" id="37,12" style=""></path><path d="M 377.2 190.6 L 397.3 190.6 L 397.3 330.2" id="38,13" style=""></path><path d="M 440.3 225.5 L 420.2 225.5 L 420.2 330.2" id="41,14" style=""></path><path d="M 460.4 260.4 L 443.2 260.4 L 443.2 330.2" id="40,15" style=""></path><path d="M 477.6 295.3 L 466.1 295.3 L 466.1 330.2" id="39,16" style=""></path><path d="M 477.6 295.3 L 489.1 295.3 L 489.1 330.2" id="39,17" style=""></path><path d="M 523.5 225.5 L 512.0 225.5 L 512.0 330.2" id="42,18" style=""></path><path d="M 523.5 225.5 L 535.0 225.5 L 535.0 330.2" id="42,19" style=""></path><path d="M 569.4 190.6 L 557.9 190.6 L 557.9 330.2" id="47,20" style=""></path><path d="M 569.4 190.6 L 580.9 190.6 L 580.9 330.2" id="47,21" style=""></path><path d="M 615.3 190.6 L 603.8 190.6 L 603.8 330.2" id="48,22" style=""></path><path d="M 615.3 190.6 L 626.7 190.6 L 626.7 330.2" id="48,23" style=""></path><path d="M 621.0 120.8 L 649.7 120.8 L 649.7 330.2" id="50,24" style=""></path><path d="M 689.8 120.8 L 672.6 120.8 L 672.6 330.2" id="52,25" style=""></path><path d="M 707.1 155.7 L 695.6 155.7 L 695.6 330.2" id="51,26" style=""></path><path d="M 707.1 155.7 L 718.5 155.7 L 718.5 330.2" id="51,27" style=""></path><path d="M 127.7 225.5 L 110.5 225.5 L 110.5 260.4" id="29,28" style=""></path><path d="M 147.8 190.6 L 127.7 190.6 L 127.7 225.5" id="30,29" style=""></path><path d="M 169.3 155.7 L 147.8 155.7 L 147.8 190.6" id="31,30" style=""></path><path d="M 191.5 120.8 L 169.3 120.8 L 169.3 155.7" id="32,31" style=""></path><path d="M 270.9 85.9 L 191.5 85.9 L 191.5 120.8" id="46,32" style=""></path><path d="M 271.1 155.7 L 248.2 155.7 L 248.2 190.6" id="35,33" style=""></path><path d="M 271.1 155.7 L 294.0 155.7 L 294.0 190.6" id="35,34" style=""></path><path d="M 350.3 120.8 L 271.1 120.8 L 271.1 155.7" id="45,35" style=""></path><path d="M 357.1 225.5 L 339.9 225.5 L 339.9 260.4" id="37,36" style=""></path><path d="M 377.2 190.6 L 357.1 190.6 L 357.1 225.5" id="38,37" style=""></path><path d="M 429.6 155.7 L 377.2 155.7 L 377.2 190.6" id="44,38" style=""></path><path d="M 460.4 260.4 L 477.6 260.4 L 477.6 295.3" id="40,39" style=""></path><path d="M 440.3 225.5 L 460.4 225.5 L 460.4 260.4" id="41,40" style=""></path><path d="M 481.9 190.6 L 440.3 190.6 L 440.3 225.5" id="43,41" style=""></path><path d="M 481.9 190.6 L 523.5 190.6 L 523.5 225.5" id="43,42" style=""></path><path d="M 429.6 155.7 L 481.9 155.7 L 481.9 190.6" id="44,43" style=""></path><path d="M 350.3 120.8 L 429.6 120.8 L 429.6 155.7" id="45,44" style=""></path><path d="M 270.9 85.9 L 350.3 85.9 L 350.3 120.8" id="46,45" style=""></path><path d="M 463.2 51.0 L 270.9 51.0 L 270.9 85.9" id="54,46" style=""></path><path d="M 592.3 155.7 L 569.4 155.7 L 569.4 190.6" id="49,47" style=""></path><path d="M 592.3 155.7 L 615.3 155.7 L 615.3 190.6" id="49,48" style=""></path><path d="M 621.0 120.8 L 592.3 120.8 L 592.3 155.7" id="50,49" style=""></path><path d="M 655.4 85.9 L 621.0 85.9 L 621.0 120.8" id="53,50" style=""></path><path d="M 689.8 120.8 L 707.1 120.8 L 707.1 155.7" id="52,51" style=""></path><path d="M 655.4 85.9 L 689.8 85.9 L 689.8 120.8" id="53,52" style=""></path><path d="M 463.2 51.0 L 655.4 51.0 L 655.4 85.9" id="54,53" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0071,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(121.952,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(144.897,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(167.843,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(190.788,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(213.733,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(236.678,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(259.623,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(282.569,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(305.514,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(328.459,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(351.404,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(374.349,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(397.295,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(420.24,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(443.185,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(466.13,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(489.075,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(512.021,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(534.966,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(557.911,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(580.856,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(603.801,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(626.747,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(649.692,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(672.637,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(695.582,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(718.527,330.249)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="tebf956844443476c9350d8942606ef63"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.0070603002466,330.24853906655176)"><text x="-49.008" y="58.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="t9faf5932053b4d2ca6ddf3aa38d744e7"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.0070603002466,330.24853906655176)"><text x="-49.008" y="83.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(390.0,42.0)"><text x="-155.988" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Two correlated traits: separate color mappings</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc6671200978246fe936607f9d9337a6c";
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
        })(modules["toyplot.coordinates.Axis"],"t17dd565b437d41d1bc3d6f65592935fa",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0107133444245178, "min": -0.9642009982066647}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 370.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
canvas = toyplot.Canvas(width=620, height=340)
axes = canvas.cartesian(xlabel="Trait 1", ylabel="Trait 2", label="Tip association from one joint BM realization")
axes.scatterplot(traits_mv.trait1, traits_mv.trait2, color="darkcyan", size=7);
```


<div class="toyplot" id="t9512e08737994d23a7245c0d47b669b5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="620.0px" height="340.0px" viewBox="0 0 620.0 340.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t4db141b971ad42a686650dd60beda873"><g class="toyplot-coordinates-Cartesian" id="t3da5aa7185a04885a8a717181a904ce2"><clipPath id="t80943cafe1ac4ce89d93c6cf673d8d0a"><rect x="40.0" y="40.0" width="540.0" height="260.0"></rect></clipPath><g clip-path="url(#t80943cafe1ac4ce89d93c6cf673d8d0a)"><g class="toyplot-mark-Point" id="td63c65f7476d4c62989217f279a26982"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(284.44194597712686, 106.79722798481194)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(328.46166723261445, 126.14938246576179)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(307.1234979428196, 180.87424294931535)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(476.6746123397702, 92.57110732393275)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(325.82936895677943, 112.70432972213857)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(191.57487326896313, 191.06972212518133)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(251.521072462674, 241.15613562761985)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(273.8135456782131, 130.39527173681918)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.26598448596133, 169.45075310815707)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.53274466354065, 183.97782714951057)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(320.43364963657154, 112.8556182545928)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(285.7206767514634, 223.0811722630102)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(224.56796851977032, 145.40930030685044)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(171.88793119796546, 137.30316812706639)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(344.8774096777867, 67.78611578576498)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(287.59173341521887, 179.75780912378053)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(243.15234825029523, 202.291353878268)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(283.9123824793454, 164.34983633296255)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(289.56043718325134, 109.56375799029587)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(410.99409996004965, 117.05528400676742)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(353.72222322733785, 90.36593647251047)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(536.0783981176803, 53.40080971659929)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(302.42091513189246, 190.86393927196156)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(306.43602117189204, 136.7122600646524)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(156.73401934597752, 116.0293854417429)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(116.92700573757571, 158.55573841138758)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(59.39427767186922, 206.7816957112604)"><circle r="3.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(151.61142350697708, 286.5991902834008)"><circle r="3.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="td11f676a81a449b9a91fed23762edfba" transform="translate(50.0,290.0)translate(0,10.0)"><line x1="9.394277671869213" y1="0" x2="486.0783981176803" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-4</text></g><g transform="translate(130.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(260.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(390.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(520.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g><g transform="translate(260.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t1c075fe6007947319a0aeeefa1605f8e" transform="translate(50.0,290.0)rotate(-90.0)translate(0,-10.0)"><line x1="3.4008097165991997" y1="0" x2="236.5991902834007" y2="0" style=""></line><g><g transform="translate(3.669814276787651,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(62.22610323443277,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(120.7823921920779,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(179.33868114972304,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(237.89497010736818,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(120.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(310.0,42.0)"><text x="-148.97400000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Tip association from one joint BM realization</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t9512e08737994d23a7245c0d47b669b5";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t4db141b971ad42a686650dd60beda873";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td63c65f7476d4c62989217f279a26982","data","point",["x", "y0"],[[-0.39320083112112514, 0.28402564973253, -0.044253877802775246, 2.564224805227233, 0.24352875318122236, -1.821925026631336, -0.8996758082665539, -0.5567146818736446, -2.1959079309852103, -1.0533423897916823, 0.1605176867164852, -0.3735280499774863, -1.3143389458496877, -2.124801058492839, 0.5365755335044111, -0.3447425628427868, -1.028425411533919, -0.4013479618562243, -0.314454812565364, 1.5537553840007634, 0.67264958811289, 3.478129201810466, -0.11660130566319216, -0.054830443509353344, -2.357938163908038, -2.9703537578834505, -3.855472651202012, -2.436747330661891], [1.0659893400734461, 0.7355012776392365, -0.19906717705120808, 1.308937124403994, 0.9651103082481994, -0.373181338951744, -1.2285363212093618, 0.6629917428541934, -0.003981558674314156, -0.2520688999308822, 0.9625266654807476, -0.9198595985829743, 0.4065883942592856, 0.5450215553096271, 1.7322049232922607, -0.1800011835361075, -0.5648197086784101, 0.08312978096136697, 1.0187436888422867, 0.8908065167668787, 1.3465961169849159, 1.9778712099582565, -0.3696670647912247, 0.5551128379529209, 0.9083263866781458, 0.18207898052157034, -0.6415039028601882, -2.0045939482330075]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"td11f676a81a449b9a91fed23762edfba",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.0, "min": -4.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 520.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1c075fe6007947319a0aeeefa1605f8e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0359488268485464, "min": -2.062671565123297}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


[Phylogenetic covariance](pcm-covariance.md) describes dependence among species, while R describes dependence among traits. Both structures are present here. [PIC](pcm-pic.md) can compare standardized evolutionary differences in the two traits. A [PGLS](pgls.md) regression asks about a conditional response relationship; choosing a predictor after joint simulation does not make its coefficient a separately supplied generating beta. The [multivariate fitting and reconstruction page](pcm-fit-multivariate-continuous.md) now fits the full matrix R under BM and scalar or diagonal OU. Fitting each column separately does not recover that joint covariance. General selection matrices, regime-dependent multivariate models, and multivariate EB remain broader simulation options rather than implemented fitting models.

### Multivariate OU and EB parameter shapes

The same interface also supports `params=(R, A)` for OU, where A is a matrix of attraction rates, and `params=(R, r)` for EB, where r is a vector with one time-scaling rate per trait. The OU optimum vector defaults to `root_states`; `optimum_states` can set it explicitly. A may couple trait dynamics as well as pull each trait toward its optimum. Below we use a diagonal A so the two attraction strengths are easy to interpret.

These smaller examples display tip associations under OU and EB. R remains the initial diffusion covariance, but the time-dependent covariance of the realized trait values changes with A or r. The panels should not be read as a recovery test of those matrix parameters.


```python
A = np.diag([0.8, 1.5])
r_vector = np.array([-0.8, -0.3])
mv_ou = tree.pcm.simulate_multivariate_continuous_trait(
    model="ou", params=(R, A), root_states=[0.0, 0.0],
    names=["trait1", "trait2"], tips_only=True, seed=50,
)
mv_eb = tree.pcm.simulate_multivariate_continuous_trait(
    model="eb", params=(R, r_vector), root_states=[0.0, 0.0],
    names=["trait1", "trait2"], tips_only=True, seed=51,
)
canvas = toyplot.Canvas(width=760, height=330)
for column, (title, values) in enumerate([("Multivariate OU", mv_ou), ("Multivariate EB", mv_eb)]):
    axes = canvas.cartesian(grid=(1, 2, column), xlabel="Trait 1", ylabel="Trait 2", label=title)
    axes.scatterplot(values.trait1, values.trait2, color="darkcyan", size=6);
```


<div class="toyplot" id="t4a94ea37fd414807bd1bf3c7bece1737" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="330.0px" viewBox="0 0 760.0 330.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t78759733bc34456ebc141052bf5abafd"><g class="toyplot-coordinates-Cartesian" id="tb139a516a63e42918ef4cd07231a0f65"><clipPath id="t735a0a86c3554778a5caa371abbacf62"><rect x="40.0" y="40.0" width="300.0" height="250.0"></rect></clipPath><g clip-path="url(#t735a0a86c3554778a5caa371abbacf62)"><g class="toyplot-mark-Point" id="t038a2466e724412c8c34b06c1696f215"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(272.0741735682297, 179.11391728872505)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(166.66455342641717, 105.19237825459223)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.2809671768852, 210.97303639351395)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(138.10516931134606, 137.72318581648292)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(218.66693021001282, 57.85526547530133)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(235.45715029337046, 63.35226862221488)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(276.39900894238696, 114.97421804175231)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(225.7998433995047, 163.03191538306137)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(252.34100547985472, 90.1910627950522)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(231.41495664356742, 181.131645367094)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(67.87339142445892, 111.14726355047534)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(208.7790165805871, 134.31330375263204)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(251.4439903436811, 52.90409824020618)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(248.3488992958464, 79.0944203715915)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(179.33307057626547, 87.846965757371)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(327.06293706293707, 158.45560939320077)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(188.90573778408287, 206.98735271761907)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(207.89058364004092, 162.50352329937462)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(174.74172953121516, 190.12110973563932)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(241.76733285761622, 155.83606911065237)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(182.05395070588878, 197.84752601426172)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(155.7174400515842, 267.56117816396693)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(142.8654617890521, 174.03472678665682)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(190.158052032591, 117.8771674418464)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.35950221527446, 196.59878121217298)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.31920643387554, 89.72124156182262)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.937062937062926, 275.55162998934986)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(254.3335535945551, 97.9853753713378)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t0599d69ad923462ca40cbd7a48705362" transform="translate(50.0,280.0)translate(0,10.0)"><line x1="2.9370629370629247" y1="0" x2="277.06293706293707" y2="0" style=""></line><g><g transform="translate(45.04144200797146,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(139.58768689454394,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(234.13393178111642,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(140.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tec8f004facac4c9fa8ac0bc3ec403af8" transform="translate(50.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="4.448370010650169" y1="0" x2="227.0959017597938" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-8.615" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1.0</text></g><g transform="translate(65.40092044154368,-6)"><text x="-8.615" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-0.5</text></g><g transform="translate(130.80184088308735,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.0</text></g><g transform="translate(196.20276132463098,-6)"><text x="-6.95" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g></g><g transform="translate(115.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(190.0,42.0)"><text x="-51.345" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Multivariate OU</text></g></g><g class="toyplot-coordinates-Cartesian" id="tb5c6dd97fd11412a8dbc2a9114e8e7fd"><clipPath id="t45f165c0d5434a618b4f571d6f99402e"><rect x="420.0" y="40.0" width="300.0" height="250.0"></rect></clipPath><g clip-path="url(#t45f165c0d5434a618b4f571d6f99402e)"><g class="toyplot-mark-Point" id="t2be1b3f3f1754262880b494ce1a188a5"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(632.1391447907589, 64.98263219845433)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(616.7439622414436, 52.923728813559315)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(639.4013976296119, 88.04204224770824)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(651.7490610097778, 62.67952848995535)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(543.1328504999312, 126.31873865318855)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(682.8782136535797, 99.98409506778992)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(432.6806877772464, 175.43130589674257)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(442.8825600546237, 199.13109625281834)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(486.8026982254877, 144.3624572459278)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(475.0158850154056, 176.21641397998619)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(511.57465869690924, 189.89327067716056)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.6083661497904, 221.6301345969188)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(518.0155927181772, 277.0762711864407)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(487.87980908493296, 232.63472859686803)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(526.150224546402, 123.00548810477748)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(467.52820670035425, 130.26018376188912)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(503.2303806284123, 133.2768914673085)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(536.7402507316804, 159.95130795704077)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(564.8783715572629, 112.43784242954095)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(575.8593628150938, 185.33197488608613)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(490.1096825666443, 168.0203397045699)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(533.7160108951101, 83.25616272133402)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(524.0645748037189, 134.7257268652872)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(515.2559755097561, 125.63435734882535)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(598.8751856783888, 65.68673387597988)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(516.7330932738748, 123.23654769822838)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(504.6250561907275, 154.84408433466953)"><circle r="3.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(509.0976994815749, 226.23431664989752)"><circle r="3.0"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t4c2de24b7d394cc59e330b5bb702a20d" transform="translate(430.0,280.0)translate(0,10.0)"><line x1="2.6806877772464244" y1="0" x2="252.87821365357973" y2="0" style=""></line><g><g transform="translate(20.19162796682723,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(85.14372097512042,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(150.09581398341362,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(215.0479069917068,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(280.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g><g transform="translate(140.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tac3eebe28382490e9bf0d566c7740687" transform="translate(430.0,280.0)rotate(-90.0)translate(0,-10.0)"><line x1="2.9237288135593116" y1="0" x2="227.0762711864407" y2="0" style=""></line><g><g transform="translate(13.327082264448773,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-2</text></g><g transform="translate(121.18395182146628,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(229.04082137848377,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(115.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(570.0,42.0)"><text x="-50.568000000000005" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Multivariate EB</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t4a94ea37fd414807bd1bf3c7bece1737";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t78759733bc34456ebc141052bf5abafd";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t038a2466e724412c8c34b06c1696f215","data","point",["x", "y0"],[[0.8724459313285797, -0.24245419260836565, 0.5467512786399705, -0.5445220764183882, 0.30756634861971877, 0.48515373036609016, 0.9181890000178314, 0.383009992077471, 0.6637314751167135, 0.4424001164636825, -1.2873519790881822, 0.20298352101732917, 0.6542438943328357, 0.6215076280586128, -0.10846138131219274, 1.4540529910344167, -0.007212862988680457, 0.19358671269763328, -0.15702323641874427, 0.5518954880299312, -0.07968308204829727, -0.35824000079108387, -0.4941732499428685, 0.006032657761620569, -0.5841393779893316, 0.8115765954680351, -1.44533105594433, 0.6848063270803306], [-0.2287105286121433, 0.3364308985655138, -0.4722783476099289, 0.08772791898767113, 0.6983303371338251, 0.6563049106581623, 0.26164724321999594, -0.10576117409932734, 0.4511182405651452, -0.24413636715345588, 0.29090489330687475, 0.11379698682975674, 0.7361827649105914, 0.5359537623631839, 0.4690392195196878, -0.0707746176490171, -0.4418071887257249, -0.10172153612390303, -0.31286219171260915, -0.05074783312623861, -0.371931821210625, -0.9049033121242455, -0.18987934345620916, 0.23945375281882642, -0.36238497696395344, 0.45471009546609836, -0.9659915336006151, 0.3915295335281225]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0599d69ad923462ca40cbd7a48705362",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.4851178201091888, "min": -1.4763958850191021}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tec8f004facac4c9fa8ac0bc3ec403af8",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.7583850383694332, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2be1b3f3f1754262880b494ce1a188a5","data","point",["x", "y0"],[[1.8012571788979974, 1.5642335229035744, 1.9130665525840103, 2.103170717180976, 0.4309195936339889, 2.582433989572017, -1.2695977816657114, -1.1125301368082208, -0.43633732859099966, -0.6178066648997935, -0.05494914964103578, -0.03903422827354128, 0.044215230180344886, -0.4197541699958206, 0.1694557182302998, -0.7330866808046748, -0.18341734338240662, 0.3324993661682681, 0.7657128243087146, 0.9347757559132253, -0.3854231210883339, 0.28593828250643705, 0.13734513262658654, 0.001728266626010333, 1.2891265057860013, 0.02446991659762965, -0.16194497047308248, -0.09308432128235683], [2.174952239144935, 2.454463953012178, 1.640461247890462, 2.2283355729547836, 0.7532508049514125, 1.3636579976865277, -0.3851228435066294, -0.9344571245175181, 0.33501785727623834, -0.40332075909763726, -0.7203347970849038, -1.455959334726913, -2.741137942664603, -1.7110333519208707, 0.8300481976909527, 0.6618925742497286, 0.5919687085328434, -0.026314035053346452, 1.074994247920281, -0.6146091300548779, -0.21334504616718997, 1.751392511379529, 0.558386346001619, 0.7691139879636314, 2.158631960232304, 0.8246924981791856, 0.09206562039528751, -1.5626790567040283]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4c2de24b7d394cc59e330b5bb702a20d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0, "min": -1.3108695506432584}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 280.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tac3eebe28382490e9bf0d566c7740687",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.5222326733905707, "min": -2.8089066630429955}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 230.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


## Output and tree storage

The returned DataFrame uses numeric node indices, with columns in the supplied `names` order. `root_states` supplies one initial value per trait. `tips_only=True` returns only tip rows; leave it false to retain simulated internal states as well. With `inplace=True`, the columns are also stored as tree features; tip-only storage leaves internal values missing. This page instead stores selected columns explicitly to make the drawing inputs visible.

For repeated joint simulations, keep each DataFrame separately and use the independent random streams described in the [overview](pcm-simulate-traits.md#reproducibility-and-replicates). Repeating one seed generates the same realization, not a collection of independent replicates.

## Validation, limitations, and comparison with R

The [simulation validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation) describes independent matrix checks of multivariate BM/OU/EB transition covariance and empirical covariance across realizations. Tests cover zero and singular diffusion matrices, invalid indefinite matrices, output alignment, and reproducible streams. These distribution checks are distinct from fitting recovery. The [joint inference page](pcm-fit-multivariate-continuous.md#validation-limitations-and-comparison-with-r) describes matched multivariate likelihood/ancestral references and its reproducible recovery studies.

A positive-semidefinite, singular diffusion matrix can generate deterministic relationships. That is valid for simulation but may make an ordinary nonsingular Gaussian fitting model inappropriate. The [covariance](pcm-covariance.md) and [PGLS](pgls.md) pages explain related assumptions for downstream analysis.

No direct R comparison of this multivariate generator, or claim of superior estimation performance, is established. Scalar reference agreements elsewhere in the documentation do not validate every multivariate parameterization.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative models and independent contrasts.
- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models in comparative adaptation studies.
- Harmon, L. J., et al. (2010). [Early bursts of body size and shape evolution are rare in comparative data](https://doi.org/10.1111/j.1558-5646.2010.01025.x). *Evolution*, 64, 2385–2396. Early-burst hypotheses and empirical model comparisons.
