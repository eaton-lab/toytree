<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit multivariate continuous traits

Use `fit_multivariate_continuous_ml` when the evolutionary question concerns **several continuous traits jointly**. For example, two morphological measurements may tend to increase together along a lineage. A multivariate model estimates their evolutionary covariance, while accounting for the shared history of species. It also describes uncertainty in an ancestor's *combination* of trait values.

This page demonstrates three models: **multivariate BM**, **OU with shared attraction**, and **OU with trait-specific diagonal attraction**. All three use the same fitting and ancestral-reconstruction methods. We begin with a full BM example, reconstruct joint ancestral uncertainty, and then examine known measurement error and alternative OU dynamics. The existing [multivariate simulator](pcm-simulate-multivariate.md) supplies the generative counterpart. [Felsenstein (1985), Bartoszek et al. (2012), and Clavel et al. (2015)](#references) provide the comparative-model background.

This is a joint model of trait evolution. If the question is instead whether a response changes with a specified predictor, see [PGLS](pgls.md). Correlated evolutionary increments do not, by themselves, establish a causal direction between traits.

Related tutorials: [investigate ancestral states](pcm-asr-multivariate-continuous.md).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
from scipy.stats import chi2
```

## Begin with correlated evolutionary changes

We retain the two-trait diffusion matrix from the simulation example:

$$R=\begin{pmatrix}1.0 & 0.4\\0.4 & 0.7\end{pmatrix}.$$

Diagonal entries are **variance rates**; off-diagonal entries describe covariance in evolutionary increments, in trait-i × trait-j units per time. The increment correlation is $0.4/\sqrt{1.0\times0.7}$, about 0.48. This is a correlation of increments, not a guarantee that a single tip scatter plot will have that correlation. Shared ancestry and sampling both influence the visible association.

Here the traits are centered measurements in arbitrary trait units, so negative values are allowed. The tree has a crown age of three time units. BM has no attraction toward an optimum: expected trait values remain at the root vector, while evolutionary variance accumulates along branches. We retain simulated internal states for later illustration, but give **only tips** to the fitter.


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=40, crown_age=3.0, seed=801,
)
R = np.array([[1.0, 0.4], [0.4, 0.7]])
trait_names = ["trait1", "trait2"]
truth = tree.pcm.simulate_multivariate_continuous_trait(
    model="bm", params=R, root_states=[0.0, 0.0],
    names=trait_names, tips_only=False, seed=802,
)
observed = truth.iloc[:tree.ntips].copy()
for name in trait_names:
    tree.set_node_data(name, observed[name], inplace=True)

label_style = {"fill": "#262626", "text-anchor": "end", "-toyplot-anchor-shift": -15}
canvas, axes, mark = tree.draw(
    width=820, height=480, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 9},
    label="Observed tip traits before fitting: separate color mappings",
)
tree.annotate.add_tip_tiles(axes, offset=42, depth=20, color=("trait1", "BlueRed"))
tree.annotate.add_tip_tiles(axes, offset=68, depth=20, color=("trait2", "BlueRed"))
axes.text(0, 0, "Trait 1", style={"baseline-shift": -52, **label_style})
axes.text(0, 0, "Trait 2", style={"baseline-shift": -78, **label_style});
```


<div class="toyplot" id="tafd28735b74041f3b829869f21cb90b1" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="480.0px" viewBox="0 0 820.0 480.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tcff584e63d1a46eba1fab640dd04f77b"><g class="toyplot-coordinates-Cartesian" id="t3a5baf9d99b14301a505d9803f30e2e1"><clipPath id="t962cfc9b945e4b719dae3010feb8ca36"><rect x="78.60718953728565" y="50.0" width="720.0" height="380.0"></rect></clipPath><g clip-path="url(#t962cfc9b945e4b719dae3010feb8ca36)"></g><g class="toyplot-coordinates-Axis" id="tb76a437df0724aa094db76de3292cffc" transform="translate(78.60718953728565,430.0)rotate(-90.0)"><line x1="87.79708045519263" y1="0" x2="379.0023059039182" y2="0" style=""></line><g><line x1="87.79708045519263" y1="0" x2="87.79708045519263" y2="5.0" style=""></line><line x1="184.86548893810112" y1="0" x2="184.86548893810112" y2="5.0" style=""></line><line x1="281.93389742100965" y1="0" x2="281.93389742100965" y2="5.0" style=""></line><line x1="379.00230590391817" y1="0" x2="379.00230590391817" y2="5.0" style=""></line></g><g><g transform="translate(87.79708045519263,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(184.86548893810112,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(281.93389742100965,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(379.00230590391817,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tb6baf0d3373a4427b768dd24f1249f16"><clipPath id="te1b82841aac74b2782fa4aaea1a78a7e"><rect x="35.0" y="35.0" width="750.0" height="410.0"></rect></clipPath><g clip-path="url(#te1b82841aac74b2782fa4aaea1a78a7e)"><g class="toytree-Annotation-TipTiles" id="te110401c9c07410092279dde868227c0" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 384.20292 L 107.50077 384.20292 L 107.50077 404.20292 L 90.51361 404.20292 Z" style="fill:rgb(88.9%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 384.20292 L 124.48793 384.20292 L 124.48793 404.20292 L 107.50077 404.20292 Z" style="fill:rgb(46.8%,70.7%,83.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 384.20292 L 141.47509 384.20292 L 141.47509 404.20292 L 124.48793 404.20292 Z" style="fill:rgb(28.3%,58.9%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 384.20292 L 158.46225 384.20292 L 158.46225 404.20292 L 141.47509 404.20292 Z" style="fill:rgb(7.1%,28.8%,51.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 384.20292 L 175.44941 384.20292 L 175.44941 404.20292 L 158.46225 404.20292 Z" style="fill:rgb(99.0%,84.8%,76.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 384.20292 L 192.43657 384.20292 L 192.43657 404.20292 L 175.44941 404.20292 Z" style="fill:rgb(98.2%,79.9%,70.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 384.20292 L 209.42373 384.20292 L 209.42373 404.20292 L 192.43657 404.20292 Z" style="fill:rgb(70.6%,84.0%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 384.20292 L 226.41089 384.20292 L 226.41089 404.20292 L 209.42373 404.20292 Z" style="fill:rgb(97.8%,92.3%,89.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 384.20292 L 243.39805 384.20292 L 243.39805 404.20292 L 226.41089 404.20292 Z" style="fill:rgb(7.9%,30.2%,53.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 384.20292 L 260.38521 384.20292 L 260.38521 404.20292 L 243.39805 404.20292 Z" style="fill:rgb(14.2%,41.6%,68.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 384.20292 L 277.37237 384.20292 L 277.37237 404.20292 L 260.38521 404.20292 Z" style="fill:rgb(13.0%,40.1%,67.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 384.20292 L 294.35953 384.20292 L 294.35953 404.20292 L 277.37237 404.20292 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 384.20292 L 311.34669 384.20292 L 311.34669 404.20292 L 294.35953 404.20292 Z" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 384.20292 L 328.33385 384.20292 L 328.33385 404.20292 L 311.34669 404.20292 Z" style="fill:rgb(33.3%,62.1%,78.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 384.20292 L 345.32101 384.20292 L 345.32101 404.20292 L 328.33385 404.20292 Z" style="fill:rgb(26.0%,57.2%,76.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 384.20292 L 362.30817 384.20292 L 362.30817 404.20292 L 345.32101 404.20292 Z" style="fill:rgb(84.1%,90.8%,94.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 384.20292 L 379.29533 384.20292 L 379.29533 404.20292 L 362.30817 404.20292 Z" style="fill:rgb(92.8%,94.9%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 384.20292 L 396.28249 384.20292 L 396.28249 404.20292 L 379.29533 404.20292 Z" style="fill:rgb(50.6%,73.0%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 384.20292 L 413.26965 384.20292 L 413.26965 404.20292 L 396.28249 404.20292 Z" style="fill:rgb(27.3%,58.3%,76.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 384.20292 L 430.2568 384.20292 L 430.2568 404.20292 L 413.26965 404.20292 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 384.20292 L 447.24396 384.20292 L 447.24396 404.20292 L 430.2568 404.20292 Z" style="fill:rgb(22.7%,53.0%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 384.20292 L 464.23112 384.20292 L 464.23112 404.20292 L 447.24396 404.20292 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 384.20292 L 481.21828 384.20292 L 481.21828 404.20292 L 464.23112 404.20292 Z" style="fill:rgb(15.0%,42.8%,68.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 384.20292 L 498.20544 384.20292 L 498.20544 404.20292 L 481.21828 404.20292 Z" style="fill:rgb(31.9%,61.2%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 384.20292 L 515.1926 384.20292 L 515.1926 404.20292 L 498.20544 404.20292 Z" style="fill:rgb(97.1%,73.2%,61.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 384.20292 L 532.17976 384.20292 L 532.17976 404.20292 L 515.1926 404.20292 Z" style="fill:rgb(19.7%,48.9%,72.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 384.20292 L 549.16692 384.20292 L 549.16692 404.20292 L 532.17976 404.20292 Z" style="fill:rgb(62.3%,79.8%,88.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 384.20292 L 566.15408 384.20292 L 566.15408 404.20292 L 549.16692 404.20292 Z" style="fill:rgb(98.7%,88.1%,81.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 384.20292 L 583.14124 384.20292 L 583.14124 404.20292 L 566.15408 404.20292 Z" style="fill:rgb(8.0%,30.4%,54.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 384.20292 L 600.1284 384.20292 L 600.1284 404.20292 L 583.14124 404.20292 Z" style="fill:rgb(21.6%,51.4%,73.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 384.20292 L 617.11556 384.20292 L 617.11556 404.20292 L 600.1284 404.20292 Z" style="fill:rgb(23.7%,54.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 384.20292 L 634.10272 384.20292 L 634.10272 404.20292 L 617.11556 404.20292 Z" style="fill:rgb(53.1%,74.6%,85.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 384.20292 L 651.08988 384.20292 L 651.08988 404.20292 L 634.10272 404.20292 Z" style="fill:rgb(28.5%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 384.20292 L 668.07704 384.20292 L 668.07704 404.20292 L 651.08988 404.20292 Z" style="fill:rgb(95.9%,66.0%,52.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 384.20292 L 685.0642 384.20292 L 685.0642 404.20292 L 668.07704 404.20292 Z" style="fill:rgb(87.0%,44.7%,35.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 384.20292 L 702.05136 384.20292 L 702.05136 404.20292 L 685.0642 404.20292 Z" style="fill:rgb(86.6%,43.8%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 384.20292 L 719.03852 384.20292 L 719.03852 404.20292 L 702.05136 404.20292 Z" style="fill:rgb(81.4%,32.7%,27.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 384.20292 L 736.02568 384.20292 L 736.02568 404.20292 L 719.03852 404.20292 Z" style="fill:rgb(22.3%,52.3%,73.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 384.20292 L 753.01284 384.20292 L 753.01284 404.20292 L 736.02568 404.20292 Z" style="fill:rgb(92.2%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 384.20292 L 770 384.20292 L 770 404.20292 L 753.01284 404.20292 Z" style="fill:rgb(43.5%,68.6%,82.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t7a83ce97b7b240d096060e1d289baecd" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 410.20292 L 107.50077 410.20292 L 107.50077 430.20292 L 90.51361 430.20292 Z" style="fill:rgb(95.8%,65.3%,51.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 410.20292 L 124.48793 410.20292 L 124.48793 430.20292 L 107.50077 430.20292 Z" style="fill:rgb(59.7%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 410.20292 L 141.47509 410.20292 L 141.47509 430.20292 L 124.48793 430.20292 Z" style="fill:rgb(85.1%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 410.20292 L 158.46225 410.20292 L 158.46225 430.20292 L 141.47509 430.20292 Z" style="fill:rgb(98.3%,90.0%,85.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 410.20292 L 175.44941 410.20292 L 175.44941 430.20292 L 158.46225 430.20292 Z" style="fill:rgb(98.6%,82.2%,73.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 410.20292 L 192.43657 410.20292 L 192.43657 430.20292 L 175.44941 430.20292 Z" style="fill:rgb(87.2%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 410.20292 L 209.42373 410.20292 L 209.42373 430.20292 L 192.43657 430.20292 Z" style="fill:rgb(39.4%,65.9%,81.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 410.20292 L 226.41089 410.20292 L 226.41089 430.20292 L 209.42373 430.20292 Z" style="fill:rgb(29.5%,59.7%,77.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 410.20292 L 243.39805 410.20292 L 243.39805 430.20292 L 226.41089 430.20292 Z" style="fill:rgb(5.4%,25.5%,47.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 410.20292 L 260.38521 410.20292 L 260.38521 430.20292 L 243.39805 430.20292 Z" style="fill:rgb(32.3%,61.5%,78.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 410.20292 L 277.37237 410.20292 L 277.37237 430.20292 L 260.38521 430.20292 Z" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 410.20292 L 294.35953 410.20292 L 294.35953 430.20292 L 277.37237 430.20292 Z" style="fill:rgb(50.4%,72.9%,84.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 410.20292 L 311.34669 410.20292 L 311.34669 430.20292 L 294.35953 430.20292 Z" style="fill:rgb(70.8%,84.1%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 410.20292 L 328.33385 410.20292 L 328.33385 430.20292 L 311.34669 430.20292 Z" style="fill:rgb(69.1%,83.3%,90.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 410.20292 L 345.32101 410.20292 L 345.32101 430.20292 L 328.33385 430.20292 Z" style="fill:rgb(23.4%,53.9%,74.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 410.20292 L 362.30817 410.20292 L 362.30817 430.20292 L 345.32101 430.20292 Z" style="fill:rgb(70.3%,83.9%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 410.20292 L 379.29533 410.20292 L 379.29533 430.20292 L 362.30817 430.20292 Z" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 410.20292 L 396.28249 410.20292 L 396.28249 430.20292 L 379.29533 430.20292 Z" style="fill:rgb(74.3%,85.9%,91.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 410.20292 L 413.26965 410.20292 L 413.26965 430.20292 L 396.28249 430.20292 Z" style="fill:rgb(71.8%,84.7%,91.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 410.20292 L 430.2568 410.20292 L 430.2568 430.20292 L 413.26965 430.20292 Z" style="fill:rgb(97.4%,75.1%,64.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 410.20292 L 447.24396 410.20292 L 447.24396 430.20292 L 430.2568 430.20292 Z" style="fill:rgb(53.7%,75.0%,85.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 410.20292 L 464.23112 410.20292 L 464.23112 430.20292 L 447.24396 430.20292 Z" style="fill:rgb(25.5%,56.6%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 410.20292 L 481.21828 410.20292 L 481.21828 430.20292 L 464.23112 430.20292 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 410.20292 L 498.20544 410.20292 L 498.20544 430.20292 L 481.21828 430.20292 Z" style="fill:rgb(90.7%,94.0%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 410.20292 L 515.1926 410.20292 L 515.1926 430.20292 L 498.20544 430.20292 Z" style="fill:rgb(92.5%,94.8%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 410.20292 L 532.17976 410.20292 L 532.17976 430.20292 L 515.1926 430.20292 Z" style="fill:rgb(22.5%,52.6%,73.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 410.20292 L 549.16692 410.20292 L 549.16692 430.20292 L 532.17976 430.20292 Z" style="fill:rgb(25.0%,56.0%,75.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 410.20292 L 566.15408 410.20292 L 566.15408 430.20292 L 549.16692 430.20292 Z" style="fill:rgb(87.2%,45.2%,36.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 410.20292 L 583.14124 410.20292 L 583.14124 430.20292 L 566.15408 430.20292 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 410.20292 L 600.1284 410.20292 L 600.1284 430.20292 L 583.14124 430.20292 Z" style="fill:rgb(98.0%,78.9%,69.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 410.20292 L 617.11556 410.20292 L 617.11556 430.20292 L 600.1284 430.20292 Z" style="fill:rgb(97.7%,77.0%,66.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 410.20292 L 634.10272 410.20292 L 634.10272 430.20292 L 617.11556 430.20292 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 410.20292 L 651.08988 410.20292 L 651.08988 430.20292 L 634.10272 430.20292 Z" style="fill:rgb(97.7%,93.1%,90.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 410.20292 L 668.07704 410.20292 L 668.07704 430.20292 L 651.08988 430.20292 Z" style="fill:rgb(83.1%,36.0%,29.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 410.20292 L 685.0642 410.20292 L 685.0642 430.20292 L 668.07704 430.20292 Z" style="fill:rgb(77.8%,25.3%,24.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 410.20292 L 702.05136 410.20292 L 702.05136 430.20292 L 685.0642 430.20292 Z" style="fill:rgb(43.8%,1.1%,12.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 410.20292 L 719.03852 410.20292 L 719.03852 430.20292 L 702.05136 430.20292 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 410.20292 L 736.02568 410.20292 L 736.02568 430.20292 L 719.03852 430.20292 Z" style="fill:rgb(50.5%,73.0%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 410.20292 L 753.01284 410.20292 L 753.01284 430.20292 L 736.02568 430.20292 Z" style="fill:rgb(97.3%,94.7%,93.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 410.20292 L 770 410.20292 L 770 430.20292 L 753.01284 430.20292 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t759006583f9d4844b3a59134fbcd4a67"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 131.9 155.8 L 99.0 155.8 L 99.0 342.2" id="46,0" style=""></path><path d="M 124.5 334.3 L 116.0 334.3 L 116.0 342.2" id="40,1" style=""></path><path d="M 124.5 334.3 L 133.0 334.3 L 133.0 342.2" id="40,2" style=""></path><path d="M 137.2 317.0 L 150.0 317.0 L 150.0 342.2" id="41,3" style=""></path><path d="M 175.4 319.7 L 167.0 319.7 L 167.0 342.2" id="42,4" style=""></path><path d="M 175.4 319.7 L 183.9 319.7 L 183.9 342.2" id="42,5" style=""></path><path d="M 209.4 314.6 L 200.9 314.6 L 200.9 342.2" id="43,6" style=""></path><path d="M 209.4 314.6 L 217.9 314.6 L 217.9 342.2" id="43,7" style=""></path><path d="M 270.7 200.5 L 234.9 200.5 L 234.9 342.2" id="56,8" style=""></path><path d="M 264.6 309.6 L 251.9 309.6 L 251.9 342.2" id="48,9" style=""></path><path d="M 277.4 329.8 L 268.9 329.8 L 268.9 342.2" id="47,10" style=""></path><path d="M 277.4 329.8 L 285.9 329.8 L 285.9 342.2" id="47,11" style=""></path><path d="M 311.3 335.4 L 302.9 335.4 L 302.9 342.2" id="49,12" style=""></path><path d="M 311.3 335.4 L 319.8 335.4 L 319.8 342.2" id="49,13" style=""></path><path d="M 324.1 316.2 L 336.8 316.2 L 336.8 342.2" id="50,14" style=""></path><path d="M 372.9 316.0 L 353.8 316.0 L 353.8 342.2" id="53,15" style=""></path><path d="M 379.3 332.4 L 370.8 332.4 L 370.8 342.2" id="51,16" style=""></path><path d="M 379.3 332.4 L 387.8 332.4 L 387.8 342.2" id="51,17" style=""></path><path d="M 392.0 326.5 L 404.8 326.5 L 404.8 342.2" id="52,18" style=""></path><path d="M 450.4 240.1 L 421.8 240.1 L 421.8 342.2" id="61,19" style=""></path><path d="M 447.2 300.6 L 438.8 300.6 L 438.8 342.2" id="57,20" style=""></path><path d="M 447.2 300.6 L 455.7 300.6 L 455.7 342.2" id="57,21" style=""></path><path d="M 460.0 288.8 L 472.7 288.8 L 472.7 342.2" id="58,22" style=""></path><path d="M 498.2 304.3 L 489.7 304.3 L 489.7 342.2" id="59,23" style=""></path><path d="M 498.2 304.3 L 506.7 304.3 L 506.7 342.2" id="59,24" style=""></path><path d="M 532.2 303.1 L 523.7 303.1 L 523.7 342.2" id="64,25" style=""></path><path d="M 532.2 303.1 L 540.7 303.1 L 540.7 342.2" id="64,26" style=""></path><path d="M 544.9 273.6 L 557.7 273.6 L 557.7 342.2" id="65,27" style=""></path><path d="M 559.8 271.2 L 574.6 271.2 L 574.6 342.2" id="66,28" style=""></path><path d="M 606.5 291.9 L 591.6 291.9 L 591.6 342.2" id="69,29" style=""></path><path d="M 621.4 302.8 L 608.6 302.8 L 608.6 342.2" id="68,30" style=""></path><path d="M 634.1 332.3 L 625.6 332.3 L 625.6 342.2" id="67,31" style=""></path><path d="M 634.1 332.3 L 642.6 332.3 L 642.6 342.2" id="67,32" style=""></path><path d="M 668.1 324.4 L 659.6 324.4 L 659.6 342.2" id="71,33" style=""></path><path d="M 668.1 324.4 L 676.6 324.4 L 676.6 342.2" id="71,34" style=""></path><path d="M 702.1 334.4 L 693.6 334.4 L 693.6 342.2" id="72,35" style=""></path><path d="M 702.1 334.4 L 710.5 334.4 L 710.5 342.2" id="72,36" style=""></path><path d="M 740.3 221.7 L 727.5 221.7 L 727.5 342.2" id="76,37" style=""></path><path d="M 753.0 312.0 L 744.5 312.0 L 744.5 342.2" id="75,38" style=""></path><path d="M 753.0 312.0 L 761.5 312.0 L 761.5 342.2" id="75,39" style=""></path><path d="M 137.2 317.0 L 124.5 317.0 L 124.5 334.3" id="41,40" style=""></path><path d="M 164.8 158.1 L 137.2 158.1 L 137.2 317.0" id="45,41" style=""></path><path d="M 192.4 298.2 L 175.4 298.2 L 175.4 319.7" id="44,42" style=""></path><path d="M 192.4 298.2 L 209.4 298.2 L 209.4 314.6" id="44,43" style=""></path><path d="M 164.8 158.1 L 192.4 158.1 L 192.4 298.2" id="45,44" style=""></path><path d="M 131.9 155.8 L 164.8 155.8 L 164.8 158.1" id="46,45" style=""></path><path d="M 246.3 155.2 L 131.9 155.2 L 131.9 155.8" id="63,46" style=""></path><path d="M 264.6 309.6 L 277.4 309.6 L 277.4 329.8" id="48,47" style=""></path><path d="M 306.6 256.7 L 264.6 256.7 L 264.6 309.6" id="55,48" style=""></path><path d="M 324.1 316.2 L 311.3 316.2 L 311.3 335.4" id="50,49" style=""></path><path d="M 348.5 273.7 L 324.1 273.7 L 324.1 316.2" id="54,50" style=""></path><path d="M 392.0 326.5 L 379.3 326.5 L 379.3 332.4" id="52,51" style=""></path><path d="M 372.9 316.0 L 392.0 316.0 L 392.0 326.5" id="53,52" style=""></path><path d="M 348.5 273.7 L 372.9 273.7 L 372.9 316.0" id="54,53" style=""></path><path d="M 306.6 256.7 L 348.5 256.7 L 348.5 273.7" id="55,54" style=""></path><path d="M 270.7 200.5 L 306.6 200.5 L 306.6 256.7" id="56,55" style=""></path><path d="M 360.6 194.9 L 270.7 194.9 L 270.7 200.5" id="62,56" style=""></path><path d="M 460.0 288.8 L 447.2 288.8 L 447.2 300.6" id="58,57" style=""></path><path d="M 479.1 274.9 L 460.0 274.9 L 460.0 288.8" id="60,58" style=""></path><path d="M 479.1 274.9 L 498.2 274.9 L 498.2 304.3" id="60,59" style=""></path><path d="M 450.4 240.1 L 479.1 240.1 L 479.1 274.9" id="61,60" style=""></path><path d="M 360.6 194.9 L 450.4 194.9 L 450.4 240.1" id="62,61" style=""></path><path d="M 246.3 155.2 L 360.6 155.2 L 360.6 194.9" id="63,62" style=""></path><path d="M 466.7 51.0 L 246.3 51.0 L 246.3 155.2" id="78,63" style=""></path><path d="M 544.9 273.6 L 532.2 273.6 L 532.2 303.1" id="65,64" style=""></path><path d="M 559.8 271.2 L 544.9 271.2 L 544.9 273.6" id="66,65" style=""></path><path d="M 583.1 269.0 L 559.8 269.0 L 559.8 271.2" id="70,66" style=""></path><path d="M 621.4 302.8 L 634.1 302.8 L 634.1 332.3" id="68,67" style=""></path><path d="M 606.5 291.9 L 621.4 291.9 L 621.4 302.8" id="69,68" style=""></path><path d="M 583.1 269.0 L 606.5 269.0 L 606.5 291.9" id="70,69" style=""></path><path d="M 634.1 178.7 L 583.1 178.7 L 583.1 269.0" id="74,70" style=""></path><path d="M 685.1 279.3 L 668.1 279.3 L 668.1 324.4" id="73,71" style=""></path><path d="M 685.1 279.3 L 702.1 279.3 L 702.1 334.4" id="73,72" style=""></path><path d="M 634.1 178.7 L 685.1 178.7 L 685.1 279.3" id="74,73" style=""></path><path d="M 687.2 124.9 L 634.1 124.9 L 634.1 178.7" id="77,74" style=""></path><path d="M 740.3 221.7 L 753.0 221.7 L 753.0 312.0" id="76,75" style=""></path><path d="M 687.2 124.9 L 740.3 124.9 L 740.3 221.7" id="77,76" style=""></path><path d="M 466.7 51.0 L 687.2 51.0 L 687.2 124.9" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0072,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(115.994,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(132.982,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(149.969,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(166.956,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(183.943,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(200.93,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(217.917,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(234.904,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(251.892,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(268.879,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(285.866,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(302.853,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(319.84,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(336.827,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(353.815,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(370.802,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(387.789,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(404.776,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(421.763,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(438.75,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(455.738,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(472.725,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(489.712,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(506.699,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(523.686,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(540.673,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(557.661,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.648,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(591.635,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(608.622,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(625.609,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(642.596,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(659.583,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(676.571,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(693.558,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(710.545,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(727.532,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(744.519,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(761.506,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g></g></g><g class="toyplot-mark-Text" id="ta412b96f22ed46af9978cc3b9ce19293"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,342.2029195448074)"><text x="-49.008" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="tf8377bb143ca49b5ab52fbd288613d9b"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,342.2029195448074)"><text x="-49.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-193.711" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed tip traits before fitting: separate color mappings</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tcff584e63d1a46eba1fab640dd04f77b";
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
        })(modules["toyplot.coordinates.Axis"],"tb76a437df0724aa094db76de3292cffc",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.010278257485364, "min": -0.9044866587119499}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 380.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The tiles make phylogenetic clustering visible before any model is fitted. Related species may resemble one another, but the two rows need not show identical patterns. Each row has its own color range; a color should not be read as the same numeric value in both traits.

### What data does the method expect?

Supply a DataFrame with distinct trait-name columns, or a sequence of names of tip features already stored on the tree. DataFrame rows align by explicit node identity: unique names, integer node indices, or the actual Node objects. The returned parameter matrices follow the **column order**. Reordering rows is safe; ambiguous names, duplicate aliases, and anonymous observation arrays are rejected.

This first implementation requires every trait at every tip to be finite. Entrywise missing values and observed internal fossils are not supported here. A known root can be supplied separately with `root_states`. Branch durations must be finite and nonnegative; valid zero branches remain zero. A singular Gaussian model raises an informative error instead of receiving hidden covariance jitter.


```python
# Reverse rows deliberately: labels, rather than input row position, align tips.
fit = tree.pcm.fit_multivariate_continuous_ml(observed.iloc[::-1], model="BM")
fit
```




    PCMMultivariateContinuousMLFitResult(model='multivariate BM', ntraits=2, log_likelihood=-89.032, converged=True, boundary=False)



### Interpret the diffusion matrix

Under BM, the tip covariance is $K\otimes R$, when observations are stacked tip by tip. $K$ describes the shared duration of evolution among species; $R$ describes covariance among traits. The [phylogenetic covariance page](pcm-covariance.md) explains $K$. Neither matrix is a substitute for the other.

For complete observations without measurement error, BM has an exact matrix-normal maximum-likelihood solution. The root is a generalized least-squares mean vector, and $\widehat R$ is the whitened residual scatter divided by the **number of tips**. This is an ML estimate, not a residual-degrees-of-freedom correction. Small samples can therefore underestimate diffusion; adding more traits also adds covariance parameters.


```python
fit.R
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
      <th>trait</th>
      <th>trait1</th>
      <th>trait2</th>
    </tr>
    <tr>
      <th>trait</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>0.857050</td>
      <td>0.315544</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>0.315544</td>
      <td>0.708909</td>
    </tr>
  </tbody>
</table>
</div>



`R.loc["trait1", "trait1"]` estimates variance accumulated by trait 1 per unit of branch time. `R.loc["trait1", "trait2"]` estimates the covariance accumulated by their increments. A positive off-diagonal entry indicates a tendency for changes to occur in the same direction; a negative entry indicates opposing changes. Its magnitude depends on both traits' units.

A dimensionless correlation is easier to compare across pairs. It is computed from the fitted diffusion matrix, rather than from a simple scatter plot of tip values:


```python
fit.correlation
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
      <th>trait</th>
      <th>trait1</th>
      <th>trait2</th>
    </tr>
    <tr>
      <th>trait</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>1.000000</td>
      <td>0.404819</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>0.404819</td>
      <td>1.000000</td>
    </tr>
  </tbody>
</table>
</div>



The fitted root need not equal the generating root in this single realization. With two traits and an unknown root, BM estimates two root means and three independent entries of $R$: five nominal parameters. The fit object also reports convergence, a diffusion-rank diagnostic, and whether the covariance approaches a boundary. Analytic BM does not need random optimizer restarts.


```python
pd.DataFrame({
    "generating_root": [0.0, 0.0],
    "fitted_root": fit.root_states,
    "generating_variance_rate": np.diag(R),
    "fitted_variance_rate": np.diag(fit.R),
}, index=trait_names)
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
      <th>generating_root</th>
      <th>fitted_root</th>
      <th>generating_variance_rate</th>
      <th>fitted_variance_rate</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>0.0</td>
      <td>0.645776</td>
      <td>1.0</td>
      <td>0.857050</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>0.0</td>
      <td>-0.190554</td>
      <td>0.7</td>
      <td>0.708909</td>
    </tr>
  </tbody>
</table>
</div>



## Reconstruct ancestral traits

The fitted process can be reused to condition on the observations. The [multivariate reconstruction tutorial](pcm-asr-multivariate-continuous.md) explains the returned trait means, marginal intervals, and joint covariance ellipses, including when other traits influence an ancestral mean.


```python
ancestral = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
    observed, model_fit=fit,
)
ancestral["data"].iloc[tree.ntips:].head()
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
      <th>trait1_anc</th>
      <th>trait1_anc_var</th>
      <th>trait2_anc</th>
      <th>trait2_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>40</th>
      <td>0.056569</td>
      <td>0.031682</td>
      <td>-0.663917</td>
      <td>0.026205</td>
    </tr>
    <tr>
      <th>41</th>
      <td>-0.175128</td>
      <td>0.096108</td>
      <td>-0.350628</td>
      <td>0.079496</td>
    </tr>
    <tr>
      <th>42</th>
      <td>1.458637</td>
      <td>0.080175</td>
      <td>-0.259289</td>
      <td>0.066317</td>
    </tr>
    <tr>
      <th>43</th>
      <td>1.052407</td>
      <td>0.092825</td>
      <td>-1.044619</td>
      <td>0.076780</td>
    </tr>
    <tr>
      <th>44</th>
      <td>1.187935</td>
      <td>0.127178</td>
      <td>-0.690377</td>
      <td>0.105195</td>
    </tr>
  </tbody>
</table>
</div>




```python
fixed_root_fit = tree.pcm.fit_multivariate_continuous_ml(
    observed, root_states={"trait2": 0.0, "trait1": 0.0},
)
pd.DataFrame({
    "estimated_root_model": fit.root_states,
    "supplied_root_model": fixed_root_fit.root_states,
})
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
      <th>estimated_root_model</th>
      <th>supplied_root_model</th>
    </tr>
    <tr>
      <th>trait</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>0.645776</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>-0.190554</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



The supplied-root BM fit estimates only the three diffusion parameters. For OU, `root_states=None` instead conditions the root at the fitted optimum vector. Supplying a numeric root allows it to differ from the optimum. The mean then follows

$$E[X_i(t)]=e^{-\alpha_i t}x_{0i}+(1-e^{-\alpha_i t})\theta_i.$$

At exactly $\alpha_i=0$, a supplied-root model cannot identify $\theta_i$; that optimum is reported as NaN. A very small positive attraction can support a very large optimum while their product gives a finite drift. Such estimates need interpretation as weakly identified dynamics, not as a precisely recovered remote optimum.

## Known measurement covariance

Suppose trait 1 is measured less precisely than trait 2. `error_cov` supplies the known measurement covariance **for every tip**. These are variances and cross-trait covariances, not standard errors. They describe uncertainty in observations, separately from evolutionary diffusion $R$.

Each block can be a labeled DataFrame, with both axes aligned to trait names, or a numeric matrix in the observed column order. Blocks must be finite, symmetric and positive semidefinite. Errors may be correlated within a species, as below, but the current model assumes errors are independent between species. The method treats these matrices as known; it does not estimate them from one measurement per species.


```python
error_rng = np.random.default_rng(821)
error_cov = {}
measured = observed.copy()
for index in observed.index:
    sd = np.array([0.15 + 0.5 * index / (tree.ntips - 1), 0.08])
    block = np.array([[sd[0]**2, 0.2 * sd[0] * sd[1]],
                      [0.2 * sd[0] * sd[1], sd[1]**2]])
    error_cov[index] = pd.DataFrame(block, index=trait_names, columns=trait_names)
    measured.loc[index] += error_rng.multivariate_normal(np.zeros(2), block)

measured_tree = tree.copy()
for name in trait_names:
    measured_tree.set_node_data(name, measured[name], inplace=True)
canvas, axes, mark = measured_tree.draw(
    width=820, height=460, layout="d", scale_bar=True,
    tip_labels_style={"font-size": 9}, label="Noisy observations supplied to the next fit",
)
measured_tree.annotate.add_tip_tiles(axes, offset=42, depth=20, color=("trait1", "BlueRed"))
measured_tree.annotate.add_tip_tiles(axes, offset=68, depth=20, color=("trait2", "BlueRed"))
axes.text(0, 0, "Trait 1", style={"baseline-shift": -52, **label_style})
axes.text(0, 0, "Trait 2", style={"baseline-shift": -78, **label_style});
```


<div class="toyplot" id="te2f7ed71faad4ed981a012fd35d4f6f5" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="460.0px" viewBox="0 0 820.0 460.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8c0ef75fc4434651b86b87cb734a48e2"><g class="toyplot-coordinates-Cartesian" id="t397ecc2b753049098fbc897f1ce557af"><clipPath id="t0b6652d272824aad806d0bc3043e618e"><rect x="78.60718953728565" y="50.0" width="720.0" height="360.0"></rect></clipPath><g clip-path="url(#t0b6652d272824aad806d0bc3043e618e)"></g><g class="toyplot-coordinates-Axis" id="t8bcb91f0bead492ba88df5dbefc3c5d2" transform="translate(78.60718953728565,410.0)rotate(-90.0)"><line x1="87.75231440889637" y1="0" x2="359.00281460898987" y2="0" style=""></line><g><line x1="87.75231440889637" y1="0" x2="87.75231440889637" y2="5.0" style=""></line><line x1="178.1691478089275" y1="0" x2="178.1691478089275" y2="5.0" style=""></line><line x1="268.58598120895863" y1="0" x2="268.58598120895863" y2="5.0" style=""></line><line x1="359.0028146089898" y1="0" x2="359.0028146089898" y2="5.0" style=""></line></g><g><g transform="translate(87.75231440889637,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(178.1691478089275,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(268.58598120895863,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(359.0028146089898,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2ae17ebdde2840669d4dbfdac404ecdd"><clipPath id="t50c9dd46e98d47b69870ecdc9429110a"><rect x="35.0" y="35.0" width="750.0" height="390.0"></rect></clipPath><g clip-path="url(#t50c9dd46e98d47b69870ecdc9429110a)"><g class="toytree-Annotation-TipTiles" id="td7db750d8cc84837a5ab55e577c31429" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 364.24769 L 107.50077 364.24769 L 107.50077 384.24769 L 90.51361 384.24769 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 364.24769 L 124.48793 364.24769 L 124.48793 384.24769 L 107.50077 384.24769 Z" style="fill:rgb(53.2%,74.7%,85.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 364.24769 L 141.47509 364.24769 L 141.47509 384.24769 L 124.48793 384.24769 Z" style="fill:rgb(30.8%,60.5%,78.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 364.24769 L 158.46225 364.24769 L 158.46225 384.24769 L 141.47509 384.24769 Z" style="fill:rgb(11.6%,37.3%,63.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 364.24769 L 175.44941 364.24769 L 175.44941 384.24769 L 158.46225 384.24769 Z" style="fill:rgb(98.0%,78.4%,68.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 364.24769 L 192.43657 364.24769 L 192.43657 384.24769 L 175.44941 384.24769 Z" style="fill:rgb(95.9%,65.8%,52.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 364.24769 L 209.42373 364.24769 L 209.42373 384.24769 L 192.43657 384.24769 Z" style="fill:rgb(72.3%,84.9%,91.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 364.24769 L 226.41089 364.24769 L 226.41089 384.24769 L 209.42373 384.24769 Z" style="fill:rgb(98.6%,88.8%,83.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 364.24769 L 243.39805 364.24769 L 243.39805 384.24769 L 226.41089 384.24769 Z" style="fill:rgb(19.1%,48.1%,71.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 364.24769 L 260.38521 364.24769 L 260.38521 384.24769 L 243.39805 384.24769 Z" style="fill:rgb(25.1%,56.2%,75.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 364.24769 L 277.37237 364.24769 L 277.37237 384.24769 L 260.38521 384.24769 Z" style="fill:rgb(9.5%,33.3%,58.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 364.24769 L 294.35953 364.24769 L 294.35953 384.24769 L 277.37237 384.24769 Z" style="fill:rgb(4.5%,23.7%,44.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 364.24769 L 311.34669 364.24769 L 311.34669 384.24769 L 294.35953 384.24769 Z" style="fill:rgb(38.5%,65.4%,80.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 364.24769 L 328.33385 364.24769 L 328.33385 384.24769 L 311.34669 384.24769 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 364.24769 L 345.32101 364.24769 L 345.32101 384.24769 L 328.33385 384.24769 Z" style="fill:rgb(24.9%,55.9%,75.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 364.24769 L 362.30817 364.24769 L 362.30817 384.24769 L 345.32101 384.24769 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 364.24769 L 379.29533 364.24769 L 379.29533 384.24769 L 362.30817 384.24769 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 364.24769 L 396.28249 364.24769 L 396.28249 384.24769 L 379.29533 384.24769 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 364.24769 L 413.26965 364.24769 L 413.26965 384.24769 L 396.28249 384.24769 Z" style="fill:rgb(24.2%,54.9%,75.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 364.24769 L 430.2568 364.24769 L 430.2568 384.24769 L 413.26965 384.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 364.24769 L 447.24396 364.24769 L 447.24396 384.24769 L 430.2568 384.24769 Z" style="fill:rgb(24.2%,54.9%,75.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 364.24769 L 464.23112 364.24769 L 464.23112 384.24769 L 447.24396 384.24769 Z" style="fill:rgb(84.2%,90.9%,94.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 364.24769 L 481.21828 364.24769 L 481.21828 384.24769 L 464.23112 384.24769 Z" style="fill:rgb(16.6%,44.8%,69.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 364.24769 L 498.20544 364.24769 L 498.20544 384.24769 L 481.21828 384.24769 Z" style="fill:rgb(63.6%,80.5%,88.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 364.24769 L 515.1926 364.24769 L 515.1926 384.24769 L 498.20544 384.24769 Z" style="fill:rgb(97.8%,77.5%,67.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 364.24769 L 532.17976 364.24769 L 532.17976 384.24769 L 515.1926 384.24769 Z" style="fill:rgb(8.3%,31.1%,55.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 364.24769 L 549.16692 364.24769 L 549.16692 384.24769 L 532.17976 384.24769 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 364.24769 L 566.15408 364.24769 L 566.15408 384.24769 L 549.16692 384.24769 Z" style="fill:rgb(99.1%,84.9%,76.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 364.24769 L 583.14124 364.24769 L 583.14124 384.24769 L 566.15408 384.24769 Z" style="fill:rgb(3.6%,21.9%,42.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 364.24769 L 600.1284 364.24769 L 600.1284 384.24769 L 583.14124 384.24769 Z" style="fill:rgb(22.2%,52.3%,73.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 364.24769 L 617.11556 364.24769 L 617.11556 384.24769 L 600.1284 384.24769 Z" style="fill:rgb(18.9%,47.9%,71.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 364.24769 L 634.10272 364.24769 L 634.10272 384.24769 L 617.11556 384.24769 Z" style="fill:rgb(97.1%,95.9%,95.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 364.24769 L 651.08988 364.24769 L 651.08988 384.24769 L 634.10272 384.24769 Z" style="fill:rgb(97.6%,93.5%,91.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 364.24769 L 668.07704 364.24769 L 668.07704 384.24769 L 651.08988 384.24769 Z" style="fill:rgb(81.0%,31.8%,27.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 364.24769 L 685.0642 364.24769 L 685.0642 384.24769 L 668.07704 384.24769 Z" style="fill:rgb(86.1%,42.7%,34.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 364.24769 L 702.05136 364.24769 L 702.05136 384.24769 L 685.0642 384.24769 Z" style="fill:rgb(93.0%,58.5%,46.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 364.24769 L 719.03852 364.24769 L 719.03852 384.24769 L 702.05136 384.24769 Z" style="fill:rgb(86.3%,43.1%,34.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 364.24769 L 736.02568 364.24769 L 736.02568 384.24769 L 719.03852 384.24769 Z" style="fill:rgb(27.0%,58.1%,76.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 364.24769 L 753.01284 364.24769 L 753.01284 384.24769 L 736.02568 384.24769 Z" style="fill:rgb(95.6%,96.3%,96.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 364.24769 L 770 364.24769 L 770 384.24769 L 753.01284 384.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t2679eac7d2fc47e4b8223c59b179266b" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 390.24769 L 107.50077 390.24769 L 107.50077 410.24769 L 90.51361 410.24769 Z" style="fill:rgb(92.6%,57.6%,45.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 390.24769 L 124.48793 390.24769 L 124.48793 410.24769 L 107.50077 410.24769 Z" style="fill:rgb(59.1%,78.2%,87.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 390.24769 L 141.47509 390.24769 L 141.47509 410.24769 L 124.48793 410.24769 Z" style="fill:rgb(85.7%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 390.24769 L 158.46225 390.24769 L 158.46225 410.24769 L 141.47509 410.24769 Z" style="fill:rgb(98.0%,91.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 390.24769 L 175.44941 390.24769 L 175.44941 410.24769 L 158.46225 410.24769 Z" style="fill:rgb(97.1%,73.0%,61.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 390.24769 L 192.43657 390.24769 L 192.43657 410.24769 L 175.44941 410.24769 Z" style="fill:rgb(94.5%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 390.24769 L 209.42373 390.24769 L 209.42373 410.24769 L 192.43657 410.24769 Z" style="fill:rgb(40.5%,66.7%,81.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 390.24769 L 226.41089 390.24769 L 226.41089 410.24769 L 209.42373 410.24769 Z" style="fill:rgb(30.5%,60.3%,77.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 390.24769 L 243.39805 390.24769 L 243.39805 410.24769 L 226.41089 410.24769 Z" style="fill:rgb(6.3%,27.2%,49.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 390.24769 L 260.38521 390.24769 L 260.38521 410.24769 L 243.39805 410.24769 Z" style="fill:rgb(40.2%,66.5%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 390.24769 L 277.37237 390.24769 L 277.37237 410.24769 L 260.38521 410.24769 Z" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 390.24769 L 294.35953 390.24769 L 294.35953 410.24769 L 277.37237 410.24769 Z" style="fill:rgb(66.0%,81.7%,89.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 390.24769 L 311.34669 390.24769 L 311.34669 410.24769 L 294.35953 410.24769 Z" style="fill:rgb(66.5%,82.0%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 390.24769 L 328.33385 390.24769 L 328.33385 410.24769 L 311.34669 410.24769 Z" style="fill:rgb(76.2%,86.9%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 390.24769 L 345.32101 390.24769 L 345.32101 410.24769 L 328.33385 410.24769 Z" style="fill:rgb(24.4%,55.2%,75.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 390.24769 L 362.30817 390.24769 L 362.30817 410.24769 L 345.32101 410.24769 Z" style="fill:rgb(77.0%,87.3%,92.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 390.24769 L 379.29533 390.24769 L 379.29533 410.24769 L 362.30817 410.24769 Z" style="fill:rgb(87.3%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 390.24769 L 396.28249 390.24769 L 396.28249 410.24769 L 379.29533 410.24769 Z" style="fill:rgb(83.0%,90.3%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 390.24769 L 413.26965 390.24769 L 413.26965 410.24769 L 396.28249 410.24769 Z" style="fill:rgb(72.9%,85.2%,91.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 390.24769 L 430.2568 390.24769 L 430.2568 410.24769 L 413.26965 410.24769 Z" style="fill:rgb(96.6%,70.3%,58.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 390.24769 L 447.24396 390.24769 L 447.24396 410.24769 L 430.2568 410.24769 Z" style="fill:rgb(59.6%,78.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 390.24769 L 464.23112 390.24769 L 464.23112 410.24769 L 447.24396 410.24769 Z" style="fill:rgb(30.6%,60.4%,78.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 390.24769 L 481.21828 390.24769 L 481.21828 410.24769 L 464.23112 410.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 390.24769 L 498.20544 390.24769 L 498.20544 410.24769 L 481.21828 410.24769 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 390.24769 L 515.1926 390.24769 L 515.1926 410.24769 L 498.20544 410.24769 Z" style="fill:rgb(94.8%,95.9%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 390.24769 L 532.17976 390.24769 L 532.17976 410.24769 L 515.1926 410.24769 Z" style="fill:rgb(25.8%,57.0%,76.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 390.24769 L 549.16692 390.24769 L 549.16692 410.24769 L 532.17976 410.24769 Z" style="fill:rgb(24.9%,55.8%,75.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 390.24769 L 566.15408 390.24769 L 566.15408 410.24769 L 549.16692 410.24769 Z" style="fill:rgb(82.7%,35.2%,29.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 390.24769 L 583.14124 390.24769 L 583.14124 410.24769 L 566.15408 410.24769 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 390.24769 L 600.1284 390.24769 L 600.1284 410.24769 L 583.14124 410.24769 Z" style="fill:rgb(97.4%,74.7%,63.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 390.24769 L 617.11556 390.24769 L 617.11556 410.24769 L 600.1284 410.24769 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 390.24769 L 634.10272 390.24769 L 634.10272 410.24769 L 617.11556 410.24769 Z" style="fill:rgb(97.9%,78.0%,67.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 390.24769 L 651.08988 390.24769 L 651.08988 410.24769 L 634.10272 410.24769 Z" style="fill:rgb(97.7%,92.8%,89.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 390.24769 L 668.07704 390.24769 L 668.07704 410.24769 L 651.08988 410.24769 Z" style="fill:rgb(83.7%,37.2%,30.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 390.24769 L 685.0642 390.24769 L 685.0642 410.24769 L 668.07704 410.24769 Z" style="fill:rgb(77.5%,24.7%,24.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 390.24769 L 702.05136 390.24769 L 702.05136 410.24769 L 685.0642 410.24769 Z" style="fill:rgb(42.5%,0.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 390.24769 L 719.03852 390.24769 L 719.03852 410.24769 L 702.05136 410.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 390.24769 L 736.02568 390.24769 L 736.02568 410.24769 L 719.03852 410.24769 Z" style="fill:rgb(55.6%,76.2%,86.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 390.24769 L 753.01284 390.24769 L 753.01284 410.24769 L 736.02568 410.24769 Z" style="fill:rgb(98.0%,91.8%,88.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 390.24769 L 770 390.24769 L 770 410.24769 L 753.01284 410.24769 Z" style="fill:rgb(97.9%,91.8%,88.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t1ff5d6f0a4364dca9e52f35d790c08cd"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 131.9 148.6 L 99.0 148.6 L 99.0 322.2" id="46,0" style=""></path><path d="M 124.5 314.9 L 116.0 314.9 L 116.0 322.2" id="40,1" style=""></path><path d="M 124.5 314.9 L 133.0 314.9 L 133.0 322.2" id="40,2" style=""></path><path d="M 137.2 298.7 L 150.0 298.7 L 150.0 322.2" id="41,3" style=""></path><path d="M 175.4 301.3 L 167.0 301.3 L 167.0 322.2" id="42,4" style=""></path><path d="M 175.4 301.3 L 183.9 301.3 L 183.9 322.2" id="42,5" style=""></path><path d="M 209.4 296.5 L 200.9 296.5 L 200.9 322.2" id="43,6" style=""></path><path d="M 209.4 296.5 L 217.9 296.5 L 217.9 322.2" id="43,7" style=""></path><path d="M 270.7 190.2 L 234.9 190.2 L 234.9 322.2" id="56,8" style=""></path><path d="M 264.6 291.9 L 251.9 291.9 L 251.9 322.2" id="48,9" style=""></path><path d="M 277.4 310.7 L 268.9 310.7 L 268.9 322.2" id="47,10" style=""></path><path d="M 277.4 310.7 L 285.9 310.7 L 285.9 322.2" id="47,11" style=""></path><path d="M 311.3 315.9 L 302.9 315.9 L 302.9 322.2" id="49,12" style=""></path><path d="M 311.3 315.9 L 319.8 315.9 L 319.8 322.2" id="49,13" style=""></path><path d="M 324.1 298.1 L 336.8 298.1 L 336.8 322.2" id="50,14" style=""></path><path d="M 372.9 297.8 L 353.8 297.8 L 353.8 322.2" id="53,15" style=""></path><path d="M 379.3 313.2 L 370.8 313.2 L 370.8 322.2" id="51,16" style=""></path><path d="M 379.3 313.2 L 387.8 313.2 L 387.8 322.2" id="51,17" style=""></path><path d="M 392.0 307.6 L 404.8 307.6 L 404.8 322.2" id="52,18" style=""></path><path d="M 450.4 227.2 L 421.8 227.2 L 421.8 322.2" id="61,19" style=""></path><path d="M 447.2 283.5 L 438.8 283.5 L 438.8 322.2" id="57,20" style=""></path><path d="M 447.2 283.5 L 455.7 283.5 L 455.7 322.2" id="57,21" style=""></path><path d="M 460.0 272.5 L 472.7 272.5 L 472.7 322.2" id="58,22" style=""></path><path d="M 498.2 287.0 L 489.7 287.0 L 489.7 322.2" id="59,23" style=""></path><path d="M 498.2 287.0 L 506.7 287.0 L 506.7 322.2" id="59,24" style=""></path><path d="M 532.2 285.8 L 523.7 285.8 L 523.7 322.2" id="64,25" style=""></path><path d="M 532.2 285.8 L 540.7 285.8 L 540.7 322.2" id="64,26" style=""></path><path d="M 544.9 258.3 L 557.7 258.3 L 557.7 322.2" id="65,27" style=""></path><path d="M 559.8 256.1 L 574.6 256.1 L 574.6 322.2" id="66,28" style=""></path><path d="M 606.5 275.4 L 591.6 275.4 L 591.6 322.2" id="69,29" style=""></path><path d="M 621.4 285.5 L 608.6 285.5 L 608.6 322.2" id="68,30" style=""></path><path d="M 634.1 313.0 L 625.6 313.0 L 625.6 322.2" id="67,31" style=""></path><path d="M 634.1 313.0 L 642.6 313.0 L 642.6 322.2" id="67,32" style=""></path><path d="M 668.1 305.7 L 659.6 305.7 L 659.6 322.2" id="71,33" style=""></path><path d="M 668.1 305.7 L 676.6 305.7 L 676.6 322.2" id="71,34" style=""></path><path d="M 702.1 314.9 L 693.6 314.9 L 693.6 322.2" id="72,35" style=""></path><path d="M 702.1 314.9 L 710.5 314.9 L 710.5 322.2" id="72,36" style=""></path><path d="M 740.3 210.0 L 727.5 210.0 L 727.5 322.2" id="76,37" style=""></path><path d="M 753.0 294.1 L 744.5 294.1 L 744.5 322.2" id="75,38" style=""></path><path d="M 753.0 294.1 L 761.5 294.1 L 761.5 322.2" id="75,39" style=""></path><path d="M 137.2 298.7 L 124.5 298.7 L 124.5 314.9" id="41,40" style=""></path><path d="M 164.8 150.7 L 137.2 150.7 L 137.2 298.7" id="45,41" style=""></path><path d="M 192.4 281.2 L 175.4 281.2 L 175.4 301.3" id="44,42" style=""></path><path d="M 192.4 281.2 L 209.4 281.2 L 209.4 296.5" id="44,43" style=""></path><path d="M 164.8 150.7 L 192.4 150.7 L 192.4 281.2" id="45,44" style=""></path><path d="M 131.9 148.6 L 164.8 148.6 L 164.8 150.7" id="46,45" style=""></path><path d="M 246.3 148.0 L 131.9 148.0 L 131.9 148.6" id="63,46" style=""></path><path d="M 264.6 291.9 L 277.4 291.9 L 277.4 310.7" id="48,47" style=""></path><path d="M 306.6 242.6 L 264.6 242.6 L 264.6 291.9" id="55,48" style=""></path><path d="M 324.1 298.1 L 311.3 298.1 L 311.3 315.9" id="50,49" style=""></path><path d="M 348.5 258.4 L 324.1 258.4 L 324.1 298.1" id="54,50" style=""></path><path d="M 392.0 307.6 L 379.3 307.6 L 379.3 313.2" id="52,51" style=""></path><path d="M 372.9 297.8 L 392.0 297.8 L 392.0 307.6" id="53,52" style=""></path><path d="M 348.5 258.4 L 372.9 258.4 L 372.9 297.8" id="54,53" style=""></path><path d="M 306.6 242.6 L 348.5 242.6 L 348.5 258.4" id="55,54" style=""></path><path d="M 270.7 190.2 L 306.6 190.2 L 306.6 242.6" id="56,55" style=""></path><path d="M 360.6 185.1 L 270.7 185.1 L 270.7 190.2" id="62,56" style=""></path><path d="M 460.0 272.5 L 447.2 272.5 L 447.2 283.5" id="58,57" style=""></path><path d="M 479.1 259.5 L 460.0 259.5 L 460.0 272.5" id="60,58" style=""></path><path d="M 479.1 259.5 L 498.2 259.5 L 498.2 287.0" id="60,59" style=""></path><path d="M 450.4 227.2 L 479.1 227.2 L 479.1 259.5" id="61,60" style=""></path><path d="M 360.6 185.1 L 450.4 185.1 L 450.4 227.2" id="62,61" style=""></path><path d="M 246.3 148.0 L 360.6 148.0 L 360.6 185.1" id="63,62" style=""></path><path d="M 466.7 51.0 L 246.3 51.0 L 246.3 148.0" id="78,63" style=""></path><path d="M 544.9 258.3 L 532.2 258.3 L 532.2 285.8" id="65,64" style=""></path><path d="M 559.8 256.1 L 544.9 256.1 L 544.9 258.3" id="66,65" style=""></path><path d="M 583.1 254.1 L 559.8 254.1 L 559.8 256.1" id="70,66" style=""></path><path d="M 621.4 285.5 L 634.1 285.5 L 634.1 313.0" id="68,67" style=""></path><path d="M 606.5 275.4 L 621.4 275.4 L 621.4 285.5" id="69,68" style=""></path><path d="M 583.1 254.1 L 606.5 254.1 L 606.5 275.4" id="70,69" style=""></path><path d="M 634.1 169.9 L 583.1 169.9 L 583.1 254.1" id="74,70" style=""></path><path d="M 685.1 263.7 L 668.1 263.7 L 668.1 305.7" id="73,71" style=""></path><path d="M 685.1 263.7 L 702.1 263.7 L 702.1 314.9" id="73,72" style=""></path><path d="M 634.1 169.9 L 685.1 169.9 L 685.1 263.7" id="74,73" style=""></path><path d="M 687.2 119.8 L 634.1 119.8 L 634.1 169.9" id="77,74" style=""></path><path d="M 740.3 210.0 L 753.0 210.0 L 753.0 294.1" id="76,75" style=""></path><path d="M 687.2 119.8 L 740.3 119.8 L 740.3 210.0" id="77,76" style=""></path><path d="M 466.7 51.0 L 687.2 51.0 L 687.2 119.8" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0072,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(115.994,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(132.982,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(149.969,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(166.956,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(183.943,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(200.93,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(217.917,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(234.904,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(251.892,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(268.879,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(285.866,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(302.853,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(319.84,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(336.827,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(353.815,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(370.802,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(387.789,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(404.776,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(421.763,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(438.75,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(455.738,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(472.725,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(489.712,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(506.699,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(523.686,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(540.673,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(557.661,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.648,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(591.635,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(608.622,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(625.609,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(642.596,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(659.583,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(676.571,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(693.558,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(710.545,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(727.532,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(744.519,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(761.506,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g></g></g><g class="toyplot-mark-Text" id="t313983a92ce746e68afe6155851f254d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,322.2476855911036)"><text x="-49.008" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="t551ae5c2230545c6abb91787856921ab"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,322.2476855911036)"><text x="-49.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-141.197" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Noisy observations supplied to the next fit</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8c0ef75fc4434651b86b87cb734a48e2";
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
        })(modules["toyplot.coordinates.Axis"],"t8bcb91f0bead492ba88df5dbefc3c5d2",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0110287581804416, "min": -0.970530719878829}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 360.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
error_fit = tree.pcm.fit_multivariate_continuous_ml(
    measured, error_cov=error_cov, nstarts=5, seed=822,
)
error_fit.R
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
      <th>trait</th>
      <th>trait1</th>
      <th>trait2</th>
    </tr>
    <tr>
      <th>trait</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>0.722518</td>
      <td>0.279724</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>0.279724</td>
      <td>0.748379</td>
    </tr>
  </tbody>
</table>
</div>



Known error separates evolutionary diffusion from observation variance. Its likelihood is nonseparable, so numerical optimization replaces the analytic no-error BM solution. Inspect convergence and the retained starts. Zero or lower-rank evolutionary diffusion can be a valid boundary when known error keeps the observed covariance nonsingular; correlations involving zero evolutionary variance are undefined. The [ancestral tutorial](pcm-asr-multivariate-continuous.md) shows how known error changes latent tip estimates and joint uncertainty.


```python
error_fit.optimizer_starts.loc[:, [
    "start", "log_likelihood", "converged", "nit", "nfev",
]]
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
      <th>start</th>
      <th>log_likelihood</th>
      <th>converged</th>
      <th>nit</th>
      <th>nfev</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>-97.692267</td>
      <td>True</td>
      <td>5</td>
      <td>358</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>-97.692267</td>
      <td>True</td>
      <td>5</td>
      <td>347</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>-97.692267</td>
      <td>True</td>
      <td>6</td>
      <td>353</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>-97.692267</td>
      <td>True</td>
      <td>5</td>
      <td>295</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>-97.692267</td>
      <td>True</td>
      <td>5</td>
      <td>310</td>
    </tr>
    <tr>
      <th>5</th>
      <td>cholesky[0]=0</td>
      <td>-227.560831</td>
      <td>True</td>
      <td>2</td>
      <td>137</td>
    </tr>
    <tr>
      <th>6</th>
      <td>cholesky[1]=0</td>
      <td>-190.828222</td>
      <td>True</td>
      <td>5</td>
      <td>239</td>
    </tr>
    <tr>
      <th>7</th>
      <td>zero diffusion</td>
      <td>-3507.481047</td>
      <td>True</td>
      <td>0</td>
      <td>1</td>
    </tr>
  </tbody>
</table>
</div>



## OU: distinguish diffusion from attraction

Under multivariate OU,

$$dX=-A(X-\theta)dt+L\,dW,\qquad R=LL^T.$$

The diffusion matrix still describes stochastic increments. The selection matrix $A$ describes attraction toward the optimum. With `selection="scalar"`, $A=\alpha I$: traits share one attraction rate. With `selection="diagonal"`, each trait has its own nonnegative attraction rate, while $R$ remains a full covariance matrix. These are restricted versions of multivariate OU models; see [Bartoszek et al. (2012)](#references).

The simulator also accepts more general selection matrices and regime-dependent parameters, and supports multivariate EB. Those broader simulation capabilities do not imply that this fitter estimates them. Use the simpler scalar model when a common attraction rate is scientifically reasonable or when the data cannot support separate rates.

We simulate a smaller example with two different attraction rates. Terminal lengths are varied deliberately, giving a non-ultrametric tree. The same fixed-root-at-optimum convention will be used in simulation and fitting.


```python
ou_tree = toytree.rtree.unittree(28, treeheight=3.0, seed=831)
for node in ou_tree[:ou_tree.ntips]:
    node._dist *= 1.0 + 0.25 * (node.idx % 3)
ou_tree._update()
A = np.diag([0.4, 1.3])
ou_truth = ou_tree.pcm.simulate_multivariate_continuous_trait(
    model="ou", params=(R, A), root_states=[0.3, -0.6],
    optimum_states=[0.3, -0.6], names=trait_names, seed=832,
)
ou_observed = ou_truth.iloc[:ou_tree.ntips].copy()
for name in trait_names:
    ou_tree.set_node_data(name, ou_observed[name], inplace=True)
canvas, axes, mark = ou_tree.draw(
    width=820, height=460, layout="d", scale_bar=True, tip_labels_align=True,
    tip_labels_style={"font-size": 10}, label="OU observations: unequal attraction and branch durations",
)
ou_tree.annotate.add_tip_tiles(axes, offset=42, depth=20, color=("trait1", "BlueRed"))
ou_tree.annotate.add_tip_tiles(axes, offset=68, depth=20, color=("trait2", "BlueRed"))
axes.text(0, 0, "Trait 1", style={"baseline-shift": -52, **label_style})
axes.text(0, 0, "Trait 2", style={"baseline-shift": -78, **label_style});
```


<div class="toyplot" id="t8ee4e0508cab46f691c0f8f64ecb5cba" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="460.0px" viewBox="0 0 820.0 460.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tca3c1b460ac5440a8334b46777f1ec37"><g class="toyplot-coordinates-Cartesian" id="te588287a8b604aa6ab79de42b327bd4e"><clipPath id="te7ed01f88b1247ec99b22fe40b829c5d"><rect x="78.00726367899293" y="50.0" width="720.0" height="360.0"></rect></clipPath><g clip-path="url(#te7ed01f88b1247ec99b22fe40b829c5d)"></g><g class="toyplot-coordinates-Axis" id="t73e70748bef34f4d865db646cb8eca2e" transform="translate(78.00726367899293,410.0)rotate(-90.0)"><line x1="87.75231440889635" y1="0" x2="359.0028146089897" y2="0" style=""></line><g><line x1="87.75231440889635" y1="0" x2="87.75231440889635" y2="5.0" style=""></line><line x1="153.5100114271008" y1="0" x2="153.5100114271008" y2="5.0" style=""></line><line x1="219.26770844530526" y1="0" x2="219.26770844530526" y2="5.0" style=""></line><line x1="285.02540546350974" y1="0" x2="285.02540546350974" y2="5.0" style=""></line><line x1="350.78310248171414" y1="0" x2="350.78310248171414" y2="5.0" style=""></line></g><g><g transform="translate(87.75231440889635,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(153.5100114271008,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(219.26770844530526,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(285.02540546350974,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(350.78310248171414,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0e35bef6fb4e4e388ed075ffc9925891"><clipPath id="t88a1b3055d4b4cd4a2f9d49ab365ec9b"><rect x="35.0" y="35.0" width="750.0" height="390.0"></rect></clipPath><g clip-path="url(#t88a1b3055d4b4cd4a2f9d49ab365ec9b)"><g class="toytree-Annotation-TipTiles" id="t79ee87131b6b4569aa6a412355a8401f" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 86.807396 364.24769 L 111.20713 364.24769 L 111.20713 384.24769 L 86.807396 384.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 111.20713 364.24769 L 135.60687 364.24769 L 135.60687 384.24769 L 111.20713 384.24769 Z" style="fill:rgb(77.9%,25.7%,24.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 135.60687 364.24769 L 160.0066 364.24769 L 160.0066 384.24769 L 135.60687 384.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.0066 364.24769 L 184.40634 364.24769 L 184.40634 384.24769 L 160.0066 384.24769 Z" style="fill:rgb(81.5%,32.7%,27.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 184.40634 364.24769 L 208.80608 364.24769 L 208.80608 384.24769 L 184.40634 384.24769 Z" style="fill:rgb(98.1%,91.1%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 208.80608 364.24769 L 233.20581 364.24769 L 233.20581 384.24769 L 208.80608 384.24769 Z" style="fill:rgb(98.2%,90.5%,86.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 233.20581 364.24769 L 257.60555 364.24769 L 257.60555 384.24769 L 233.20581 384.24769 Z" style="fill:rgb(89.2%,49.7%,39.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 257.60555 364.24769 L 282.00528 364.24769 L 282.00528 384.24769 L 257.60555 384.24769 Z" style="fill:rgb(98.2%,79.5%,69.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.00528 364.24769 L 306.40502 364.24769 L 306.40502 384.24769 L 282.00528 384.24769 Z" style="fill:rgb(98.9%,87.3%,80.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 306.40502 364.24769 L 330.80475 364.24769 L 330.80475 384.24769 L 306.40502 384.24769 Z" style="fill:rgb(75.0%,86.3%,92.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 330.80475 364.24769 L 355.20449 364.24769 L 355.20449 384.24769 L 330.80475 384.24769 Z" style="fill:rgb(38.7%,65.5%,80.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 355.20449 364.24769 L 379.60423 364.24769 L 379.60423 384.24769 L 355.20449 384.24769 Z" style="fill:rgb(76.7%,87.1%,92.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 379.60423 364.24769 L 404.00396 364.24769 L 404.00396 384.24769 L 379.60423 384.24769 Z" style="fill:rgb(99.0%,87.0%,79.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.00396 364.24769 L 428.4037 364.24769 L 428.4037 384.24769 L 404.00396 384.24769 Z" style="fill:rgb(62.2%,7.0%,15.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 428.4037 364.24769 L 452.80343 364.24769 L 452.80343 384.24769 L 428.4037 384.24769 Z" style="fill:rgb(99.1%,86.4%,78.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 452.80343 364.24769 L 477.20317 364.24769 L 477.20317 384.24769 L 452.80343 384.24769 Z" style="fill:rgb(37.9%,65.0%,80.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.20317 364.24769 L 501.60291 364.24769 L 501.60291 384.24769 L 477.20317 384.24769 Z" style="fill:rgb(32.6%,61.6%,78.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 501.60291 364.24769 L 526.00264 364.24769 L 526.00264 384.24769 L 501.60291 384.24769 Z" style="fill:rgb(39.7%,66.2%,81.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.00264 364.24769 L 550.40238 364.24769 L 550.40238 384.24769 L 526.00264 384.24769 Z" style="fill:rgb(23.6%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.40238 364.24769 L 574.80211 364.24769 L 574.80211 384.24769 L 550.40238 384.24769 Z" style="fill:rgb(36.0%,63.8%,79.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 574.80211 364.24769 L 599.20185 364.24769 L 599.20185 384.24769 L 574.80211 384.24769 Z" style="fill:rgb(72.2%,84.8%,91.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.20185 364.24769 L 623.60158 364.24769 L 623.60158 384.24769 L 599.20185 384.24769 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.60158 364.24769 L 648.00132 364.24769 L 648.00132 384.24769 L 623.60158 384.24769 Z" style="fill:rgb(25.2%,56.2%,75.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.00132 364.24769 L 672.40106 364.24769 L 672.40106 384.24769 L 648.00132 384.24769 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.40106 364.24769 L 696.80079 364.24769 L 696.80079 384.24769 L 672.40106 384.24769 Z" style="fill:rgb(77.4%,87.5%,92.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.80079 364.24769 L 721.20053 364.24769 L 721.20053 384.24769 L 696.80079 384.24769 Z" style="fill:rgb(33.2%,62.0%,78.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.20053 364.24769 L 745.60026 364.24769 L 745.60026 384.24769 L 721.20053 384.24769 Z" style="fill:rgb(98.0%,91.8%,88.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.60026 364.24769 L 770 364.24769 L 770 384.24769 L 745.60026 384.24769 Z" style="fill:rgb(78.3%,87.9%,93.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="tea39d9c441ae496aad912086c62f71a4" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 86.807396 390.24769 L 111.20713 390.24769 L 111.20713 410.24769 L 86.807396 410.24769 Z" style="fill:rgb(84.3%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 111.20713 390.24769 L 135.60687 390.24769 L 135.60687 410.24769 L 111.20713 410.24769 Z" style="fill:rgb(74.6%,19.0%,21.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 135.60687 390.24769 L 160.0066 390.24769 L 160.0066 410.24769 L 135.60687 410.24769 Z" style="fill:rgb(94.6%,62.1%,49.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.0066 390.24769 L 184.40634 390.24769 L 184.40634 410.24769 L 160.0066 410.24769 Z" style="fill:rgb(79.8%,88.7%,93.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 184.40634 390.24769 L 208.80608 390.24769 L 208.80608 410.24769 L 184.40634 410.24769 Z" style="fill:rgb(66.3%,81.8%,89.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 208.80608 390.24769 L 233.20581 390.24769 L 233.20581 410.24769 L 208.80608 410.24769 Z" style="fill:rgb(79.6%,28.9%,26.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 233.20581 390.24769 L 257.60555 390.24769 L 257.60555 410.24769 L 233.20581 410.24769 Z" style="fill:rgb(98.8%,87.8%,81.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 257.60555 390.24769 L 282.00528 390.24769 L 282.00528 410.24769 L 257.60555 410.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.00528 390.24769 L 306.40502 390.24769 L 306.40502 410.24769 L 282.00528 410.24769 Z" style="fill:rgb(52.4%,3.8%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 306.40502 390.24769 L 330.80475 390.24769 L 330.80475 410.24769 L 306.40502 410.24769 Z" style="fill:rgb(98.0%,78.8%,69.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 330.80475 390.24769 L 355.20449 390.24769 L 355.20449 410.24769 L 330.80475 410.24769 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 355.20449 390.24769 L 379.60423 390.24769 L 379.60423 410.24769 L 355.20449 410.24769 Z" style="fill:rgb(92.2%,56.8%,44.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 379.60423 390.24769 L 404.00396 390.24769 L 404.00396 410.24769 L 379.60423 410.24769 Z" style="fill:rgb(86.9%,44.4%,35.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.00396 390.24769 L 428.4037 390.24769 L 428.4037 410.24769 L 404.00396 410.24769 Z" style="fill:rgb(95.9%,65.8%,52.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 428.4037 390.24769 L 452.80343 390.24769 L 452.80343 410.24769 L 428.4037 410.24769 Z" style="fill:rgb(24.7%,55.6%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 452.80343 390.24769 L 477.20317 390.24769 L 477.20317 410.24769 L 452.80343 410.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.20317 390.24769 L 501.60291 390.24769 L 501.60291 410.24769 L 477.20317 410.24769 Z" style="fill:rgb(89.0%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 501.60291 390.24769 L 526.00264 390.24769 L 526.00264 410.24769 L 501.60291 410.24769 Z" style="fill:rgb(97.6%,93.6%,91.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.00264 390.24769 L 550.40238 390.24769 L 550.40238 410.24769 L 526.00264 410.24769 Z" style="fill:rgb(98.5%,89.5%,84.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.40238 390.24769 L 574.80211 390.24769 L 574.80211 410.24769 L 550.40238 410.24769 Z" style="fill:rgb(52.7%,74.4%,85.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 574.80211 390.24769 L 599.20185 390.24769 L 599.20185 410.24769 L 574.80211 410.24769 Z" style="fill:rgb(95.7%,64.9%,51.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.20185 390.24769 L 623.60158 390.24769 L 623.60158 410.24769 L 599.20185 410.24769 Z" style="fill:rgb(87.1%,92.2%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.60158 390.24769 L 648.00132 390.24769 L 648.00132 410.24769 L 623.60158 410.24769 Z" style="fill:rgb(94.9%,95.9%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.00132 390.24769 L 672.40106 390.24769 L 672.40106 410.24769 L 648.00132 410.24769 Z" style="fill:rgb(58.6%,5.8%,15.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.40106 390.24769 L 696.80079 390.24769 L 696.80079 410.24769 L 672.40106 410.24769 Z" style="fill:rgb(80.8%,31.4%,27.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.80079 390.24769 L 721.20053 390.24769 L 721.20053 410.24769 L 696.80079 410.24769 Z" style="fill:rgb(83.4%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.20053 390.24769 L 745.60026 390.24769 L 745.60026 410.24769 L 721.20053 410.24769 Z" style="fill:rgb(97.2%,74.0%,62.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.60026 390.24769 L 770 390.24769 L 770 410.24769 L 745.60026 410.24769 Z" style="fill:rgb(52.5%,3.9%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="taaea3bfd71bf42ba9ef1751bafb80cc2"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 172.6 100.3 L 99.0 100.3 L 99.0 248.3" id="36,0" style=""></path><path d="M 135.6 199.0 L 123.4 199.0 L 123.4 260.6" id="28,1" style=""></path><path d="M 135.6 199.0 L 147.8 199.0 L 147.8 272.9" id="28,2" style=""></path><path d="M 190.5 199.0 L 172.2 199.0 L 172.2 248.3" id="30,3" style=""></path><path d="M 208.8 223.6 L 196.6 223.6 L 196.6 254.4" id="29,4" style=""></path><path d="M 208.8 223.6 L 221.0 223.6 L 221.0 260.6" id="29,5" style=""></path><path d="M 204.2 149.6 L 245.4 149.6 L 245.4 248.3" id="32,6" style=""></path><path d="M 288.1 149.6 L 269.8 149.6 L 269.8 272.9" id="34,7" style=""></path><path d="M 306.4 174.3 L 294.2 174.3 L 294.2 285.3" id="33,8" style=""></path><path d="M 306.4 174.3 L 318.6 174.3 L 318.6 248.3" id="33,9" style=""></path><path d="M 361.3 199.0 L 343.0 199.0 L 343.0 260.6" id="38,10" style=""></path><path d="M 379.6 223.6 L 367.4 223.6 L 367.4 260.6" id="37,11" style=""></path><path d="M 379.6 223.6 L 391.8 223.6 L 391.8 248.3" id="37,12" style=""></path><path d="M 428.4 199.0 L 416.2 199.0 L 416.2 260.6" id="39,13" style=""></path><path d="M 428.4 199.0 L 440.6 199.0 L 440.6 272.9" id="39,14" style=""></path><path d="M 477.2 174.3 L 465.0 174.3 L 465.0 248.3" id="41,15" style=""></path><path d="M 477.2 174.3 L 489.4 174.3 L 489.4 266.8" id="41,16" style=""></path><path d="M 474.9 125.0 L 513.8 125.0 L 513.8 309.9" id="43,17" style=""></path><path d="M 550.4 199.0 L 538.2 199.0 L 538.2 248.3" id="44,18" style=""></path><path d="M 550.4 199.0 L 562.6 199.0 L 562.6 260.6" id="44,19" style=""></path><path d="M 568.7 174.3 L 587.0 174.3 L 587.0 285.3" id="45,20" style=""></path><path d="M 623.6 174.3 L 611.4 174.3 L 611.4 248.3" id="46,21" style=""></path><path d="M 623.6 174.3 L 635.8 174.3 L 635.8 266.8" id="46,22" style=""></path><path d="M 628.2 125.0 L 660.2 125.0 L 660.2 309.9" id="48,23" style=""></path><path d="M 696.8 125.0 L 684.6 125.0 L 684.6 248.3" id="51,24" style=""></path><path d="M 696.8 125.0 L 709.0 125.0 L 709.0 279.1" id="51,25" style=""></path><path d="M 715.1 100.3 L 733.4 100.3 L 733.4 322.2" id="52,26" style=""></path><path d="M 736.5 75.7 L 757.8 75.7 L 757.8 248.3" id="53,27" style=""></path><path d="M 163.1 174.3 L 135.6 174.3 L 135.6 199.0" id="31,28" style=""></path><path d="M 190.5 199.0 L 208.8 199.0 L 208.8 223.6" id="30,29" style=""></path><path d="M 163.1 174.3 L 190.5 174.3 L 190.5 199.0" id="31,30" style=""></path><path d="M 204.2 149.6 L 163.1 149.6 L 163.1 174.3" id="32,31" style=""></path><path d="M 246.2 125.0 L 204.2 125.0 L 204.2 149.6" id="35,32" style=""></path><path d="M 288.1 149.6 L 306.4 149.6 L 306.4 174.3" id="34,33" style=""></path><path d="M 246.2 125.0 L 288.1 125.0 L 288.1 149.6" id="35,34" style=""></path><path d="M 172.6 100.3 L 246.2 100.3 L 246.2 125.0" id="36,35" style=""></path><path d="M 362.1 75.7 L 172.6 75.7 L 172.6 100.3" id="50,36" style=""></path><path d="M 361.3 199.0 L 379.6 199.0 L 379.6 223.6" id="38,37" style=""></path><path d="M 394.9 174.3 L 361.3 174.3 L 361.3 199.0" id="40,38" style=""></path><path d="M 394.9 174.3 L 428.4 174.3 L 428.4 199.0" id="40,39" style=""></path><path d="M 436.0 149.6 L 394.9 149.6 L 394.9 174.3" id="42,40" style=""></path><path d="M 436.0 149.6 L 477.2 149.6 L 477.2 174.3" id="42,41" style=""></path><path d="M 474.9 125.0 L 436.0 125.0 L 436.0 149.6" id="43,42" style=""></path><path d="M 551.5 100.3 L 474.9 100.3 L 474.9 125.0" id="49,43" style=""></path><path d="M 568.7 174.3 L 550.4 174.3 L 550.4 199.0" id="45,44" style=""></path><path d="M 596.2 149.6 L 568.7 149.6 L 568.7 174.3" id="47,45" style=""></path><path d="M 596.2 149.6 L 623.6 149.6 L 623.6 174.3" id="47,46" style=""></path><path d="M 628.2 125.0 L 596.2 125.0 L 596.2 149.6" id="48,47" style=""></path><path d="M 551.5 100.3 L 628.2 100.3 L 628.2 125.0" id="49,48" style=""></path><path d="M 362.1 75.7 L 551.5 75.7 L 551.5 100.3" id="50,49" style=""></path><path d="M 549.3 51.0 L 362.1 51.0 L 362.1 75.7" id="54,50" style=""></path><path d="M 715.1 100.3 L 696.8 100.3 L 696.8 125.0" id="52,51" style=""></path><path d="M 736.5 75.7 L 715.1 75.7 L 715.1 100.3" id="53,52" style=""></path><path d="M 549.3 51.0 L 736.5 51.0 L 736.5 75.7" id="54,53" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 99.0 322.2 L 99.0 248.3"></path><path d="M 123.4 322.2 L 123.4 260.6"></path><path d="M 147.8 322.2 L 147.8 272.9"></path><path d="M 172.2 322.2 L 172.2 248.3"></path><path d="M 196.6 322.2 L 196.6 254.4"></path><path d="M 221.0 322.2 L 221.0 260.6"></path><path d="M 245.4 322.2 L 245.4 248.3"></path><path d="M 269.8 322.2 L 269.8 272.9"></path><path d="M 294.2 322.2 L 294.2 285.3"></path><path d="M 318.6 322.2 L 318.6 248.3"></path><path d="M 343.0 322.2 L 343.0 260.6"></path><path d="M 367.4 322.2 L 367.4 260.6"></path><path d="M 391.8 322.2 L 391.8 248.3"></path><path d="M 416.2 322.2 L 416.2 260.6"></path><path d="M 440.6 322.2 L 440.6 272.9"></path><path d="M 465.0 322.2 L 465.0 248.3"></path><path d="M 489.4 322.2 L 489.4 266.8"></path><path d="M 513.8 322.2 L 513.8 309.9"></path><path d="M 538.2 322.2 L 538.2 248.3"></path><path d="M 562.6 322.2 L 562.6 260.6"></path><path d="M 587.0 322.2 L 587.0 285.3"></path><path d="M 611.4 322.2 L 611.4 248.3"></path><path d="M 635.8 322.2 L 635.8 266.8"></path><path d="M 660.2 322.2 L 660.2 309.9"></path><path d="M 684.6 322.2 L 684.6 248.3"></path><path d="M 709.0 322.2 L 709.0 279.1"></path><path d="M 733.4 322.2 L 733.4 322.2"></path><path d="M 757.8 322.2 L 757.8 248.3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0073,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(123.407,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(147.807,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(172.206,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(196.606,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(221.006,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(245.406,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(269.805,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(294.205,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(318.605,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(343.005,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(367.404,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(391.804,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(416.204,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(440.604,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(465.003,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(489.403,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(513.803,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(538.203,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(562.602,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(587.002,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(611.402,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(635.801,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(660.201,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(684.601,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(709.001,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(733.4,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(757.8,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="tbddae2421e654e959e8b77429696d779"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00726367899293,322.2476855911037)"><text x="-49.008" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="t46195138051e49acafb460b2c1285708"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00726367899293,322.2476855911037)"><text x="-49.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-194.481" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU observations: unequal attraction and branch durations</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tca3c1b460ac5440a8334b46777f1ec37";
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
        })(modules["toyplot.coordinates.Axis"],"t73e70748bef34f4d865db646cb8eca2e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.140164542498108, "min": -1.33447973983339}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 360.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


Fit BM and both OU alternatives to exactly the same observed data. `bounds_alpha` is in **inverse branch-time units**, so these bounds must be rescaled inversely if branch units change. Zero is permitted and explicitly evaluated. On an equal-depth star tree, scalar attraction and diffusion cannot be separately identified: changing alpha can be absorbed into R while preserving the tip covariance. Such trees remain in the validation study to expose this limitation. `nstarts` gives the number of initial optimization runs; additional boundary searches are retained in the diagnostics. A seed makes random starts reproducible, without making a local optimum a global guarantee.


```python
ou_fits = {"BM": ou_tree.pcm.fit_multivariate_continuous_ml(ou_observed)}
for selection in ["scalar", "diagonal"]:
    ou_fits[selection] = ou_tree.pcm.fit_multivariate_continuous_ml(
        ou_observed, model="OU", selection=selection,
        bounds_alpha=(0.0, 5.0), nstarts=3, seed=833,
    )
comparison = toytree.pcm.aic_table(list(ou_fits.values()), nobs=ou_tree.ntips)
comparison.loc[:, ["model", "loglik", "k", "AIC", "converged", "weight_AIC"]]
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
      <th>weight_AIC</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>multivariate OU (scalar)</td>
      <td>-53.815222</td>
      <td>6</td>
      <td>119.630445</td>
      <td>True</td>
      <td>0.478176</td>
    </tr>
    <tr>
      <th>1</th>
      <td>multivariate OU (diagonal)</td>
      <td>-52.815482</td>
      <td>7</td>
      <td>119.630964</td>
      <td>True</td>
      <td>0.478052</td>
    </tr>
    <tr>
      <th>2</th>
      <td>multivariate BM</td>
      <td>-57.206194</td>
      <td>5</td>
      <td>124.412389</td>
      <td>True</td>
      <td>0.043773</td>
    </tr>
  </tbody>
</table>
</div>



In this realization, scalar and diagonal OU are almost tied: their AIC values differ by about 0.0005, with roughly 0.48 weight each. The data do not decisively support the extra attraction parameter, despite its presence in the generating model.

These comparisons use the same observed tips and traits, observation-error convention, and root treatment. AIC trades improved fit against additional parameters. Here `nobs` counts tips; its AICc correction is a convention, not a guarantee of calibration for a phylogenetically correlated multivariate sample. A model that generated a dataset need not win this comparison in one finite sample. Failed fits stay in the table for inspection, but receive no normalized model weight. AICc is undefined when there are too few tips relative to the nominal parameter count; it should not be interpreted as an arbitrarily large finite correction.

Inspect the **parameters**, not just the ranking. Here we examine the diagonal OU candidate because it allows the distinction we simulated. That choice for illustration does not override the comparison table.


```python
diagonal_fit = ou_fits["diagonal"]
attraction = np.diag(diagonal_fit.A)
half_life = np.divide(
    np.log(2.0), attraction, out=np.full(2, np.inf), where=attraction > 0,
)
pd.DataFrame({
    "generating_alpha": np.diag(A),
    "fitted_alpha": attraction,
    "fitted_half_life": half_life,
    "fitted_optimum": diagonal_fit.optimum_states,
}, index=trait_names)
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
      <th>generating_alpha</th>
      <th>fitted_alpha</th>
      <th>fitted_half_life</th>
      <th>fitted_optimum</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>0.4</td>
      <td>0.367443</td>
      <td>1.886408</td>
      <td>0.284238</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>1.3</td>
      <td>3.171601</td>
      <td>0.218548</td>
      <td>-0.489645</td>
    </tr>
  </tbody>
</table>
</div>



The fitted attraction for trait 1 is close to its generating value here, while trait 2 is estimated at about 3.17 rather than 1.3. Convergence and a plausible model family do not imply precise recovery from one tree.

Attraction has units of inverse time. The half-life $\log(2)/\alpha_i$ is the time required for an expected displacement from the optimum to halve. Zero attraction gives an infinite half-life and BM behavior for that mean component. An estimate at the upper bound can indicate very short phylogenetic memory, limited temporal resolution, or a poorly determined optimum/rate combination; the bound itself is not biological evidence.

$R$ is **not the stationary covariance** of OU trait values. If all diagonal attraction rates are positive, the stationary covariance entry is $R_{ij}/(\alpha_i+\alpha_j)$. This fitter instead uses a deterministic root and finite branch durations, so it does not add a stationary random-root variance. Distinguishing these conventions matters when comparing programs.


```python
diagonal_fit.R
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
      <th>trait</th>
      <th>trait1</th>
      <th>trait2</th>
    </tr>
    <tr>
      <th>trait</th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>0.831699</td>
      <td>0.482782</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>0.482782</td>
      <td>1.208804</td>
    </tr>
  </tbody>
</table>
</div>



The [multivariate ancestral method](pcm-asr-multivariate-continuous.md) also reuses OU fits and returns within-node trait covariance matrices. For fresh simulation, `diagonal_fit.simulation_params` provides `(R, A)` and `diagonal_fit.simulation_optimum` gives the optimum vector. Supply its root vector explicitly to match the fitted root convention.

## Validation, limitations, and comparison with R

Independent correctness tests compare BM with dense Kronecker calculations and generic joint Gaussian optimization. OU covariance is checked against independently integrated edge innovations; ancestral means and complete within-node covariance matrices are checked by direct Gaussian conditioning. Tests include non-ultrametric and multifurcating trees, zero branches, trait/time rescaling, known correlated error, singularity diagnostics, exact boundaries and near-BM limits. One-trait models reduce to the existing scalar fits under matched conventions.

Stored **mvMORPH 1.2.1** fixtures provide 72 comparisons across three tree shapes, two branch scales, BM/scalar OU/diagonal OU, known diagonal error, and explicit roots. Likelihoods, profiled means where matched, and ancestral means/marginal variances agree within $10^{-9}$. In the numeric-root OU fixtures, both root and optimum are fixed. These references do not establish parity of optimized covariance estimates, general nonsymmetric selection matrices, or full joint ancestral covariance with R. The independent dense tests cover joint covariance and correlated measurement error. [Clavel et al. (2015)](#references) describes mvMORPH.

The [reproducible implementation and validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) separates these exact numerical checks from empirical recovery. Independent data generation and known-parameter oracle reconstruction allow the study to measure parameter error, ancestral coverage, boundary frequency and runtime. Weak identifiability is retained as a finding, not removed by selecting favorable realizations.

Conditional ancestral uncertainty excludes uncertainty in estimated diffusion, attraction, optima and root parameters. Good optimizer convergence does not ensure that all these quantities are well identified. Adding traits adds covariance parameters; a singular empirical scatter or an unbounded variance boundary is a reason to reconsider the information and assumptions, not to accept an undocumented regularized fit.

### What the recovery study shows

The confirmation study used **448 datasets: 64 realizations with 64 tips in each of seven scenarios**. It crossed balanced, asymmetric, star and non-ultrametric trees with two or three traits and generating diffusion correlations of 0 or 0.7. The higher-dimensional BM case used 16 traits. Branch units cycled through 1, 0.01 and 100, with parameters and bounds rescaled consistently. All scenarios used ten optimizer starts. **448 of 448 fits converged**, with **0 task errors** retained in the report.

A separate audit regenerated the observations and checked every available saved fitted likelihood and full ancestral covariance block without refitting. It checked 448 fitted datasets and 21,280 ancestral node outputs; the maximum absolute log-likelihood discrepancy was 1.1e-12. This numerical agreement is distinct from the empirical accuracy below.

The table is a compact extract of the [saved confirmation report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-multivariate-confirmation.json). Coverage pools **non-root** ancestors; star trees have no such nodes and therefore contribute to parameter and root summaries, but not to this coverage denominator. Nodes within a realization are dependent. The saved report also gives equal-dataset coverage and separate tree-shape, trait-count and diffusion-correlation summaries. The earlier [56-dataset quick report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-multivariate-quick.json) remains available as preliminary evidence; the two studies are not pooled.


```python
# Compact values from the saved study report; no models are refitted here.
validation_summary = pd.DataFrame(
{'scenario': ['BM',
              'BM with error',
              'Scalar OU',
              'OU with error',
              'Diagonal OU',
              'Weak OU',
              'BM, 16 traits'],
 'fits': [64, 64, 64, 64, 64, 64, 64],
 'converged': [64, 64, 64, 64, 64, 64, 64],
 'boundary_percent': [0.0, 0.0, 26.6, 31.2, 37.5, 51.6, 0.0],
 'fitted_marginal_percent': [94.4, 94.7, 94.5, 94.1, 93.4, 94.0, 93.9],
 'fitted_joint_percent': [91.8, 92.1, 93.0, 85.2, 90.9, 92.7, 67.6],
 'oracle_joint_percent': [94.4, 95.1, 95.3, 95.8, 94.9, 95.0, 95.3]}
)
validation_summary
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
      <th>scenario</th>
      <th>fits</th>
      <th>converged</th>
      <th>boundary_percent</th>
      <th>fitted_marginal_percent</th>
      <th>fitted_joint_percent</th>
      <th>oracle_joint_percent</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BM</td>
      <td>64</td>
      <td>64</td>
      <td>0.0</td>
      <td>94.4</td>
      <td>91.8</td>
      <td>94.4</td>
    </tr>
    <tr>
      <th>1</th>
      <td>BM with error</td>
      <td>64</td>
      <td>64</td>
      <td>0.0</td>
      <td>94.7</td>
      <td>92.1</td>
      <td>95.1</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Scalar OU</td>
      <td>64</td>
      <td>64</td>
      <td>26.6</td>
      <td>94.5</td>
      <td>93.0</td>
      <td>95.3</td>
    </tr>
    <tr>
      <th>3</th>
      <td>OU with error</td>
      <td>64</td>
      <td>64</td>
      <td>31.2</td>
      <td>94.1</td>
      <td>85.2</td>
      <td>95.8</td>
    </tr>
    <tr>
      <th>4</th>
      <td>Diagonal OU</td>
      <td>64</td>
      <td>64</td>
      <td>37.5</td>
      <td>93.4</td>
      <td>90.9</td>
      <td>94.9</td>
    </tr>
    <tr>
      <th>5</th>
      <td>Weak OU</td>
      <td>64</td>
      <td>64</td>
      <td>51.6</td>
      <td>94.0</td>
      <td>92.7</td>
      <td>95.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>BM, 16 traits</td>
      <td>64</td>
      <td>64</td>
      <td>0.0</td>
      <td>93.9</td>
      <td>67.6</td>
      <td>95.3</td>
    </tr>
  </tbody>
</table>
</div>




```python
positions = np.arange(len(validation_summary))
canvas = toyplot.Canvas(width=820, height=430)
axes = canvas.cartesian(
    bounds=(195, 755, 55, 340), xmin=0, xmax=100,
    xlabel="Non-root joint 95% coverage (%)",
)
axes.y.ticks.locator = toyplot.locator.Explicit(
    positions, labels=validation_summary.scenario.tolist(),
)
axes.y.ticks.labels.angle = -90
axes.y.ticks.labels.style = {"text-anchor": "end"}
for index, row in validation_summary.iterrows():
    axes.plot([row.fitted_joint_percent, row.oracle_joint_percent], [index, index], color="lightgray")
axes.scatterplot(validation_summary.fitted_joint_percent, positions, color="darkcyan", size=8)
axes.scatterplot(validation_summary.oracle_joint_percent, positions, color="salmon", marker="^", size=9)
axes.plot([95, 95], [-0.5, len(positions) - 0.5], color="gray", style={"stroke-dasharray": "4,3"})
canvas.text(410, 25, "Confirmation study: fitted parameters versus known-parameter oracle")
canvas.text(410, 395, "Teal circles: fitted; salmon triangles: oracle; dashed line: nominal 95%");
```


<div class="toyplot" id="t413695ae667249ab870e6c864cb2d128" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="430.0px" viewBox="0 0 820.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tff5c45fc0fbe4385bc440563bb837fd9"><g class="toyplot-coordinates-Cartesian" id="t5c32f360aff5421d86d2b84adde69142"><clipPath id="tc716d6793fc44c509410afcaf4be4e66"><rect x="185.0" y="45.0" width="580.0" height="305.0"></rect></clipPath><g clip-path="url(#tc716d6793fc44c509410afcaf4be4e66)"><g class="toyplot-mark-Plot" style="fill:none" id="tc380994bfc274faa9a23d536891d774f"><g class="toyplot-Series"><path d="M 709.0799999999999 319.64285714285717 L 723.64 319.64285714285717" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t3087cd3db1bf42e886760e1010ba83b2"><g class="toyplot-Series"><path d="M 710.7599999999999 278.9285714285714 L 727.5600000000001 278.9285714285714" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2b4b405de521431d8b698b5f045f309d"><g class="toyplot-Series"><path d="M 715.8000000000001 238.2142857142857 L 728.68 238.2142857142857" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t0819c999574e4fd6b21903dec1f9b084"><g class="toyplot-Series"><path d="M 672.12 197.5 L 731.48 197.5" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t055c3589626048bca5422f6f6e78fceb"><g class="toyplot-Series"><path d="M 704.0400000000001 156.78571428571428 L 726.4399999999999 156.78571428571428" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb4134ee2859042329cfc7c19330abf62"><g class="toyplot-Series"><path d="M 714.12 116.07142857142858 L 727.0 116.07142857142858" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tbdf20e3246d54e4cb3b1ebc4c2ca3d6d"><g class="toyplot-Series"><path d="M 573.56 75.35714285714285 L 728.68 75.35714285714285" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="t87a1a2cf8a2949349269eec6b764d4b1"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(709.0799999999999, 319.64285714285717)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(710.7599999999999, 278.9285714285714)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(715.8000000000001, 238.2142857142857)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(672.12, 197.5)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(704.0400000000001, 156.78571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(714.12, 116.07142857142858)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(573.56, 75.35714285714285)"><circle r="4.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t068c3495d19b4767a8ffebc9966fe716"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(723.64, 319.64285714285717)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(727.5600000000001, 278.9285714285714)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(728.68, 238.2142857142857)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(731.48, 197.5)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(726.4399999999999, 156.78571428571428)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(727.0, 116.07142857142858)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(728.68, 75.35714285714285)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="t756e734a40c840b7af6533d019ffcff0"><g class="toyplot-Series"><path d="M 727.0 340.0 L 727.0 55.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="tb61a9e83dc374e7298ef4f4a52219527" transform="translate(195.0,340.0)translate(0,10.0)"><line x1="378.55999999999995" y1="0" x2="536.48" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(280.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">50</text></g><g transform="translate(560.0,6)"><text x="-8.34" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">100</text></g></g><g transform="translate(280.0,22)"><text x="-92.346" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Non-root joint 95% coverage (%)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t2898c2dfffc84b0fa9d41632bce52753" transform="translate(195.0,340.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="285.0" y2="0" style=""></line><g><g transform="translate(20.357142857142858,-6)rotate(90)"><text x="-15.0" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g><g transform="translate(61.07142857142857,-6)rotate(90)"><text x="-59.45000000000001" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM with error</text></g><g transform="translate(101.78571428571429,-6)rotate(90)"><text x="-46.120000000000005" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Scalar OU</text></g><g transform="translate(142.5,-6)rotate(90)"><text x="-59.45000000000001" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">OU with error</text></g><g transform="translate(183.21428571428572,-6)rotate(90)"><text x="-57.24" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Diagonal OU</text></g><g transform="translate(223.92857142857142,-6)rotate(90)"><text x="-43.34" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Weak OU</text></g><g transform="translate(264.64285714285717,-6)rotate(90)"><text x="-56.13" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM, 16 traits</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t6966c0fdab3e4b11980910cac80054fa"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,25.0)"><text x="-184.062" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Confirmation study: fitted parameters versus known-parameter oracle</text></g></g></g><g class="toyplot-mark-Text" id="t4449f89f62cf439eae49121e0cec91a3"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,395.0)"><text x="-185.40599999999998" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Teal circles: fitted; salmon triangles: oracle; dashed line: nominal 95%</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t413695ae667249ab870e6c864cb2d128";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tff5c45fc0fbe4385bc440563bb837fd9";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc380994bfc274faa9a23d536891d774f","data","plot data",["x", "y0"],[[91.8, 94.4], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3087cd3db1bf42e886760e1010ba83b2","data","plot data",["x", "y0"],[[92.1, 95.1], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2b4b405de521431d8b698b5f045f309d","data","plot data",["x", "y0"],[[93.0, 95.3], [2.0, 2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t0819c999574e4fd6b21903dec1f9b084","data","plot data",["x", "y0"],[[85.2, 95.8], [3.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t055c3589626048bca5422f6f6e78fceb","data","plot data",["x", "y0"],[[90.9, 94.9], [4.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb4134ee2859042329cfc7c19330abf62","data","plot data",["x", "y0"],[[92.7, 95.0], [5.0, 5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbdf20e3246d54e4cb3b1ebc4c2ca3d6d","data","plot data",["x", "y0"],[[67.6, 95.3], [6.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t87a1a2cf8a2949349269eec6b764d4b1","data","point",["x", "y0"],[[91.8, 92.1, 93.0, 85.2, 90.9, 92.7, 67.6], [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t068c3495d19b4767a8ffebc9966fe716","data","point",["x", "y0"],[[94.4, 95.1, 95.3, 95.8, 94.9, 95.0, 95.3], [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t756e734a40c840b7af6533d019ffcff0","data","plot data",["x", "y0"],[[95.0, 95.0], [-0.5, 6.5]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tb61a9e83dc374e7298ef4f4a52219527",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 100.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 560.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t2898c2dfffc84b0fa9d41632bce52753",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 6.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The higher-dimensional BM case makes the distinction between **marginal** and **joint** calibration concrete. Its fitted marginal coverage was 93.9%, whereas joint coverage was 67.6%; the known-parameter oracle's joint coverage was 95.3%. A whole trait vector imposes a stronger requirement than one coordinate at a time. Treating estimated parameters as known can understate that uncertainty, even when numerical fitting converges.

Known-error OU shows another dimension effect: joint coverage was about 94% with two traits and 76% with three. Of its 2,976 non-root ancestral covariance blocks, 186 were numerically rank deficient under the study's scaled eigenvalue tolerance of $10^{-10}$. Known observation error permits an ML diffusion estimate on a lower-rank boundary; conditioning on that estimate can assign zero or negligible uncertainty to directions that actually vary in the generating process. Inspect `diffusion_rank` and the boundary diagnostics before interpreting narrow ancestral ellipses.

OU boundary frequency and diffusion-recovery error should be read alongside tree shape and temporal information. In particular, an equal-depth star cannot separate scalar attraction from an unrestricted diffusion matrix: changing alpha can be absorbed into R. Those cases remain in the study, including extreme estimates. For weak OU, mean relative diffusion-matrix error was 8.80 while the median was 0.27; the star-tree group had mean error 34.45. The shape-specific summaries prevent this lack of identification from being confused with ordinary error on informative trees. A large fitted rate is not by itself evidence of a resolved evolutionary process.

The oracle uses the generating root, diffusion and attraction, which would not be known in an empirical analysis. It distinguishes known-parameter prediction from the additional difficulty of parameter estimation. Root covariance in the fitted reconstruction is zero by convention and is **not** an interval for an estimated root parameter. These comparisons establish **no statistical accuracy or speed advantage over an R implementation**.

Numerical cost also differs across models. In this local study, a diagonal-OU task averaged about 4.9 minutes and a known-error scalar-OU task about 2.3 minutes, compared with about one second for no-error scalar OU. These task timers include independent generation, fitting, reconstruction and oracle calculation under concurrent load; they are not isolated fitter benchmarks. Ten starts and explicit boundary searches were retained for every numerical fit. Reducing `nstarts` or `max_iter` can shorten a practical run, but requires closer attention to start disagreement and convergence.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative models and phylogenetic dependence.
- Bartoszek, K., Pienaar, J., Mostad, P., Andersson, S., & Hansen, T. F. (2012). [A phylogenetic comparative method for studying multivariate adaptation](https://doi.org/10.1016/j.jtbi.2012.08.005). *Journal of Theoretical Biology*, 314, 204–215. Multivariate OU models of adaptive evolution; the present fitter supports scalar and diagonal attraction rather than the full general model.
- Clavel, J., Escarguel, G., & Merceron, G. (2015). [mvMORPH: an R package for fitting multivariate evolutionary models to morphometric data](https://doi.org/10.1111/2041-210X.12420). *Methods in Ecology and Evolution*, 6, 1311–1319. Multivariate Gaussian comparative fitting and the external implementation used for matched numerical references.
