<div class="nb-md-page-hook" aria-hidden="true"></div>

# Fit multivariate continuous traits

Use `fit_multivariate_continuous_ml` when the evolutionary question concerns **several continuous traits jointly**. For example, two morphological measurements may tend to increase together along a lineage. A multivariate model estimates their evolutionary covariance, while accounting for the shared history of species. It also describes uncertainty in an ancestor's *combination* of trait values.

This page demonstrates three models: **multivariate BM**, **OU with shared attraction**, and **OU with trait-specific diagonal attraction**. All three use the same fitting and ancestral-reconstruction methods. We begin with a full BM example, reconstruct joint ancestral uncertainty, and then examine known measurement error and alternative OU dynamics. The existing [multivariate simulator](pcm-simulate-multivariate.md) supplies the generative counterpart. [Felsenstein (1985), Bartoszek et al. (2012), and Clavel et al. (2015)](#references) provide the comparative-model background.

This is a joint model of trait evolution. If the question is instead whether a response changes with a specified predictor, see [PGLS](pgls.md). Correlated evolutionary increments do not, by themselves, establish a causal direction between traits.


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


<div class="toyplot" id="t385328404c02417bbacb1304f001bcbe" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="480.0px" viewBox="0 0 820.0 480.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="td9282830d8084af1b5a6e49f1f8ba536"><g class="toyplot-coordinates-Cartesian" id="ta9cadc82311f417589eaf848c3332d90"><clipPath id="t8b44d9985ec445ccb8fb1df130f352eb"><rect x="78.60718953728565" y="50.0" width="720.0" height="380.0"></rect></clipPath><g clip-path="url(#t8b44d9985ec445ccb8fb1df130f352eb)"></g><g class="toyplot-coordinates-Axis" id="t3190f1d5561b459481dccffcf34943f6" transform="translate(78.60718953728565,430.0)rotate(-90.0)"><line x1="87.79708045519263" y1="0" x2="379.0023059039182" y2="0" style=""></line><g><line x1="87.79708045519263" y1="0" x2="87.79708045519263" y2="5.0" style=""></line><line x1="184.86548893810112" y1="0" x2="184.86548893810112" y2="5.0" style=""></line><line x1="281.93389742100965" y1="0" x2="281.93389742100965" y2="5.0" style=""></line><line x1="379.00230590391817" y1="0" x2="379.00230590391817" y2="5.0" style=""></line></g><g><g transform="translate(87.79708045519263,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(184.86548893810112,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(281.93389742100965,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(379.00230590391817,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t1699b2dcdb654c26a599db033617f914"><clipPath id="t2d5fc01f1ac54342ad06d38cdde6d564"><rect x="35.0" y="35.0" width="750.0" height="410.0"></rect></clipPath><g clip-path="url(#t2d5fc01f1ac54342ad06d38cdde6d564)"><g class="toytree-Annotation-TipTiles" id="t814ee174fe264bd6828edc4924fe433a" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 384.20292 L 107.50077 384.20292 L 107.50077 404.20292 L 90.51361 404.20292 Z" style="fill:rgb(88.9%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 384.20292 L 124.48793 384.20292 L 124.48793 404.20292 L 107.50077 404.20292 Z" style="fill:rgb(46.8%,70.7%,83.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 384.20292 L 141.47509 384.20292 L 141.47509 404.20292 L 124.48793 404.20292 Z" style="fill:rgb(28.3%,58.9%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 384.20292 L 158.46225 384.20292 L 158.46225 404.20292 L 141.47509 404.20292 Z" style="fill:rgb(7.1%,28.8%,51.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 384.20292 L 175.44941 384.20292 L 175.44941 404.20292 L 158.46225 404.20292 Z" style="fill:rgb(99.0%,84.8%,76.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 384.20292 L 192.43657 384.20292 L 192.43657 404.20292 L 175.44941 404.20292 Z" style="fill:rgb(98.2%,79.9%,70.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 384.20292 L 209.42373 384.20292 L 209.42373 404.20292 L 192.43657 404.20292 Z" style="fill:rgb(70.6%,84.0%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 384.20292 L 226.41089 384.20292 L 226.41089 404.20292 L 209.42373 404.20292 Z" style="fill:rgb(97.8%,92.3%,89.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 384.20292 L 243.39805 384.20292 L 243.39805 404.20292 L 226.41089 404.20292 Z" style="fill:rgb(7.9%,30.2%,53.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 384.20292 L 260.38521 384.20292 L 260.38521 404.20292 L 243.39805 404.20292 Z" style="fill:rgb(14.2%,41.6%,68.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 384.20292 L 277.37237 384.20292 L 277.37237 404.20292 L 260.38521 404.20292 Z" style="fill:rgb(13.0%,40.1%,67.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 384.20292 L 294.35953 384.20292 L 294.35953 404.20292 L 277.37237 404.20292 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 384.20292 L 311.34669 384.20292 L 311.34669 404.20292 L 294.35953 404.20292 Z" style="fill:rgb(75.9%,86.7%,92.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 384.20292 L 328.33385 384.20292 L 328.33385 404.20292 L 311.34669 404.20292 Z" style="fill:rgb(33.3%,62.1%,78.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 384.20292 L 345.32101 384.20292 L 345.32101 404.20292 L 328.33385 404.20292 Z" style="fill:rgb(26.0%,57.2%,76.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 384.20292 L 362.30817 384.20292 L 362.30817 404.20292 L 345.32101 404.20292 Z" style="fill:rgb(84.1%,90.8%,94.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 384.20292 L 379.29533 384.20292 L 379.29533 404.20292 L 362.30817 404.20292 Z" style="fill:rgb(92.8%,94.9%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 384.20292 L 396.28249 384.20292 L 396.28249 404.20292 L 379.29533 404.20292 Z" style="fill:rgb(50.6%,73.0%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 384.20292 L 413.26965 384.20292 L 413.26965 404.20292 L 396.28249 404.20292 Z" style="fill:rgb(27.3%,58.3%,76.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 384.20292 L 430.2568 384.20292 L 430.2568 404.20292 L 413.26965 404.20292 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 384.20292 L 447.24396 384.20292 L 447.24396 404.20292 L 430.2568 404.20292 Z" style="fill:rgb(22.7%,53.0%,74.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 384.20292 L 464.23112 384.20292 L 464.23112 404.20292 L 447.24396 404.20292 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 384.20292 L 481.21828 384.20292 L 481.21828 404.20292 L 464.23112 404.20292 Z" style="fill:rgb(15.0%,42.8%,68.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 384.20292 L 498.20544 384.20292 L 498.20544 404.20292 L 481.21828 404.20292 Z" style="fill:rgb(31.9%,61.2%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 384.20292 L 515.1926 384.20292 L 515.1926 404.20292 L 498.20544 404.20292 Z" style="fill:rgb(97.1%,73.2%,61.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 384.20292 L 532.17976 384.20292 L 532.17976 404.20292 L 515.1926 404.20292 Z" style="fill:rgb(19.7%,48.9%,72.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 384.20292 L 549.16692 384.20292 L 549.16692 404.20292 L 532.17976 404.20292 Z" style="fill:rgb(62.3%,79.8%,88.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 384.20292 L 566.15408 384.20292 L 566.15408 404.20292 L 549.16692 404.20292 Z" style="fill:rgb(98.7%,88.1%,81.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 384.20292 L 583.14124 384.20292 L 583.14124 404.20292 L 566.15408 404.20292 Z" style="fill:rgb(8.0%,30.4%,54.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 384.20292 L 600.1284 384.20292 L 600.1284 404.20292 L 583.14124 404.20292 Z" style="fill:rgb(21.6%,51.4%,73.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 384.20292 L 617.11556 384.20292 L 617.11556 404.20292 L 600.1284 404.20292 Z" style="fill:rgb(23.7%,54.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 384.20292 L 634.10272 384.20292 L 634.10272 404.20292 L 617.11556 404.20292 Z" style="fill:rgb(53.1%,74.6%,85.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 384.20292 L 651.08988 384.20292 L 651.08988 404.20292 L 634.10272 404.20292 Z" style="fill:rgb(28.5%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 384.20292 L 668.07704 384.20292 L 668.07704 404.20292 L 651.08988 404.20292 Z" style="fill:rgb(95.9%,66.0%,52.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 384.20292 L 685.0642 384.20292 L 685.0642 404.20292 L 668.07704 404.20292 Z" style="fill:rgb(87.0%,44.7%,35.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 384.20292 L 702.05136 384.20292 L 702.05136 404.20292 L 685.0642 404.20292 Z" style="fill:rgb(86.6%,43.8%,34.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 384.20292 L 719.03852 384.20292 L 719.03852 404.20292 L 702.05136 404.20292 Z" style="fill:rgb(81.4%,32.7%,27.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 384.20292 L 736.02568 384.20292 L 736.02568 404.20292 L 719.03852 404.20292 Z" style="fill:rgb(22.3%,52.3%,73.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 384.20292 L 753.01284 384.20292 L 753.01284 404.20292 L 736.02568 404.20292 Z" style="fill:rgb(92.2%,94.6%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 384.20292 L 770 384.20292 L 770 404.20292 L 753.01284 404.20292 Z" style="fill:rgb(43.5%,68.6%,82.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t7d78e974578046e1b176216537fb64f9" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 410.20292 L 107.50077 410.20292 L 107.50077 430.20292 L 90.51361 430.20292 Z" style="fill:rgb(95.8%,65.3%,51.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 410.20292 L 124.48793 410.20292 L 124.48793 430.20292 L 107.50077 430.20292 Z" style="fill:rgb(59.7%,78.5%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 410.20292 L 141.47509 410.20292 L 141.47509 430.20292 L 124.48793 430.20292 Z" style="fill:rgb(85.1%,91.3%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 410.20292 L 158.46225 410.20292 L 158.46225 430.20292 L 141.47509 430.20292 Z" style="fill:rgb(98.3%,90.0%,85.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 410.20292 L 175.44941 410.20292 L 175.44941 430.20292 L 158.46225 430.20292 Z" style="fill:rgb(98.6%,82.2%,73.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 410.20292 L 192.43657 410.20292 L 192.43657 430.20292 L 175.44941 430.20292 Z" style="fill:rgb(87.2%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 410.20292 L 209.42373 410.20292 L 209.42373 430.20292 L 192.43657 430.20292 Z" style="fill:rgb(39.4%,65.9%,81.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 410.20292 L 226.41089 410.20292 L 226.41089 430.20292 L 209.42373 430.20292 Z" style="fill:rgb(29.5%,59.7%,77.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 410.20292 L 243.39805 410.20292 L 243.39805 430.20292 L 226.41089 430.20292 Z" style="fill:rgb(5.4%,25.5%,47.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 410.20292 L 260.38521 410.20292 L 260.38521 430.20292 L 243.39805 430.20292 Z" style="fill:rgb(32.3%,61.5%,78.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 410.20292 L 277.37237 410.20292 L 277.37237 430.20292 L 260.38521 430.20292 Z" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 410.20292 L 294.35953 410.20292 L 294.35953 430.20292 L 277.37237 430.20292 Z" style="fill:rgb(50.4%,72.9%,84.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 410.20292 L 311.34669 410.20292 L 311.34669 430.20292 L 294.35953 430.20292 Z" style="fill:rgb(70.8%,84.1%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 410.20292 L 328.33385 410.20292 L 328.33385 430.20292 L 311.34669 430.20292 Z" style="fill:rgb(69.1%,83.3%,90.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 410.20292 L 345.32101 410.20292 L 345.32101 430.20292 L 328.33385 430.20292 Z" style="fill:rgb(23.4%,53.9%,74.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 410.20292 L 362.30817 410.20292 L 362.30817 430.20292 L 345.32101 430.20292 Z" style="fill:rgb(70.3%,83.9%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 410.20292 L 379.29533 410.20292 L 379.29533 430.20292 L 362.30817 430.20292 Z" style="fill:rgb(87.5%,92.4%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 410.20292 L 396.28249 410.20292 L 396.28249 430.20292 L 379.29533 430.20292 Z" style="fill:rgb(74.3%,85.9%,91.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 410.20292 L 413.26965 410.20292 L 413.26965 430.20292 L 396.28249 430.20292 Z" style="fill:rgb(71.8%,84.7%,91.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 410.20292 L 430.2568 410.20292 L 430.2568 430.20292 L 413.26965 430.20292 Z" style="fill:rgb(97.4%,75.1%,64.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 410.20292 L 447.24396 410.20292 L 447.24396 430.20292 L 430.2568 430.20292 Z" style="fill:rgb(53.7%,75.0%,85.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 410.20292 L 464.23112 410.20292 L 464.23112 430.20292 L 447.24396 430.20292 Z" style="fill:rgb(25.5%,56.6%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 410.20292 L 481.21828 410.20292 L 481.21828 430.20292 L 464.23112 430.20292 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 410.20292 L 498.20544 410.20292 L 498.20544 430.20292 L 481.21828 430.20292 Z" style="fill:rgb(90.7%,94.0%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 410.20292 L 515.1926 410.20292 L 515.1926 430.20292 L 498.20544 430.20292 Z" style="fill:rgb(92.5%,94.8%,96.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 410.20292 L 532.17976 410.20292 L 532.17976 430.20292 L 515.1926 430.20292 Z" style="fill:rgb(22.5%,52.6%,73.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 410.20292 L 549.16692 410.20292 L 549.16692 430.20292 L 532.17976 430.20292 Z" style="fill:rgb(25.0%,56.0%,75.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 410.20292 L 566.15408 410.20292 L 566.15408 430.20292 L 549.16692 430.20292 Z" style="fill:rgb(87.2%,45.2%,36.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 410.20292 L 583.14124 410.20292 L 583.14124 430.20292 L 566.15408 430.20292 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 410.20292 L 600.1284 410.20292 L 600.1284 430.20292 L 583.14124 430.20292 Z" style="fill:rgb(98.0%,78.9%,69.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 410.20292 L 617.11556 410.20292 L 617.11556 430.20292 L 600.1284 430.20292 Z" style="fill:rgb(97.7%,77.0%,66.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 410.20292 L 634.10272 410.20292 L 634.10272 430.20292 L 617.11556 430.20292 Z" style="fill:rgb(99.2%,86.0%,78.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 410.20292 L 651.08988 410.20292 L 651.08988 430.20292 L 634.10272 430.20292 Z" style="fill:rgb(97.7%,93.1%,90.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 410.20292 L 668.07704 410.20292 L 668.07704 430.20292 L 651.08988 430.20292 Z" style="fill:rgb(83.1%,36.0%,29.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 410.20292 L 685.0642 410.20292 L 685.0642 430.20292 L 668.07704 430.20292 Z" style="fill:rgb(77.8%,25.3%,24.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 410.20292 L 702.05136 410.20292 L 702.05136 430.20292 L 685.0642 430.20292 Z" style="fill:rgb(43.8%,1.1%,12.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 410.20292 L 719.03852 410.20292 L 719.03852 430.20292 L 702.05136 430.20292 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 410.20292 L 736.02568 410.20292 L 736.02568 430.20292 L 719.03852 430.20292 Z" style="fill:rgb(50.5%,73.0%,84.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 410.20292 L 753.01284 410.20292 L 753.01284 430.20292 L 736.02568 430.20292 Z" style="fill:rgb(97.3%,94.7%,93.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 410.20292 L 770 410.20292 L 770 430.20292 L 753.01284 430.20292 Z" style="fill:rgb(97.4%,94.2%,92.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t26743e8529174c36b4d128a4f2df7e73"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 131.9 155.8 L 99.0 155.8 L 99.0 342.2" id="46,0" style=""></path><path d="M 124.5 334.3 L 116.0 334.3 L 116.0 342.2" id="40,1" style=""></path><path d="M 124.5 334.3 L 133.0 334.3 L 133.0 342.2" id="40,2" style=""></path><path d="M 137.2 317.0 L 150.0 317.0 L 150.0 342.2" id="41,3" style=""></path><path d="M 175.4 319.7 L 167.0 319.7 L 167.0 342.2" id="42,4" style=""></path><path d="M 175.4 319.7 L 183.9 319.7 L 183.9 342.2" id="42,5" style=""></path><path d="M 209.4 314.6 L 200.9 314.6 L 200.9 342.2" id="43,6" style=""></path><path d="M 209.4 314.6 L 217.9 314.6 L 217.9 342.2" id="43,7" style=""></path><path d="M 270.7 200.5 L 234.9 200.5 L 234.9 342.2" id="56,8" style=""></path><path d="M 264.6 309.6 L 251.9 309.6 L 251.9 342.2" id="48,9" style=""></path><path d="M 277.4 329.8 L 268.9 329.8 L 268.9 342.2" id="47,10" style=""></path><path d="M 277.4 329.8 L 285.9 329.8 L 285.9 342.2" id="47,11" style=""></path><path d="M 311.3 335.4 L 302.9 335.4 L 302.9 342.2" id="49,12" style=""></path><path d="M 311.3 335.4 L 319.8 335.4 L 319.8 342.2" id="49,13" style=""></path><path d="M 324.1 316.2 L 336.8 316.2 L 336.8 342.2" id="50,14" style=""></path><path d="M 372.9 316.0 L 353.8 316.0 L 353.8 342.2" id="53,15" style=""></path><path d="M 379.3 332.4 L 370.8 332.4 L 370.8 342.2" id="51,16" style=""></path><path d="M 379.3 332.4 L 387.8 332.4 L 387.8 342.2" id="51,17" style=""></path><path d="M 392.0 326.5 L 404.8 326.5 L 404.8 342.2" id="52,18" style=""></path><path d="M 450.4 240.1 L 421.8 240.1 L 421.8 342.2" id="61,19" style=""></path><path d="M 447.2 300.6 L 438.8 300.6 L 438.8 342.2" id="57,20" style=""></path><path d="M 447.2 300.6 L 455.7 300.6 L 455.7 342.2" id="57,21" style=""></path><path d="M 460.0 288.8 L 472.7 288.8 L 472.7 342.2" id="58,22" style=""></path><path d="M 498.2 304.3 L 489.7 304.3 L 489.7 342.2" id="59,23" style=""></path><path d="M 498.2 304.3 L 506.7 304.3 L 506.7 342.2" id="59,24" style=""></path><path d="M 532.2 303.1 L 523.7 303.1 L 523.7 342.2" id="64,25" style=""></path><path d="M 532.2 303.1 L 540.7 303.1 L 540.7 342.2" id="64,26" style=""></path><path d="M 544.9 273.6 L 557.7 273.6 L 557.7 342.2" id="65,27" style=""></path><path d="M 559.8 271.2 L 574.6 271.2 L 574.6 342.2" id="66,28" style=""></path><path d="M 606.5 291.9 L 591.6 291.9 L 591.6 342.2" id="69,29" style=""></path><path d="M 621.4 302.8 L 608.6 302.8 L 608.6 342.2" id="68,30" style=""></path><path d="M 634.1 332.3 L 625.6 332.3 L 625.6 342.2" id="67,31" style=""></path><path d="M 634.1 332.3 L 642.6 332.3 L 642.6 342.2" id="67,32" style=""></path><path d="M 668.1 324.4 L 659.6 324.4 L 659.6 342.2" id="71,33" style=""></path><path d="M 668.1 324.4 L 676.6 324.4 L 676.6 342.2" id="71,34" style=""></path><path d="M 702.1 334.4 L 693.6 334.4 L 693.6 342.2" id="72,35" style=""></path><path d="M 702.1 334.4 L 710.5 334.4 L 710.5 342.2" id="72,36" style=""></path><path d="M 740.3 221.7 L 727.5 221.7 L 727.5 342.2" id="76,37" style=""></path><path d="M 753.0 312.0 L 744.5 312.0 L 744.5 342.2" id="75,38" style=""></path><path d="M 753.0 312.0 L 761.5 312.0 L 761.5 342.2" id="75,39" style=""></path><path d="M 137.2 317.0 L 124.5 317.0 L 124.5 334.3" id="41,40" style=""></path><path d="M 164.8 158.1 L 137.2 158.1 L 137.2 317.0" id="45,41" style=""></path><path d="M 192.4 298.2 L 175.4 298.2 L 175.4 319.7" id="44,42" style=""></path><path d="M 192.4 298.2 L 209.4 298.2 L 209.4 314.6" id="44,43" style=""></path><path d="M 164.8 158.1 L 192.4 158.1 L 192.4 298.2" id="45,44" style=""></path><path d="M 131.9 155.8 L 164.8 155.8 L 164.8 158.1" id="46,45" style=""></path><path d="M 246.3 155.2 L 131.9 155.2 L 131.9 155.8" id="63,46" style=""></path><path d="M 264.6 309.6 L 277.4 309.6 L 277.4 329.8" id="48,47" style=""></path><path d="M 306.6 256.7 L 264.6 256.7 L 264.6 309.6" id="55,48" style=""></path><path d="M 324.1 316.2 L 311.3 316.2 L 311.3 335.4" id="50,49" style=""></path><path d="M 348.5 273.7 L 324.1 273.7 L 324.1 316.2" id="54,50" style=""></path><path d="M 392.0 326.5 L 379.3 326.5 L 379.3 332.4" id="52,51" style=""></path><path d="M 372.9 316.0 L 392.0 316.0 L 392.0 326.5" id="53,52" style=""></path><path d="M 348.5 273.7 L 372.9 273.7 L 372.9 316.0" id="54,53" style=""></path><path d="M 306.6 256.7 L 348.5 256.7 L 348.5 273.7" id="55,54" style=""></path><path d="M 270.7 200.5 L 306.6 200.5 L 306.6 256.7" id="56,55" style=""></path><path d="M 360.6 194.9 L 270.7 194.9 L 270.7 200.5" id="62,56" style=""></path><path d="M 460.0 288.8 L 447.2 288.8 L 447.2 300.6" id="58,57" style=""></path><path d="M 479.1 274.9 L 460.0 274.9 L 460.0 288.8" id="60,58" style=""></path><path d="M 479.1 274.9 L 498.2 274.9 L 498.2 304.3" id="60,59" style=""></path><path d="M 450.4 240.1 L 479.1 240.1 L 479.1 274.9" id="61,60" style=""></path><path d="M 360.6 194.9 L 450.4 194.9 L 450.4 240.1" id="62,61" style=""></path><path d="M 246.3 155.2 L 360.6 155.2 L 360.6 194.9" id="63,62" style=""></path><path d="M 466.7 51.0 L 246.3 51.0 L 246.3 155.2" id="78,63" style=""></path><path d="M 544.9 273.6 L 532.2 273.6 L 532.2 303.1" id="65,64" style=""></path><path d="M 559.8 271.2 L 544.9 271.2 L 544.9 273.6" id="66,65" style=""></path><path d="M 583.1 269.0 L 559.8 269.0 L 559.8 271.2" id="70,66" style=""></path><path d="M 621.4 302.8 L 634.1 302.8 L 634.1 332.3" id="68,67" style=""></path><path d="M 606.5 291.9 L 621.4 291.9 L 621.4 302.8" id="69,68" style=""></path><path d="M 583.1 269.0 L 606.5 269.0 L 606.5 291.9" id="70,69" style=""></path><path d="M 634.1 178.7 L 583.1 178.7 L 583.1 269.0" id="74,70" style=""></path><path d="M 685.1 279.3 L 668.1 279.3 L 668.1 324.4" id="73,71" style=""></path><path d="M 685.1 279.3 L 702.1 279.3 L 702.1 334.4" id="73,72" style=""></path><path d="M 634.1 178.7 L 685.1 178.7 L 685.1 279.3" id="74,73" style=""></path><path d="M 687.2 124.9 L 634.1 124.9 L 634.1 178.7" id="77,74" style=""></path><path d="M 740.3 221.7 L 753.0 221.7 L 753.0 312.0" id="76,75" style=""></path><path d="M 687.2 124.9 L 740.3 124.9 L 740.3 221.7" id="77,76" style=""></path><path d="M 466.7 51.0 L 687.2 51.0 L 687.2 124.9" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0072,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(115.994,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(132.982,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(149.969,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(166.956,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(183.943,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(200.93,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(217.917,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(234.904,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(251.892,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(268.879,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(285.866,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(302.853,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(319.84,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(336.827,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(353.815,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(370.802,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(387.789,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(404.776,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(421.763,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(438.75,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(455.738,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(472.725,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(489.712,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(506.699,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(523.686,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(540.673,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(557.661,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.648,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(591.635,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(608.622,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(625.609,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(642.596,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(659.583,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(676.571,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(693.558,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(710.545,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(727.532,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(744.519,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(761.506,342.203)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g></g></g><g class="toyplot-mark-Text" id="t25ba146bb7764f59a46e32c12000cec7"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,342.2029195448074)"><text x="-49.008" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="tb4c56a404fdc4f25bc08d91326207c86"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,342.2029195448074)"><text x="-49.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-193.711" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed tip traits before fitting: separate color mappings</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "td9282830d8084af1b5a6e49f1f8ba536";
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
        })(modules["toyplot.coordinates.Axis"],"t3190f1d5561b459481dccffcf34943f6",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.010278257485364, "min": -0.9044866587119499}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 380.0, "min": 0.0}, "scale": "linear"}]);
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



## Reconstruct a vector of ancestral traits

`infer_ancestral_states_multivariate_continuous_ml` returns a node-indexed `data` table with each trait's conditional mean and variance. Its additional `node_covariance` mapping retains the **full covariance among traits at each node**. Marginal variances alone would lose the orientation of joint uncertainty.

Passing `model_fit=fit` reuses the fit without optimization. The tree, aligned observations, trait order, root convention, and known error must match. If the fit used `error_cov`, supply that same evidence again. `inplace=True` also stores the reconstruction columns as tree features, making them available to drawing methods.


```python
ancestral = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
    observed, model_fit=fit, inplace=True,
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
canvas = toyplot.Canvas(width=820, height=440)
for name, bounds in zip(trait_names, [(45, 350, 55, 385), (445, 750, 55, 385)]):
    axes = canvas.cartesian(bounds=bounds)
    trait_map = toyplot.color.brewer.map(
        "BlueRed", domain_min=observed[name].min(), domain_max=observed[name].max(),
    )
    _, axes, mark = tree.draw(
        axes=axes, tip_labels=False, scale_bar=True,
        node_colors=(f"{name}_anc", trait_map), node_sizes=6, node_mask=False,
        label=f"Conditional ancestral {name}",
    )
    x = bounds[1] + 34
    canvas.color_scale(trait_map, x1=x, y1=105, x2=x, y2=300, show=False)
    canvas.text(x, 90, f"{observed[name].min():.1f}")
    canvas.text(x, 320, f"{observed[name].max():.1f}");
```


<div class="toyplot" id="te6285dba8606417186b1d88c966c51fd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="440.0px" viewBox="0 0 820.0 440.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf58dc91efec34f559ea32bd888b0c3f7"><g class="toyplot-coordinates-Cartesian" id="t59ca97cb5cb44fa8b343d1ff92fe140c"><clipPath id="taa77f3f1de9044088eeb2ee97e8ddeb6"><rect x="45.0" y="70.11946902654864" width="305.0" height="330.0"></rect></clipPath><g clip-path="url(#taa77f3f1de9044088eeb2ee97e8ddeb6)"></g><g class="toyplot-coordinates-Axis" id="t741caf0e6ae3409a9ba171ef0afe024f" transform="translate(45.0,400.11946902654864)"><line x1="4.3710191082802865" y1="0" x2="300.6289808917197" y2="0" style=""></line><g><line x1="4.371019108280331" y1="0" x2="4.371019108280331" y2="-5.0" style=""></line><line x1="103.12367303609346" y1="0" x2="103.12367303609346" y2="-5.0" style=""></line><line x1="201.8763269639066" y1="0" x2="201.8763269639066" y2="-5.0" style=""></line><line x1="300.6289808917197" y1="0" x2="300.6289808917197" y2="-5.0" style=""></line></g><g><g transform="translate(4.371019108280331,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(103.12367303609346,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(201.8763269639066,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(300.6289808917197,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t04c2298566cb44708b911cf07a717386"><clipPath id="t1715ca17ac254744a3fe08e519baccdd"><rect x="35.0" y="45.0" width="325.0" height="350.0"></rect></clipPath><g clip-path="url(#t1715ca17ac254744a3fe08e519baccdd)"><g class="toytree-mark-Toytree" id="t62b606852aa84943b28154013a31b0b5"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 156.0 364.7 L 156.0 380.6 L 345.6 380.6" id="46,0" style=""></path><path d="M 337.6 368.3 L 337.6 372.4 L 345.6 372.4" id="40,1" style=""></path><path d="M 337.6 368.3 L 337.6 364.1 L 345.6 364.1" id="40,2" style=""></path><path d="M 320.0 362.1 L 320.0 355.9 L 345.6 355.9" id="41,3" style=""></path><path d="M 322.8 343.6 L 322.8 347.7 L 345.6 347.7" id="42,4" style=""></path><path d="M 322.8 343.6 L 322.8 339.4 L 345.6 339.4" id="42,5" style=""></path><path d="M 317.5 327.1 L 317.5 331.2 L 345.6 331.2" id="43,6" style=""></path><path d="M 317.5 327.1 L 317.5 323.0 L 345.6 323.0" id="43,7" style=""></path><path d="M 201.5 297.3 L 201.5 314.7 L 345.6 314.7" id="56,8" style=""></path><path d="M 312.5 300.3 L 312.5 306.5 L 345.6 306.5" id="48,9" style=""></path><path d="M 333.0 294.1 L 333.0 298.3 L 345.6 298.3" id="47,10" style=""></path><path d="M 333.0 294.1 L 333.0 290.0 L 345.6 290.0" id="47,11" style=""></path><path d="M 338.7 277.7 L 338.7 281.8 L 345.6 281.8" id="49,12" style=""></path><path d="M 338.7 277.7 L 338.7 273.5 L 345.6 273.5" id="49,13" style=""></path><path d="M 319.2 271.5 L 319.2 265.3 L 345.6 265.3" id="50,14" style=""></path><path d="M 318.9 247.8 L 318.9 257.1 L 345.6 257.1" id="53,15" style=""></path><path d="M 335.7 244.7 L 335.7 248.8 L 345.6 248.8" id="51,16" style=""></path><path d="M 335.7 244.7 L 335.7 240.6 L 345.6 240.6" id="51,17" style=""></path><path d="M 329.6 238.5 L 329.6 232.4 L 345.6 232.4" id="52,18" style=""></path><path d="M 241.8 210.2 L 241.8 224.1 L 345.6 224.1" id="61,19" style=""></path><path d="M 303.3 211.8 L 303.3 215.9 L 345.6 215.9" id="57,20" style=""></path><path d="M 303.3 211.8 L 303.3 207.6 L 345.6 207.6" id="57,21" style=""></path><path d="M 291.3 205.6 L 291.3 199.4 L 345.6 199.4" id="58,22" style=""></path><path d="M 307.1 187.1 L 307.1 191.2 L 345.6 191.2" id="59,23" style=""></path><path d="M 307.1 187.1 L 307.1 182.9 L 345.6 182.9" id="59,24" style=""></path><path d="M 305.8 170.6 L 305.8 174.7 L 345.6 174.7" id="64,25" style=""></path><path d="M 305.8 170.6 L 305.8 166.5 L 345.6 166.5" id="64,26" style=""></path><path d="M 275.8 164.4 L 275.8 158.2 L 345.6 158.2" id="65,27" style=""></path><path d="M 273.4 157.2 L 273.4 150.0 L 345.6 150.0" id="66,28" style=""></path><path d="M 294.4 134.5 L 294.4 141.7 L 345.6 141.7" id="69,29" style=""></path><path d="M 305.5 127.3 L 305.5 133.5 L 345.6 133.5" id="68,30" style=""></path><path d="M 335.6 121.2 L 335.6 125.3 L 345.6 125.3" id="67,31" style=""></path><path d="M 335.6 121.2 L 335.6 117.0 L 345.6 117.0" id="67,32" style=""></path><path d="M 327.5 104.7 L 327.5 108.8 L 345.6 108.8" id="71,33" style=""></path><path d="M 327.5 104.7 L 327.5 100.6 L 345.6 100.6" id="71,34" style=""></path><path d="M 337.7 88.2 L 337.7 92.3 L 345.6 92.3" id="72,35" style=""></path><path d="M 337.7 88.2 L 337.7 84.1 L 345.6 84.1" id="72,36" style=""></path><path d="M 223.1 69.7 L 223.1 75.9 L 345.6 75.9" id="76,37" style=""></path><path d="M 314.9 63.5 L 314.9 67.6 L 345.6 67.6" id="75,38" style=""></path><path d="M 314.9 63.5 L 314.9 59.4 L 345.6 59.4" id="75,39" style=""></path><path d="M 320.0 362.1 L 320.0 368.3 L 337.6 368.3" id="41,40" style=""></path><path d="M 158.3 348.7 L 158.3 362.1 L 320.0 362.1" id="45,41" style=""></path><path d="M 300.8 335.3 L 300.8 343.6 L 322.8 343.6" id="44,42" style=""></path><path d="M 300.8 335.3 L 300.8 327.1 L 317.5 327.1" id="44,43" style=""></path><path d="M 158.3 348.7 L 158.3 335.3 L 300.8 335.3" id="45,44" style=""></path><path d="M 156.0 364.7 L 156.0 348.7 L 158.3 348.7" id="46,45" style=""></path><path d="M 155.3 309.2 L 155.3 364.7 L 156.0 364.7" id="63,46" style=""></path><path d="M 312.5 300.3 L 312.5 294.1 L 333.0 294.1" id="48,47" style=""></path><path d="M 258.7 280.0 L 258.7 300.3 L 312.5 300.3" id="55,48" style=""></path><path d="M 319.2 271.5 L 319.2 277.7 L 338.7 277.7" id="50,49" style=""></path><path d="M 275.9 259.6 L 275.9 271.5 L 319.2 271.5" id="54,50" style=""></path><path d="M 329.6 238.5 L 329.6 244.7 L 335.7 244.7" id="52,51" style=""></path><path d="M 318.9 247.8 L 318.9 238.5 L 329.6 238.5" id="53,52" style=""></path><path d="M 275.9 259.6 L 275.9 247.8 L 318.9 247.8" id="54,53" style=""></path><path d="M 258.7 280.0 L 258.7 259.6 L 275.9 259.6" id="55,54" style=""></path><path d="M 201.5 297.3 L 201.5 280.0 L 258.7 280.0" id="56,55" style=""></path><path d="M 195.8 253.8 L 195.8 297.3 L 201.5 297.3" id="62,56" style=""></path><path d="M 291.3 205.6 L 291.3 211.8 L 303.3 211.8" id="58,57" style=""></path><path d="M 277.1 196.3 L 277.1 205.6 L 291.3 205.6" id="60,58" style=""></path><path d="M 277.1 196.3 L 277.1 187.1 L 307.1 187.1" id="60,59" style=""></path><path d="M 241.8 210.2 L 241.8 196.3 L 277.1 196.3" id="61,60" style=""></path><path d="M 195.8 253.8 L 195.8 210.2 L 241.8 210.2" id="62,61" style=""></path><path d="M 155.3 309.2 L 155.3 253.8 L 195.8 253.8" id="63,62" style=""></path><path d="M 49.4 202.3 L 49.4 309.2 L 155.3 309.2" id="78,63" style=""></path><path d="M 275.8 164.4 L 275.8 170.6 L 305.8 170.6" id="65,64" style=""></path><path d="M 273.4 157.2 L 273.4 164.4 L 275.8 164.4" id="66,65" style=""></path><path d="M 271.2 145.9 L 271.2 157.2 L 273.4 157.2" id="70,66" style=""></path><path d="M 305.5 127.3 L 305.5 121.2 L 335.6 121.2" id="68,67" style=""></path><path d="M 294.4 134.5 L 294.4 127.3 L 305.5 127.3" id="69,68" style=""></path><path d="M 271.2 145.9 L 271.2 134.5 L 294.4 134.5" id="70,69" style=""></path><path d="M 179.3 121.2 L 179.3 145.9 L 271.2 145.9" id="74,70" style=""></path><path d="M 281.7 96.4 L 281.7 104.7 L 327.5 104.7" id="73,71" style=""></path><path d="M 281.7 96.4 L 281.7 88.2 L 337.7 88.2" id="73,72" style=""></path><path d="M 179.3 121.2 L 179.3 96.4 L 281.7 96.4" id="74,73" style=""></path><path d="M 124.5 95.4 L 124.5 121.2 L 179.3 121.2" id="77,74" style=""></path><path d="M 223.1 69.7 L 223.1 63.5 L 314.9 63.5" id="76,75" style=""></path><path d="M 124.5 95.4 L 124.5 69.7 L 223.1 69.7" id="77,76" style=""></path><path d="M 49.4 202.3 L 49.4 95.4 L 124.5 95.4" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(88.9%,93.1%,95.4%)" transform="translate(345.629,380.619)"><circle r="3.0"></circle></g><g id="Node-1" style="fill:rgb(46.8%,70.7%,83.5%)" transform="translate(345.629,372.383)"><circle r="3.0"></circle></g><g id="Node-2" style="fill:rgb(28.3%,58.9%,77.2%)" transform="translate(345.629,364.146)"><circle r="3.0"></circle></g><g id="Node-3" style="fill:rgb(7.1%,28.8%,51.9%)" transform="translate(345.629,355.909)"><circle r="3.0"></circle></g><g id="Node-4" style="fill:rgb(99.0%,84.8%,76.6%)" transform="translate(345.629,347.672)"><circle r="3.0"></circle></g><g id="Node-5" style="fill:rgb(98.2%,79.9%,70.4%)" transform="translate(345.629,339.435)"><circle r="3.0"></circle></g><g id="Node-6" style="fill:rgb(70.6%,84.0%,90.9%)" transform="translate(345.629,331.198)"><circle r="3.0"></circle></g><g id="Node-7" style="fill:rgb(97.8%,92.3%,89.0%)" transform="translate(345.629,322.961)"><circle r="3.0"></circle></g><g id="Node-8" style="fill:rgb(7.9%,30.2%,53.8%)" transform="translate(345.629,314.724)"><circle r="3.0"></circle></g><g id="Node-9" style="fill:rgb(14.2%,41.6%,68.3%)" transform="translate(345.629,306.487)"><circle r="3.0"></circle></g><g id="Node-10" style="fill:rgb(13.0%,40.1%,67.5%)" transform="translate(345.629,298.251)"><circle r="3.0"></circle></g><g id="Node-11" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(345.629,290.014)"><circle r="3.0"></circle></g><g id="Node-12" style="fill:rgb(75.9%,86.7%,92.4%)" transform="translate(345.629,281.777)"><circle r="3.0"></circle></g><g id="Node-13" style="fill:rgb(33.3%,62.1%,78.9%)" transform="translate(345.629,273.54)"><circle r="3.0"></circle></g><g id="Node-14" style="fill:rgb(26.0%,57.2%,76.3%)" transform="translate(345.629,265.303)"><circle r="3.0"></circle></g><g id="Node-15" style="fill:rgb(84.1%,90.8%,94.5%)" transform="translate(345.629,257.066)"><circle r="3.0"></circle></g><g id="Node-16" style="fill:rgb(92.8%,94.9%,96.1%)" transform="translate(345.629,248.829)"><circle r="3.0"></circle></g><g id="Node-17" style="fill:rgb(50.6%,73.0%,84.8%)" transform="translate(345.629,240.592)"><circle r="3.0"></circle></g><g id="Node-18" style="fill:rgb(27.3%,58.3%,76.8%)" transform="translate(345.629,232.355)"><circle r="3.0"></circle></g><g id="Node-19" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(345.629,224.118)"><circle r="3.0"></circle></g><g id="Node-20" style="fill:rgb(22.7%,53.0%,74.1%)" transform="translate(345.629,215.882)"><circle r="3.0"></circle></g><g id="Node-21" style="fill:rgb(89.4%,93.3%,95.5%)" transform="translate(345.629,207.645)"><circle r="3.0"></circle></g><g id="Node-22" style="fill:rgb(15.0%,42.8%,68.9%)" transform="translate(345.629,199.408)"><circle r="3.0"></circle></g><g id="Node-23" style="fill:rgb(31.9%,61.2%,78.4%)" transform="translate(345.629,191.171)"><circle r="3.0"></circle></g><g id="Node-24" style="fill:rgb(97.1%,73.2%,61.9%)" transform="translate(345.629,182.934)"><circle r="3.0"></circle></g><g id="Node-25" style="fill:rgb(19.7%,48.9%,72.0%)" transform="translate(345.629,174.697)"><circle r="3.0"></circle></g><g id="Node-26" style="fill:rgb(62.3%,79.8%,88.5%)" transform="translate(345.629,166.46)"><circle r="3.0"></circle></g><g id="Node-27" style="fill:rgb(98.7%,88.1%,81.8%)" transform="translate(345.629,158.223)"><circle r="3.0"></circle></g><g id="Node-28" style="fill:rgb(8.0%,30.4%,54.2%)" transform="translate(345.629,149.986)"><circle r="3.0"></circle></g><g id="Node-29" style="fill:rgb(21.6%,51.4%,73.3%)" transform="translate(345.629,141.749)"><circle r="3.0"></circle></g><g id="Node-30" style="fill:rgb(23.7%,54.3%,74.7%)" transform="translate(345.629,133.513)"><circle r="3.0"></circle></g><g id="Node-31" style="fill:rgb(53.1%,74.6%,85.7%)" transform="translate(345.629,125.276)"><circle r="3.0"></circle></g><g id="Node-32" style="fill:rgb(28.5%,59.0%,77.2%)" transform="translate(345.629,117.039)"><circle r="3.0"></circle></g><g id="Node-33" style="fill:rgb(95.9%,66.0%,52.6%)" transform="translate(345.629,108.802)"><circle r="3.0"></circle></g><g id="Node-34" style="fill:rgb(87.0%,44.7%,35.6%)" transform="translate(345.629,100.565)"><circle r="3.0"></circle></g><g id="Node-35" style="fill:rgb(86.6%,43.8%,34.9%)" transform="translate(345.629,92.3281)"><circle r="3.0"></circle></g><g id="Node-36" style="fill:rgb(81.4%,32.7%,27.9%)" transform="translate(345.629,84.0912)"><circle r="3.0"></circle></g><g id="Node-37" style="fill:rgb(22.3%,52.3%,73.8%)" transform="translate(345.629,75.8543)"><circle r="3.0"></circle></g><g id="Node-38" style="fill:rgb(92.2%,94.6%,96.0%)" transform="translate(345.629,67.6174)"><circle r="3.0"></circle></g><g id="Node-39" style="fill:rgb(43.5%,68.6%,82.4%)" transform="translate(345.629,59.3805)"><circle r="3.0"></circle></g><g id="Node-40" style="fill:rgb(33.4%,62.2%,78.9%)" transform="translate(337.601,368.264)"><circle r="3.0"></circle></g><g id="Node-41" style="fill:rgb(21.5%,51.3%,73.2%)" transform="translate(319.952,362.086)"><circle r="3.0"></circle></g><g id="Node-42" style="fill:rgb(98.8%,88.0%,81.7%)" transform="translate(322.756,343.553)"><circle r="3.0"></circle></g><g id="Node-43" style="fill:rgb(93.4%,95.2%,96.2%)" transform="translate(317.506,327.08)"><circle r="3.0"></circle></g><g id="Node-44" style="fill:rgb(97.1%,95.6%,94.7%)" transform="translate(300.822,335.317)"><circle r="3.0"></circle></g><g id="Node-45" style="fill:rgb(71.6%,84.6%,91.2%)" transform="translate(158.285,348.701)"><circle r="3.0"></circle></g><g id="Node-46" style="fill:rgb(71.7%,84.6%,91.2%)" transform="translate(155.992,364.66)"><circle r="3.0"></circle></g><g id="Node-47" style="fill:rgb(9.1%,32.6%,57.2%)" transform="translate(333.041,294.132)"><circle r="3.0"></circle></g><g id="Node-48" style="fill:rgb(14.7%,42.4%,68.7%)" transform="translate(312.5,300.31)"><circle r="3.0"></circle></g><g id="Node-49" style="fill:rgb(54.9%,75.8%,86.3%)" transform="translate(338.701,277.658)"><circle r="3.0"></circle></g><g id="Node-50" style="fill:rgb(43.5%,68.5%,82.3%)" transform="translate(319.22,271.481)"><circle r="3.0"></circle></g><g id="Node-51" style="fill:rgb(69.3%,83.4%,90.5%)" transform="translate(335.706,244.711)"><circle r="3.0"></circle></g><g id="Node-52" style="fill:rgb(61.1%,79.2%,88.2%)" transform="translate(329.622,238.533)"><circle r="3.0"></circle></g><g id="Node-53" style="fill:rgb(65.3%,81.3%,89.3%)" transform="translate(318.947,247.8)"><circle r="3.0"></circle></g><g id="Node-54" style="fill:rgb(47.4%,71.0%,83.7%)" transform="translate(275.92,259.64)"><circle r="3.0"></circle></g><g id="Node-55" style="fill:rgb(41.0%,66.9%,81.5%)" transform="translate(258.669,279.975)"><circle r="3.0"></circle></g><g id="Node-56" style="fill:rgb(62.5%,79.9%,88.5%)" transform="translate(201.457,297.35)"><circle r="3.0"></circle></g><g id="Node-57" style="fill:rgb(61.0%,79.2%,88.1%)" transform="translate(303.348,211.763)"><circle r="3.0"></circle></g><g id="Node-58" style="fill:rgb(61.5%,79.4%,88.3%)" transform="translate(291.309,205.585)"><circle r="3.0"></circle></g><g id="Node-59" style="fill:rgb(83.9%,90.7%,94.5%)" transform="translate(307.113,187.052)"><circle r="3.0"></circle></g><g id="Node-60" style="fill:rgb(75.1%,86.3%,92.2%)" transform="translate(277.115,196.319)"><circle r="3.0"></circle></g><g id="Node-61" style="fill:rgb(91.1%,94.1%,95.8%)" transform="translate(241.796,210.219)"><circle r="3.0"></circle></g><g id="Node-62" style="fill:rgb(66.9%,82.1%,89.8%)" transform="translate(195.8,253.784)"><circle r="3.0"></circle></g><g id="Node-63" style="fill:rgb(71.7%,84.6%,91.2%)" transform="translate(155.334,309.222)"><circle r="3.0"></circle></g><g id="Node-64" style="fill:rgb(43.3%,68.4%,82.3%)" transform="translate(305.808,170.579)"><circle r="3.0"></circle></g><g id="Node-65" style="fill:rgb(52.4%,74.2%,85.4%)" transform="translate(275.788,164.401)"><circle r="3.0"></circle></g><g id="Node-66" style="fill:rgb(49.9%,72.6%,84.6%)" transform="translate(273.388,157.194)"><circle r="3.0"></circle></g><g id="Node-67" style="fill:rgb(39.9%,66.3%,81.1%)" transform="translate(335.555,121.157)"><circle r="3.0"></circle></g><g id="Node-68" style="fill:rgb(34.4%,62.8%,79.3%)" transform="translate(305.5,127.335)"><circle r="3.0"></circle></g><g id="Node-69" style="fill:rgb(36.3%,64.0%,79.9%)" transform="translate(294.439,134.542)"><circle r="3.0"></circle></g><g id="Node-70" style="fill:rgb(49.8%,72.5%,84.5%)" transform="translate(271.184,145.868)"><circle r="3.0"></circle></g><g id="Node-71" style="fill:rgb(92.5%,57.4%,45.4%)" transform="translate(327.531,104.683)"><circle r="3.0"></circle></g><g id="Node-72" style="fill:rgb(85.1%,40.3%,32.2%)" transform="translate(337.655,88.2097)"><circle r="3.0"></circle></g><g id="Node-73" style="fill:rgb(96.0%,66.5%,53.3%)" transform="translate(281.684,96.4466)"><circle r="3.0"></circle></g><g id="Node-74" style="fill:rgb(86.6%,92.0%,95.0%)" transform="translate(179.279,121.157)"><circle r="3.0"></circle></g><g id="Node-75" style="fill:rgb(70.9%,84.2%,90.9%)" transform="translate(314.868,63.499)"><circle r="3.0"></circle></g><g id="Node-76" style="fill:rgb(60.6%,78.9%,88.0%)" transform="translate(223.076,69.6767)"><circle r="3.0"></circle></g><g id="Node-77" style="fill:rgb(78.0%,87.8%,93.0%)" transform="translate(124.536,95.417)"><circle r="3.0"></circle></g><g id="Node-78" style="fill:rgb(75.4%,86.5%,92.2%)" transform="translate(49.371,202.32)"><circle r="3.0"></circle></g></g></g></g><g transform="translate(197.5,47.0)"><text x="-90.24399999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral trait1</text></g></g><g class="toyplot-coordinates-Numberline" id="t68279b7efa294252aad7cb0e8cb6391e"><clipPath id="taf2bd587e8154eadaf7bb447ddfaba7a"><rect x="0" y="-10.0" width="195.0" height="20.0"></rect></clipPath><g clip-path="url(#taf2bd587e8154eadaf7bb447ddfaba7a)" transform="translate(384.0,105.0)rotate(90.0)"><g class="toyplot-color-Map" id="td5d884bb62ac45d4bb4206a1dcdcc5b4"><defs><linearGradient id="t230a67cae89e4d2e8466e7925c8169b2" x1="0.0" x2="195.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015872"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031744"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904762"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206349"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507936"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809525"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111112"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412698"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714285"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015872"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317462"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.1904761904761905"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920637"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222224"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.25396825396825395"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142857"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.3333333333333334"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.380952380952381"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047616"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285714"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206349"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666669"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396826"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857142"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.761904761904762"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777777"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507938"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698412"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428571"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.873015873015873"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619047"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079365"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539681"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269841"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="0.0" y="-5.0" width="195.0" height="10" style="fill:url(#t230a67cae89e4d2e8466e7925c8169b2);stroke:none;stroke-width:1.0"></rect></g></g></g><g class="toyplot-mark-Text" id="td11f262b8cf64a869efe08b52ee4d951"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(384.0,90.0)"><text x="-10.338000000000001" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">-0.8</text></g></g></g><g class="toyplot-mark-Text" id="t9e160ff18b094e4985e96d9b248e5655"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(384.0,320.0)"><text x="-8.340000000000002" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">3.1</text></g></g></g><g class="toyplot-coordinates-Cartesian" id="t634a574e12f246728025b6a4db007e2c"><clipPath id="t77b29c6144254d099ef4ae8a5b52b335"><rect x="445.0" y="70.11946902654864" width="305.0" height="330.0"></rect></clipPath><g clip-path="url(#t77b29c6144254d099ef4ae8a5b52b335)"></g><g class="toyplot-coordinates-Axis" id="t1021c548eb3e4b488b4c2618e36e8942" transform="translate(445.0,400.11946902654864)"><line x1="4.3710191082802865" y1="0" x2="300.6289808917197" y2="0" style=""></line><g><line x1="4.371019108280331" y1="0" x2="4.371019108280331" y2="-5.0" style=""></line><line x1="103.12367303609346" y1="0" x2="103.12367303609346" y2="-5.0" style=""></line><line x1="201.8763269639066" y1="0" x2="201.8763269639066" y2="-5.0" style=""></line><line x1="300.6289808917197" y1="0" x2="300.6289808917197" y2="-5.0" style=""></line></g><g><g transform="translate(4.371019108280331,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(103.12367303609346,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(201.8763269639066,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(300.6289808917197,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t2ac2ff717d6c4fd7a1760992f03631a7"><clipPath id="t9724dadc7a9b49ed8d640cc8b5682621"><rect x="435.0" y="45.0" width="325.0" height="350.0"></rect></clipPath><g clip-path="url(#t9724dadc7a9b49ed8d640cc8b5682621)"><g class="toytree-mark-Toytree" id="t623691d642eb4f509d51c04e7ed3e8d0"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 556.0 364.7 L 556.0 380.6 L 745.6 380.6" id="46,0" style=""></path><path d="M 737.6 368.3 L 737.6 372.4 L 745.6 372.4" id="40,1" style=""></path><path d="M 737.6 368.3 L 737.6 364.1 L 745.6 364.1" id="40,2" style=""></path><path d="M 720.0 362.1 L 720.0 355.9 L 745.6 355.9" id="41,3" style=""></path><path d="M 722.8 343.6 L 722.8 347.7 L 745.6 347.7" id="42,4" style=""></path><path d="M 722.8 343.6 L 722.8 339.4 L 745.6 339.4" id="42,5" style=""></path><path d="M 717.5 327.1 L 717.5 331.2 L 745.6 331.2" id="43,6" style=""></path><path d="M 717.5 327.1 L 717.5 323.0 L 745.6 323.0" id="43,7" style=""></path><path d="M 601.5 297.3 L 601.5 314.7 L 745.6 314.7" id="56,8" style=""></path><path d="M 712.5 300.3 L 712.5 306.5 L 745.6 306.5" id="48,9" style=""></path><path d="M 733.0 294.1 L 733.0 298.3 L 745.6 298.3" id="47,10" style=""></path><path d="M 733.0 294.1 L 733.0 290.0 L 745.6 290.0" id="47,11" style=""></path><path d="M 738.7 277.7 L 738.7 281.8 L 745.6 281.8" id="49,12" style=""></path><path d="M 738.7 277.7 L 738.7 273.5 L 745.6 273.5" id="49,13" style=""></path><path d="M 719.2 271.5 L 719.2 265.3 L 745.6 265.3" id="50,14" style=""></path><path d="M 718.9 247.8 L 718.9 257.1 L 745.6 257.1" id="53,15" style=""></path><path d="M 735.7 244.7 L 735.7 248.8 L 745.6 248.8" id="51,16" style=""></path><path d="M 735.7 244.7 L 735.7 240.6 L 745.6 240.6" id="51,17" style=""></path><path d="M 729.6 238.5 L 729.6 232.4 L 745.6 232.4" id="52,18" style=""></path><path d="M 641.8 210.2 L 641.8 224.1 L 745.6 224.1" id="61,19" style=""></path><path d="M 703.3 211.8 L 703.3 215.9 L 745.6 215.9" id="57,20" style=""></path><path d="M 703.3 211.8 L 703.3 207.6 L 745.6 207.6" id="57,21" style=""></path><path d="M 691.3 205.6 L 691.3 199.4 L 745.6 199.4" id="58,22" style=""></path><path d="M 707.1 187.1 L 707.1 191.2 L 745.6 191.2" id="59,23" style=""></path><path d="M 707.1 187.1 L 707.1 182.9 L 745.6 182.9" id="59,24" style=""></path><path d="M 705.8 170.6 L 705.8 174.7 L 745.6 174.7" id="64,25" style=""></path><path d="M 705.8 170.6 L 705.8 166.5 L 745.6 166.5" id="64,26" style=""></path><path d="M 675.8 164.4 L 675.8 158.2 L 745.6 158.2" id="65,27" style=""></path><path d="M 673.4 157.2 L 673.4 150.0 L 745.6 150.0" id="66,28" style=""></path><path d="M 694.4 134.5 L 694.4 141.7 L 745.6 141.7" id="69,29" style=""></path><path d="M 705.5 127.3 L 705.5 133.5 L 745.6 133.5" id="68,30" style=""></path><path d="M 735.6 121.2 L 735.6 125.3 L 745.6 125.3" id="67,31" style=""></path><path d="M 735.6 121.2 L 735.6 117.0 L 745.6 117.0" id="67,32" style=""></path><path d="M 727.5 104.7 L 727.5 108.8 L 745.6 108.8" id="71,33" style=""></path><path d="M 727.5 104.7 L 727.5 100.6 L 745.6 100.6" id="71,34" style=""></path><path d="M 737.7 88.2 L 737.7 92.3 L 745.6 92.3" id="72,35" style=""></path><path d="M 737.7 88.2 L 737.7 84.1 L 745.6 84.1" id="72,36" style=""></path><path d="M 623.1 69.7 L 623.1 75.9 L 745.6 75.9" id="76,37" style=""></path><path d="M 714.9 63.5 L 714.9 67.6 L 745.6 67.6" id="75,38" style=""></path><path d="M 714.9 63.5 L 714.9 59.4 L 745.6 59.4" id="75,39" style=""></path><path d="M 720.0 362.1 L 720.0 368.3 L 737.6 368.3" id="41,40" style=""></path><path d="M 558.3 348.7 L 558.3 362.1 L 720.0 362.1" id="45,41" style=""></path><path d="M 700.8 335.3 L 700.8 343.6 L 722.8 343.6" id="44,42" style=""></path><path d="M 700.8 335.3 L 700.8 327.1 L 717.5 327.1" id="44,43" style=""></path><path d="M 558.3 348.7 L 558.3 335.3 L 700.8 335.3" id="45,44" style=""></path><path d="M 556.0 364.7 L 556.0 348.7 L 558.3 348.7" id="46,45" style=""></path><path d="M 555.3 309.2 L 555.3 364.7 L 556.0 364.7" id="63,46" style=""></path><path d="M 712.5 300.3 L 712.5 294.1 L 733.0 294.1" id="48,47" style=""></path><path d="M 658.7 280.0 L 658.7 300.3 L 712.5 300.3" id="55,48" style=""></path><path d="M 719.2 271.5 L 719.2 277.7 L 738.7 277.7" id="50,49" style=""></path><path d="M 675.9 259.6 L 675.9 271.5 L 719.2 271.5" id="54,50" style=""></path><path d="M 729.6 238.5 L 729.6 244.7 L 735.7 244.7" id="52,51" style=""></path><path d="M 718.9 247.8 L 718.9 238.5 L 729.6 238.5" id="53,52" style=""></path><path d="M 675.9 259.6 L 675.9 247.8 L 718.9 247.8" id="54,53" style=""></path><path d="M 658.7 280.0 L 658.7 259.6 L 675.9 259.6" id="55,54" style=""></path><path d="M 601.5 297.3 L 601.5 280.0 L 658.7 280.0" id="56,55" style=""></path><path d="M 595.8 253.8 L 595.8 297.3 L 601.5 297.3" id="62,56" style=""></path><path d="M 691.3 205.6 L 691.3 211.8 L 703.3 211.8" id="58,57" style=""></path><path d="M 677.1 196.3 L 677.1 205.6 L 691.3 205.6" id="60,58" style=""></path><path d="M 677.1 196.3 L 677.1 187.1 L 707.1 187.1" id="60,59" style=""></path><path d="M 641.8 210.2 L 641.8 196.3 L 677.1 196.3" id="61,60" style=""></path><path d="M 595.8 253.8 L 595.8 210.2 L 641.8 210.2" id="62,61" style=""></path><path d="M 555.3 309.2 L 555.3 253.8 L 595.8 253.8" id="63,62" style=""></path><path d="M 449.4 202.3 L 449.4 309.2 L 555.3 309.2" id="78,63" style=""></path><path d="M 675.8 164.4 L 675.8 170.6 L 705.8 170.6" id="65,64" style=""></path><path d="M 673.4 157.2 L 673.4 164.4 L 675.8 164.4" id="66,65" style=""></path><path d="M 671.2 145.9 L 671.2 157.2 L 673.4 157.2" id="70,66" style=""></path><path d="M 705.5 127.3 L 705.5 121.2 L 735.6 121.2" id="68,67" style=""></path><path d="M 694.4 134.5 L 694.4 127.3 L 705.5 127.3" id="69,68" style=""></path><path d="M 671.2 145.9 L 671.2 134.5 L 694.4 134.5" id="70,69" style=""></path><path d="M 579.3 121.2 L 579.3 145.9 L 671.2 145.9" id="74,70" style=""></path><path d="M 681.7 96.4 L 681.7 104.7 L 727.5 104.7" id="73,71" style=""></path><path d="M 681.7 96.4 L 681.7 88.2 L 737.7 88.2" id="73,72" style=""></path><path d="M 579.3 121.2 L 579.3 96.4 L 681.7 96.4" id="74,73" style=""></path><path d="M 524.5 95.4 L 524.5 121.2 L 579.3 121.2" id="77,74" style=""></path><path d="M 623.1 69.7 L 623.1 63.5 L 714.9 63.5" id="76,75" style=""></path><path d="M 524.5 95.4 L 524.5 69.7 L 623.1 69.7" id="77,76" style=""></path><path d="M 449.4 202.3 L 449.4 95.4 L 524.5 95.4" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(95.8%,65.3%,51.8%)" transform="translate(745.629,380.619)"><circle r="3.0"></circle></g><g id="Node-1" style="fill:rgb(59.7%,78.5%,87.8%)" transform="translate(745.629,372.383)"><circle r="3.0"></circle></g><g id="Node-2" style="fill:rgb(85.1%,91.3%,94.7%)" transform="translate(745.629,364.146)"><circle r="3.0"></circle></g><g id="Node-3" style="fill:rgb(98.3%,90.0%,85.1%)" transform="translate(745.629,355.909)"><circle r="3.0"></circle></g><g id="Node-4" style="fill:rgb(98.6%,82.2%,73.4%)" transform="translate(745.629,347.672)"><circle r="3.0"></circle></g><g id="Node-5" style="fill:rgb(87.2%,92.3%,95.1%)" transform="translate(745.629,339.435)"><circle r="3.0"></circle></g><g id="Node-6" style="fill:rgb(39.4%,65.9%,81.0%)" transform="translate(745.629,331.198)"><circle r="3.0"></circle></g><g id="Node-7" style="fill:rgb(29.5%,59.7%,77.6%)" transform="translate(745.629,322.961)"><circle r="3.0"></circle></g><g id="Node-8" style="fill:rgb(5.4%,25.5%,47.3%)" transform="translate(745.629,314.724)"><circle r="3.0"></circle></g><g id="Node-9" style="fill:rgb(32.3%,61.5%,78.5%)" transform="translate(745.629,306.487)"><circle r="3.0"></circle></g><g id="Node-10" style="fill:rgb(82.8%,90.2%,94.3%)" transform="translate(745.629,298.251)"><circle r="3.0"></circle></g><g id="Node-11" style="fill:rgb(50.4%,72.9%,84.7%)" transform="translate(745.629,290.014)"><circle r="3.0"></circle></g><g id="Node-12" style="fill:rgb(70.8%,84.1%,90.9%)" transform="translate(745.629,281.777)"><circle r="3.0"></circle></g><g id="Node-13" style="fill:rgb(69.1%,83.3%,90.5%)" transform="translate(745.629,273.54)"><circle r="3.0"></circle></g><g id="Node-14" style="fill:rgb(23.4%,53.9%,74.5%)" transform="translate(745.629,265.303)"><circle r="3.0"></circle></g><g id="Node-15" style="fill:rgb(70.3%,83.9%,90.8%)" transform="translate(745.629,257.066)"><circle r="3.0"></circle></g><g id="Node-16" style="fill:rgb(87.5%,92.4%,95.1%)" transform="translate(745.629,248.829)"><circle r="3.0"></circle></g><g id="Node-17" style="fill:rgb(74.3%,85.9%,91.9%)" transform="translate(745.629,240.592)"><circle r="3.0"></circle></g><g id="Node-18" style="fill:rgb(71.8%,84.7%,91.2%)" transform="translate(745.629,232.355)"><circle r="3.0"></circle></g><g id="Node-19" style="fill:rgb(97.4%,75.1%,64.3%)" transform="translate(745.629,224.118)"><circle r="3.0"></circle></g><g id="Node-20" style="fill:rgb(53.7%,75.0%,85.8%)" transform="translate(745.629,215.882)"><circle r="3.0"></circle></g><g id="Node-21" style="fill:rgb(25.5%,56.6%,76.0%)" transform="translate(745.629,207.645)"><circle r="3.0"></circle></g><g id="Node-22" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(745.629,199.408)"><circle r="3.0"></circle></g><g id="Node-23" style="fill:rgb(90.7%,94.0%,95.7%)" transform="translate(745.629,191.171)"><circle r="3.0"></circle></g><g id="Node-24" style="fill:rgb(92.5%,94.8%,96.1%)" transform="translate(745.629,182.934)"><circle r="3.0"></circle></g><g id="Node-25" style="fill:rgb(22.5%,52.6%,73.9%)" transform="translate(745.629,174.697)"><circle r="3.0"></circle></g><g id="Node-26" style="fill:rgb(25.0%,56.0%,75.6%)" transform="translate(745.629,166.46)"><circle r="3.0"></circle></g><g id="Node-27" style="fill:rgb(87.2%,45.2%,36.0%)" transform="translate(745.629,158.223)"><circle r="3.0"></circle></g><g id="Node-28" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(745.629,149.986)"><circle r="3.0"></circle></g><g id="Node-29" style="fill:rgb(98.0%,78.9%,69.1%)" transform="translate(745.629,141.749)"><circle r="3.0"></circle></g><g id="Node-30" style="fill:rgb(97.7%,77.0%,66.7%)" transform="translate(745.629,133.513)"><circle r="3.0"></circle></g><g id="Node-31" style="fill:rgb(99.2%,86.0%,78.2%)" transform="translate(745.629,125.276)"><circle r="3.0"></circle></g><g id="Node-32" style="fill:rgb(97.7%,93.1%,90.4%)" transform="translate(745.629,117.039)"><circle r="3.0"></circle></g><g id="Node-33" style="fill:rgb(83.1%,36.0%,29.4%)" transform="translate(745.629,108.802)"><circle r="3.0"></circle></g><g id="Node-34" style="fill:rgb(77.8%,25.3%,24.4%)" transform="translate(745.629,100.565)"><circle r="3.0"></circle></g><g id="Node-35" style="fill:rgb(43.8%,1.1%,12.7%)" transform="translate(745.629,92.3281)"><circle r="3.0"></circle></g><g id="Node-36" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(745.629,84.0912)"><circle r="3.0"></circle></g><g id="Node-37" style="fill:rgb(50.5%,73.0%,84.8%)" transform="translate(745.629,75.8543)"><circle r="3.0"></circle></g><g id="Node-38" style="fill:rgb(97.3%,94.7%,93.1%)" transform="translate(745.629,67.6174)"><circle r="3.0"></circle></g><g id="Node-39" style="fill:rgb(97.4%,94.2%,92.3%)" transform="translate(745.629,59.3805)"><circle r="3.0"></circle></g><g id="Node-40" style="fill:rgb(77.5%,87.5%,92.8%)" transform="translate(737.601,368.264)"><circle r="3.0"></circle></g><g id="Node-41" style="fill:rgb(90.0%,93.6%,95.6%)" transform="translate(719.952,362.086)"><circle r="3.0"></circle></g><g id="Node-42" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(722.756,343.553)"><circle r="3.0"></circle></g><g id="Node-43" style="fill:rgb(55.6%,76.2%,86.5%)" transform="translate(717.506,327.08)"><circle r="3.0"></circle></g><g id="Node-44" style="fill:rgb(76.0%,86.8%,92.4%)" transform="translate(700.822,335.317)"><circle r="3.0"></circle></g><g id="Node-45" style="fill:rgb(86.0%,91.7%,94.9%)" transform="translate(558.285,348.701)"><circle r="3.0"></circle></g><g id="Node-46" style="fill:rgb(86.1%,91.8%,94.9%)" transform="translate(555.992,364.66)"><circle r="3.0"></circle></g><g id="Node-47" style="fill:rgb(64.7%,81.1%,89.2%)" transform="translate(733.041,294.132)"><circle r="3.0"></circle></g><g id="Node-48" style="fill:rgb(55.3%,76.0%,86.4%)" transform="translate(712.5,300.31)"><circle r="3.0"></circle></g><g id="Node-49" style="fill:rgb(67.4%,82.4%,89.9%)" transform="translate(738.701,277.658)"><circle r="3.0"></circle></g><g id="Node-50" style="fill:rgb(51.7%,73.7%,85.1%)" transform="translate(719.22,271.481)"><circle r="3.0"></circle></g><g id="Node-51" style="fill:rgb(79.8%,88.7%,93.5%)" transform="translate(735.706,244.711)"><circle r="3.0"></circle></g><g id="Node-52" style="fill:rgb(76.1%,86.8%,92.5%)" transform="translate(729.622,238.533)"><circle r="3.0"></circle></g><g id="Node-53" style="fill:rgb(72.6%,85.1%,91.4%)" transform="translate(718.947,247.8)"><circle r="3.0"></circle></g><g id="Node-54" style="fill:rgb(62.2%,79.8%,88.5%)" transform="translate(675.92,259.64)"><circle r="3.0"></circle></g><g id="Node-55" style="fill:rgb(61.8%,79.6%,88.4%)" transform="translate(658.669,279.975)"><circle r="3.0"></circle></g><g id="Node-56" style="fill:rgb(67.0%,82.2%,89.8%)" transform="translate(601.457,297.35)"><circle r="3.0"></circle></g><g id="Node-57" style="fill:rgb(40.7%,66.8%,81.4%)" transform="translate(703.348,211.763)"><circle r="3.0"></circle></g><g id="Node-58" style="fill:rgb(41.7%,67.4%,81.7%)" transform="translate(691.309,205.585)"><circle r="3.0"></circle></g><g id="Node-59" style="fill:rgb(83.1%,90.3%,94.3%)" transform="translate(707.113,187.052)"><circle r="3.0"></circle></g><g id="Node-60" style="fill:rgb(61.8%,79.6%,88.4%)" transform="translate(677.115,196.319)"><circle r="3.0"></circle></g><g id="Node-61" style="fill:rgb(78.2%,87.9%,93.1%)" transform="translate(641.796,210.219)"><circle r="3.0"></circle></g><g id="Node-62" style="fill:rgb(70.5%,84.0%,90.8%)" transform="translate(595.8,253.784)"><circle r="3.0"></circle></g><g id="Node-63" style="fill:rgb(86.0%,91.7%,94.9%)" transform="translate(555.334,309.222)"><circle r="3.0"></circle></g><g id="Node-64" style="fill:rgb(61.6%,79.4%,88.3%)" transform="translate(705.808,170.579)"><circle r="3.0"></circle></g><g id="Node-65" style="fill:rgb(97.4%,94.3%,92.5%)" transform="translate(675.788,164.401)"><circle r="3.0"></circle></g><g id="Node-66" style="fill:rgb(97.6%,93.5%,91.0%)" transform="translate(673.388,157.194)"><circle r="3.0"></circle></g><g id="Node-67" style="fill:rgb(98.5%,89.2%,83.7%)" transform="translate(735.555,121.157)"><circle r="3.0"></circle></g><g id="Node-68" style="fill:rgb(98.9%,87.2%,80.4%)" transform="translate(705.5,127.335)"><circle r="3.0"></circle></g><g id="Node-69" style="fill:rgb(98.7%,88.2%,82.0%)" transform="translate(694.439,134.542)"><circle r="3.0"></circle></g><g id="Node-70" style="fill:rgb(97.7%,92.8%,89.9%)" transform="translate(671.184,145.868)"><circle r="3.0"></circle></g><g id="Node-71" style="fill:rgb(80.0%,29.9%,26.5%)" transform="translate(727.531,104.683)"><circle r="3.0"></circle></g><g id="Node-72" style="fill:rgb(45.1%,1.5%,12.9%)" transform="translate(737.655,88.2097)"><circle r="3.0"></circle></g><g id="Node-73" style="fill:rgb(78.0%,25.9%,24.6%)" transform="translate(681.684,96.4466)"><circle r="3.0"></circle></g><g id="Node-74" style="fill:rgb(98.8%,83.2%,74.6%)" transform="translate(579.279,121.157)"><circle r="3.0"></circle></g><g id="Node-75" style="fill:rgb(97.2%,95.5%,94.5%)" transform="translate(714.868,63.499)"><circle r="3.0"></circle></g><g id="Node-76" style="fill:rgb(90.1%,93.7%,95.6%)" transform="translate(623.076,69.6767)"><circle r="3.0"></circle></g><g id="Node-77" style="fill:rgb(97.7%,93.0%,90.2%)" transform="translate(524.536,95.417)"><circle r="3.0"></circle></g><g id="Node-78" style="fill:rgb(95.4%,96.2%,96.6%)" transform="translate(449.371,202.32)"><circle r="3.0"></circle></g></g></g></g><g transform="translate(597.5,47.0)"><text x="-90.24399999999999" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral trait2</text></g></g><g class="toyplot-coordinates-Numberline" id="tf82aa9d982c247f780e7785d326a952a"><clipPath id="tf69c87229b874d38a298688f342a3ec9"><rect x="0" y="-10.0" width="195.0" height="20.0"></rect></clipPath><g clip-path="url(#tf69c87229b874d38a298688f342a3ec9)" transform="translate(784.0,105.0)rotate(90.0)"><g class="toyplot-color-Map" id="t9d979c62245149c19298588466de5b6f"><defs><linearGradient id="t4fc0885eb88d478d936ca729ec49d3ab" x1="0.0" x2="195.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015872"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031744"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.047619047619047616"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206349"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507936"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809523"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.1111111111111111"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412698"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714285"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015872"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.1746031746031746"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619052"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920637"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222224"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.2380952380952381"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873016"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603175"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.3333333333333334"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936517"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238104"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904762"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.4920634920634921"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825398"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015873"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746033"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.634920634920635"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666669"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396826"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857142"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587303"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047621"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777779"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507938"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238096"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698414"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428573"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619049"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079365"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809524"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539681"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="0.0" y="-5.0" width="195.0" height="10" style="fill:url(#t4fc0885eb88d478d936ca729ec49d3ab);stroke:none;stroke-width:1.0"></rect></g></g></g><g class="toyplot-mark-Text" id="t6028aed15a024d84a6d6fd0c918cfa74"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(784.0,90.0)"><text x="-10.338000000000001" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">-2.3</text></g></g></g><g class="toyplot-mark-Text" id="t949d0bdd38d840858705f8f23b16b51e"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(784.0,320.0)"><text x="-8.340000000000002" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">2.0</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf58dc91efec34f559ea32bd888b0c3f7";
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
        })(modules["toyplot.coordinates.Axis"],"t741caf0e6ae3409a9ba171ef0afe024f",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.044262295081967336, "min": -3.044262295081968}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 305.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1021c548eb3e4b488b4c2618e36e8942",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.044262295081967336, "min": -3.044262295081968}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 305.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


These colors show conditional means, not known historical values. Exact tips have zero conditional variance. The root also has zero process variance under the model's deterministic-root convention, even when its value was estimated. This **does not mean the root estimate has no sampling uncertainty**: the returned covariance conditions on estimated root and evolutionary parameters, rather than integrating their uncertainty.

### Joint uncertainty is more than two error bars

Choose an internal node close to the root and examine its two-dimensional uncertainty. The ellipse below contains 95% probability under its fitted conditional Gaussian distribution. The gray rectangle combines the separate 95% marginal intervals; it is not automatically a 95% joint region. The simulated ancestral value was withheld from fitting, and is shown only as an illustration of what reconstruction is trying to recover.


```python
node = max(tree[tree.ntips:-1], key=lambda item: item.height)
mean = ancestral["data"].loc[node.idx, ["trait1_anc", "trait2_anc"]].to_numpy()
covariance = ancestral["node_covariance"][node.idx].to_numpy()
eigenvalues, eigenvectors = np.linalg.eigh(covariance)
angles = np.linspace(0.0, 2 * np.pi, 200)
circle = np.vstack([np.cos(angles), np.sin(angles)])
ellipse = mean[:, None] + eigenvectors @ (
    np.sqrt(chi2.ppf(0.95, 2) * eigenvalues)[:, None] * circle
)
se = np.sqrt(np.diag(covariance))
low, high = mean - 1.96 * se, mean + 1.96 * se

canvas = toyplot.Canvas(width=740, height=430)
axes = canvas.cartesian(bounds=(75, 680, 55, 345), xlabel="Trait 1", ylabel="Trait 2")
axes.plot(ellipse[0], ellipse[1], color="darkcyan", style={"stroke-width": 2})
axes.plot(
    [low[0], high[0], high[0], low[0], low[0]],
    [low[1], low[1], high[1], high[1], low[1]],
    color="gray", style={"stroke-dasharray": "4,3"},
)
axes.scatterplot(mean[0], mean[1], color="darkcyan", size=9)
axes.scatterplot(truth.loc[node.idx, "trait1"], truth.loc[node.idx, "trait2"],
                 color="salmon", marker="^", size=11)
canvas.text(370, 25, f"Node {node.idx}: conditional uncertainty in a trait combination")
canvas.text(370, 395, "Teal: fitted mean and joint 95% ellipse; salmon: simulated ancestor");
```


<div class="toyplot" id="t184f24a9bcdd4cb890896a7a557e1bc3" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="740.0px" height="430.0px" viewBox="0 0 740.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf60ff0088e2e4662af4deeff55acc749"><g class="toyplot-coordinates-Cartesian" id="t228228c208934089823a18c96e08f44c"><clipPath id="td22bc59f36ea4832a52315194bcb661c"><rect x="65.0" y="45.0" width="625.0" height="310.0"></rect></clipPath><g clip-path="url(#td22bc59f36ea4832a52315194bcb661c)"><g class="toyplot-mark-Plot" style="fill:none;stroke-width:2" id="t3154b56db5704c558c6327b790b39e6c"><g class="toyplot-Series"><path d="M 533.292574353339 291.4296340779122 L 525.6694164387073 294.9369568945022 L 517.9320349223484 298.3496405757611 L 510.08814259442767 301.6642832843777 L 502.14555841740395 304.8775809124144 L 494.1121997319173 307.9863303749137 L 485.9960743646123 310.98743280280354 L 477.8052726457616 313.87789663191677 L 469.5479593446492 316.6548405850478 L 461.23236553075094 319.31549654407206 L 452.8667803688253 321.8572123092667 L 444.45954285609326 324.2774542430805 L 436.0190335097453 326.5738097957193 L 427.55366601305917 328.7439899100279 L 419.0718788284574 330.785831303272 L 410.58212678586455 332.6972986235457 L 402.0928726547488 334.4764864786539 L 393.6125787082495 336.1216213354498 L 385.14969828779897 337.6310632877301 L 376.7126673766481 339.0033076909301 L 368.3098961906947 340.2369866619856 L 359.9497607949975 341.33087044286845 L 351.6405947543323 342.28386862643663 L 343.39068082611317 343.0950312433753 L 335.20824270396014 343.7635497091469 L 327.1014368201421 344.28875763000605 L 319.07834421506806 344.67013146727527 L 311.1469624819303 344.9072910592196 L 303.31519779452924 345.0 L 295.59085702622787 344.9481658753282 L 287.98163996789015 344.751840354587 L 280.49513165256246 344.41121913932494 L 273.13879479454766 343.92664176817715 L 265.9199623504087 343.2985912784057 L 258.8458302093187 342.52769372439735 L 251.92345002004168 341.6147175535991 L 245.15972216169558 340.56057284051326 L 238.5613888653051 339.3663103795148 L 232.1350274929982 338.0331206373974 L 225.88704398154908 336.56233256668963 L 219.8236664568009 334.9554122809267 L 213.95093902533466 333.213961593196 L 208.27471574957195 331.33971641941577 L 202.80065481231867 329.3345450479355 L 197.53421287656505 327.200446277186 L 192.4806396461653 324.9395474232338 L 187.64497263281896 322.5541021992257 L 183.03203213456925 320.0464884688387 L 178.6464164308255 317.41920587597394 L 174.492497198698 314.6748733530574 L 170.5744151552154 311.8162265104307 L 166.89607592976773 308.8461149094353 L 163.46114617089006 305.76749922190805 L 160.27304989126776 302.583448278919 L 157.33496505460602 299.29713601169374 L 154.64982040776636 295.91183828776974 L 152.22029256132845 292.4309296455406 L 150.04880332148608 288.8578799304424 L 148.13751727593834 285.19625083613664 L 146.48833963618137 281.44969235413635 L 145.10291433835235 277.6219391354153 L 143.98262240451777 273.71680676762645 L 143.12858056604097 269.73818797164154 L 142.54164015040016 265.69004872120195 L 142.22238623256607 261.5764242895501 L 142.17113705178696 257.4014152269812 L 142.3879436943609 253.1691832733254 L 142.87259004271152 248.88394720943512 L 143.62459299081877 244.5499786518129 L 144.6432029257898 240.17159779457043 L 145.92740447508908 235.75316910296576 L 147.47591751868367 231.29909696280916 L 149.28719846509543 226.81382129007545 L 151.35944179008578 222.3018131050996 L 153.6905818364419 217.76757007576592 L 156.2782948730689 213.21561203413512 L 159.12000141133504 208.6504764709775 L 162.21286877636254 204.07671401270346 L 165.5538139306995 199.4988838852 L 169.1395065475581 194.92154936909523 L 172.96637233055768 190.34927325098118 L 177.03059657666026 185.78661327512853 L 181.3281279787501 181.23811760022843 L 185.85468266406434 176.70832026568868 L 190.60574846445064 172.20173667200484 L 195.57658941419473 167.7228590797107 L 200.76225047093374 163.2761521313954 L 206.15756245495044 158.86604840125034 L 211.7571472019237 154.49694397658317 L 217.55542292400006 150.17319407570216 L 223.5466097738406 145.89910870653995 L 229.72473560609933 141.67894837034385 L 236.0836419305869 137.51691981471555 L 242.61699005118788 133.41717184023364 L 249.31826738441052 129.3837911648389 L 256.180793951272 125.42079835010529 L 263.1977290360467 121.53214379345621 L 270.3620780052403 117.72170379032283 L 277.6666992799924 113.99327667016853 L 285.1043114549581 110.35057901023099 L 292.66750055657076 106.79724193075793 L 300.34872743345215 103.33680747542695 L 308.14033527160285 99.97272508055934 L 316.0345572268806 96.70834813664715 L 324.02352416715974 93.5469306456207 L 332.09927251645263 90.49162397718848 L 340.25375219317624 87.54547372748328 L 348.4788346346481 84.71141668314586 L 356.7663208998143 81.9922778938721 L 365.10794984213226 79.39076785634208 L 373.4954063444616 76.90947981233782 L 381.92032960775305 74.55088716374392 L 390.37432148527563 72.31734100700636 L 398.8489548540714 70.21106778950843 L 407.3357820152948 68.23416709019983 L 415.8263431150632 66.38860952669071 L 424.31217457742224 64.67623479089684 L 432.78481754102353 63.09874981519502 L 441.2358262911009 61.657727070915655 L 449.6567766783426 60.354603000868984 L 458.03927451626674 59.19067658746806 L 466.37496394872886 58.1671080578743 L 474.6555357792207 57.284917727458335 L 482.87273575365924 56.544984982726966 L 491.0183727884046 55.94804740473207 L 499.08432713531226 55.49470003383333 L 507.0625584756738 55.18539477654926 L 514.945113934981 55.02043995508708 L 522.7241360105254 55.0 L 530.3918704039262 55.12409528628002 L 537.9406737507849 55.392602113046905 L 545.3630212397569 55.80525282685628 L 552.6515141134463 56.36163608850251 L 559.7988870436492 57.06119728305027 L 566.7980153735899 57.9032390726871 L 573.6419222199346 58.88692209184468 L 580.3237854275001 60.01126578389665 L 586.8369443697262 61.27514937859888 L 593.1749065881334 62.677313009297855 L 599.3313542641465 64.21635896879258 L 605.3001505168337 65.89075310259999 L 611.0753455202831 67.6988263382335 L 616.6511824345185 69.63877634897028 L 622.0221031440421 71.70866935045049 L 627.1827537982863 73.90644202831479 L 632.1279901484461 76.22990359496148 L 636.852882675381 78.67673797337116 L 641.3527215034643 81.24450610582251 L 645.623021095492 83.93064838519823 L 649.6595247239611 86.73248720645677 L 653.4582087142705 89.64722963572791 L 657.0152864556063 92.67197019436925 L 660.3272121755176 95.80369375521082 L 663.3906844744206 99.03927854809977 L 666.2026496165039 102.37549927174791 L 668.7603045737607 105.80903030878312 L 671.0610998201063 109.33644904079645 L 673.1027418728022 112.95423926008262 L 674.8831955786497 116.65879467467273 L 676.4006861426737 120.44642250316402 L 677.6537008972786 124.31334715576517 L 678.6409908101066 128.25571399788586 L 679.3615717291011 132.26959319252057 L 679.8147253635316 136.35098361759577 L 680.0 140.49581685437494 L 679.9172109527195 144.69996124294747 L 679.5664407476128 148.95922600075642 L 678.9480390400487 153.26936540006213 L 678.0626222662984 157.62608300017612 L 676.9110730290573 162.02503593024608 L 675.4945392176489 166.46183921832454 L 673.8144328637825 170.93207016240382 L 671.8724287340101 175.43127273906174 L 669.6704626602824 179.95496204532304 L 667.210729610269 184.49862876930735 L 664.4956814993677 189.05774368521026 L 661.5280247465815 193.6277621681335 L 658.3107175767011 198.2041287242662 L 654.8469670714821 202.7822815319 L 651.1402259727568 207.3576569887519 L 647.1941892406652 211.92569426106317 L 643.012790370439 216.48183982993643 L 638.6001974714075 221.0215520303834 L 633.9608091121358 225.5403055785544 L 629.0992499358368 230.0335960826404 L 624.0203660504244 234.49694453294842 L 618.7292201978098 238.9259017666757 L 613.2310867072486 243.31605290293254 L 607.5314462377756 247.6630217435906 L 601.635980314965 251.9624751355731 L 595.5505656674607 256.2101272902361 L 589.2812683689274 260.4017440555352 L 582.8343377912541 264.5331471367211 L 576.2162003750466 268.600218261354 L 569.4334532236105 272.59890328448756 L 562.4928575268149 276.5252162299289 L 555.401331821392 280.37524326354577 L 548.1659450943891 284.1451465946621 L 540.7939097366484 287.83116830165096 L 533.292574353339 291.4296340779122" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0;stroke-width:2"></path></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="t65ee50818daf4234a3af4fd5427d6f02"><g class="toyplot-Series"><path d="M 195.744970572076 316.107154087974 L 626.4182810217802 316.107154087974 L 626.4182810217802 83.88499688059407 L 195.744970572076 83.88499688059407 L 195.744970572076 316.107154087974" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tdc015290c07f40a2be21c92b2c68f32b"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(411.08162579692817, 199.996075484284)"><circle r="4.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t4a523182b6f74b458e1cfa8da108d751"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(447.21527296576653, 222.0945448601492)"><polygon points="-5.5,5.5 0,-5.5 5.5,5.5"></polygon></g></g></g></g><g class="toyplot-coordinates-Axis" id="t3a208bce87d84e7495a4051ea3b0f51b" transform="translate(75.0,345.0)translate(0,10.0)"><line x1="67.17113705178694" y1="0" x2="605.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-4.445" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(199.1597696176859,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(398.3195392353718,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(597.4793088530577,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g></g><g transform="translate(302.5,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t877188937ff54b35b4f4ea06fb4c681d" transform="translate(75.0,345.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="290.0" y2="0" style=""></line><g><g transform="translate(26.289541556916095,-6)"><text x="-4.445" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">-1</text></g><g transform="translate(144.36648257877346,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(262.44342360063087,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g></g><g transform="translate(145.0,-22)"><text x="-18.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t843cb006fee8495eb73c0b8c044dcf81"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(370.0,25.0)"><text x="-142.734" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Node 77: conditional uncertainty in a trait combination</text></g></g></g><g class="toyplot-mark-Text" id="tbfb5048e2cd84f269adfe17b22319973"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(370.0,395.0)"><text x="-177.74400000000003" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Teal: fitted mean and joint 95% ellipse; salmon: simulated ancestor</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t184f24a9bcdd4cb890896a7a557e1bc3";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tf60ff0088e2e4662af4deeff55acc749";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t3154b56db5704c558c6327b790b39e6c","data","plot data",["x", "y0"],[[1.3011302695975877, 1.2628536742326433, 1.2240035513829741, 1.1846186276959358, 1.1447381629199893, 1.1044019107697296, 1.063650079298519, 1.0225232908182247, 0.9810625414060148, 0.9393091600385772, 0.8973047673944977, 0.8550912343658602, 0.8127106403204332, 0.7702052311560393, 0.7276173771889267, 0.6849895309181157, 0.6423641847078243, 0.5997838284301564, 0.5572909071102726, 0.5149277786162654, 0.47273667143591636, 0.43075964258242055, 0.38903853567104085, 0.3476149392084825, 0.3065301451365657, 0.2658251076715187, 0.22554040247992596, 0.18571618623202035, 0.14639215657264104, 0.10760751254975742, 0.06940091554000671, 0.03181045071019195, -0.0051264109468400765, -0.04137284996409962, -0.07689273510289918, -0.11165065936925844, -0.1456119753083659, -0.17874282954191345, -0.21101019651388353, -0.24238191141113907, -0.27282670222600913, -0.3023142209289066, -0.3308150737199045, -0.35830085032911363, -0.38474415233665904, -0.41011862048402015, -0.434398960949512, -0.45756097056171874, -0.4795815609257392, -0.5004387814382025, -0.5201118411681063, -0.5385811295816687, -0.5558282360905358, -0.5718359684038552, -0.5865883696659264, -0.6000707343623415, -0.612269622978761, -0.623172875397715, -0.6327696230200723, -0.6410502995990961, -0.6480066507762869, -0.6536317423095075, -0.6579199669851847, -0.6608670502077028, -0.6624700542604136, -0.6627273812340162, -0.6616387746193864, -0.6592053195632726, -0.6554294417865969, -0.6503149051664432, -0.6438668079841436, -0.636091577843201, -0.6269969652621121, -0.6165920359484847, -0.6048871617621414, -0.5918940103762242, -0.5776255336466056, -0.5620959547011957, -0.5453207537620184, -0.5273166527141921, -0.5081015984371875, -0.48769474491499065, -0.4661164341429933, -0.4433881758506506, -0.4195326260601149, -0.3945735645022195, -0.3685358709123263, -0.34144550022966436, -0.3133294567248821, -0.2842157670816027, -0.2541334524588178, -0.22311249956196277, -0.191183830751518, -0.15837927321892709, -0.12473152726056069, -0.09027413368135018, -0.05504144036058234, -0.01906856801318768, 0.017608624819352436, 0.05495357751357999, 0.09292906380848354, 0.13149722891344717, 0.17061962724272695, 0.21025726073884815, 0.2503706177467168, 0.29091971239969516, 0.33186412447838587, 0.3731630397023842, 0.41477529041484035, 0.45665939661927535, 0.49877360732774434, 0.5410759421791265, 0.5835242332860663, 0.6260761672688376, 0.6686893274342417, 0.7113212360574901, 0.753929396724922, 0.7964713366953574, 0.8389046492378461, 0.8811870359036211, 0.9232763486901112, 0.9651306320549877, 1.006708164738359, 1.0479675013514331, 1.08886751369018, 1.1293674317328217, 1.1694268842802757, 1.2090059391990418, 1.2480651432264276, 1.2865655612984113, 1.3244688153609645, 1.3617371226261326, 1.3983333332347339, 1.4342209672881532, 1.4693642512122942, 1.5037281534174558, 1.5372784192185875, 1.5699816049810982, 1.6018051114582033, 1.6327172162865593, 1.6626871056078067, 1.6916849047844968, 1.7196817081797753, 1.7466496079711535, 1.772561721969631, 1.7973922204164452, 1.8211163517307412, 1.8437104671824787, 1.8651520444660086, 1.8854197101507886, 1.9044932609868916, 1.9223536840440385, 1.9389831756641034, 1.9543651592081879, 1.9684843015805717, 1.9813265285130819, 1.9928790385946225, 2.003130316031904, 2.0120701421286364, 2.019689605471746, 2.025981110814467, 2.030938386647449, 2.034556491450331, 2.0368318186175616, 2.0377621000535364, 2.0373464084334896, 2.035585158127868, 2.0324801047892787, 2.0280343436024184, 2.0222523061987214, 2.0151397562388196, 2.0067037836671924, 1.9969527976447625, 1.9858965181664585, 1.9735459663721122, 1.959913453560347, 1.9450125689164104, 1.928858165966173, 1.9114663477698168, 1.8928544508699516, 1.8730410280101712, 1.8520458296412787, 1.8298897842336037, 1.8065949774150503, 1.7821846299556643, 1.7566830746206588, 1.7301157319149925, 1.7025090847436501, 1.6738906520129126, 1.6442889611989107, 1.613733519910813, 1.5822547864770067, 1.5498841395835654, 1.5166538469952988, 1.4825970333905407, 1.447747647341746, 1.4121404274748228, 1.3758108678409058, 1.3387951825351214, 1.301130269597588], [-0.7689572228999252, -0.7986609295359288, -0.8275631322160203, -0.8556350205960135, -0.8828486120070731, -0.9091767793494493, -0.9345932781333591, -0.9590727726400654, -0.9825908611770727, -1.005124100402264, -1.0266500286927345, -1.0471471885350256, -1.0665951479144418, -1.0849745206821262, -1.1022669858795957, -1.1184553060014708, -1.133523344178196, -1.1474560802616227, -1.160239625797418, -1.1718612378693805, -1.1823093318018534, -1.1915734927075836, -1.1996444858695066, -1.2065142659461132, -1.2121759849912217, -1.2166239992801586, -1.219853874935547, -1.2218623923470913, -1.222647549380955, -1.2222085633755317, -1.2205458719216187, -1.2176611324262163, -1.2135572204603902, -1.2082382268928382, -1.2017094538120243, -1.1939774092409408, -1.1850498006497698, -1.17493552727291, -1.1636446712380246, -1.151188487515959, -1.1375793927015405, -1.1228309526364455, -1.106957868886475, -1.089975964086713, -1.0719021661691808, -1.0527544914887053, -1.0325520268638249, -1.0113149105506336, -0.9890643121685301, -0.9658224115978801, -0.9416123768706286, -0.916458341075904, -0.8903853783036266, -0.8634194786501148, -0.8355875223105874, -0.8069172527844036, -0.7774372492197381, -0.7471768979252652, -0.7161663630772465, -0.6844365566512252, -0.6520191076082953, -0.6189463303666662, -0.5852511925899481, -0.5509672823242662, -0.5161287745169684, -0.480770396950293, -0.44492739562395955, -0.4086354996211912, -0.371930885493188, -0.3348501411975514, -0.2974302296266141, -0.2597084517620259, -0.22172240949232122, -0.18350996813054313, -0.1451092186692714, -0.10655843981069486, -0.06789605980956889, -0.02916061816709481, 0.009609272786094004, 0.048374966379540085, 0.08709782012680742, 0.12573923424514927, 0.16426069013261274, 0.20262378876421822, 0.24079028896894147, 0.2787221455493471, 0.3163815472058671, 0.3537309542279264, 0.3907331359143438, 0.4273512076857039, 0.46354866785170706, 0.4992894339968506, 0.5345378789481631, 0.5692588662891461, 0.603417785384519, 0.6369805858808498, 0.6699138116486925, 0.7021846341323813, 0.7337608850742495, 0.7646110885806499, 0.7947044924978064, 0.824011099066234, 0.852501694823156, 0.8801478797231176, 0.9069220954477716, 0.9327976528766067, 0.9577487586912452, 0.9817505410867834, 1.004779074564547, 1.0268114037815486, 1.0478255664328735, 1.0678006151441821, 1.086716638352508, 1.104554780154539, 1.1212972591025887, 1.136927385929532, 1.1514295801850292, 1.1647893857664577, 1.1769934853290696, 1.1880297135610105, 1.1978870693099666, 1.2065557265493532, 1.2140270441731105, 1.2202935746093486, 1.2253490712442454, 1.2291884946488103, 1.2318080176022954, 1.233205028907252, 1.2333781359924298, 1.2323271663009212, 1.2300531674621715, 1.2265584062476764, 1.2218463663114183, 1.2159217447172808, 1.2087904472569155, 1.2004595825627207, 1.1909374550217993, 1.180233556497969, 1.168358556870062, 1.1553242933959613, 1.141143758912963, 1.125831088886232, 1.1094015473182666, 1.0918715115334046, 1.0732584558525542, 1.053580934174409, 1.0328585614805164, 1.0111119942826414, 0.988362910031903, 0.9646339855102225, 0.9399488742256104, 0.9143321828338388, 0.8878094466099908, 0.8604071039943402, 0.8321524702379441, 0.8030737101742018, 0.77319981014354, 0.7425605490991972, 0.7111864689229132, 0.6791088439801215, 0.6463596499449765, 0.6129715319263118, 0.578977771926282, 0.5444122556641381, 0.5093094387982107, 0.4737043125797537, 0.4376323689729109, 0.40112956527555016, 0.3642322882762457, 0.32697731798314134, 0.28940179096083163, 0.2515431633118328, 0.21343917333952256, 0.17512780392977556, 0.13664724468880418, 0.0980358538749192, 0.05933212016219341, 0.020574624274104725, -0.018197999474560238, -0.056947101689233615, -0.09563405642212842, -0.13422029967541407, -0.17266736784265777, -0.21093693605017588, -0.2489908563601046, -0.28679119579709794, -0.3243002741607341, -0.36148070158596807, -0.3982954158141544, -0.43470771913751566, -0.470681314980219, -0.5061803440795853, -0.5411694202313896, -0.5756136655635926, -0.6094787453033647, -0.6427309020027372, -0.675336989188754, -0.7072645044046039, -0.7384816216087707, -0.768957222899925]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t65ee50818daf4234a3af4fd5427d6f02","data","plot data",["x", "y0"],[[-0.39372810681664117, 1.7687232320076598, 1.7687232320076598, -0.39372810681664117, -0.39372810681664117], [-0.9779524746103644, -0.9779524746103644, 0.988749535093571, 0.988749535093571, -0.9779524746103644]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdc015290c07f40a2be21c92b2c68f32b","data","point",["x", "y0"],[[0.6874975625955093], [0.005398530241603305]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4a523182b6f74b458e1cfa8da108d751","data","point",["x", "y0"],[[0.8689280153330365], [-0.18175460215343797]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3a208bce87d84e7495a4051ea3b0f51b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 2.0377621000535364, "min": -1.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 605.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t877188937ff54b35b4f4ea06fb4c681d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 1.2333781359924298, "min": -1.222647549380955}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 290.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### When do the other traits change an ancestral mean?

With complete, error-free BM observations, $R$ cancels from the Gaussian conditioning formula for the mean. Fitting the traits jointly therefore does **not** improve the individual ancestral point estimates merely because the fitted increment correlation is large. The important additional result in that setting is the joint uncertainty. The same cancellation holds for scalar OU at a fixed shared attraction rate.

Known measurement error breaks this separable structure. Diagonal OU can also break it because different traits have different attraction rates. Those are settings in which cross-trait covariance can affect ancestral means. They still require enough information to estimate the extra parameters reliably.

## A supplied root is a different assumption

If an external source justifies a known root vector, give it with `root_states`. A mapping or Series aligns by **trait name**; a numeric vector follows the DataFrame column order. Supplying an observed fossil elsewhere on the tree is not equivalent to fixing the root.

Here the generating root is known because we simulated it. In an empirical analysis, choosing an arbitrary root solely to stabilize a fit would change the model being fitted.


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


<div class="toyplot" id="t0dfcb46065354d65aca77d7e89913756" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="460.0px" viewBox="0 0 820.0 460.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tf6b32ccf713342209afd23d7a80789b9"><g class="toyplot-coordinates-Cartesian" id="t08cf062e524b4006b8c2da3d44253f71"><clipPath id="t6b26867d80dd489e93eae5914874d50d"><rect x="78.60718953728565" y="50.0" width="720.0" height="360.0"></rect></clipPath><g clip-path="url(#t6b26867d80dd489e93eae5914874d50d)"></g><g class="toyplot-coordinates-Axis" id="t118fb336dd804ca4bcf9c20cb0890374" transform="translate(78.60718953728565,410.0)rotate(-90.0)"><line x1="87.75231440889637" y1="0" x2="359.00281460898987" y2="0" style=""></line><g><line x1="87.75231440889637" y1="0" x2="87.75231440889637" y2="5.0" style=""></line><line x1="178.1691478089275" y1="0" x2="178.1691478089275" y2="5.0" style=""></line><line x1="268.58598120895863" y1="0" x2="268.58598120895863" y2="5.0" style=""></line><line x1="359.0028146089898" y1="0" x2="359.0028146089898" y2="5.0" style=""></line></g><g><g transform="translate(87.75231440889637,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(178.1691478089275,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(268.58598120895863,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(359.0028146089898,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t545a9b7a7f2246269cde8af0b83f09f2"><clipPath id="tccf48299b9f64fd5a5d71d717e81d562"><rect x="35.0" y="35.0" width="750.0" height="390.0"></rect></clipPath><g clip-path="url(#tccf48299b9f64fd5a5d71d717e81d562)"><g class="toytree-Annotation-TipTiles" id="t4c2a0aac054e40f19fd776b1a1dd2f95" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 364.24769 L 107.50077 364.24769 L 107.50077 384.24769 L 90.51361 384.24769 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 364.24769 L 124.48793 364.24769 L 124.48793 384.24769 L 107.50077 384.24769 Z" style="fill:rgb(53.2%,74.7%,85.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 364.24769 L 141.47509 364.24769 L 141.47509 384.24769 L 124.48793 384.24769 Z" style="fill:rgb(30.8%,60.5%,78.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 364.24769 L 158.46225 364.24769 L 158.46225 384.24769 L 141.47509 384.24769 Z" style="fill:rgb(11.6%,37.3%,63.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 364.24769 L 175.44941 364.24769 L 175.44941 384.24769 L 158.46225 384.24769 Z" style="fill:rgb(98.0%,78.4%,68.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 364.24769 L 192.43657 364.24769 L 192.43657 384.24769 L 175.44941 384.24769 Z" style="fill:rgb(95.9%,65.8%,52.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 364.24769 L 209.42373 364.24769 L 209.42373 384.24769 L 192.43657 384.24769 Z" style="fill:rgb(72.3%,84.9%,91.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 364.24769 L 226.41089 364.24769 L 226.41089 384.24769 L 209.42373 384.24769 Z" style="fill:rgb(98.6%,88.8%,83.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 364.24769 L 243.39805 364.24769 L 243.39805 384.24769 L 226.41089 384.24769 Z" style="fill:rgb(19.1%,48.1%,71.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 364.24769 L 260.38521 364.24769 L 260.38521 384.24769 L 243.39805 384.24769 Z" style="fill:rgb(25.1%,56.2%,75.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 364.24769 L 277.37237 364.24769 L 277.37237 384.24769 L 260.38521 384.24769 Z" style="fill:rgb(9.5%,33.3%,58.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 364.24769 L 294.35953 364.24769 L 294.35953 384.24769 L 277.37237 384.24769 Z" style="fill:rgb(4.5%,23.7%,44.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 364.24769 L 311.34669 364.24769 L 311.34669 384.24769 L 294.35953 384.24769 Z" style="fill:rgb(38.5%,65.4%,80.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 364.24769 L 328.33385 364.24769 L 328.33385 384.24769 L 311.34669 384.24769 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 364.24769 L 345.32101 364.24769 L 345.32101 384.24769 L 328.33385 384.24769 Z" style="fill:rgb(24.9%,55.9%,75.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 364.24769 L 362.30817 364.24769 L 362.30817 384.24769 L 345.32101 384.24769 Z" style="fill:rgb(91.7%,94.4%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 364.24769 L 379.29533 364.24769 L 379.29533 384.24769 L 362.30817 384.24769 Z" style="fill:rgb(96.1%,96.5%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 364.24769 L 396.28249 364.24769 L 396.28249 384.24769 L 379.29533 384.24769 Z" style="fill:rgb(90.2%,93.7%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 364.24769 L 413.26965 364.24769 L 413.26965 384.24769 L 396.28249 384.24769 Z" style="fill:rgb(24.2%,54.9%,75.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 364.24769 L 430.2568 364.24769 L 430.2568 384.24769 L 413.26965 384.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 364.24769 L 447.24396 364.24769 L 447.24396 384.24769 L 430.2568 384.24769 Z" style="fill:rgb(24.2%,54.9%,75.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 364.24769 L 464.23112 364.24769 L 464.23112 384.24769 L 447.24396 384.24769 Z" style="fill:rgb(84.2%,90.9%,94.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 364.24769 L 481.21828 364.24769 L 481.21828 384.24769 L 464.23112 384.24769 Z" style="fill:rgb(16.6%,44.8%,69.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 364.24769 L 498.20544 364.24769 L 498.20544 384.24769 L 481.21828 384.24769 Z" style="fill:rgb(63.6%,80.5%,88.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 364.24769 L 515.1926 364.24769 L 515.1926 384.24769 L 498.20544 384.24769 Z" style="fill:rgb(97.8%,77.5%,67.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 364.24769 L 532.17976 364.24769 L 532.17976 384.24769 L 515.1926 384.24769 Z" style="fill:rgb(8.3%,31.1%,55.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 364.24769 L 549.16692 364.24769 L 549.16692 384.24769 L 532.17976 384.24769 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 364.24769 L 566.15408 364.24769 L 566.15408 384.24769 L 549.16692 384.24769 Z" style="fill:rgb(99.1%,84.9%,76.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 364.24769 L 583.14124 364.24769 L 583.14124 384.24769 L 566.15408 384.24769 Z" style="fill:rgb(3.6%,21.9%,42.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 364.24769 L 600.1284 364.24769 L 600.1284 384.24769 L 583.14124 384.24769 Z" style="fill:rgb(22.2%,52.3%,73.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 364.24769 L 617.11556 364.24769 L 617.11556 384.24769 L 600.1284 384.24769 Z" style="fill:rgb(18.9%,47.9%,71.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 364.24769 L 634.10272 364.24769 L 634.10272 384.24769 L 617.11556 384.24769 Z" style="fill:rgb(97.1%,95.9%,95.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 364.24769 L 651.08988 364.24769 L 651.08988 384.24769 L 634.10272 384.24769 Z" style="fill:rgb(97.6%,93.5%,91.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 364.24769 L 668.07704 364.24769 L 668.07704 384.24769 L 651.08988 384.24769 Z" style="fill:rgb(81.0%,31.8%,27.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 364.24769 L 685.0642 364.24769 L 685.0642 384.24769 L 668.07704 384.24769 Z" style="fill:rgb(86.1%,42.7%,34.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 364.24769 L 702.05136 364.24769 L 702.05136 384.24769 L 685.0642 384.24769 Z" style="fill:rgb(93.0%,58.5%,46.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 364.24769 L 719.03852 364.24769 L 719.03852 384.24769 L 702.05136 384.24769 Z" style="fill:rgb(86.3%,43.1%,34.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 364.24769 L 736.02568 364.24769 L 736.02568 384.24769 L 719.03852 384.24769 Z" style="fill:rgb(27.0%,58.1%,76.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 364.24769 L 753.01284 364.24769 L 753.01284 384.24769 L 736.02568 384.24769 Z" style="fill:rgb(95.6%,96.3%,96.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 364.24769 L 770 364.24769 L 770 384.24769 L 753.01284 384.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="tcfca1d6f524448b093197eab6ba4cb45" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 90.51361 390.24769 L 107.50077 390.24769 L 107.50077 410.24769 L 90.51361 410.24769 Z" style="fill:rgb(92.6%,57.6%,45.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 107.50077 390.24769 L 124.48793 390.24769 L 124.48793 410.24769 L 107.50077 410.24769 Z" style="fill:rgb(59.1%,78.2%,87.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 124.48793 390.24769 L 141.47509 390.24769 L 141.47509 410.24769 L 124.48793 410.24769 Z" style="fill:rgb(85.7%,91.6%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 141.47509 390.24769 L 158.46225 390.24769 L 158.46225 410.24769 L 141.47509 410.24769 Z" style="fill:rgb(98.0%,91.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 158.46225 390.24769 L 175.44941 390.24769 L 175.44941 410.24769 L 158.46225 410.24769 Z" style="fill:rgb(97.1%,73.0%,61.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 175.44941 390.24769 L 192.43657 390.24769 L 192.43657 410.24769 L 175.44941 410.24769 Z" style="fill:rgb(94.5%,95.7%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 192.43657 390.24769 L 209.42373 390.24769 L 209.42373 410.24769 L 192.43657 410.24769 Z" style="fill:rgb(40.5%,66.7%,81.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 209.42373 390.24769 L 226.41089 390.24769 L 226.41089 410.24769 L 209.42373 410.24769 Z" style="fill:rgb(30.5%,60.3%,77.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 226.41089 390.24769 L 243.39805 390.24769 L 243.39805 410.24769 L 226.41089 410.24769 Z" style="fill:rgb(6.3%,27.2%,49.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 243.39805 390.24769 L 260.38521 390.24769 L 260.38521 410.24769 L 243.39805 410.24769 Z" style="fill:rgb(40.2%,66.5%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 260.38521 390.24769 L 277.37237 390.24769 L 277.37237 410.24769 L 260.38521 410.24769 Z" style="fill:rgb(85.9%,91.7%,94.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 277.37237 390.24769 L 294.35953 390.24769 L 294.35953 410.24769 L 277.37237 410.24769 Z" style="fill:rgb(66.0%,81.7%,89.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 294.35953 390.24769 L 311.34669 390.24769 L 311.34669 410.24769 L 294.35953 410.24769 Z" style="fill:rgb(66.5%,82.0%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 311.34669 390.24769 L 328.33385 390.24769 L 328.33385 410.24769 L 311.34669 410.24769 Z" style="fill:rgb(76.2%,86.9%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 328.33385 390.24769 L 345.32101 390.24769 L 345.32101 410.24769 L 328.33385 410.24769 Z" style="fill:rgb(24.4%,55.2%,75.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 345.32101 390.24769 L 362.30817 390.24769 L 362.30817 410.24769 L 345.32101 410.24769 Z" style="fill:rgb(77.0%,87.3%,92.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 362.30817 390.24769 L 379.29533 390.24769 L 379.29533 410.24769 L 362.30817 410.24769 Z" style="fill:rgb(87.3%,92.3%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 379.29533 390.24769 L 396.28249 390.24769 L 396.28249 410.24769 L 379.29533 410.24769 Z" style="fill:rgb(83.0%,90.3%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 396.28249 390.24769 L 413.26965 390.24769 L 413.26965 410.24769 L 396.28249 410.24769 Z" style="fill:rgb(72.9%,85.2%,91.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 413.26965 390.24769 L 430.2568 390.24769 L 430.2568 410.24769 L 413.26965 410.24769 Z" style="fill:rgb(96.6%,70.3%,58.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 430.2568 390.24769 L 447.24396 390.24769 L 447.24396 410.24769 L 430.2568 410.24769 Z" style="fill:rgb(59.6%,78.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 447.24396 390.24769 L 464.23112 390.24769 L 464.23112 410.24769 L 447.24396 410.24769 Z" style="fill:rgb(30.6%,60.4%,78.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 464.23112 390.24769 L 481.21828 390.24769 L 481.21828 410.24769 L 464.23112 410.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 481.21828 390.24769 L 498.20544 390.24769 L 498.20544 410.24769 L 481.21828 410.24769 Z" style="fill:rgb(91.5%,94.3%,95.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 498.20544 390.24769 L 515.1926 390.24769 L 515.1926 410.24769 L 498.20544 410.24769 Z" style="fill:rgb(94.8%,95.9%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 515.1926 390.24769 L 532.17976 390.24769 L 532.17976 410.24769 L 515.1926 410.24769 Z" style="fill:rgb(25.8%,57.0%,76.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 532.17976 390.24769 L 549.16692 390.24769 L 549.16692 410.24769 L 532.17976 410.24769 Z" style="fill:rgb(24.9%,55.8%,75.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 549.16692 390.24769 L 566.15408 390.24769 L 566.15408 410.24769 L 549.16692 410.24769 Z" style="fill:rgb(82.7%,35.2%,29.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 566.15408 390.24769 L 583.14124 390.24769 L 583.14124 410.24769 L 566.15408 410.24769 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 583.14124 390.24769 L 600.1284 390.24769 L 600.1284 410.24769 L 583.14124 410.24769 Z" style="fill:rgb(97.4%,74.7%,63.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 600.1284 390.24769 L 617.11556 390.24769 L 617.11556 410.24769 L 600.1284 410.24769 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 617.11556 390.24769 L 634.10272 390.24769 L 634.10272 410.24769 L 617.11556 410.24769 Z" style="fill:rgb(97.9%,78.0%,67.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 634.10272 390.24769 L 651.08988 390.24769 L 651.08988 410.24769 L 634.10272 410.24769 Z" style="fill:rgb(97.7%,92.8%,89.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 651.08988 390.24769 L 668.07704 390.24769 L 668.07704 410.24769 L 651.08988 410.24769 Z" style="fill:rgb(83.7%,37.2%,30.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 668.07704 390.24769 L 685.0642 390.24769 L 685.0642 410.24769 L 668.07704 410.24769 Z" style="fill:rgb(77.5%,24.7%,24.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 685.0642 390.24769 L 702.05136 390.24769 L 702.05136 410.24769 L 685.0642 410.24769 Z" style="fill:rgb(42.5%,0.7%,12.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 702.05136 390.24769 L 719.03852 390.24769 L 719.03852 410.24769 L 702.05136 410.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 719.03852 390.24769 L 736.02568 390.24769 L 736.02568 410.24769 L 719.03852 410.24769 Z" style="fill:rgb(55.6%,76.2%,86.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 736.02568 390.24769 L 753.01284 390.24769 L 753.01284 410.24769 L 736.02568 410.24769 Z" style="fill:rgb(98.0%,91.8%,88.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 753.01284 390.24769 L 770 390.24769 L 770 410.24769 L 753.01284 410.24769 Z" style="fill:rgb(97.9%,91.8%,88.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t62da4e8e6a4c4cbdadb37f2ab45c4650"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 131.9 148.6 L 99.0 148.6 L 99.0 322.2" id="46,0" style=""></path><path d="M 124.5 314.9 L 116.0 314.9 L 116.0 322.2" id="40,1" style=""></path><path d="M 124.5 314.9 L 133.0 314.9 L 133.0 322.2" id="40,2" style=""></path><path d="M 137.2 298.7 L 150.0 298.7 L 150.0 322.2" id="41,3" style=""></path><path d="M 175.4 301.3 L 167.0 301.3 L 167.0 322.2" id="42,4" style=""></path><path d="M 175.4 301.3 L 183.9 301.3 L 183.9 322.2" id="42,5" style=""></path><path d="M 209.4 296.5 L 200.9 296.5 L 200.9 322.2" id="43,6" style=""></path><path d="M 209.4 296.5 L 217.9 296.5 L 217.9 322.2" id="43,7" style=""></path><path d="M 270.7 190.2 L 234.9 190.2 L 234.9 322.2" id="56,8" style=""></path><path d="M 264.6 291.9 L 251.9 291.9 L 251.9 322.2" id="48,9" style=""></path><path d="M 277.4 310.7 L 268.9 310.7 L 268.9 322.2" id="47,10" style=""></path><path d="M 277.4 310.7 L 285.9 310.7 L 285.9 322.2" id="47,11" style=""></path><path d="M 311.3 315.9 L 302.9 315.9 L 302.9 322.2" id="49,12" style=""></path><path d="M 311.3 315.9 L 319.8 315.9 L 319.8 322.2" id="49,13" style=""></path><path d="M 324.1 298.1 L 336.8 298.1 L 336.8 322.2" id="50,14" style=""></path><path d="M 372.9 297.8 L 353.8 297.8 L 353.8 322.2" id="53,15" style=""></path><path d="M 379.3 313.2 L 370.8 313.2 L 370.8 322.2" id="51,16" style=""></path><path d="M 379.3 313.2 L 387.8 313.2 L 387.8 322.2" id="51,17" style=""></path><path d="M 392.0 307.6 L 404.8 307.6 L 404.8 322.2" id="52,18" style=""></path><path d="M 450.4 227.2 L 421.8 227.2 L 421.8 322.2" id="61,19" style=""></path><path d="M 447.2 283.5 L 438.8 283.5 L 438.8 322.2" id="57,20" style=""></path><path d="M 447.2 283.5 L 455.7 283.5 L 455.7 322.2" id="57,21" style=""></path><path d="M 460.0 272.5 L 472.7 272.5 L 472.7 322.2" id="58,22" style=""></path><path d="M 498.2 287.0 L 489.7 287.0 L 489.7 322.2" id="59,23" style=""></path><path d="M 498.2 287.0 L 506.7 287.0 L 506.7 322.2" id="59,24" style=""></path><path d="M 532.2 285.8 L 523.7 285.8 L 523.7 322.2" id="64,25" style=""></path><path d="M 532.2 285.8 L 540.7 285.8 L 540.7 322.2" id="64,26" style=""></path><path d="M 544.9 258.3 L 557.7 258.3 L 557.7 322.2" id="65,27" style=""></path><path d="M 559.8 256.1 L 574.6 256.1 L 574.6 322.2" id="66,28" style=""></path><path d="M 606.5 275.4 L 591.6 275.4 L 591.6 322.2" id="69,29" style=""></path><path d="M 621.4 285.5 L 608.6 285.5 L 608.6 322.2" id="68,30" style=""></path><path d="M 634.1 313.0 L 625.6 313.0 L 625.6 322.2" id="67,31" style=""></path><path d="M 634.1 313.0 L 642.6 313.0 L 642.6 322.2" id="67,32" style=""></path><path d="M 668.1 305.7 L 659.6 305.7 L 659.6 322.2" id="71,33" style=""></path><path d="M 668.1 305.7 L 676.6 305.7 L 676.6 322.2" id="71,34" style=""></path><path d="M 702.1 314.9 L 693.6 314.9 L 693.6 322.2" id="72,35" style=""></path><path d="M 702.1 314.9 L 710.5 314.9 L 710.5 322.2" id="72,36" style=""></path><path d="M 740.3 210.0 L 727.5 210.0 L 727.5 322.2" id="76,37" style=""></path><path d="M 753.0 294.1 L 744.5 294.1 L 744.5 322.2" id="75,38" style=""></path><path d="M 753.0 294.1 L 761.5 294.1 L 761.5 322.2" id="75,39" style=""></path><path d="M 137.2 298.7 L 124.5 298.7 L 124.5 314.9" id="41,40" style=""></path><path d="M 164.8 150.7 L 137.2 150.7 L 137.2 298.7" id="45,41" style=""></path><path d="M 192.4 281.2 L 175.4 281.2 L 175.4 301.3" id="44,42" style=""></path><path d="M 192.4 281.2 L 209.4 281.2 L 209.4 296.5" id="44,43" style=""></path><path d="M 164.8 150.7 L 192.4 150.7 L 192.4 281.2" id="45,44" style=""></path><path d="M 131.9 148.6 L 164.8 148.6 L 164.8 150.7" id="46,45" style=""></path><path d="M 246.3 148.0 L 131.9 148.0 L 131.9 148.6" id="63,46" style=""></path><path d="M 264.6 291.9 L 277.4 291.9 L 277.4 310.7" id="48,47" style=""></path><path d="M 306.6 242.6 L 264.6 242.6 L 264.6 291.9" id="55,48" style=""></path><path d="M 324.1 298.1 L 311.3 298.1 L 311.3 315.9" id="50,49" style=""></path><path d="M 348.5 258.4 L 324.1 258.4 L 324.1 298.1" id="54,50" style=""></path><path d="M 392.0 307.6 L 379.3 307.6 L 379.3 313.2" id="52,51" style=""></path><path d="M 372.9 297.8 L 392.0 297.8 L 392.0 307.6" id="53,52" style=""></path><path d="M 348.5 258.4 L 372.9 258.4 L 372.9 297.8" id="54,53" style=""></path><path d="M 306.6 242.6 L 348.5 242.6 L 348.5 258.4" id="55,54" style=""></path><path d="M 270.7 190.2 L 306.6 190.2 L 306.6 242.6" id="56,55" style=""></path><path d="M 360.6 185.1 L 270.7 185.1 L 270.7 190.2" id="62,56" style=""></path><path d="M 460.0 272.5 L 447.2 272.5 L 447.2 283.5" id="58,57" style=""></path><path d="M 479.1 259.5 L 460.0 259.5 L 460.0 272.5" id="60,58" style=""></path><path d="M 479.1 259.5 L 498.2 259.5 L 498.2 287.0" id="60,59" style=""></path><path d="M 450.4 227.2 L 479.1 227.2 L 479.1 259.5" id="61,60" style=""></path><path d="M 360.6 185.1 L 450.4 185.1 L 450.4 227.2" id="62,61" style=""></path><path d="M 246.3 148.0 L 360.6 148.0 L 360.6 185.1" id="63,62" style=""></path><path d="M 466.7 51.0 L 246.3 51.0 L 246.3 148.0" id="78,63" style=""></path><path d="M 544.9 258.3 L 532.2 258.3 L 532.2 285.8" id="65,64" style=""></path><path d="M 559.8 256.1 L 544.9 256.1 L 544.9 258.3" id="66,65" style=""></path><path d="M 583.1 254.1 L 559.8 254.1 L 559.8 256.1" id="70,66" style=""></path><path d="M 621.4 285.5 L 634.1 285.5 L 634.1 313.0" id="68,67" style=""></path><path d="M 606.5 275.4 L 621.4 275.4 L 621.4 285.5" id="69,68" style=""></path><path d="M 583.1 254.1 L 606.5 254.1 L 606.5 275.4" id="70,69" style=""></path><path d="M 634.1 169.9 L 583.1 169.9 L 583.1 254.1" id="74,70" style=""></path><path d="M 685.1 263.7 L 668.1 263.7 L 668.1 305.7" id="73,71" style=""></path><path d="M 685.1 263.7 L 702.1 263.7 L 702.1 314.9" id="73,72" style=""></path><path d="M 634.1 169.9 L 685.1 169.9 L 685.1 263.7" id="74,73" style=""></path><path d="M 687.2 119.8 L 634.1 119.8 L 634.1 169.9" id="77,74" style=""></path><path d="M 740.3 210.0 L 753.0 210.0 L 753.0 294.1" id="76,75" style=""></path><path d="M 687.2 119.8 L 740.3 119.8 L 740.3 210.0" id="77,76" style=""></path><path d="M 466.7 51.0 L 687.2 51.0 L 687.2 119.8" id="78,77" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:9px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0072,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(115.994,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(132.982,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(149.969,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(166.956,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(183.943,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(200.93,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(217.917,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(234.904,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(251.892,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(268.879,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(285.866,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(302.853,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(319.84,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(336.827,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(353.815,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(370.802,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(387.789,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(404.776,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(421.763,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(438.75,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(455.738,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(472.725,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(489.712,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(506.699,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(523.686,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(540.673,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(557.661,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(574.648,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(591.635,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(608.622,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(625.609,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(642.596,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(659.583,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(676.571,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(693.558,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(710.545,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(727.532,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(744.519,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(761.506,322.248)rotate(90)"><text x="15.0" y="2.2995" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:9.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g></g></g><g class="toyplot-mark-Text" id="t1b2f795abb3943409bf740a40d2e5b88"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,322.2476855911036)"><text x="-49.008" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="t9e2997b25fc5411aa4e88d6cc7c2af58"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00718953728565,322.2476855911036)"><text x="-49.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-141.197" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Noisy observations supplied to the next fit</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tf6b32ccf713342209afd23d7a80789b9";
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
        })(modules["toyplot.coordinates.Axis"],"t118fb336dd804ca4bcf9c20cb0890374",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0110287581804416, "min": -0.970530719878829}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 360.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
error_fit = tree.pcm.fit_multivariate_continuous_ml(
    measured, error_cov=error_cov, nstarts=5, seed=822,
)
error_ancestral = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
    measured, error_cov=error_cov, model_fit=error_fit,
)
tip = tree.ntips - 1
pd.DataFrame({
    "observed": measured.loc[tip],
    "latent_tip_mean": error_ancestral["data"].loc[tip, ["trait1_anc", "trait2_anc"]].to_numpy(),
    "conditional_SD": np.sqrt(np.diag(error_ancestral["node_covariance"][tip])),
    "withheld_simulated_value": truth.loc[tip],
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
      <th>observed</th>
      <th>latent_tip_mean</th>
      <th>conditional_SD</th>
      <th>withheld_simulated_value</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>trait1</th>
      <td>-1.122733</td>
      <td>-0.329593</td>
      <td>0.495496</td>
      <td>0.184911</td>
    </tr>
    <tr>
      <th>trait2</th>
      <td>-0.026513</td>
      <td>-0.012870</td>
      <td>0.079024</td>
      <td>-0.043285</td>
    </tr>
  </tbody>
</table>
</div>



A noisy tip now has a **latent** trait estimate and nonzero conditional uncertainty. The measured value is evidence about that latent value, rather than an exact constraint. Information from relatives and correlated traits can influence the estimate. The true simulated value is not supplied to either fitting call, and this one table is not an accuracy study.

Known error makes the likelihood nonseparable, so numerical optimization replaces the simple analytic BM solution. Inspect convergence and the retained starts. Zero or lower-rank evolutionary diffusion can be a legitimate boundary when known error keeps the observed covariance nonsingular; correlations involving a zero evolutionary variance are undefined and reported as NaN. In contrast, certain combinations of exact and noisy observations have an unbounded likelihood. The method diagnoses an unconstrained exact-tip scatter direction rather than silently adding variance to obtain a finite fit.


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


<div class="toyplot" id="t3e166f52071740ad8bf31cce3ad6f73d" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="460.0px" viewBox="0 0 820.0 460.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8f6118b450d7496c82a15c838367f798"><g class="toyplot-coordinates-Cartesian" id="t5c9ad941e837442f96a65b89f3a9b0fa"><clipPath id="ta0e0b471c46443a39481759b5c003155"><rect x="78.00726367899293" y="50.0" width="720.0" height="360.0"></rect></clipPath><g clip-path="url(#ta0e0b471c46443a39481759b5c003155)"></g><g class="toyplot-coordinates-Axis" id="t7f944d45f5f44a099a1cc0d5a42fd3c9" transform="translate(78.00726367899293,410.0)rotate(-90.0)"><line x1="87.75231440889635" y1="0" x2="359.0028146089897" y2="0" style=""></line><g><line x1="87.75231440889635" y1="0" x2="87.75231440889635" y2="5.0" style=""></line><line x1="153.5100114271008" y1="0" x2="153.5100114271008" y2="5.0" style=""></line><line x1="219.26770844530526" y1="0" x2="219.26770844530526" y2="5.0" style=""></line><line x1="285.02540546350974" y1="0" x2="285.02540546350974" y2="5.0" style=""></line><line x1="350.78310248171414" y1="0" x2="350.78310248171414" y2="5.0" style=""></line></g><g><g transform="translate(87.75231440889635,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(153.5100114271008,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(219.26770844530526,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(285.02540546350974,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(350.78310248171414,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tcc07790b42a343d3965775c1354242a4"><clipPath id="tc6d8d5f5ee1d483ea02859268e5b769a"><rect x="35.0" y="35.0" width="750.0" height="390.0"></rect></clipPath><g clip-path="url(#tc6d8d5f5ee1d483ea02859268e5b769a)"><g class="toytree-Annotation-TipTiles" id="ta76979c30dbb4200a56f9c83897e3f8b" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 86.807396 364.24769 L 111.20713 364.24769 L 111.20713 384.24769 L 86.807396 384.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 111.20713 364.24769 L 135.60687 364.24769 L 135.60687 384.24769 L 111.20713 384.24769 Z" style="fill:rgb(77.9%,25.7%,24.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 135.60687 364.24769 L 160.0066 364.24769 L 160.0066 384.24769 L 135.60687 384.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.0066 364.24769 L 184.40634 364.24769 L 184.40634 384.24769 L 160.0066 384.24769 Z" style="fill:rgb(81.5%,32.7%,27.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 184.40634 364.24769 L 208.80608 364.24769 L 208.80608 384.24769 L 184.40634 384.24769 Z" style="fill:rgb(98.1%,91.1%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 208.80608 364.24769 L 233.20581 364.24769 L 233.20581 384.24769 L 208.80608 384.24769 Z" style="fill:rgb(98.2%,90.5%,86.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 233.20581 364.24769 L 257.60555 364.24769 L 257.60555 384.24769 L 233.20581 384.24769 Z" style="fill:rgb(89.2%,49.7%,39.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 257.60555 364.24769 L 282.00528 364.24769 L 282.00528 384.24769 L 257.60555 384.24769 Z" style="fill:rgb(98.2%,79.5%,69.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.00528 364.24769 L 306.40502 364.24769 L 306.40502 384.24769 L 282.00528 384.24769 Z" style="fill:rgb(98.9%,87.3%,80.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 306.40502 364.24769 L 330.80475 364.24769 L 330.80475 384.24769 L 306.40502 384.24769 Z" style="fill:rgb(75.0%,86.3%,92.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 330.80475 364.24769 L 355.20449 364.24769 L 355.20449 384.24769 L 330.80475 384.24769 Z" style="fill:rgb(38.7%,65.5%,80.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 355.20449 364.24769 L 379.60423 364.24769 L 379.60423 384.24769 L 355.20449 384.24769 Z" style="fill:rgb(76.7%,87.1%,92.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 379.60423 364.24769 L 404.00396 364.24769 L 404.00396 384.24769 L 379.60423 384.24769 Z" style="fill:rgb(99.0%,87.0%,79.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.00396 364.24769 L 428.4037 364.24769 L 428.4037 384.24769 L 404.00396 384.24769 Z" style="fill:rgb(62.2%,7.0%,15.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 428.4037 364.24769 L 452.80343 364.24769 L 452.80343 384.24769 L 428.4037 384.24769 Z" style="fill:rgb(99.1%,86.4%,78.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 452.80343 364.24769 L 477.20317 364.24769 L 477.20317 384.24769 L 452.80343 384.24769 Z" style="fill:rgb(37.9%,65.0%,80.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.20317 364.24769 L 501.60291 364.24769 L 501.60291 384.24769 L 477.20317 384.24769 Z" style="fill:rgb(32.6%,61.6%,78.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 501.60291 364.24769 L 526.00264 364.24769 L 526.00264 384.24769 L 501.60291 384.24769 Z" style="fill:rgb(39.7%,66.2%,81.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.00264 364.24769 L 550.40238 364.24769 L 550.40238 384.24769 L 526.00264 384.24769 Z" style="fill:rgb(23.6%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.40238 364.24769 L 574.80211 364.24769 L 574.80211 384.24769 L 550.40238 384.24769 Z" style="fill:rgb(36.0%,63.8%,79.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 574.80211 364.24769 L 599.20185 364.24769 L 599.20185 384.24769 L 574.80211 384.24769 Z" style="fill:rgb(72.2%,84.8%,91.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.20185 364.24769 L 623.60158 364.24769 L 623.60158 384.24769 L 599.20185 384.24769 Z" style="fill:rgb(94.0%,95.5%,96.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.60158 364.24769 L 648.00132 364.24769 L 648.00132 384.24769 L 623.60158 384.24769 Z" style="fill:rgb(25.2%,56.2%,75.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.00132 364.24769 L 672.40106 364.24769 L 672.40106 384.24769 L 648.00132 384.24769 Z" style="fill:rgb(89.4%,93.3%,95.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.40106 364.24769 L 696.80079 364.24769 L 696.80079 384.24769 L 672.40106 384.24769 Z" style="fill:rgb(77.4%,87.5%,92.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.80079 364.24769 L 721.20053 364.24769 L 721.20053 384.24769 L 696.80079 384.24769 Z" style="fill:rgb(33.2%,62.0%,78.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.20053 364.24769 L 745.60026 364.24769 L 745.60026 384.24769 L 721.20053 384.24769 Z" style="fill:rgb(98.0%,91.8%,88.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.60026 364.24769 L 770 364.24769 L 770 384.24769 L 745.60026 384.24769 Z" style="fill:rgb(78.3%,87.9%,93.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t39b4fe56b8c641e6b794a5c9d524fb02" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 86.807396 390.24769 L 111.20713 390.24769 L 111.20713 410.24769 L 86.807396 410.24769 Z" style="fill:rgb(84.3%,90.9%,94.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 111.20713 390.24769 L 135.60687 390.24769 L 135.60687 410.24769 L 111.20713 410.24769 Z" style="fill:rgb(74.6%,19.0%,21.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 135.60687 390.24769 L 160.0066 390.24769 L 160.0066 410.24769 L 135.60687 410.24769 Z" style="fill:rgb(94.6%,62.1%,49.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 160.0066 390.24769 L 184.40634 390.24769 L 184.40634 410.24769 L 160.0066 410.24769 Z" style="fill:rgb(79.8%,88.7%,93.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 184.40634 390.24769 L 208.80608 390.24769 L 208.80608 410.24769 L 184.40634 410.24769 Z" style="fill:rgb(66.3%,81.8%,89.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 208.80608 390.24769 L 233.20581 390.24769 L 233.20581 410.24769 L 208.80608 410.24769 Z" style="fill:rgb(79.6%,28.9%,26.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 233.20581 390.24769 L 257.60555 390.24769 L 257.60555 410.24769 L 233.20581 410.24769 Z" style="fill:rgb(98.8%,87.8%,81.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 257.60555 390.24769 L 282.00528 390.24769 L 282.00528 410.24769 L 257.60555 410.24769 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 282.00528 390.24769 L 306.40502 390.24769 L 306.40502 410.24769 L 282.00528 410.24769 Z" style="fill:rgb(52.4%,3.8%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 306.40502 390.24769 L 330.80475 390.24769 L 330.80475 410.24769 L 306.40502 410.24769 Z" style="fill:rgb(98.0%,78.8%,69.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 330.80475 390.24769 L 355.20449 390.24769 L 355.20449 410.24769 L 330.80475 410.24769 Z" style="fill:rgb(97.8%,92.7%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 355.20449 390.24769 L 379.60423 390.24769 L 379.60423 410.24769 L 355.20449 410.24769 Z" style="fill:rgb(92.2%,56.8%,44.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 379.60423 390.24769 L 404.00396 390.24769 L 404.00396 410.24769 L 379.60423 410.24769 Z" style="fill:rgb(86.9%,44.4%,35.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 404.00396 390.24769 L 428.4037 390.24769 L 428.4037 410.24769 L 404.00396 410.24769 Z" style="fill:rgb(95.9%,65.8%,52.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 428.4037 390.24769 L 452.80343 390.24769 L 452.80343 410.24769 L 428.4037 410.24769 Z" style="fill:rgb(24.7%,55.6%,75.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 452.80343 390.24769 L 477.20317 390.24769 L 477.20317 410.24769 L 452.80343 410.24769 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 477.20317 390.24769 L 501.60291 390.24769 L 501.60291 410.24769 L 477.20317 410.24769 Z" style="fill:rgb(89.0%,93.1%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 501.60291 390.24769 L 526.00264 390.24769 L 526.00264 410.24769 L 501.60291 410.24769 Z" style="fill:rgb(97.6%,93.6%,91.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 526.00264 390.24769 L 550.40238 390.24769 L 550.40238 410.24769 L 526.00264 410.24769 Z" style="fill:rgb(98.5%,89.5%,84.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 550.40238 390.24769 L 574.80211 390.24769 L 574.80211 410.24769 L 550.40238 410.24769 Z" style="fill:rgb(52.7%,74.4%,85.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 574.80211 390.24769 L 599.20185 390.24769 L 599.20185 410.24769 L 574.80211 410.24769 Z" style="fill:rgb(95.7%,64.9%,51.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 599.20185 390.24769 L 623.60158 390.24769 L 623.60158 410.24769 L 599.20185 410.24769 Z" style="fill:rgb(87.1%,92.2%,95.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 623.60158 390.24769 L 648.00132 390.24769 L 648.00132 410.24769 L 623.60158 410.24769 Z" style="fill:rgb(94.9%,95.9%,96.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 648.00132 390.24769 L 672.40106 390.24769 L 672.40106 410.24769 L 648.00132 410.24769 Z" style="fill:rgb(58.6%,5.8%,15.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 672.40106 390.24769 L 696.80079 390.24769 L 696.80079 410.24769 L 672.40106 410.24769 Z" style="fill:rgb(80.8%,31.4%,27.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 696.80079 390.24769 L 721.20053 390.24769 L 721.20053 410.24769 L 696.80079 410.24769 Z" style="fill:rgb(83.4%,90.5%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 721.20053 390.24769 L 745.60026 390.24769 L 745.60026 410.24769 L 721.20053 410.24769 Z" style="fill:rgb(97.2%,74.0%,62.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 745.60026 390.24769 L 770 390.24769 L 770 410.24769 L 745.60026 410.24769 Z" style="fill:rgb(52.5%,3.9%,14.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t3c9f18dfe75b4714a85b511082007c05"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 172.6 100.3 L 99.0 100.3 L 99.0 248.3" id="36,0" style=""></path><path d="M 135.6 199.0 L 123.4 199.0 L 123.4 260.6" id="28,1" style=""></path><path d="M 135.6 199.0 L 147.8 199.0 L 147.8 272.9" id="28,2" style=""></path><path d="M 190.5 199.0 L 172.2 199.0 L 172.2 248.3" id="30,3" style=""></path><path d="M 208.8 223.6 L 196.6 223.6 L 196.6 254.4" id="29,4" style=""></path><path d="M 208.8 223.6 L 221.0 223.6 L 221.0 260.6" id="29,5" style=""></path><path d="M 204.2 149.6 L 245.4 149.6 L 245.4 248.3" id="32,6" style=""></path><path d="M 288.1 149.6 L 269.8 149.6 L 269.8 272.9" id="34,7" style=""></path><path d="M 306.4 174.3 L 294.2 174.3 L 294.2 285.3" id="33,8" style=""></path><path d="M 306.4 174.3 L 318.6 174.3 L 318.6 248.3" id="33,9" style=""></path><path d="M 361.3 199.0 L 343.0 199.0 L 343.0 260.6" id="38,10" style=""></path><path d="M 379.6 223.6 L 367.4 223.6 L 367.4 260.6" id="37,11" style=""></path><path d="M 379.6 223.6 L 391.8 223.6 L 391.8 248.3" id="37,12" style=""></path><path d="M 428.4 199.0 L 416.2 199.0 L 416.2 260.6" id="39,13" style=""></path><path d="M 428.4 199.0 L 440.6 199.0 L 440.6 272.9" id="39,14" style=""></path><path d="M 477.2 174.3 L 465.0 174.3 L 465.0 248.3" id="41,15" style=""></path><path d="M 477.2 174.3 L 489.4 174.3 L 489.4 266.8" id="41,16" style=""></path><path d="M 474.9 125.0 L 513.8 125.0 L 513.8 309.9" id="43,17" style=""></path><path d="M 550.4 199.0 L 538.2 199.0 L 538.2 248.3" id="44,18" style=""></path><path d="M 550.4 199.0 L 562.6 199.0 L 562.6 260.6" id="44,19" style=""></path><path d="M 568.7 174.3 L 587.0 174.3 L 587.0 285.3" id="45,20" style=""></path><path d="M 623.6 174.3 L 611.4 174.3 L 611.4 248.3" id="46,21" style=""></path><path d="M 623.6 174.3 L 635.8 174.3 L 635.8 266.8" id="46,22" style=""></path><path d="M 628.2 125.0 L 660.2 125.0 L 660.2 309.9" id="48,23" style=""></path><path d="M 696.8 125.0 L 684.6 125.0 L 684.6 248.3" id="51,24" style=""></path><path d="M 696.8 125.0 L 709.0 125.0 L 709.0 279.1" id="51,25" style=""></path><path d="M 715.1 100.3 L 733.4 100.3 L 733.4 322.2" id="52,26" style=""></path><path d="M 736.5 75.7 L 757.8 75.7 L 757.8 248.3" id="53,27" style=""></path><path d="M 163.1 174.3 L 135.6 174.3 L 135.6 199.0" id="31,28" style=""></path><path d="M 190.5 199.0 L 208.8 199.0 L 208.8 223.6" id="30,29" style=""></path><path d="M 163.1 174.3 L 190.5 174.3 L 190.5 199.0" id="31,30" style=""></path><path d="M 204.2 149.6 L 163.1 149.6 L 163.1 174.3" id="32,31" style=""></path><path d="M 246.2 125.0 L 204.2 125.0 L 204.2 149.6" id="35,32" style=""></path><path d="M 288.1 149.6 L 306.4 149.6 L 306.4 174.3" id="34,33" style=""></path><path d="M 246.2 125.0 L 288.1 125.0 L 288.1 149.6" id="35,34" style=""></path><path d="M 172.6 100.3 L 246.2 100.3 L 246.2 125.0" id="36,35" style=""></path><path d="M 362.1 75.7 L 172.6 75.7 L 172.6 100.3" id="50,36" style=""></path><path d="M 361.3 199.0 L 379.6 199.0 L 379.6 223.6" id="38,37" style=""></path><path d="M 394.9 174.3 L 361.3 174.3 L 361.3 199.0" id="40,38" style=""></path><path d="M 394.9 174.3 L 428.4 174.3 L 428.4 199.0" id="40,39" style=""></path><path d="M 436.0 149.6 L 394.9 149.6 L 394.9 174.3" id="42,40" style=""></path><path d="M 436.0 149.6 L 477.2 149.6 L 477.2 174.3" id="42,41" style=""></path><path d="M 474.9 125.0 L 436.0 125.0 L 436.0 149.6" id="43,42" style=""></path><path d="M 551.5 100.3 L 474.9 100.3 L 474.9 125.0" id="49,43" style=""></path><path d="M 568.7 174.3 L 550.4 174.3 L 550.4 199.0" id="45,44" style=""></path><path d="M 596.2 149.6 L 568.7 149.6 L 568.7 174.3" id="47,45" style=""></path><path d="M 596.2 149.6 L 623.6 149.6 L 623.6 174.3" id="47,46" style=""></path><path d="M 628.2 125.0 L 596.2 125.0 L 596.2 149.6" id="48,47" style=""></path><path d="M 551.5 100.3 L 628.2 100.3 L 628.2 125.0" id="49,48" style=""></path><path d="M 362.1 75.7 L 551.5 75.7 L 551.5 100.3" id="50,49" style=""></path><path d="M 549.3 51.0 L 362.1 51.0 L 362.1 75.7" id="54,50" style=""></path><path d="M 715.1 100.3 L 696.8 100.3 L 696.8 125.0" id="52,51" style=""></path><path d="M 736.5 75.7 L 715.1 75.7 L 715.1 100.3" id="53,52" style=""></path><path d="M 549.3 51.0 L 736.5 51.0 L 736.5 75.7" id="54,53" style=""></path></g><g class="toytree-AlignEdges" style="stroke:rgb(66.0%,66.0%,66.0%);stroke-opacity:0.75;stroke-dasharray:2,4;stroke-linecap:round;stroke-linejoin:round;stroke-width:2"><path d="M 99.0 322.2 L 99.0 248.3"></path><path d="M 123.4 322.2 L 123.4 260.6"></path><path d="M 147.8 322.2 L 147.8 272.9"></path><path d="M 172.2 322.2 L 172.2 248.3"></path><path d="M 196.6 322.2 L 196.6 254.4"></path><path d="M 221.0 322.2 L 221.0 260.6"></path><path d="M 245.4 322.2 L 245.4 248.3"></path><path d="M 269.8 322.2 L 269.8 272.9"></path><path d="M 294.2 322.2 L 294.2 285.3"></path><path d="M 318.6 322.2 L 318.6 248.3"></path><path d="M 343.0 322.2 L 343.0 260.6"></path><path d="M 367.4 322.2 L 367.4 260.6"></path><path d="M 391.8 322.2 L 391.8 248.3"></path><path d="M 416.2 322.2 L 416.2 260.6"></path><path d="M 440.6 322.2 L 440.6 272.9"></path><path d="M 465.0 322.2 L 465.0 248.3"></path><path d="M 489.4 322.2 L 489.4 266.8"></path><path d="M 513.8 322.2 L 513.8 309.9"></path><path d="M 538.2 322.2 L 538.2 248.3"></path><path d="M 562.6 322.2 L 562.6 260.6"></path><path d="M 587.0 322.2 L 587.0 285.3"></path><path d="M 611.4 322.2 L 611.4 248.3"></path><path d="M 635.8 322.2 L 635.8 266.8"></path><path d="M 660.2 322.2 L 660.2 309.9"></path><path d="M 684.6 322.2 L 684.6 248.3"></path><path d="M 709.0 322.2 L 709.0 279.1"></path><path d="M 733.4 322.2 L 733.4 322.2"></path><path d="M 757.8 322.2 L 757.8 248.3"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(99.0073,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(123.407,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(147.807,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(172.206,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(196.606,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(221.006,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(245.406,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(269.805,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(294.205,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(318.605,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(343.005,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(367.404,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(391.804,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(416.204,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(440.604,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(465.003,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(489.403,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(513.803,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(538.203,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(562.602,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(587.002,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(611.402,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(635.801,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(660.201,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(684.601,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(709.001,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(733.4,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(757.8,322.248)rotate(90)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g></g></g><g class="toyplot-mark-Text" id="t473bfaa23a0a4346b0a73ad162c3895a"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00726367899293,322.2476855911037)"><text x="-49.008" y="55.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 1</text></g></g></g><g class="toyplot-mark-Text" id="t3244aeaa159147469c96cd6089fa778d"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(99.00726367899293,322.2476855911037)"><text x="-49.008" y="81.066" style="fill:rgb(14.9%,14.9%,14.9%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Trait 2</text></g></g></g></g><g transform="translate(410.0,42.0)"><text x="-194.481" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU observations: unequal attraction and branch durations</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t8f6118b450d7496c82a15c838367f798";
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
        })(modules["toyplot.coordinates.Axis"],"t7f944d45f5f44a099a1cc0d5a42fd3c9",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 4.140164542498108, "min": -1.33447973983339}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 360.0, "min": 0.0}, "scale": "linear"}]);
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



The same ancestral method handles OU without a new output convention. It returns a conditional covariance matrix for each node, and verifies the nondefault selection structure and bounds saved in the fit. Use the matching simulator parameters for further realizations: `diagonal_fit.simulation_params` supplies `(R, A)` and `diagonal_fit.simulation_optimum` supplies the optimum vector. Also pass its root vector explicitly; the simulator's default root is zero.


```python
ou_ancestral = ou_tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
    ou_observed, model_fit=diagonal_fit,
)
ou_ancestral["data"].iloc[ou_tree.ntips:].head()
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
      <th>28</th>
      <td>2.169859</td>
      <td>0.269574</td>
      <td>-0.224736</td>
      <td>0.177216</td>
    </tr>
    <tr>
      <th>29</th>
      <td>1.309950</td>
      <td>0.155370</td>
      <td>-0.586822</td>
      <td>0.164650</td>
    </tr>
    <tr>
      <th>30</th>
      <td>1.828716</td>
      <td>0.208250</td>
      <td>-0.407580</td>
      <td>0.173742</td>
    </tr>
    <tr>
      <th>31</th>
      <td>1.918683</td>
      <td>0.259405</td>
      <td>-0.218981</td>
      <td>0.175639</td>
    </tr>
    <tr>
      <th>32</th>
      <td>1.562926</td>
      <td>0.308453</td>
      <td>-0.197229</td>
      <td>0.177294</td>
    </tr>
  </tbody>
</table>
</div>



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


<div class="toyplot" id="t27c725a477bf41d191ec9eb9fa6cfa41" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="430.0px" viewBox="0 0 820.0 430.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tbb17d8fa13004977a0c8b61211526179"><g class="toyplot-coordinates-Cartesian" id="tb18fe94c2dba4e329dbf747636c7b318"><clipPath id="t67a8c5bf502f430e98ca3758fc1c7841"><rect x="185.0" y="45.0" width="580.0" height="305.0"></rect></clipPath><g clip-path="url(#t67a8c5bf502f430e98ca3758fc1c7841)"><g class="toyplot-mark-Plot" style="fill:none" id="tfebdf44464324ca4879cf11ff7e9abd9"><g class="toyplot-Series"><path d="M 709.0799999999999 319.64285714285717 L 723.64 319.64285714285717" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t49d804256e07481aa274ad32a948a2eb"><g class="toyplot-Series"><path d="M 710.7599999999999 278.9285714285714 L 727.5600000000001 278.9285714285714" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t71c5c5f24b2e462894b4e80c6f343e3c"><g class="toyplot-Series"><path d="M 715.8000000000001 238.2142857142857 L 728.68 238.2142857142857" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb706d316a5f74ec19eab7020d0bb1376"><g class="toyplot-Series"><path d="M 672.12 197.5 L 731.48 197.5" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t147e0992ffa4492b9041451811f89adb"><g class="toyplot-Series"><path d="M 704.0400000000001 156.78571428571428 L 726.4399999999999 156.78571428571428" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tcc913eee00104d918fbdb566a73208ce"><g class="toyplot-Series"><path d="M 714.12 116.07142857142858 L 727.0 116.07142857142858" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t558b08f908ba48c4a9012f184126b86f"><g class="toyplot-Series"><path d="M 573.56 75.35714285714285 L 728.68 75.35714285714285" style="stroke:rgb(82.7%,82.7%,82.7%);stroke-opacity:1.0;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="td042cbb3d91c447789696baf14b4fe25"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(709.0799999999999, 319.64285714285717)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(710.7599999999999, 278.9285714285714)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(715.8000000000001, 238.2142857142857)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(672.12, 197.5)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(704.0400000000001, 156.78571428571428)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(714.12, 116.07142857142858)"><circle r="4.0"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(573.56, 75.35714285714285)"><circle r="4.0"></circle></g></g></g><g class="toyplot-mark-Point" id="t7ea652bd84f442b782870dc08a4303f7"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(723.64, 319.64285714285717)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(727.5600000000001, 278.9285714285714)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(728.68, 238.2142857142857)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(731.48, 197.5)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(726.4399999999999, 156.78571428571428)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(727.0, 116.07142857142858)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(728.68, 75.35714285714285)"><polygon points="-4.5,4.5 0,-4.5 4.5,4.5"></polygon></g></g></g><g class="toyplot-mark-Plot" style="fill:none;stroke-dasharray:4,3" id="tbb6443a7589a4b16bb060ea9a1237b7e"><g class="toyplot-Series"><path d="M 727.0 340.0 L 727.0 55.0" style="stroke:rgb(50.2%,50.2%,50.2%);stroke-dasharray:4,3;stroke-opacity:1.0;stroke-width:2.0"></path></g></g></g><g class="toyplot-coordinates-Axis" id="t95cb4483a85f49bea89aa61a864810d5" transform="translate(195.0,340.0)translate(0,10.0)"><line x1="378.55999999999995" y1="0" x2="536.48" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(280.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">50</text></g><g transform="translate(560.0,6)"><text x="-8.34" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">100</text></g></g><g transform="translate(280.0,22)"><text x="-92.346" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Non-root joint 95% coverage (%)</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="tdbcaa3de471e463d9e6a98be2b119700" transform="translate(195.0,340.0)rotate(-90.0)translate(0,-10.0)"><line x1="0" y1="0" x2="285.0" y2="0" style=""></line><g><g transform="translate(20.357142857142858,-6)rotate(90)"><text x="-15.0" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM</text></g><g transform="translate(61.07142857142857,-6)rotate(90)"><text x="-59.45000000000001" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM with error</text></g><g transform="translate(101.78571428571429,-6)rotate(90)"><text x="-46.120000000000005" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Scalar OU</text></g><g transform="translate(142.5,-6)rotate(90)"><text x="-59.45000000000001" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">OU with error</text></g><g transform="translate(183.21428571428572,-6)rotate(90)"><text x="-57.24" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Diagonal OU</text></g><g transform="translate(223.92857142857142,-6)rotate(90)"><text x="-43.34" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">Weak OU</text></g><g transform="translate(264.64285714285717,-6)rotate(90)"><text x="-56.13" y="2.5549999999999997" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">BM, 16 traits</text></g></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g><g class="toyplot-mark-Text" id="t42869ea464d14f1387ce4ece547e7aa4"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,25.0)"><text x="-184.062" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Confirmation study: fitted parameters versus known-parameter oracle</text></g></g></g><g class="toyplot-mark-Text" id="t50abf004b5b6468fb9e319bb09446042"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(410.0,395.0)"><text x="-185.40599999999998" y="3.066" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:normal;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">Teal circles: fitted; salmon triangles: oracle; dashed line: nominal 95%</text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t27c725a477bf41d191ec9eb9fa6cfa41";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "tbb17d8fa13004977a0c8b61211526179";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tfebdf44464324ca4879cf11ff7e9abd9","data","plot data",["x", "y0"],[[91.8, 94.4], [0.0, 0.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t49d804256e07481aa274ad32a948a2eb","data","plot data",["x", "y0"],[[92.1, 95.1], [1.0, 1.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t71c5c5f24b2e462894b4e80c6f343e3c","data","plot data",["x", "y0"],[[93.0, 95.3], [2.0, 2.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb706d316a5f74ec19eab7020d0bb1376","data","plot data",["x", "y0"],[[85.2, 95.8], [3.0, 3.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t147e0992ffa4492b9041451811f89adb","data","plot data",["x", "y0"],[[90.9, 94.9], [4.0, 4.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcc913eee00104d918fbdb566a73208ce","data","plot data",["x", "y0"],[[92.7, 95.0], [5.0, 5.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t558b08f908ba48c4a9012f184126b86f","data","plot data",["x", "y0"],[[67.6, 95.3], [6.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td042cbb3d91c447789696baf14b4fe25","data","point",["x", "y0"],[[91.8, 92.1, 93.0, 85.2, 90.9, 92.7, 67.6], [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7ea652bd84f442b782870dc08a4303f7","data","point",["x", "y0"],[[94.4, 95.1, 95.3, 95.8, 94.9, 95.0, 95.3], [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tbb6443a7589a4b16bb060ea9a1237b7e","data","plot data",["x", "y0"],[[95.0, 95.0], [-0.5, 6.5]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t95cb4483a85f49bea89aa61a864810d5",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 100.0, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 560.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tdbcaa3de471e463d9e6a98be2b119700",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 6.5, "min": -0.5}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 285.0, "min": 0.0}, "scale": "linear"}]);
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
