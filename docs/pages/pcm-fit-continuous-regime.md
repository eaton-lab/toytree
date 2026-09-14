<div class="nb-md-page-hook" aria-hidden="true"></div>

# Continuous traits under supplied evolutionary regimes

Does a trait evolve faster in one environment than another? Do lineages in different environments tend toward different trait values? These are different biological questions. A **regime-specific Brownian motion (BM)** model addresses differences in the accumulation of variance. A **regime-specific Ornstein–Uhlenbeck (OU)** model addresses differences in expected trait trajectories toward optima.

This page uses `fit_continuous_regime_ml` to fit both kinds of model with a brief handoff to ancestral reconstruction. We begin with a BM example that compares one diffusion rate with two supplied rates, then examine OU optima and known measurement error. Reconstruction conditions on the supplied regimes and fitted parameters. The method estimates neither regime assignments nor their uncertainty.

If all branches share one process, start with [continuous ML fitting](pcm-fit-continuous.md). If your question concerns a categorical response and *unobserved* rate regimes, see [hidden-rate CTMCs](pcm-fit-discrete-hidden.md). The [continuous simulation page](pcm-simulate-continuous.md) introduces the generator used here. Regime-specific OU models follow the comparative framework discussed by [Beaulieu et al. (2012)](#references).


```python
import numpy as np
import pandas as pd
import toyplot
import toytree
```

## What a regime means

A regime is a label you supply for an evolutionary process on a branch: for example, an independently established habitat history. **The label on a nonroot node applies to its entire incoming branch.** Assigning a new regime to a clade therefore includes the branch leading into that clade. This convention matches `simulate_continuous_trait`.

Use a node-indexed Series or a tree feature. Every nonroot node needs a label, including internal nodes. A table of present-day habitats alone does not specify the historical regime map. This first implementation does not place changes partway along a branch. It accepts string or integer regime labels; keep their type consistent.

| Process and sharing | What varies by regime? | What is shared? |
| --- | --- | --- |
| `model="BM", shared=None` | Diffusion variance rate, `sigma2` | Root mean |
| `model="BM", shared=("sigma2",)` | Nothing in the process | Diffusion variance rate and root mean |
| `model="OU", shared=None` | Optimum | Diffusion variance rate and attraction, `alpha` |
| `model="OU", shared=("sigma2", "alpha", "optimum")` | Nothing in the process | Diffusion, attraction, and optimum |

These are the supported sharing structures. A regime-specific OU diffusion or attraction model requires a further extension. More parameters are not automatically more informative: a regime that appears on only a short terminal edge may have very little independent evidence.

## Main example: faster BM evolution in a clade

Under BM, a branch of duration $t$ adds variance $sigma^2 t$ and has no directional tendency to change the mean. A larger diffusion rate therefore predicts more variability, rather than a systematically larger trait value. This distinction is central to interpreting the fitted table. BM also supplies the covariance underlying the comparative framework of [Felsenstein (1985)](#references).

We generate a tree of 40 tips with a crown age of 3 time units. As in the [simulation examples](pcm-simulate-continuous.md), a fast clade is shown in salmon and slower edges in dark cyan. The root starts at 5 trait units, and the generating diffusion rates are 0.2 and 1.6 trait units squared per time unit. Retaining all simulated node values lets us check reconstruction later; fitting receives only the tips.


```python
tree = toytree.rtree.birth_death_conditioned_tree(
    ntips=40, crown_age=3.0, seed=601,
)
regime = pd.Series("slow", index=range(tree.nnodes), name="regime")
fast_nodes = [node.idx for node in tree.treenode.children[0].traverse()]
regime.loc[fast_nodes] = "fast"
tree.set_node_data("regime", regime, inplace=True)

truth = tree.pcm.simulate_continuous_trait(
    model="BM", params={"slow": 0.2, "fast": 1.6}, regime="regime",
    root_state=5.0, name="size", seed=602,
)
observed = truth.iloc[:tree.ntips].copy()
tree.set_node_data("size", observed, inplace=True)

trait_map = toyplot.color.brewer.map(
    "BlueRed", domain_min=observed.min(), domain_max=observed.max(),
)
edge_colors = ["salmon" if value == "fast" else "darkcyan" for value in regime]
canvas = toyplot.Canvas(width=820, height=540)
axes = canvas.cartesian(bounds=(55, 700, 55, 480))
_, axes, mark = tree.draw(
    axes=axes, edge_colors=edge_colors, node_colors=("size", trait_map),
    node_sizes=7, node_mask=(True, False, False), scale_bar=True,
    tip_labels_style={"font-size": 10},
    label="Observed sizes; fast clade in salmon, slow edges in dark cyan",
)
tree.annotate.add_tip_tiles(axes, offset=38, depth=20, color=("size", trait_map))
canvas.color_scale(trait_map, x1=785, y1=110, x2=785, y2=350, label="Size");
```


<div class="toyplot" id="t3c5a40b518064f3aabc718b3c425facf" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="540.0px" viewBox="0 0 820.0 540.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t92f220025e38471a8082baf73b9ab23d"><g class="toyplot-coordinates-Cartesian" id="t3f855b61a08c4b20aec96c2754a718f7"><clipPath id="t484307f4ebf54ec78b80d11bb6294eac"><rect x="55.0" y="70.00054627960822" width="645.0" height="425.0"></rect></clipPath><g clip-path="url(#t484307f4ebf54ec78b80d11bb6294eac)"></g><g class="toyplot-coordinates-Axis" id="t13c0eacdb05e4bd59b7a59807296698e" transform="translate(55.0,495.0005462796082)"><line x1="4.95691760614298" y1="0" x2="587.4997557687423" y2="0" style=""></line><g><line x1="4.956917606143066" y1="0" x2="4.956917606143066" y2="-5.0" style=""></line><line x1="102.04739063324293" y1="0" x2="102.04739063324293" y2="-5.0" style=""></line><line x1="199.1378636603428" y1="0" x2="199.1378636603428" y2="-5.0" style=""></line><line x1="296.22833668744266" y1="0" x2="296.22833668744266" y2="-5.0" style=""></line><line x1="393.3188097145425" y1="0" x2="393.3188097145425" y2="-5.0" style=""></line><line x1="490.4092827416424" y1="0" x2="490.4092827416424" y2="-5.0" style=""></line><line x1="587.4997557687423" y1="0" x2="587.4997557687423" y2="-5.0" style=""></line></g><g><g transform="translate(4.956917606143066,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(102.04739063324293,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(199.1378636603428,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(296.22833668744266,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(393.3188097145425,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(490.4092827416424,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(587.4997557687423,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t166eebfb6e2949bab744c0034d67c893"><clipPath id="t14810dc7dc224904a959d8f872ef7e13"><rect x="45.0" y="45.0" width="665.0" height="445.0"></rect></clipPath><g clip-path="url(#t14810dc7dc224904a959d8f872ef7e13)"><g class="toytree-Annotation-TipTiles" id="t4db85218ca3f4fdeaac0fd714d8d5217" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 680.49976 468.70566 L 700.49976 468.70566 L 700.49976 479.29543 L 680.49976 479.29543 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 680.49976 458.11589 L 700.49976 458.11589 L 700.49976 468.70566 L 680.49976 468.70566 Z" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 680.49976 447.52612 L 700.49976 447.52612 L 700.49976 458.11589 L 680.49976 458.11589 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 680.49976 436.93635 L 700.49976 436.93635 L 700.49976 447.52612 L 680.49976 447.52612 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 680.49976 426.34657 L 700.49976 426.34657 L 700.49976 436.93635 L 680.49976 436.93635 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 680.49976 415.7568 L 700.49976 415.7568 L 700.49976 426.34657 L 680.49976 426.34657 Z" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 680.49976 405.16703 L 700.49976 405.16703 L 700.49976 415.7568 L 680.49976 415.7568 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 680.49976 394.57726 L 700.49976 394.57726 L 700.49976 405.16703 L 680.49976 405.16703 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 680.49976 383.98749 L 700.49976 383.98749 L 700.49976 394.57726 L 680.49976 394.57726 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 680.49976 373.39772 L 700.49976 373.39772 L 700.49976 383.98749 L 680.49976 383.98749 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 680.49976 362.80794 L 700.49976 362.80794 L 700.49976 373.39772 L 680.49976 373.39772 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 680.49976 352.21817 L 700.49976 352.21817 L 700.49976 362.80794 L 680.49976 362.80794 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 680.49976 341.6284 L 700.49976 341.6284 L 700.49976 352.21817 L 680.49976 352.21817 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 680.49976 331.03863 L 700.49976 331.03863 L 700.49976 341.6284 L 680.49976 341.6284 Z" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 680.49976 320.44886 L 700.49976 320.44886 L 700.49976 331.03863 L 680.49976 331.03863 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 680.49976 309.85909 L 700.49976 309.85909 L 700.49976 320.44886 L 680.49976 320.44886 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 680.49976 299.26931 L 700.49976 299.26931 L 700.49976 309.85909 L 680.49976 309.85909 Z" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 680.49976 288.67954 L 700.49976 288.67954 L 700.49976 299.26931 L 680.49976 299.26931 Z" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 680.49976 278.08977 L 700.49976 278.08977 L 700.49976 288.67954 L 680.49976 288.67954 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 680.49976 267.5 L 700.49976 267.5 L 700.49976 278.08977 L 680.49976 278.08977 Z" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 680.49976 256.91023 L 700.49976 256.91023 L 700.49976 267.5 L 680.49976 267.5 Z" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 680.49976 246.32046 L 700.49976 246.32046 L 700.49976 256.91023 L 680.49976 256.91023 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 680.49976 235.73069 L 700.49976 235.73069 L 700.49976 246.32046 L 680.49976 246.32046 Z" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 680.49976 225.14091 L 700.49976 225.14091 L 700.49976 235.73069 L 680.49976 235.73069 Z" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 680.49976 214.55114 L 700.49976 214.55114 L 700.49976 225.14091 L 680.49976 225.14091 Z" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 680.49976 203.96137 L 700.49976 203.96137 L 700.49976 214.55114 L 680.49976 214.55114 Z" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 680.49976 193.3716 L 700.49976 193.3716 L 700.49976 203.96137 L 680.49976 203.96137 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 680.49976 182.78183 L 700.49976 182.78183 L 700.49976 193.3716 L 680.49976 193.3716 Z" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 680.49976 172.19206 L 700.49976 172.19206 L 700.49976 182.78183 L 680.49976 182.78183 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 680.49976 161.60228 L 700.49976 161.60228 L 700.49976 172.19206 L 680.49976 172.19206 Z" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 680.49976 151.01251 L 700.49976 151.01251 L 700.49976 161.60228 L 680.49976 161.60228 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 680.49976 140.42274 L 700.49976 140.42274 L 700.49976 151.01251 L 680.49976 151.01251 Z" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 680.49976 129.83297 L 700.49976 129.83297 L 700.49976 140.42274 L 680.49976 140.42274 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 680.49976 119.2432 L 700.49976 119.2432 L 700.49976 129.83297 L 680.49976 129.83297 Z" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 680.49976 108.65343 L 700.49976 108.65343 L 700.49976 119.2432 L 680.49976 119.2432 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 680.49976 98.063654 L 700.49976 98.063654 L 700.49976 108.65343 L 680.49976 108.65343 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 680.49976 87.473883 L 700.49976 87.473883 L 700.49976 98.063654 L 680.49976 98.063654 Z" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 680.49976 76.884111 L 700.49976 76.884111 L 700.49976 87.473883 L 680.49976 87.473883 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 680.49976 66.29434 L 700.49976 66.29434 L 700.49976 76.884111 L 680.49976 76.884111 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 680.49976 55.704568 L 700.49976 55.704568 L 700.49976 66.29434 L 680.49976 66.29434 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t85fc2ea371a442f89c6f56e5de60a092"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 622.6 468.7 L 622.6 474.0 L 642.5 474.0" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 622.6 468.7 L 622.6 463.4 L 642.5 463.4" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 531.4 460.8 L 531.4 452.8 L 642.5 452.8" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 264.7 388.3 L 264.7 442.2 L 642.5 442.2" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 533.9 426.3 L 533.9 431.6 L 642.5 431.6" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 533.9 426.3 L 533.9 421.1 L 642.5 421.1" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 639.0 405.2 L 639.0 410.5 L 642.5 410.5" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 639.0 405.2 L 639.0 399.9 L 642.5 399.9" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 642.0 384.0 L 642.0 389.3 L 642.5 389.3" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 642.0 384.0 L 642.0 378.7 L 642.5 378.7" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 612.6 376.0 L 612.6 368.1 L 642.5 368.1" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.3 352.2 L 585.3 357.5 L 642.5 357.5" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.3 352.2 L 585.3 346.9 L 642.5 346.9" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 446.2 344.3 L 446.2 336.3 L 642.5 336.3" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 402.8 316.5 L 402.8 325.7 L 642.5 325.7" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 634.9 307.2 L 634.9 315.2 L 642.5 315.2" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 640.4 299.3 L 640.4 304.6 L 642.5 304.6" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 640.4 299.3 L 640.4 294.0 L 642.5 294.0" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 292.9 268.2 L 292.9 283.4 L 642.5 283.4" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 553.1 264.9 L 553.1 272.8 L 642.5 272.8" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 620.2 256.9 L 620.2 262.2 L 642.5 262.2" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 620.2 256.9 L 620.2 251.6 L 642.5 251.6" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 478.1 252.9 L 478.1 241.0 L 642.5 241.0" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 371.6 213.9 L 371.6 230.4 L 642.5 230.4" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 608.2 214.6 L 608.2 219.8 L 642.5 219.8" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 608.2 214.6 L 608.2 209.3 L 642.5 209.3" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 522.8 206.6 L 522.8 198.7 L 642.5 198.7" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 482.9 197.3 L 482.9 188.1 L 642.5 188.1" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 450.5 172.2 L 450.5 177.5 L 642.5 177.5" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 450.5 172.2 L 450.5 166.9 L 642.5 166.9" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 440.6 164.2 L 440.6 156.3 L 642.5 156.3" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 449.4 140.4 L 449.4 145.7 L 642.5 145.7" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 449.4 140.4 L 449.4 135.1 L 642.5 135.1" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 379.7 132.5 L 379.7 124.5 L 642.5 124.5" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 574.4 108.7 L 574.4 113.9 L 642.5 113.9" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 574.4 108.7 L 574.4 103.4 L 642.5 103.4" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 629.0 87.5 L 629.0 92.8 L 642.5 92.8" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 629.0 87.5 L 629.0 82.2 L 642.5 82.2" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 606.8 66.3 L 606.8 71.6 L 642.5 71.6" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 606.8 66.3 L 606.8 61.0 L 642.5 61.0" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 531.4 460.8 L 531.4 468.7 L 622.6 468.7" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.0 424.5 L 235.0 460.8 L 531.4 460.8" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.0 408.5 L 484.0 426.3 L 533.9 426.3" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 583.8 390.6 L 583.8 405.2 L 639.0 405.2" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 612.6 376.0 L 612.6 384.0 L 642.0 384.0" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 583.8 390.6 L 583.8 376.0 L 612.6 376.0" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.0 408.5 L 484.0 390.6 L 583.8 390.6" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 344.6 376.4 L 344.6 408.5 L 484.0 408.5" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 446.2 344.3 L 446.2 352.2 L 585.3 352.2" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 344.6 376.4 L 344.6 344.3 L 446.2 344.3" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 265.7 334.3 L 265.7 376.4 L 344.6 376.4" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 634.9 307.2 L 634.9 299.3 L 640.4 299.3" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 402.8 316.5 L 402.8 307.2 L 634.9 307.2" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 286.1 292.3 L 286.1 316.5 L 402.8 316.5" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 553.1 264.9 L 553.1 256.9 L 620.2 256.9" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 478.1 252.9 L 478.1 264.9 L 553.1 264.9" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 292.9 268.2 L 292.9 252.9 L 478.1 252.9" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 286.1 292.3 L 286.1 268.2 L 292.9 268.2" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 265.7 334.3 L 265.7 292.3 L 286.1 292.3" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 264.7 388.3 L 264.7 334.3 L 265.7 334.3" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.0 424.5 L 235.0 388.3 L 264.7 388.3" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.6 302.8 L 108.6 424.5 L 235.0 424.5" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 522.8 206.6 L 522.8 214.6 L 608.2 214.6" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 482.9 197.3 L 482.9 206.6 L 522.8 206.6" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 371.6 213.9 L 371.6 197.3 L 482.9 197.3" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.2 181.1 L 299.2 213.9 L 371.6 213.9" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 440.6 164.2 L 440.6 172.2 L 450.5 172.2" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 374.3 148.4 L 374.3 164.2 L 440.6 164.2" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 379.7 132.5 L 379.7 140.4 L 449.4 140.4" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 374.3 148.4 L 374.3 132.5 L 379.7 132.5" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.2 181.1 L 299.2 148.4 L 374.3 148.4" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.6 302.8 L 108.6 181.1 L 299.2 181.1" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 60.0 192.5 L 60.0 302.8 L 108.6 302.8" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 523.8 98.1 L 523.8 108.7 L 574.4 108.7" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 523.8 98.1 L 523.8 87.5 L 629.0 87.5" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 483.7 82.2 L 483.7 98.1 L 523.8 98.1" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 483.7 82.2 L 483.7 66.3 L 606.8 66.3" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 60.0 192.5 L 60.0 82.2 L 483.7 82.2" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(78.7%,88.2%,93.2%)" transform="translate(642.5,474.001)"><circle r="3.5"></circle></g><g id="Node-1" style="fill:rgb(57.7%,77.5%,87.2%)" transform="translate(642.5,463.411)"><circle r="3.5"></circle></g><g id="Node-2" style="fill:rgb(59.9%,78.6%,87.8%)" transform="translate(642.5,452.821)"><circle r="3.5"></circle></g><g id="Node-3" style="fill:rgb(98.0%,91.5%,87.7%)" transform="translate(642.5,442.231)"><circle r="3.5"></circle></g><g id="Node-4" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(642.5,431.641)"><circle r="3.5"></circle></g><g id="Node-5" style="fill:rgb(93.6%,60.0%,47.4%)" transform="translate(642.5,421.052)"><circle r="3.5"></circle></g><g id="Node-6" style="fill:rgb(90.4%,93.8%,95.7%)" transform="translate(642.5,410.462)"><circle r="3.5"></circle></g><g id="Node-7" style="fill:rgb(90.5%,93.9%,95.7%)" transform="translate(642.5,399.872)"><circle r="3.5"></circle></g><g id="Node-8" style="fill:rgb(97.1%,95.8%,95.0%)" transform="translate(642.5,389.282)"><circle r="3.5"></circle></g><g id="Node-9" style="fill:rgb(97.2%,95.4%,94.4%)" transform="translate(642.5,378.693)"><circle r="3.5"></circle></g><g id="Node-10" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(642.5,368.103)"><circle r="3.5"></circle></g><g id="Node-11" style="fill:rgb(56.8%,77.0%,86.9%)" transform="translate(642.5,357.513)"><circle r="3.5"></circle></g><g id="Node-12" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(642.5,346.923)"><circle r="3.5"></circle></g><g id="Node-13" style="fill:rgb(11.1%,36.5%,62.6%)" transform="translate(642.5,336.334)"><circle r="3.5"></circle></g><g id="Node-14" style="fill:rgb(41.5%,67.3%,81.7%)" transform="translate(642.5,325.744)"><circle r="3.5"></circle></g><g id="Node-15" style="fill:rgb(60.4%,78.9%,88.0%)" transform="translate(642.5,315.154)"><circle r="3.5"></circle></g><g id="Node-16" style="fill:rgb(27.4%,58.4%,76.9%)" transform="translate(642.5,304.564)"><circle r="3.5"></circle></g><g id="Node-17" style="fill:rgb(23.7%,54.2%,74.7%)" transform="translate(642.5,293.974)"><circle r="3.5"></circle></g><g id="Node-18" style="fill:rgb(34.1%,62.6%,79.2%)" transform="translate(642.5,283.385)"><circle r="3.5"></circle></g><g id="Node-19" style="fill:rgb(97.3%,74.4%,63.4%)" transform="translate(642.5,272.795)"><circle r="3.5"></circle></g><g id="Node-20" style="fill:rgb(97.0%,72.7%,61.2%)" transform="translate(642.5,262.205)"><circle r="3.5"></circle></g><g id="Node-21" style="fill:rgb(99.2%,86.1%,78.4%)" transform="translate(642.5,251.615)"><circle r="3.5"></circle></g><g id="Node-22" style="fill:rgb(81.3%,89.5%,93.9%)" transform="translate(642.5,241.026)"><circle r="3.5"></circle></g><g id="Node-23" style="fill:rgb(74.4%,18.5%,21.2%)" transform="translate(642.5,230.436)"><circle r="3.5"></circle></g><g id="Node-24" style="fill:rgb(83.4%,36.6%,29.7%)" transform="translate(642.5,219.846)"><circle r="3.5"></circle></g><g id="Node-25" style="fill:rgb(92.3%,56.9%,45.0%)" transform="translate(642.5,209.256)"><circle r="3.5"></circle></g><g id="Node-26" style="fill:rgb(80.4%,30.6%,26.9%)" transform="translate(642.5,198.666)"><circle r="3.5"></circle></g><g id="Node-27" style="fill:rgb(74.5%,18.8%,21.3%)" transform="translate(642.5,188.077)"><circle r="3.5"></circle></g><g id="Node-28" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(642.5,177.487)"><circle r="3.5"></circle></g><g id="Node-29" style="fill:rgb(85.5%,41.2%,32.9%)" transform="translate(642.5,166.897)"><circle r="3.5"></circle></g><g id="Node-30" style="fill:rgb(96.7%,70.5%,58.4%)" transform="translate(642.5,156.307)"><circle r="3.5"></circle></g><g id="Node-31" style="fill:rgb(96.3%,96.6%,96.7%)" transform="translate(642.5,145.718)"><circle r="3.5"></circle></g><g id="Node-32" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(642.5,135.128)"><circle r="3.5"></circle></g><g id="Node-33" style="fill:rgb(86.4%,43.3%,34.5%)" transform="translate(642.5,124.538)"><circle r="3.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,87.7%,81.2%)" transform="translate(642.5,113.948)"><circle r="3.5"></circle></g><g id="Node-35" style="fill:rgb(98.4%,89.9%,84.9%)" transform="translate(642.5,103.359)"><circle r="3.5"></circle></g><g id="Node-36" style="fill:rgb(98.3%,80.3%,71.0%)" transform="translate(642.5,92.7688)"><circle r="3.5"></circle></g><g id="Node-37" style="fill:rgb(98.8%,83.3%,74.7%)" transform="translate(642.5,82.179)"><circle r="3.5"></circle></g><g id="Node-38" style="fill:rgb(98.5%,89.1%,83.6%)" transform="translate(642.5,71.5892)"><circle r="3.5"></circle></g><g id="Node-39" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(642.5,60.9995)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(642.5,474.001)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(642.5,463.411)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(642.5,452.821)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(642.5,442.231)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(642.5,431.641)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(642.5,421.052)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(642.5,410.462)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(642.5,399.872)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(642.5,389.282)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(642.5,378.693)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(642.5,368.103)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(642.5,357.513)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(642.5,346.923)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(642.5,336.334)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(642.5,325.744)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(642.5,315.154)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(642.5,304.564)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(642.5,293.974)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(642.5,283.385)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(642.5,272.795)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(642.5,262.205)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(642.5,251.615)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(642.5,241.026)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(642.5,230.436)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(642.5,219.846)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(642.5,209.256)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(642.5,198.666)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(642.5,188.077)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(642.5,177.487)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(642.5,166.897)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(642.5,156.307)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(642.5,145.718)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(642.5,135.128)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(642.5,124.538)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(642.5,113.948)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(642.5,103.359)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(642.5,92.7688)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(642.5,82.179)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(642.5,71.5892)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(642.5,60.9995)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g></g><g transform="translate(377.5,47.0)"><text x="-206.976" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed sizes; fast clade in salmon, slow edges in dark cyan</text></g></g><g class="toyplot-coordinates-Numberline" id="t8acd0d4a136945b4bf9b11294ad83c4a"><clipPath id="t41112034776448b386b003bfa598876f"><rect x="0" y="-10.0" width="240.0" height="20.0"></rect></clipPath><g clip-path="url(#t41112034776448b386b003bfa598876f)" transform="translate(785.0,110.0)rotate(90.0)"><g class="toyplot-color-Map" id="ta7f84408a481496d90627a06527a956c"><defs><linearGradient id="tea076bf3ab7443a395c7f7e574e836cb" x1="22.667525659915096" x2="240.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301589"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031765"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.047619047619047616"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.0793650793650794"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809522"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111112"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.126984126984127"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.1428571428571429"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015878"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317465"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.1904761904761904"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.2063492063492063"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222227"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523808"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.2539682539682539"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873015"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984127"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.46031746031746035"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047616"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825395"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555555"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015874"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206351"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317462"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047619"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968254"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698413"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428572"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269843"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="22.667525659915096" y="-5.0" width="217.3324743400849" height="10" style="fill:url(#tea076bf3ab7443a395c7f7e574e836cb);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="tc5266c60cd834d0392dddb3e97286fc7" transform="translate(785.0,110.0)rotate(90.0)translate(0,10.0)"><line x1="22.667525659915096" y1="0" x2="240.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(73.95043136735649,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(147.90086273471297,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(221.85129410206946,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(120.0,22)"><text x="-12.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t92f220025e38471a8082baf73b9ab23d";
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
        })(modules["toyplot.coordinates.Axis"],"t13c0eacdb05e4bd59b7a59807296698e",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.29611681990265004, "min": -3.025527312060574}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 645.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tc5266c60cd834d0392dddb3e97286fc7",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.113542935529846, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


### Fit and compare the rate structures

The first fit estimates a separate diffusion rate for each supplied regime. The second imposes one common rate. Both estimate the same kind of root mean and use the same observations, branch lengths, and regime map. This makes their likelihoods suitable for comparison with [AIC](pcm-fit-continuous.md).

AIC balances fit against parameter count. The smallest AIC identifies the best-supported candidate in this comparison; an AIC weight is conditional support among these candidates, not the probability that the historical regime map is correct. With small samples, inspect AICc and its `AICc_defined` flag too. Failed fits remain inspectable and are excluded from normalized weights.

The optimizer uses several starts for covariance parameters and profiles linear means by generalized least squares. `seed` controls those restarts. A converged result means the numerical optimizer stopped successfully; it does not establish biological identifiability.


```python
separate = tree.pcm.fit_continuous_regime_ml(
    observed, regime="regime", model="BM", nstarts=10, seed=603,
)
shared = tree.pcm.fit_continuous_regime_ml(
    observed, regime="regime", model="BM", shared=("sigma2",), seed=603,
)
comparison = toytree.pcm.aic_table([separate, shared], nobs=tree.ntips, rank_by="AIC")
comparison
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
      <th>nobs</th>
      <th>AICc_defined</th>
      <th>AICc</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>evidence_ratio_vs_best_AIC</th>
      <th>dAICc</th>
      <th>weight_AICc</th>
      <th>evidence_ratio_vs_best_AICc</th>
      <th>weight</th>
      <th>evidence_ratio_vs_best</th>
      <th>rank_by</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>BMS</td>
      <td>-47.886757</td>
      <td>3</td>
      <td>101.773515</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>102.440181</td>
      <td>0.000000</td>
      <td>0.998665</td>
      <td>1.00000</td>
      <td>0.000000</td>
      <td>0.998416</td>
      <td>1.000000</td>
      <td>0.998665</td>
      <td>1.00000</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>BM1</td>
      <td>-55.504414</td>
      <td>2</td>
      <td>115.008829</td>
      <td>True</td>
      <td>40</td>
      <td>True</td>
      <td>115.333153</td>
      <td>13.235314</td>
      <td>0.001335</td>
      <td>748.19014</td>
      <td>12.892972</td>
      <td>0.001584</td>
      <td>630.482861</td>
      <td>0.001335</td>
      <td>748.19014</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>




```python
rate_table = separate.parameter_table[["sigma2"]].rename(columns={"sigma2": "fitted_sigma2"})
rate_table["generating_sigma2"] = pd.Series({"slow": 0.2, "fast": 1.6})
rate_table["fitted_sd_after_one_time_unit"] = np.sqrt(rate_table.fitted_sigma2)
rate_table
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
      <th>fitted_sigma2</th>
      <th>generating_sigma2</th>
      <th>fitted_sd_after_one_time_unit</th>
    </tr>
    <tr>
      <th>regime</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fast</th>
      <td>1.480475</td>
      <td>1.6</td>
      <td>1.216748</td>
    </tr>
    <tr>
      <th>slow</th>
      <td>0.040275</td>
      <td>0.2</td>
      <td>0.200687</td>
    </tr>
  </tbody>
</table>
</div>



A diffusion rate is a **variance rate**, not the expected amount or direction of change. For example, a rate of 1.6 adds variance 1.6 over one time unit, corresponding to a branch increment standard deviation of $sqrt{1.6}$. Over four time units, the standard deviation doubles; it does not quadruple.

In this realization, BMS has about 13.2 lower AIC than the common-rate model. Its fast rate is about 1.48, close to the generating 1.6; the slow rate is about 0.04, below the generating 0.2. The slow regime occupies relatively few tips in this particular tree. These differences illustrate why strong support for a rate contrast does not imply precise recovery of each rate.

The generating values provide context for this one realization. An estimate need not equal its generating value, and a fast clade provides fewer independent evolutionary replicates than a tip count alone might suggest. Before interpreting a large ratio of fitted rates, inspect the number and duration of edges in each regime, optimizer agreement, and whether a rate is on the zero boundary.


```python
pd.Series({
    "fitted_root": separate.root_state,
    "converged": separate.converged,
    "boundary": separate.boundary,
    "mean_design_rank": separate.mean_design_rank,
    "mean_design_condition": separate.mean_design_condition,
    "optimizer_evaluations": separate.optimizer_nfev,
})
```




    fitted_root              5.041579
    converged                    True
    boundary                    False
    mean_design_rank                1
    mean_design_condition         1.0
    optimizer_evaluations        2008
    dtype: object




```python
separate.optimizer_starts[["start", "log_likelihood", "converged", "optimizer_message"]]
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
      <th>optimizer_message</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>6</th>
      <td>6</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>7</th>
      <td>7</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>8</th>
      <td>8</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>9</th>
      <td>9</td>
      <td>-47.886757</td>
      <td>True</td>
      <td>Optimization terminated successfully.</td>
    </tr>
    <tr>
      <th>10</th>
      <td>sigma2[0]=0</td>
      <td>-inf</td>
      <td>False</td>
      <td>Singular or non-positive-definite covariance; ...</td>
    </tr>
    <tr>
      <th>11</th>
      <td>sigma2[1]=0</td>
      <td>-inf</td>
      <td>False</td>
      <td>Singular or non-positive-definite covariance; ...</td>
    </tr>
  </tbody>
</table>
</div>



### Reconstruct ancestors from a fitted process

Pass the fitted result to reuse its parameters. Reconstruction verifies the tree, observations, regimes, and any known errors. The [supplied-regime reconstruction tutorial](pcm-asr-continuous-regime.md) explains ancestral means, conditional intervals, OU optima, and latent tip states under measurement error.


```python
ancestral = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    observed, "regime", model_fit=separate,
)
ancestral["data"].tail()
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
      <th>size_anc</th>
      <th>size_anc_var</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>74</th>
      <td>5.302025</td>
      <td>0.001341</td>
    </tr>
    <tr>
      <th>75</th>
      <td>5.092441</td>
      <td>0.007514</td>
    </tr>
    <tr>
      <th>76</th>
      <td>4.993729</td>
      <td>0.003392</td>
    </tr>
    <tr>
      <th>77</th>
      <td>5.066422</td>
      <td>0.009980</td>
    </tr>
    <tr>
      <th>78</th>
      <td>5.041579</td>
      <td>0.000000</td>
    </tr>
  </tbody>
</table>
</div>



## A different question: OU optima

OU adds attraction toward an optimum. On one branch in regime $r$, with parent value $x_0$,

$$E[X_t\mid x_0]=\theta_r+(x_0-\theta_r)e^{-\alpha t},\qquad
\operatorname{Var}(X_t\mid x_0)=\sigma^2\frac{1-e^{-2\alpha t}}{2\alpha}.$$

Here $\theta_r$ is an optimum in trait units and $\alpha$ is an attraction rate in inverse time units. The **phylogenetic half-life**, $\log(2)/\alpha$, is the time needed to halve a deviation from the optimum while the regime stays constant. An optimum is a long-term expectation under that regime, not necessarily the mean of its present-day tips: inherited values and time since the regime changed matter. OU comparative models were developed by [Hansen (1997)](#references); regime-specific extensions and their interpretation are discussed by [Beaulieu et al. (2012)](#references).

In this smaller example, several branches enter a second regime. Diffusion and attraction are common, while optima are 3 and 6. The root begins at the first regime's optimum. We again draw the observed data before fitting.


```python
ou_tree = toytree.rtree.unittree(24, treeheight=3.0, seed=611)
ou_regime = pd.Series(["high" if n.idx % 3 == 0 else "low" for n in ou_tree], name="habitat")
ou_regime.iloc[-1] = "low"
ou_tree.set_node_data("habitat", ou_regime, inplace=True)
ou_truth = ou_tree.pcm.simulate_continuous_trait(
    model="OU", params={"low": (0.6, 0.9), "high": (0.6, 0.9)},
    optimum={"low": 3.0, "high": 6.0}, regime="habitat", root_state=3.0,
    name="shape", seed=612,
)
ou_observed = ou_truth.iloc[:ou_tree.ntips]
ou_tree.set_node_data("shape", ou_observed, inplace=True)
ou_map = toyplot.color.brewer.map("BlueRed", domain_min=ou_observed.min(), domain_max=ou_observed.max())
canvas = toyplot.Canvas(width=820, height=450)
axes = canvas.cartesian(bounds=(55, 700, 55, 390))
_, axes, mark = ou_tree.draw(
    axes=axes, scale_bar=True, tip_labels_style={"font-size": 10},
    edge_colors=["salmon" if r == "high" else "darkcyan" for r in ou_regime],
    label="OU observations; high-optimum branches in salmon",
)
ou_tree.annotate.add_tip_tiles(axes, offset=38, depth=22, color=("shape", ou_map))
canvas.color_scale(ou_map, x1=785, y1=90, x2=785, y2=300, label="Shape");
```


<div class="toyplot" id="t78648f1faf2a4f7d9b6a26a526261218" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="450.0px" viewBox="0 0 820.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t596fe42497f746a1800642e18919632b"><g class="toyplot-coordinates-Cartesian" id="td425952bb83243dbb340445cdb96906f"><clipPath id="td7771a3e078949e2a7122e48608d9e3b"><rect x="55.0" y="69.02083333333331" width="645.0" height="335.0"></rect></clipPath><g clip-path="url(#td7771a3e078949e2a7122e48608d9e3b)"></g><g class="toyplot-coordinates-Axis" id="t0f8f8af0ba5f4b34821a884dc9ffaf1b" transform="translate(55.0,404.0208333333333)"><line x1="0.9918948530901136" y1="0" x2="585.4863088145923" y2="0" style=""></line><g><line x1="0.9918948530901136" y1="0" x2="0.9918948530901136" y2="-5.0" style=""></line><line x1="98.4076305133405" y1="0" x2="98.4076305133405" y2="-5.0" style=""></line><line x1="195.82336617359084" y1="0" x2="195.82336617359084" y2="-5.0" style=""></line><line x1="293.23910183384123" y1="0" x2="293.23910183384123" y2="-5.0" style=""></line><line x1="390.6548374940916" y1="0" x2="390.6548374940916" y2="-5.0" style=""></line><line x1="488.07057315434196" y1="0" x2="488.07057315434196" y2="-5.0" style=""></line><line x1="585.4863088145923" y1="0" x2="585.4863088145923" y2="-5.0" style=""></line></g><g><g transform="translate(0.9918948530901136,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(98.4076305133405,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(195.82336617359084,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(293.23910183384123,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(390.6548374940916,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(488.07057315434196,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(585.4863088145923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tccb6a6e9ed7d40b5b808f62b7b0703ef"><clipPath id="tbe0205dbd9ee4fd49b990f6d11c47129"><rect x="45.0" y="45.0" width="665.0" height="355.0"></rect></clipPath><g clip-path="url(#tbe0205dbd9ee4fd49b990f6d11c47129)"><g class="toytree-Annotation-TipTiles" id="t37261b444ec44b90b9f2162906bc5f74" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 678.48631 376.04167 L 700.48631 376.04167 L 700.48631 390 L 678.48631 390 Z" style="fill:rgb(96.4%,68.8%,56.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 678.48631 362.08333 L 700.48631 362.08333 L 700.48631 376.04167 L 678.48631 376.04167 Z" style="fill:rgb(64.4%,80.9%,89.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 678.48631 348.125 L 700.48631 348.125 L 700.48631 362.08333 L 678.48631 362.08333 Z" style="fill:rgb(38.0%,65.1%,80.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 678.48631 334.16667 L 700.48631 334.16667 L 700.48631 348.125 L 678.48631 348.125 Z" style="fill:rgb(79.6%,29.0%,26.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 678.48631 320.20833 L 700.48631 320.20833 L 700.48631 334.16667 L 678.48631 334.16667 Z" style="fill:rgb(20.0%,49.4%,72.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 678.48631 306.25 L 700.48631 306.25 L 700.48631 320.20833 L 678.48631 320.20833 Z" style="fill:rgb(2.7%,20.3%,40.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 678.48631 292.29167 L 700.48631 292.29167 L 700.48631 306.25 L 678.48631 306.25 Z" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 678.48631 278.33333 L 700.48631 278.33333 L 700.48631 292.29167 L 678.48631 292.29167 Z" style="fill:rgb(42.2%,67.7%,81.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 678.48631 264.375 L 700.48631 264.375 L 700.48631 278.33333 L 678.48631 278.33333 Z" style="fill:rgb(28.4%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 678.48631 250.41667 L 700.48631 250.41667 L 700.48631 264.375 L 678.48631 264.375 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 678.48631 236.45833 L 700.48631 236.45833 L 700.48631 250.41667 L 678.48631 250.41667 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 678.48631 222.5 L 700.48631 222.5 L 700.48631 236.45833 L 678.48631 236.45833 Z" style="fill:rgb(45.7%,69.9%,83.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 678.48631 208.54167 L 700.48631 208.54167 L 700.48631 222.5 L 678.48631 222.5 Z" style="fill:rgb(61.1%,6.6%,15.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 678.48631 194.58333 L 700.48631 194.58333 L 700.48631 208.54167 L 678.48631 208.54167 Z" style="fill:rgb(97.7%,76.6%,66.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 678.48631 180.625 L 700.48631 180.625 L 700.48631 194.58333 L 678.48631 194.58333 Z" style="fill:rgb(24.3%,55.0%,75.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 678.48631 166.66667 L 700.48631 166.66667 L 700.48631 180.625 L 678.48631 180.625 Z" style="fill:rgb(81.0%,89.3%,93.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 678.48631 152.70833 L 700.48631 152.70833 L 700.48631 166.66667 L 678.48631 166.66667 Z" style="fill:rgb(66.7%,82.0%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 678.48631 138.75 L 700.48631 138.75 L 700.48631 152.70833 L 678.48631 152.70833 Z" style="fill:rgb(57.0%,77.1%,87.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 678.48631 124.79167 L 700.48631 124.79167 L 700.48631 138.75 L 678.48631 138.75 Z" style="fill:rgb(99.1%,85.1%,77.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 678.48631 110.83333 L 700.48631 110.83333 L 700.48631 124.79167 L 678.48631 124.79167 Z" style="fill:rgb(10.5%,35.3%,60.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 678.48631 96.875 L 700.48631 96.875 L 700.48631 110.83333 L 678.48631 110.83333 Z" style="fill:rgb(15.7%,43.6%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 678.48631 82.916667 L 700.48631 82.916667 L 700.48631 96.875 L 678.48631 96.875 Z" style="fill:rgb(96.7%,70.6%,58.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 678.48631 68.958333 L 700.48631 68.958333 L 700.48631 82.916667 L 678.48631 82.916667 Z" style="fill:rgb(18.1%,46.9%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 678.48631 55 L 700.48631 55 L 700.48631 68.958333 L 678.48631 68.958333 Z" style="fill:rgb(19.3%,48.4%,71.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="tccc37f38eac44e91894bf4ffdc640391"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 223.0 370.8 L 223.0 383.0 L 640.5 383.0" id="26,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 306.5 358.6 L 306.5 369.1 L 640.5 369.1" id="25,1" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 348.1 L 390.0 355.1 L 640.5 355.1" id="24,2" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 348.1 L 390.0 341.1 L 640.5 341.1" id="24,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 139.5 349.0 L 139.5 327.2 L 640.5 327.2" id="27,4" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 293.2 L 306.5 313.2 L 640.5 313.2" id="31,5" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 288.8 L 473.5 299.3 L 640.5 299.3" id="29,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 557.0 278.3 L 557.0 285.3 L 640.5 285.3" id="28,7" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 278.3 L 557.0 271.4 L 640.5 271.4" id="28,8" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 273.1 L 390.0 257.4 L 640.5 257.4" id="30,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 390.0 236.5 L 390.0 243.4 L 640.5 243.4" id="32,10" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 236.5 L 390.0 229.5 L 640.5 229.5" id="32,11" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 208.5 L 557.0 215.5 L 640.5 215.5" id="33,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 557.0 208.5 L 557.0 201.6 L 640.5 201.6" id="33,13" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 180.6 L 557.0 187.6 L 640.5 187.6" id="34,14" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 180.6 L 557.0 173.6 L 640.5 173.6" id="34,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 557.0 152.7 L 557.0 159.7 L 640.5 159.7" id="36,16" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 152.7 L 557.0 145.7 L 640.5 145.7" id="36,17" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 142.2 L 473.5 131.8 L 640.5 131.8" id="37,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 390.0 110.8 L 390.0 117.8 L 640.5 117.8" id="41,19" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 110.8 L 390.0 103.9 L 640.5 103.9" id="41,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 100.4 L 306.5 89.9 L 640.5 89.9" id="42,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 306.5 69.0 L 306.5 75.9 L 640.5 75.9" id="43,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 69.0 L 306.5 62.0 L 640.5 62.0" id="43,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 358.6 L 306.5 348.1 L 390.0 348.1" id="25,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.0 370.8 L 223.0 358.6 L 306.5 358.6" id="26,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 139.5 349.0 L 139.5 370.8 L 223.0 370.8" id="27,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 56.0 257.6 L 56.0 349.0 L 139.5 349.0" id="46,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 473.5 288.8 L 473.5 278.3 L 557.0 278.3" id="29,28" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 273.1 L 390.0 288.8 L 473.5 288.8" id="30,29" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 293.2 L 306.5 273.1 L 390.0 273.1" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.0 247.8 L 223.0 293.2 L 306.5 293.2" id="40,31" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 202.4 L 306.5 236.5 L 390.0 236.5" id="39,32" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 194.6 L 473.5 208.5 L 557.0 208.5" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 473.5 194.6 L 473.5 180.6 L 557.0 180.6" id="35,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 168.4 L 390.0 194.6 L 473.5 194.6" id="38,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 142.2 L 473.5 152.7 L 557.0 152.7" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 390.0 168.4 L 390.0 142.2 L 473.5 142.2" id="38,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 202.4 L 306.5 168.4 L 390.0 168.4" id="39,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 223.0 247.8 L 223.0 202.4 L 306.5 202.4" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 139.5 166.2 L 139.5 247.8 L 223.0 247.8" id="45,40" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 100.4 L 306.5 110.8 L 390.0 110.8" id="42,41" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 223.0 84.7 L 223.0 100.4 L 306.5 100.4" id="44,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.0 84.7 L 223.0 69.0 L 306.5 69.0" id="44,43" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 139.5 166.2 L 139.5 84.7 L 223.0 84.7" id="45,44" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 56.0 257.6 L 56.0 166.2 L 139.5 166.2" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(640.486,383.021)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(640.486,369.062)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(640.486,355.104)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(640.486,341.146)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(640.486,327.188)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(640.486,313.229)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(640.486,299.271)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(640.486,285.312)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(640.486,271.354)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(640.486,257.396)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(640.486,243.438)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(640.486,229.479)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(640.486,215.521)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(640.486,201.562)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(640.486,187.604)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(640.486,173.646)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(640.486,159.688)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(640.486,145.729)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(640.486,131.771)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(640.486,117.812)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(640.486,103.854)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(640.486,89.8958)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(640.486,75.9375)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(640.486,61.9792)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g></g><g transform="translate(377.5,47.0)"><text x="-174.64300000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU observations; high-optimum branches in salmon</text></g></g><g class="toyplot-coordinates-Numberline" id="t4e58bb06198b492bbb2ec87001dd231f"><clipPath id="tcbcb805cf1c745c5b755f6a9a11204a4"><rect x="0" y="-10.0" width="210.0" height="20.0"></rect></clipPath><g clip-path="url(#tcbcb805cf1c745c5b755f6a9a11204a4)" transform="translate(785.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="t2ef9072b46d54782aa721e46f563daee"><defs><linearGradient id="t0b57cf0d27dc46169fc1d73a94e182fb" x1="0.0" x2="210.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301585"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.0317460317460317"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904768"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206353"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507937"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809523"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111108"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412695"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.1428571428571428"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015875"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317462"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619047"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920634"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222215"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523814"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412698"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142857"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603175"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333326"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984127"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444453"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174603"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047605"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095237"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825397"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555557"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285714"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015871"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746034"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206349"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936507"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666669"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857144"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317459"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047619"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507936"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698413"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.857142857142857"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158729"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619047"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349206"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.968253968253968"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269844"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="0.0" y="-5.0" width="210.0" height="10" style="fill:url(#t0b57cf0d27dc46169fc1d73a94e182fb);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t4158035dd2dc4efcba527564cb2a5cce" transform="translate(785.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="0" y1="0" x2="210.0" y2="0" style=""></line><g><g transform="translate(22.25834911331112,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(80.16619050559036,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(138.07403189786962,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(195.98187329014885,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g></g><g transform="translate(105.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Shape</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t596fe42497f746a1800642e18919632b";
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
        })(modules["toyplot.coordinates.Axis"],"t0f8f8af0ba5f4b34821a884dc9ffaf1b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3054624121146564, "min": -3.005091040201911}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 645.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t4158035dd2dc4efcba527564cb2a5cce",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 6.2420764852015385, "min": 2.6156246101019613}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
ou_fit = ou_tree.pcm.fit_continuous_regime_ml(
    ou_observed, "habitat", model="OU", bounds_alpha=(0.0, 5.0),
    nstarts=10, seed=613,
)
ou_fit.parameter_table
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
      <th>sigma2</th>
      <th>alpha</th>
      <th>optimum</th>
    </tr>
    <tr>
      <th>regime</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>high</th>
      <td>0.489452</td>
      <td>1.251804</td>
      <td>5.708490</td>
    </tr>
    <tr>
      <th>low</th>
      <td>0.489452</td>
      <td>1.251804</td>
      <td>3.088279</td>
    </tr>
  </tbody>
</table>
</div>




```python
alpha = ou_fit.parameter_table.alpha.iloc[0]
pd.Series({
    "fitted_half_life": np.log(2) / alpha if alpha > 0 else np.inf,
    "tree_height": ou_tree.treenode.height,
    "conditioned_root": ou_fit.root_state,
    "root_regime": ou_fit.root_regime,
    "converged": ou_fit.converged,
    "boundary": ou_fit.boundary,
})
```




    fitted_half_life    0.553719
    tree_height              3.0
    conditioned_root    3.088279
    root_regime              low
    converged               True
    boundary               False
    dtype: object



The fitted optima in this realization are about 3.09 and 5.71, with alpha about 1.25 and a half-life about 0.55 time units. The generating optima were 3 and 6, and the generating alpha was 0.9. These are estimates from one simulated dataset, not guaranteed recovery targets.

Both rows share `sigma2` and `alpha` because that is the fitted model's constraint. Only the optima differ. A half-life much longer than the tree indicates little time for attraction to act; in that setting, optima can become very large and poorly determined. A very short half-life can instead erase information about deep ancestry. Numerical convergence alone resolves neither problem.

`bounds_alpha` uses the tree's original time units. If branch lengths are multiplied by 1,000, divide equivalent alpha bounds and diffusion rates by 1,000. The fitter explicitly evaluates both alpha endpoints, including zero when permitted. At zero, OU reduces to BM and some optima are inactive; the result reports these as `NaN`, rather than presenting arbitrary numbers as identified estimates.

To compare one optimum with multiple optima, change `shared` while keeping the same root convention and bounds:


```python
one_optimum = ou_tree.pcm.fit_continuous_regime_ml(
    ou_observed, "habitat", model="OU", shared=("sigma2", "alpha", "optimum"),
    bounds_alpha=(0.0, 5.0), nstarts=10, seed=613,
)
toytree.pcm.aic_table([ou_fit, one_optimum], nobs=ou_tree.ntips, rank_by="AIC")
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
      <th>nobs</th>
      <th>AICc_defined</th>
      <th>AICc</th>
      <th>dAIC</th>
      <th>weight_AIC</th>
      <th>evidence_ratio_vs_best_AIC</th>
      <th>dAICc</th>
      <th>weight_AICc</th>
      <th>evidence_ratio_vs_best_AICc</th>
      <th>weight</th>
      <th>evidence_ratio_vs_best</th>
      <th>rank_by</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>OUM</td>
      <td>-14.167489</td>
      <td>4</td>
      <td>36.334979</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>38.440242</td>
      <td>0.000000</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>0.000000</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>1.000000e+00</td>
      <td>AIC</td>
    </tr>
    <tr>
      <th>1</th>
      <td>OU1</td>
      <td>-34.527942</td>
      <td>3</td>
      <td>75.055884</td>
      <td>True</td>
      <td>24</td>
      <td>True</td>
      <td>76.255884</td>
      <td>38.720905</td>
      <td>3.907169e-09</td>
      <td>2.559398e+08</td>
      <td>37.815642</td>
      <td>6.143808e-09</td>
      <td>1.627655e+08</td>
      <td>3.907169e-09</td>
      <td>2.559398e+08</td>
      <td>AIC</td>
    </tr>
  </tbody>
</table>
</div>



### Reusing a fit for simulation

The result provides parameters in the existing simulator's format. For BM, `simulation_params` maps regimes to diffusion rates. For OU, it maps regimes to `(sigma2, alpha)` pairs; `simulation_optimum` provides the separate optimum mapping. Supply `root_state=fit.root_state` to reproduce the fitted root convention. A fresh simulation represents a new realization under those estimates, not a reconstruction of the observed history.

At an OU zero-attraction boundary, `simulation_optimum` raises if optima are unidentified. In that case, simulate the equivalent BM boundary or explicitly supply optima whose effect at zero attraction is absent.


```python
# Inspect the complete generative configuration without generating a new dataset.
{
    "model": ou_fit.process_model,
    "params": ou_fit.simulation_params,
    "optimum": ou_fit.simulation_optimum,
    "root_state": ou_fit.root_state,
}
```




    {'model': 'OU',
     'params': {'high': (0.4894516543221626, 1.2518038590143745),
      'low': (0.4894516543221626, 1.2518038590143745)},
     'optimum': {'high': 5.708490100813831, 'low': 3.0882794434518024},
     'root_state': 3.0882794434518024}



## Known measurement error and a known root

An observed species mean can be noisy even when the evolutionary model is appropriate. `y_stderr` accepts complete, identity-labeled **standard errors**, in trait units. Their squares are added to the tip covariance. A within-species standard deviation is not automatically the standard error of a species mean; use the quantity appropriate to how your observations were measured.

For a small illustration, add known measurement error to the BM tips. The adjacent tile columns show the original exact tips and noisy observations on the same color scale. We fix the root to its known generating value here to isolate the distinction between observed measurements and latent tip states. In an empirical analysis, fix a root only when that assumption is justified.


```python
error = pd.Series(0.35, index=observed.index, name="size_se")
noisy = (observed + np.random.default_rng(621).normal(0.0, error)).rename("noisy")
tree.set_node_data("noisy", noisy, inplace=True)
canvas = toyplot.Canvas(width=820, height=410)
axes = canvas.cartesian(bounds=(70, 700, 50, 350))
_, axes, mark = tree.draw(axes=axes, layout="d", tip_labels=False, scale_bar=True,
                         edge_colors=edge_colors, label="Exact tips (upper row) and noisy measurements (lower row)")
tree.annotate.add_tip_tiles(axes, offset=15, depth=18, color=("size", trait_map))
tree.annotate.add_tip_tiles(axes, offset=40, depth=18, color=("noisy", trait_map))
canvas.color_scale(trait_map, x1=785, y1=90, x2=785, y2=290, label="Size");
```


<div class="toyplot" id="t31e54779d76d4e988167b4939657d143" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="410.0px" viewBox="0 0 820.0 410.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t1315400decaf4dc5ae36415fce37c208"><g class="toyplot-coordinates-Cartesian" id="t9d61b37a0bad43e6a93877d156c65340"><clipPath id="ta07f1e16a4384dd88c6552cf13ff4b32"><rect x="61.875" y="50.0" width="630.0" height="300.0"></rect></clipPath><g clip-path="url(#ta07f1e16a4384dd88c6552cf13ff4b32)"></g><g class="toyplot-coordinates-Axis" id="t5ac9fbfbe9d24f3d93ace913ab1095bd" transform="translate(61.875,350.0)rotate(-90.0)"><line x1="57.64505077655837" y1="0" x2="299.00611981419723" y2="0" style=""></line><g><line x1="57.64505077655837" y1="0" x2="57.64505077655837" y2="5.0" style=""></line><line x1="138.09874045577132" y1="0" x2="138.09874045577132" y2="5.0" style=""></line><line x1="218.5524301349843" y1="0" x2="218.5524301349843" y2="5.0" style=""></line><line x1="299.00611981419723" y1="0" x2="299.00611981419723" y2="5.0" style=""></line></g><g><g transform="translate(57.64505077655837,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(138.09874045577132,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(218.5524301349843,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(299.00611981419723,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t0690cc697e8545bd952902a1cf75501f"><clipPath id="tdf7d52a3efe64777b2129963e8abafa1"><rect x="60.0" y="40.0" width="650.0" height="320.0"></rect></clipPath><g clip-path="url(#tdf7d52a3efe64777b2129963e8abafa1)"><g class="toytree-Annotation-TipTiles" id="t8281efe540e5477996b7ed26354088a0" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 70 307.35495 L 85.75 307.35495 L 85.75 325.35495 L 70 325.35495 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 85.75 307.35495 L 101.5 307.35495 L 101.5 325.35495 L 85.75 325.35495 Z" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 101.5 307.35495 L 117.25 307.35495 L 117.25 325.35495 L 101.5 325.35495 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 117.25 307.35495 L 133 307.35495 L 133 325.35495 L 117.25 325.35495 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 133 307.35495 L 148.75 307.35495 L 148.75 325.35495 L 133 325.35495 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 148.75 307.35495 L 164.5 307.35495 L 164.5 325.35495 L 148.75 325.35495 Z" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 164.5 307.35495 L 180.25 307.35495 L 180.25 325.35495 L 164.5 325.35495 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 180.25 307.35495 L 196 307.35495 L 196 325.35495 L 180.25 325.35495 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 196 307.35495 L 211.75 307.35495 L 211.75 325.35495 L 196 325.35495 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 211.75 307.35495 L 227.5 307.35495 L 227.5 325.35495 L 211.75 325.35495 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 227.5 307.35495 L 243.25 307.35495 L 243.25 325.35495 L 227.5 325.35495 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 243.25 307.35495 L 259 307.35495 L 259 325.35495 L 243.25 325.35495 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 259 307.35495 L 274.75 307.35495 L 274.75 325.35495 L 259 325.35495 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 274.75 307.35495 L 290.5 307.35495 L 290.5 325.35495 L 274.75 325.35495 Z" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 290.5 307.35495 L 306.25 307.35495 L 306.25 325.35495 L 290.5 325.35495 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 306.25 307.35495 L 322 307.35495 L 322 325.35495 L 306.25 325.35495 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 322 307.35495 L 337.75 307.35495 L 337.75 325.35495 L 322 325.35495 Z" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 337.75 307.35495 L 353.5 307.35495 L 353.5 325.35495 L 337.75 325.35495 Z" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 353.5 307.35495 L 369.25 307.35495 L 369.25 325.35495 L 353.5 325.35495 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 369.25 307.35495 L 385 307.35495 L 385 325.35495 L 369.25 325.35495 Z" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 385 307.35495 L 400.75 307.35495 L 400.75 325.35495 L 385 325.35495 Z" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 400.75 307.35495 L 416.5 307.35495 L 416.5 325.35495 L 400.75 325.35495 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 416.5 307.35495 L 432.25 307.35495 L 432.25 325.35495 L 416.5 325.35495 Z" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 432.25 307.35495 L 448 307.35495 L 448 325.35495 L 432.25 325.35495 Z" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 448 307.35495 L 463.75 307.35495 L 463.75 325.35495 L 448 325.35495 Z" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 463.75 307.35495 L 479.5 307.35495 L 479.5 325.35495 L 463.75 325.35495 Z" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 479.5 307.35495 L 495.25 307.35495 L 495.25 325.35495 L 479.5 325.35495 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 495.25 307.35495 L 511 307.35495 L 511 325.35495 L 495.25 325.35495 Z" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 511 307.35495 L 526.75 307.35495 L 526.75 325.35495 L 511 325.35495 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 526.75 307.35495 L 542.5 307.35495 L 542.5 325.35495 L 526.75 325.35495 Z" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 542.5 307.35495 L 558.25 307.35495 L 558.25 325.35495 L 542.5 325.35495 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.25 307.35495 L 574 307.35495 L 574 325.35495 L 558.25 325.35495 Z" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 574 307.35495 L 589.75 307.35495 L 589.75 325.35495 L 574 325.35495 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 589.75 307.35495 L 605.5 307.35495 L 605.5 325.35495 L 589.75 325.35495 Z" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 605.5 307.35495 L 621.25 307.35495 L 621.25 325.35495 L 605.5 325.35495 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 621.25 307.35495 L 637 307.35495 L 637 325.35495 L 621.25 325.35495 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 637 307.35495 L 652.75 307.35495 L 652.75 325.35495 L 637 325.35495 Z" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 652.75 307.35495 L 668.5 307.35495 L 668.5 325.35495 L 652.75 325.35495 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 668.5 307.35495 L 684.25 307.35495 L 684.25 325.35495 L 668.5 325.35495 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 684.25 307.35495 L 700 307.35495 L 700 325.35495 L 684.25 325.35495 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t69b9555c568540f4be37e66c9a1a0529" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 70 332.35495 L 85.75 332.35495 L 85.75 350.35495 L 70 350.35495 Z" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 85.75 332.35495 L 101.5 332.35495 L 101.5 350.35495 L 85.75 350.35495 Z" style="fill:rgb(58.0%,77.6%,87.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 101.5 332.35495 L 117.25 332.35495 L 117.25 350.35495 L 101.5 350.35495 Z" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 117.25 332.35495 L 133 332.35495 L 133 350.35495 L 117.25 350.35495 Z" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 133 332.35495 L 148.75 332.35495 L 148.75 350.35495 L 133 350.35495 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 148.75 332.35495 L 164.5 332.35495 L 164.5 350.35495 L 148.75 350.35495 Z" style="fill:rgb(97.7%,76.7%,66.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 164.5 332.35495 L 180.25 332.35495 L 180.25 350.35495 L 164.5 350.35495 Z" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 180.25 332.35495 L 196 332.35495 L 196 350.35495 L 180.25 350.35495 Z" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 196 332.35495 L 211.75 332.35495 L 211.75 350.35495 L 196 350.35495 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 211.75 332.35495 L 227.5 332.35495 L 227.5 350.35495 L 211.75 350.35495 Z" style="fill:rgb(98.1%,91.2%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 227.5 332.35495 L 243.25 332.35495 L 243.25 350.35495 L 227.5 350.35495 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 243.25 332.35495 L 259 332.35495 L 259 350.35495 L 243.25 350.35495 Z" style="fill:rgb(70.5%,84.0%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 259 332.35495 L 274.75 332.35495 L 274.75 350.35495 L 259 350.35495 Z" style="fill:rgb(8.2%,31.0%,54.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 274.75 332.35495 L 290.5 332.35495 L 290.5 350.35495 L 274.75 350.35495 Z" style="fill:rgb(11.8%,37.7%,64.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 290.5 332.35495 L 306.25 332.35495 L 306.25 350.35495 L 290.5 350.35495 Z" style="fill:rgb(34.7%,63.0%,79.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 306.25 332.35495 L 322 332.35495 L 322 350.35495 L 306.25 350.35495 Z" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 322 332.35495 L 337.75 332.35495 L 337.75 350.35495 L 322 350.35495 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 337.75 332.35495 L 353.5 332.35495 L 353.5 350.35495 L 337.75 350.35495 Z" style="fill:rgb(29.6%,59.8%,77.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 353.5 332.35495 L 369.25 332.35495 L 369.25 350.35495 L 353.5 350.35495 Z" style="fill:rgb(34.0%,62.5%,79.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 369.25 332.35495 L 385 332.35495 L 385 350.35495 L 369.25 350.35495 Z" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 385 332.35495 L 400.75 332.35495 L 400.75 350.35495 L 385 350.35495 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 400.75 332.35495 L 416.5 332.35495 L 416.5 350.35495 L 400.75 350.35495 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 416.5 332.35495 L 432.25 332.35495 L 432.25 350.35495 L 416.5 350.35495 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 432.25 332.35495 L 448 332.35495 L 448 350.35495 L 432.25 350.35495 Z" style="fill:rgb(71.9%,13.6%,18.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 448 332.35495 L 463.75 332.35495 L 463.75 350.35495 L 448 350.35495 Z" style="fill:rgb(91.1%,54.2%,42.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 463.75 332.35495 L 479.5 332.35495 L 479.5 350.35495 L 463.75 350.35495 Z" style="fill:rgb(91.9%,56.0%,44.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 479.5 332.35495 L 495.25 332.35495 L 495.25 350.35495 L 479.5 350.35495 Z" style="fill:rgb(67.6%,8.7%,16.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 495.25 332.35495 L 511 332.35495 L 511 350.35495 L 495.25 350.35495 Z" style="fill:rgb(53.3%,4.1%,14.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 511 332.35495 L 526.75 332.35495 L 526.75 350.35495 L 511 350.35495 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 526.75 332.35495 L 542.5 332.35495 L 542.5 350.35495 L 526.75 350.35495 Z" style="fill:rgb(83.3%,36.4%,29.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 542.5 332.35495 L 558.25 332.35495 L 558.25 350.35495 L 542.5 350.35495 Z" style="fill:rgb(85.4%,41.1%,32.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.25 332.35495 L 574 332.35495 L 574 350.35495 L 558.25 350.35495 Z" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 574 332.35495 L 589.75 332.35495 L 589.75 350.35495 L 574 350.35495 Z" style="fill:rgb(97.6%,93.3%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 589.75 332.35495 L 605.5 332.35495 L 605.5 350.35495 L 589.75 350.35495 Z" style="fill:rgb(85.7%,41.7%,33.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 605.5 332.35495 L 621.25 332.35495 L 621.25 350.35495 L 605.5 350.35495 Z" style="fill:rgb(97.2%,95.3%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 621.25 332.35495 L 637 332.35495 L 637 350.35495 L 621.25 350.35495 Z" style="fill:rgb(88.7%,93.0%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 637 332.35495 L 652.75 332.35495 L 652.75 350.35495 L 637 350.35495 Z" style="fill:rgb(99.0%,84.3%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 652.75 332.35495 L 668.5 332.35495 L 668.5 350.35495 L 652.75 350.35495 Z" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 668.5 332.35495 L 684.25 332.35495 L 684.25 350.35495 L 668.5 350.35495 Z" style="fill:rgb(98.4%,89.6%,84.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 684.25 332.35495 L 700 332.35495 L 700 350.35495 L 684.25 350.35495 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t8debf969419f4bdfbefbc23095916245"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 85.8 284.1 L 77.9 284.1 L 77.9 292.4" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 85.8 284.1 L 93.6 284.1 L 93.6 292.4" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 97.6 246.3 L 109.4 246.3 L 109.4 292.4" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 205.4 135.8 L 125.1 135.8 L 125.1 292.4" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 148.8 247.4 L 140.9 247.4 L 140.9 292.4" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 148.8 247.4 L 156.6 247.4 L 156.6 292.4" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 180.2 290.9 L 172.4 290.9 L 172.4 292.4" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 180.2 290.9 L 188.1 290.9 L 188.1 292.4" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 211.8 292.1 L 203.9 292.1 L 203.9 292.4" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 211.8 292.1 L 219.6 292.1 L 219.6 292.4" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.6 279.9 L 235.4 279.9 L 235.4 292.4" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 259.0 268.7 L 251.1 268.7 L 251.1 292.4" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 259.0 268.7 L 266.9 268.7 L 266.9 292.4" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 270.8 211.0 L 282.6 211.0 L 282.6 292.4" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 312.2 193.0 L 298.4 193.0 L 298.4 292.4" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.9 289.2 L 314.1 289.2 L 314.1 292.4" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 337.8 291.5 L 329.9 291.5 L 329.9 292.4" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 337.8 291.5 L 345.6 291.5 L 345.6 292.4" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 384.0 147.5 L 361.4 147.5 L 361.4 292.4" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 388.9 255.3 L 377.1 255.3 L 377.1 292.4" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 400.8 283.1 L 392.9 283.1 L 392.9 292.4" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 400.8 283.1 L 408.6 283.1 L 408.6 292.4" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 406.7 224.2 L 424.4 224.2 L 424.4 292.4" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 464.7 180.1 L 440.1 180.1 L 440.1 292.4" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 463.8 278.1 L 455.9 278.1 L 455.9 292.4" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 463.8 278.1 L 471.6 278.1 L 471.6 292.4" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 475.6 242.8 L 487.4 242.8 L 487.4 292.4" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 489.3 226.2 L 503.1 226.2 L 503.1 292.4" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 526.8 212.8 L 518.9 212.8 L 518.9 292.4" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 526.8 212.8 L 534.6 212.8 L 534.6 292.4" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 538.6 208.7 L 550.4 208.7 L 550.4 292.4" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 574.0 212.3 L 566.1 212.3 L 566.1 292.4" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 574.0 212.3 L 581.9 212.3 L 581.9 292.4" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.8 183.5 L 597.6 183.5 L 597.6 292.4" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 621.2 264.1 L 613.4 264.1 L 613.4 292.4" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 621.2 264.1 L 629.1 264.1 L 629.1 292.4" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 652.8 286.8 L 644.9 286.8 L 644.9 292.4" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 652.8 286.8 L 660.6 286.8 L 660.6 292.4" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 684.2 277.6 L 676.4 277.6 L 676.4 292.4" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 684.2 277.6 L 692.1 277.6 L 692.1 292.4" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 97.6 246.3 L 85.8 246.3 L 85.8 284.1" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 151.5 123.5 L 97.6 123.5 L 97.6 246.3" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 175.3 226.7 L 148.8 226.7 L 148.8 247.4" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 201.9 268.0 L 180.2 268.0 L 180.2 290.9" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.6 279.9 L 211.8 279.9 L 211.8 292.1" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 201.9 268.0 L 223.6 268.0 L 223.6 279.9" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 175.3 226.7 L 201.9 226.7 L 201.9 268.0" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.1 168.9 L 175.3 168.9 L 175.3 226.7" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 270.8 211.0 L 259.0 211.0 L 259.0 268.7" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.1 168.9 L 270.8 168.9 L 270.8 211.0" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 285.6 136.2 L 223.1 136.2 L 223.1 168.9" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.9 289.2 L 337.8 289.2 L 337.8 291.5" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 312.2 193.0 L 325.9 193.0 L 325.9 289.2" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 348.1 144.7 L 312.2 144.7 L 312.2 193.0" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 388.9 255.3 L 400.8 255.3 L 400.8 283.1" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 406.7 224.2 L 388.9 224.2 L 388.9 255.3" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 384.0 147.5 L 406.7 147.5 L 406.7 224.2" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 348.1 144.7 L 384.0 144.7 L 384.0 147.5" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 285.6 136.2 L 348.1 136.2 L 348.1 144.7" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 205.4 135.8 L 285.6 135.8 L 285.6 136.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 151.5 123.5 L 205.4 123.5 L 205.4 135.8" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.5 71.2 L 151.5 71.2 L 151.5 123.5" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 475.6 242.8 L 463.8 242.8 L 463.8 278.1" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 489.3 226.2 L 475.6 226.2 L 475.6 242.8" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 464.7 180.1 L 489.3 180.1 L 489.3 226.2" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 513.5 150.1 L 464.7 150.1 L 464.7 180.1" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 538.6 208.7 L 526.8 208.7 L 526.8 212.8" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 562.2 181.3 L 538.6 181.3 L 538.6 208.7" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.8 183.5 L 574.0 183.5 L 574.0 212.3" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 562.2 181.3 L 585.8 181.3 L 585.8 183.5" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 513.5 150.1 L 562.2 150.1 L 562.2 181.3" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.5 71.2 L 513.5 71.2 L 513.5 150.1" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 496.5 51.0 L 332.5 51.0 L 332.5 71.2" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 637.0 243.2 L 621.2 243.2 L 621.2 264.1" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 637.0 243.2 L 652.8 243.2 L 652.8 286.8" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 660.6 226.6 L 637.0 226.6 L 637.0 243.2" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 660.6 226.6 L 684.2 226.6 L 684.2 277.6" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 496.5 51.0 L 660.6 51.0 L 660.6 226.6" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(385.0,42.0)"><text x="-198.77200000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Exact tips (upper row) and noisy measurements (lower row)</text></g></g><g class="toyplot-coordinates-Numberline" id="t36d394d1fb0b43de965653a72d631777"><clipPath id="tbaf07704aae14ce0908f36759f994b81"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#tbaf07704aae14ce0908f36759f994b81)" transform="translate(785.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="tecd747f57096465c976c0123a64aad2b"><defs><linearGradient id="t35785bdf61e7483899c1e25e3241a0b8" x1="18.889604716595915" x2="200.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015865"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.03174603174603175"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904761"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507937"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809525"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.1111111111111111"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412698"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015875"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317465"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619044"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.2063492063492064"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222227"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523805"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412698"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142858"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634935"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.380952380952381"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444453"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904762"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.4920634920634921"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825397"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015874"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746033"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206351"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666667"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396827"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126986"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.761904761904762"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238094"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698412"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428571"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.8888888888888888"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="18.889604716595915" y="-5.0" width="181.11039528340407" height="10" style="fill:url(#t35785bdf61e7483899c1e25e3241a0b8);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="tfd235dbb05b04a73ba1de7aea6dbaf56" transform="translate(785.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="18.889604716595915" y1="0" x2="200.0" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.62535947279707,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(123.25071894559414,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(184.87607841839122,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(100.0,22)"><text x="-12.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t1315400decaf4dc5ae36415fce37c208";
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
        })(modules["toyplot.coordinates.Axis"],"t5ac9fbfbe9d24f3d93ace913ab1095bd",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0123534444444453, "min": -0.7164997777777777}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tfd235dbb05b04a73ba1de7aea6dbaf56",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.113542935529846, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
noisy_fit = tree.pcm.fit_continuous_regime_ml(
    noisy, "regime", model="BM", y_stderr=error, root_state=5.0,
    nstarts=10, seed=622,
)
noisy_fit.parameter_table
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
      <th>sigma2</th>
      <th>alpha</th>
      <th>optimum</th>
    </tr>
    <tr>
      <th>regime</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>fast</th>
      <td>1.122311</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>slow</th>
      <td>0.049564</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



Known measurement error distinguishes observations from latent trait values. The [reconstruction tutorial](pcm-asr-continuous-regime.md) demonstrates the resulting latent tip means and variances. Known measurement variance can also permit a valid zero-diffusion boundary; it is not silently added when covariance would otherwise be singular.

## Input expectations and diagnostics

- `data` is a numeric tip Series or feature name. All tips must be finite and observed. Names, node indices, and node objects resolve by identity; row order is immaterial. Duplicate identities or two aliases for one node raise errors.
- `regime` must cover every incoming branch. With OU and `root_state=None`, a root regime label is also required because it selects the fitted root optimum. BM estimates one root mean when `root_state=None`; a numeric root fixes that mean for either process.
- Nonmissing internal continuous observations are not supported in this first regime fitter. Use `root_state` for a known root. Internal fossil conditioning needs a separately validated observation model.
- Branches must be finite and nonnegative. Valid zero branches remain zero. Singular observed covariance and rank-deficient mean or diffusion designs raise actionable errors; no increasing diagonal jitter is used to force a fit.
- Inspect `optimizer_starts`, `converged`, `boundary`, and mean-design conditioning. Inactive boundary parameters remain visible. A full-rank design does not establish that alpha, diffusion, or optima are precisely estimated, especially with few independent regime changes or a star tree.

The returned conditional variances do not integrate model-parameter, tree, or regime-map uncertainty. AIC comparisons also presume that the supplied regime histories and root assumptions define the candidate models you intended to compare. Searching many histories and reporting only the best one would require accounting for that search.

## How far has this implementation been validated?

**Exact calculations.** Focused tests compare edgewise moments, Gaussian likelihoods, profiled means, and ancestral conditioning against independently assembled dense structural equations. They cover fixed and fitted roots, observation error, small alpha, zero branches and diffusion, input alignment, rank failures, unit changes, and the one-regime reduction to the established BM/OU methods. A separate simulation-moment test checks the existing generator.

**Matched R references.** There are 48 stored OUwie 3.0.2 cases across balanced, asymmetric, and multifurcating trees, two branch-unit scales, measurement error, BM, and three OU attraction strengths. They match fixed covariance parameters and profiled means, with zero root variance and the same regime history. In OUwie this requires `shift.point=1`, `root.station=FALSE`, and no height scaling. OU agreement is within $10^{-9}$; BM uses a $10^{-5}$ tolerance because OUwie approximates BM with alpha $10^{-10}$. These tests do not claim agreement of optimized estimates or R ancestral intervals. OUwie's tested explicit-root invert call fails with a dimension mismatch; independent Gaussian references cover that root convention here. See the [OUwie manual](https://cran.r-project.org/web/packages/OUwie/OUwie.pdf) and [reproducible fixture script](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/generate_r_regime_references.R).

**Recovery study.** The confirmation study used 256 independently generated 64-tip datasets: 64 per scenario, cycling balanced, asymmetric, star, and non-ultrametric trees and three branch-unit scales. All 256 selected fits converged, with zero task errors. The table compares nominal 95% intervals at fitted parameters with oracle intervals at the generating parameters.

| Scenario | Datasets | Boundary fits | Fitted-parameter coverage | Generating-parameter coverage |
| --- | --- | --- | --- | --- |
| Different BM rates | 64 | 0.0% | 92.8% | 96.0% |
| Different OU optima | 64 | 29.7% | 90.7% | 93.5% |
| OU with observation error | 64 | 26.6% | 94.6% | 94.1% |
| Weak OU, rare regime | 64 | 43.8% | 94.7% | 94.3% |

Coverage pools 2,976 nonroot ancestors per scenario; related nodes are not independent replicates. Star trees have no nonroot ancestors and still contribute to parameter, convergence, and boundary summaries. Root prediction errors are reported separately because the conditional root variance is zero.

BM rate medians were about 0.150 and 1.147, against generating rates 0.15 and 1.2. OU was substantially harder: attraction and diffusion often reached poorly informative regions, and extreme optimum estimates dominated bias and RMSE. The rare regime occurred on only one terminal edge; some optima exceeded $10^{15}$ in magnitude. A small alpha paired with an enormous optimum can retain finite directional drift through their product, so it is not automatically equivalent to BM with finite optima. These outcomes remain in the results. Full-rank mean design and successful optimization do not establish precise parameter estimation.

The [confirmation results](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-regime-confirmation.json) include bias, RMSE, conditional coverage, convergence, boundaries, and runtime. [Quick results](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-regime-quick.json) and the [validation runner](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/run_validation.py) make the study reproducible with separate cached fit and score stages. Confirmation used commit `4a8303f`. A later scalar-simulator correction preserves OU means with tiny attraction and large optima; the independent study generator does not call that simulator, and the inference code is unchanged.

No paired benchmark establishes that this fitter is statistically more accurate or faster than OUwie. Matching a likelihood is a correctness check under matched assumptions, not evidence of universal superiority. The same care applies when choosing between BM and OU on an empirical dataset.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Brownian comparative covariance and phylogenetic nonindependence.
- Hansen, T. F. (1997). [Stabilizing selection and the comparative analysis of adaptation](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x). *Evolution*, 51, 1341–1351. OU models for comparative adaptation.
- Beaulieu, J. M., Jhwueng, D.-C., Boettiger, C., & O'Meara, B. C. (2012). [Modeling stabilizing selection: expanding the Ornstein–Uhlenbeck model of adaptive evolution](https://doi.org/10.1111/j.1558-5646.2012.01619.x). *Evolution*, 66, 2369–2383. Regime-specific OU model structures and OUwie.
- [OUwie 3.0.2 manual](https://cran.r-project.org/web/packages/OUwie/OUwie.pdf). Parameterization, root treatment, regime-shift conventions, and fixed-parameter calculations used for the external reference fixtures.
- [ToyTree character-model validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README.md). Independent numerical checks, study design, source provenance, and the scope of current comparisons.
