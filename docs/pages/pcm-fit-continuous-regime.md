<div class="nb-md-page-hook" aria-hidden="true"></div>

# Continuous traits under supplied evolutionary regimes

Does a trait evolve faster in one environment than another? Do lineages in different environments tend toward different trait values? These are different biological questions. A **regime-specific Brownian motion (BM)** model addresses differences in the accumulation of variance. A **regime-specific Ornstein–Uhlenbeck (OU)** model addresses differences in expected trait trajectories toward optima.

This page uses `fit_continuous_regime_ml` to fit both kinds of model and `infer_ancestral_states_continuous_regime_ml` to reconstruct continuous ancestors. We begin with a BM example that compares one diffusion rate with two supplied rates, then examine OU optima and known measurement error. Each reconstruction conditions on the supplied regimes and fitted parameters. The method estimates neither regime assignments nor their uncertainty.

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


<div class="toyplot" id="t23b6ce117b78458c91209d2cb2d65e83" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="540.0px" viewBox="0 0 820.0 540.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tc4f2714a576a40d998ba10c121d1e96f"><g class="toyplot-coordinates-Cartesian" id="tf6feb7f53a4244d7a08ab8894b3d6b49"><clipPath id="t105cb6e1efd54055ae48a61c0e61f5ff"><rect x="55.0" y="70.00054627960822" width="645.0" height="425.0"></rect></clipPath><g clip-path="url(#t105cb6e1efd54055ae48a61c0e61f5ff)"></g><g class="toyplot-coordinates-Axis" id="t6902c7f173ee4ff08c8e05f223ec7986" transform="translate(55.0,495.0005462796082)"><line x1="4.95691760614298" y1="0" x2="587.4997557687423" y2="0" style=""></line><g><line x1="4.956917606143066" y1="0" x2="4.956917606143066" y2="-5.0" style=""></line><line x1="102.04739063324293" y1="0" x2="102.04739063324293" y2="-5.0" style=""></line><line x1="199.1378636603428" y1="0" x2="199.1378636603428" y2="-5.0" style=""></line><line x1="296.22833668744266" y1="0" x2="296.22833668744266" y2="-5.0" style=""></line><line x1="393.3188097145425" y1="0" x2="393.3188097145425" y2="-5.0" style=""></line><line x1="490.4092827416424" y1="0" x2="490.4092827416424" y2="-5.0" style=""></line><line x1="587.4997557687423" y1="0" x2="587.4997557687423" y2="-5.0" style=""></line></g><g><g transform="translate(4.956917606143066,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(102.04739063324293,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(199.1378636603428,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(296.22833668744266,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(393.3188097145425,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(490.4092827416424,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(587.4997557687423,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="tce2b9a68241b4bdf9c954c2f557d1b74"><clipPath id="t60934c3a0e1c42709347352a351fb77a"><rect x="45.0" y="45.0" width="665.0" height="445.0"></rect></clipPath><g clip-path="url(#t60934c3a0e1c42709347352a351fb77a)"><g class="toytree-Annotation-TipTiles" id="t3a545f2c2c024552bfd5f7401d3af901" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 680.49976 468.70566 L 700.49976 468.70566 L 700.49976 479.29543 L 680.49976 479.29543 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 680.49976 458.11589 L 700.49976 458.11589 L 700.49976 468.70566 L 680.49976 468.70566 Z" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 680.49976 447.52612 L 700.49976 447.52612 L 700.49976 458.11589 L 680.49976 458.11589 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 680.49976 436.93635 L 700.49976 436.93635 L 700.49976 447.52612 L 680.49976 447.52612 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 680.49976 426.34657 L 700.49976 426.34657 L 700.49976 436.93635 L 680.49976 436.93635 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 680.49976 415.7568 L 700.49976 415.7568 L 700.49976 426.34657 L 680.49976 426.34657 Z" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 680.49976 405.16703 L 700.49976 405.16703 L 700.49976 415.7568 L 680.49976 415.7568 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 680.49976 394.57726 L 700.49976 394.57726 L 700.49976 405.16703 L 680.49976 405.16703 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 680.49976 383.98749 L 700.49976 383.98749 L 700.49976 394.57726 L 680.49976 394.57726 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 680.49976 373.39772 L 700.49976 373.39772 L 700.49976 383.98749 L 680.49976 383.98749 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 680.49976 362.80794 L 700.49976 362.80794 L 700.49976 373.39772 L 680.49976 373.39772 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 680.49976 352.21817 L 700.49976 352.21817 L 700.49976 362.80794 L 680.49976 362.80794 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 680.49976 341.6284 L 700.49976 341.6284 L 700.49976 352.21817 L 680.49976 352.21817 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 680.49976 331.03863 L 700.49976 331.03863 L 700.49976 341.6284 L 680.49976 341.6284 Z" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 680.49976 320.44886 L 700.49976 320.44886 L 700.49976 331.03863 L 680.49976 331.03863 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 680.49976 309.85909 L 700.49976 309.85909 L 700.49976 320.44886 L 680.49976 320.44886 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 680.49976 299.26931 L 700.49976 299.26931 L 700.49976 309.85909 L 680.49976 309.85909 Z" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 680.49976 288.67954 L 700.49976 288.67954 L 700.49976 299.26931 L 680.49976 299.26931 Z" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 680.49976 278.08977 L 700.49976 278.08977 L 700.49976 288.67954 L 680.49976 288.67954 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 680.49976 267.5 L 700.49976 267.5 L 700.49976 278.08977 L 680.49976 278.08977 Z" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 680.49976 256.91023 L 700.49976 256.91023 L 700.49976 267.5 L 680.49976 267.5 Z" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 680.49976 246.32046 L 700.49976 246.32046 L 700.49976 256.91023 L 680.49976 256.91023 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 680.49976 235.73069 L 700.49976 235.73069 L 700.49976 246.32046 L 680.49976 246.32046 Z" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 680.49976 225.14091 L 700.49976 225.14091 L 700.49976 235.73069 L 680.49976 235.73069 Z" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 680.49976 214.55114 L 700.49976 214.55114 L 700.49976 225.14091 L 680.49976 225.14091 Z" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 680.49976 203.96137 L 700.49976 203.96137 L 700.49976 214.55114 L 680.49976 214.55114 Z" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 680.49976 193.3716 L 700.49976 193.3716 L 700.49976 203.96137 L 680.49976 203.96137 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 680.49976 182.78183 L 700.49976 182.78183 L 700.49976 193.3716 L 680.49976 193.3716 Z" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 680.49976 172.19206 L 700.49976 172.19206 L 700.49976 182.78183 L 680.49976 182.78183 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 680.49976 161.60228 L 700.49976 161.60228 L 700.49976 172.19206 L 680.49976 172.19206 Z" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 680.49976 151.01251 L 700.49976 151.01251 L 700.49976 161.60228 L 680.49976 161.60228 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 680.49976 140.42274 L 700.49976 140.42274 L 700.49976 151.01251 L 680.49976 151.01251 Z" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 680.49976 129.83297 L 700.49976 129.83297 L 700.49976 140.42274 L 680.49976 140.42274 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 680.49976 119.2432 L 700.49976 119.2432 L 700.49976 129.83297 L 680.49976 129.83297 Z" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 680.49976 108.65343 L 700.49976 108.65343 L 700.49976 119.2432 L 680.49976 119.2432 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 680.49976 98.063654 L 700.49976 98.063654 L 700.49976 108.65343 L 680.49976 108.65343 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 680.49976 87.473883 L 700.49976 87.473883 L 700.49976 98.063654 L 680.49976 98.063654 Z" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 680.49976 76.884111 L 700.49976 76.884111 L 700.49976 87.473883 L 680.49976 87.473883 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 680.49976 66.29434 L 700.49976 66.29434 L 700.49976 76.884111 L 680.49976 76.884111 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 680.49976 55.704568 L 700.49976 55.704568 L 700.49976 66.29434 L 680.49976 66.29434 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t534eb889ea4840a386a224ee4465a927"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 622.6 468.7 L 622.6 474.0 L 642.5 474.0" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 622.6 468.7 L 622.6 463.4 L 642.5 463.4" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 531.4 460.8 L 531.4 452.8 L 642.5 452.8" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 264.7 388.3 L 264.7 442.2 L 642.5 442.2" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 533.9 426.3 L 533.9 431.6 L 642.5 431.6" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 533.9 426.3 L 533.9 421.1 L 642.5 421.1" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 639.0 405.2 L 639.0 410.5 L 642.5 410.5" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 639.0 405.2 L 639.0 399.9 L 642.5 399.9" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 642.0 384.0 L 642.0 389.3 L 642.5 389.3" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 642.0 384.0 L 642.0 378.7 L 642.5 378.7" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 612.6 376.0 L 612.6 368.1 L 642.5 368.1" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.3 352.2 L 585.3 357.5 L 642.5 357.5" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.3 352.2 L 585.3 346.9 L 642.5 346.9" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 446.2 344.3 L 446.2 336.3 L 642.5 336.3" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 402.8 316.5 L 402.8 325.7 L 642.5 325.7" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 634.9 307.2 L 634.9 315.2 L 642.5 315.2" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 640.4 299.3 L 640.4 304.6 L 642.5 304.6" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 640.4 299.3 L 640.4 294.0 L 642.5 294.0" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 292.9 268.2 L 292.9 283.4 L 642.5 283.4" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 553.1 264.9 L 553.1 272.8 L 642.5 272.8" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 620.2 256.9 L 620.2 262.2 L 642.5 262.2" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 620.2 256.9 L 620.2 251.6 L 642.5 251.6" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 478.1 252.9 L 478.1 241.0 L 642.5 241.0" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 371.6 213.9 L 371.6 230.4 L 642.5 230.4" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 608.2 214.6 L 608.2 219.8 L 642.5 219.8" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 608.2 214.6 L 608.2 209.3 L 642.5 209.3" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 522.8 206.6 L 522.8 198.7 L 642.5 198.7" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 482.9 197.3 L 482.9 188.1 L 642.5 188.1" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 450.5 172.2 L 450.5 177.5 L 642.5 177.5" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 450.5 172.2 L 450.5 166.9 L 642.5 166.9" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 440.6 164.2 L 440.6 156.3 L 642.5 156.3" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 449.4 140.4 L 449.4 145.7 L 642.5 145.7" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 449.4 140.4 L 449.4 135.1 L 642.5 135.1" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 379.7 132.5 L 379.7 124.5 L 642.5 124.5" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 574.4 108.7 L 574.4 113.9 L 642.5 113.9" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 574.4 108.7 L 574.4 103.4 L 642.5 103.4" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 629.0 87.5 L 629.0 92.8 L 642.5 92.8" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 629.0 87.5 L 629.0 82.2 L 642.5 82.2" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 606.8 66.3 L 606.8 71.6 L 642.5 71.6" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 606.8 66.3 L 606.8 61.0 L 642.5 61.0" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 531.4 460.8 L 531.4 468.7 L 622.6 468.7" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.0 424.5 L 235.0 460.8 L 531.4 460.8" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.0 408.5 L 484.0 426.3 L 533.9 426.3" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 583.8 390.6 L 583.8 405.2 L 639.0 405.2" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 612.6 376.0 L 612.6 384.0 L 642.0 384.0" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 583.8 390.6 L 583.8 376.0 L 612.6 376.0" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.0 408.5 L 484.0 390.6 L 583.8 390.6" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 344.6 376.4 L 344.6 408.5 L 484.0 408.5" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 446.2 344.3 L 446.2 352.2 L 585.3 352.2" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 344.6 376.4 L 344.6 344.3 L 446.2 344.3" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 265.7 334.3 L 265.7 376.4 L 344.6 376.4" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 634.9 307.2 L 634.9 299.3 L 640.4 299.3" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 402.8 316.5 L 402.8 307.2 L 634.9 307.2" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 286.1 292.3 L 286.1 316.5 L 402.8 316.5" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 553.1 264.9 L 553.1 256.9 L 620.2 256.9" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 478.1 252.9 L 478.1 264.9 L 553.1 264.9" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 292.9 268.2 L 292.9 252.9 L 478.1 252.9" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 286.1 292.3 L 286.1 268.2 L 292.9 268.2" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 265.7 334.3 L 265.7 292.3 L 286.1 292.3" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 264.7 388.3 L 264.7 334.3 L 265.7 334.3" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 235.0 424.5 L 235.0 388.3 L 264.7 388.3" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.6 302.8 L 108.6 424.5 L 235.0 424.5" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 522.8 206.6 L 522.8 214.6 L 608.2 214.6" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 482.9 197.3 L 482.9 206.6 L 522.8 206.6" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 371.6 213.9 L 371.6 197.3 L 482.9 197.3" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.2 181.1 L 299.2 213.9 L 371.6 213.9" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 440.6 164.2 L 440.6 172.2 L 450.5 172.2" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 374.3 148.4 L 374.3 164.2 L 440.6 164.2" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 379.7 132.5 L 379.7 140.4 L 449.4 140.4" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 374.3 148.4 L 374.3 132.5 L 379.7 132.5" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 299.2 181.1 L 299.2 148.4 L 374.3 148.4" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 108.6 302.8 L 108.6 181.1 L 299.2 181.1" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 60.0 192.5 L 60.0 302.8 L 108.6 302.8" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 523.8 98.1 L 523.8 108.7 L 574.4 108.7" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 523.8 98.1 L 523.8 87.5 L 629.0 87.5" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 483.7 82.2 L 483.7 98.1 L 523.8 98.1" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 483.7 82.2 L 483.7 66.3 L 606.8 66.3" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 60.0 192.5 L 60.0 82.2 L 483.7 82.2" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(78.7%,88.2%,93.2%)" transform="translate(642.5,474.001)"><circle r="3.5"></circle></g><g id="Node-1" style="fill:rgb(57.7%,77.5%,87.2%)" transform="translate(642.5,463.411)"><circle r="3.5"></circle></g><g id="Node-2" style="fill:rgb(59.9%,78.6%,87.8%)" transform="translate(642.5,452.821)"><circle r="3.5"></circle></g><g id="Node-3" style="fill:rgb(98.0%,91.5%,87.7%)" transform="translate(642.5,442.231)"><circle r="3.5"></circle></g><g id="Node-4" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(642.5,431.641)"><circle r="3.5"></circle></g><g id="Node-5" style="fill:rgb(93.6%,60.0%,47.4%)" transform="translate(642.5,421.052)"><circle r="3.5"></circle></g><g id="Node-6" style="fill:rgb(90.4%,93.8%,95.7%)" transform="translate(642.5,410.462)"><circle r="3.5"></circle></g><g id="Node-7" style="fill:rgb(90.5%,93.9%,95.7%)" transform="translate(642.5,399.872)"><circle r="3.5"></circle></g><g id="Node-8" style="fill:rgb(97.1%,95.8%,95.0%)" transform="translate(642.5,389.282)"><circle r="3.5"></circle></g><g id="Node-9" style="fill:rgb(97.2%,95.4%,94.4%)" transform="translate(642.5,378.693)"><circle r="3.5"></circle></g><g id="Node-10" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(642.5,368.103)"><circle r="3.5"></circle></g><g id="Node-11" style="fill:rgb(56.8%,77.0%,86.9%)" transform="translate(642.5,357.513)"><circle r="3.5"></circle></g><g id="Node-12" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(642.5,346.923)"><circle r="3.5"></circle></g><g id="Node-13" style="fill:rgb(11.1%,36.5%,62.6%)" transform="translate(642.5,336.334)"><circle r="3.5"></circle></g><g id="Node-14" style="fill:rgb(41.5%,67.3%,81.7%)" transform="translate(642.5,325.744)"><circle r="3.5"></circle></g><g id="Node-15" style="fill:rgb(60.4%,78.9%,88.0%)" transform="translate(642.5,315.154)"><circle r="3.5"></circle></g><g id="Node-16" style="fill:rgb(27.4%,58.4%,76.9%)" transform="translate(642.5,304.564)"><circle r="3.5"></circle></g><g id="Node-17" style="fill:rgb(23.7%,54.2%,74.7%)" transform="translate(642.5,293.974)"><circle r="3.5"></circle></g><g id="Node-18" style="fill:rgb(34.1%,62.6%,79.2%)" transform="translate(642.5,283.385)"><circle r="3.5"></circle></g><g id="Node-19" style="fill:rgb(97.3%,74.4%,63.4%)" transform="translate(642.5,272.795)"><circle r="3.5"></circle></g><g id="Node-20" style="fill:rgb(97.0%,72.7%,61.2%)" transform="translate(642.5,262.205)"><circle r="3.5"></circle></g><g id="Node-21" style="fill:rgb(99.2%,86.1%,78.4%)" transform="translate(642.5,251.615)"><circle r="3.5"></circle></g><g id="Node-22" style="fill:rgb(81.3%,89.5%,93.9%)" transform="translate(642.5,241.026)"><circle r="3.5"></circle></g><g id="Node-23" style="fill:rgb(74.4%,18.5%,21.2%)" transform="translate(642.5,230.436)"><circle r="3.5"></circle></g><g id="Node-24" style="fill:rgb(83.4%,36.6%,29.7%)" transform="translate(642.5,219.846)"><circle r="3.5"></circle></g><g id="Node-25" style="fill:rgb(92.3%,56.9%,45.0%)" transform="translate(642.5,209.256)"><circle r="3.5"></circle></g><g id="Node-26" style="fill:rgb(80.4%,30.6%,26.9%)" transform="translate(642.5,198.666)"><circle r="3.5"></circle></g><g id="Node-27" style="fill:rgb(74.5%,18.8%,21.3%)" transform="translate(642.5,188.077)"><circle r="3.5"></circle></g><g id="Node-28" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(642.5,177.487)"><circle r="3.5"></circle></g><g id="Node-29" style="fill:rgb(85.5%,41.2%,32.9%)" transform="translate(642.5,166.897)"><circle r="3.5"></circle></g><g id="Node-30" style="fill:rgb(96.7%,70.5%,58.4%)" transform="translate(642.5,156.307)"><circle r="3.5"></circle></g><g id="Node-31" style="fill:rgb(96.3%,96.6%,96.7%)" transform="translate(642.5,145.718)"><circle r="3.5"></circle></g><g id="Node-32" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(642.5,135.128)"><circle r="3.5"></circle></g><g id="Node-33" style="fill:rgb(86.4%,43.3%,34.5%)" transform="translate(642.5,124.538)"><circle r="3.5"></circle></g><g id="Node-34" style="fill:rgb(98.8%,87.7%,81.2%)" transform="translate(642.5,113.948)"><circle r="3.5"></circle></g><g id="Node-35" style="fill:rgb(98.4%,89.9%,84.9%)" transform="translate(642.5,103.359)"><circle r="3.5"></circle></g><g id="Node-36" style="fill:rgb(98.3%,80.3%,71.0%)" transform="translate(642.5,92.7688)"><circle r="3.5"></circle></g><g id="Node-37" style="fill:rgb(98.8%,83.3%,74.7%)" transform="translate(642.5,82.179)"><circle r="3.5"></circle></g><g id="Node-38" style="fill:rgb(98.5%,89.1%,83.6%)" transform="translate(642.5,71.5892)"><circle r="3.5"></circle></g><g id="Node-39" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(642.5,60.9995)"><circle r="3.5"></circle></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(642.5,474.001)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r35</text></g><g class="toytree-TipLabel" transform="translate(642.5,463.411)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r26</text></g><g class="toytree-TipLabel" transform="translate(642.5,452.821)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(642.5,442.231)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(642.5,431.641)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(642.5,421.052)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(642.5,410.462)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r33</text></g><g class="toytree-TipLabel" transform="translate(642.5,399.872)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r30</text></g><g class="toytree-TipLabel" transform="translate(642.5,389.282)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r27</text></g><g class="toytree-TipLabel" transform="translate(642.5,378.693)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r32</text></g><g class="toytree-TipLabel" transform="translate(642.5,368.103)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(642.5,357.513)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(642.5,346.923)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r31</text></g><g class="toytree-TipLabel" transform="translate(642.5,336.334)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(642.5,325.744)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(642.5,315.154)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g><g class="toytree-TipLabel" transform="translate(642.5,304.564)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(642.5,293.974)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r37</text></g><g class="toytree-TipLabel" transform="translate(642.5,283.385)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r28</text></g><g class="toytree-TipLabel" transform="translate(642.5,272.795)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r39</text></g><g class="toytree-TipLabel" transform="translate(642.5,262.205)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(642.5,251.615)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(642.5,241.026)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r38</text></g><g class="toytree-TipLabel" transform="translate(642.5,230.436)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r24</text></g><g class="toytree-TipLabel" transform="translate(642.5,219.846)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(642.5,209.256)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r34</text></g><g class="toytree-TipLabel" transform="translate(642.5,198.666)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(642.5,188.077)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r29</text></g><g class="toytree-TipLabel" transform="translate(642.5,177.487)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(642.5,166.897)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(642.5,156.307)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r25</text></g><g class="toytree-TipLabel" transform="translate(642.5,145.718)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(642.5,135.128)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(642.5,124.538)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(642.5,113.948)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(642.5,103.359)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(642.5,92.7688)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r36</text></g><g class="toytree-TipLabel" transform="translate(642.5,82.179)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(642.5,71.5892)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(642.5,60.9995)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g></g></g></g><g transform="translate(377.5,47.0)"><text x="-206.976" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Observed sizes; fast clade in salmon, slow edges in dark cyan</text></g></g><g class="toyplot-coordinates-Numberline" id="tefc060e28c574355a14f2f4517c69064"><clipPath id="t2ad4cf2c63f14f178f772a9291148899"><rect x="0" y="-10.0" width="240.0" height="20.0"></rect></clipPath><g clip-path="url(#t2ad4cf2c63f14f178f772a9291148899)" transform="translate(785.0,110.0)rotate(90.0)"><g class="toyplot-color-Map" id="tf1eb9f6f59fb4982a604a798ad34d3fd"><defs><linearGradient id="t9e98e183988c4a9dbdbb689b3854b6b7" x1="22.667525659915096" x2="240.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301589"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031765"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.047619047619047616"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.0793650793650794"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809522"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111112"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.126984126984127"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.1428571428571429"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015878"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317465"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.1904761904761904"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.2063492063492063"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222227"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523808"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.2539682539682539"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873015"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984127"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.46031746031746035"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047616"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825395"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555555"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015874"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206351"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317462"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047619"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968254"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698413"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428572"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269843"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="22.667525659915096" y="-5.0" width="217.3324743400849" height="10" style="fill:url(#t9e98e183988c4a9dbdbb689b3854b6b7);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t25a6cb1eb358404b8bec858145b8e771" transform="translate(785.0,110.0)rotate(90.0)translate(0,10.0)"><line x1="22.667525659915096" y1="0" x2="np.float64(240.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(73.95043136735649,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(147.90086273471297,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(221.85129410206946,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(120.0,22)"><text x="-12.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tc4f2714a576a40d998ba10c121d1e96f";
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
        })(modules["toyplot.coordinates.Axis"],"t6902c7f173ee4ff08c8e05f223ec7986",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.29611681990265004, "min": -3.025527312060574}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 645.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t25a6cb1eb358404b8bec858145b8e771",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.113542935529846, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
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



### Reconstruct ancestors under the fitted process

We reuse the separate-rate fit to ask how that process interprets the ancestors. `model_fit` avoids repeating optimization and verifies that the tree, observations, regimes, and observation errors still match. It is useful when you want to examine a particular candidate even when another has more AIC support.

The reconstruction returns a node-indexed `data` table. `size_anc` contains conditional means; `size_anc_var` contains conditional variances in squared trait units. Exact observed tips retain their values and zero variance. The root is conditioned at its estimated value and also has zero conditional variance. That last statement does **not** mean the root was estimated without uncertainty.


```python
ancestral = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    observed, "regime", model_fit=separate, inplace=True,
)
canvas = toyplot.Canvas(width=820, height=470)
axes = canvas.cartesian(bounds=(55, 700, 55, 410))
_, axes, mark = tree.draw(
    axes=axes, edge_colors=edge_colors, node_colors=("size_anc", trait_map),
    node_sizes=8, node_mask=False, tip_labels=False, scale_bar=True,
    label="Conditional ancestral size under the fitted separate-rate BM model",
)
canvas.color_scale(trait_map, x1=785, y1=90, x2=785, y2=330, label="Size");
```


<div class="toyplot" id="t5318c9892d2c4f389c76c014c2ef19a9" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="470.0px" viewBox="0 0 820.0 470.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t33538769148d43b88240b5ecf3bc05df"><g class="toyplot-coordinates-Cartesian" id="tc34661c4358a4b01ad7a2e0924454e90"><clipPath id="teb3455f35a25485da95134b11b8ef28f"><rect x="55.0" y="70.16530054644812" width="645.0" height="355.0"></rect></clipPath><g clip-path="url(#teb3455f35a25485da95134b11b8ef28f)"></g><g class="toyplot-coordinates-Axis" id="td1a4ce3272af499795072f830bc93961" transform="translate(55.0,425.1653005464481)"><line x1="5.407774390243967" y1="0" x2="639.592225609756" y2="0" style=""></line><g><line x1="5.407774390244061" y1="0" x2="5.407774390244061" y2="-5.0" style=""></line><line x1="111.10518292682939" y1="0" x2="111.10518292682939" y2="-5.0" style=""></line><line x1="216.8025914634147" y1="0" x2="216.8025914634147" y2="-5.0" style=""></line><line x1="322.50000000000006" y1="0" x2="322.50000000000006" y2="-5.0" style=""></line><line x1="428.1974085365854" y1="0" x2="428.1974085365854" y2="-5.0" style=""></line><line x1="533.8948170731708" y1="0" x2="533.8948170731708" y2="-5.0" style=""></line><line x1="639.592225609756" y1="0" x2="639.592225609756" y2="-5.0" style=""></line></g><g><g transform="translate(5.407774390244061,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(111.10518292682939,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(216.8025914634147,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(322.50000000000006,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(428.1974085365854,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(533.8948170731708,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(639.592225609756,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t41a4eb293fd44b94b5ad71ded2ed8fa0"><clipPath id="ta060737dbcad4ac9b63eb5f8b42eccdb"><rect x="45.0" y="45.0" width="665.0" height="375.0"></rect></clipPath><g clip-path="url(#ta060737dbcad4ac9b63eb5f8b42eccdb)"><g class="toytree-mark-Toytree" id="t00c2cc34590d4d28aadd579eb37f9b40"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 672.9 400.3 L 672.9 404.7 L 694.6 404.7" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 672.9 400.3 L 672.9 395.8 L 694.6 395.8" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 573.6 393.6 L 573.6 387.0 L 694.6 387.0" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 283.3 333.2 L 283.3 378.2 L 694.6 378.2" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 576.4 364.9 L 576.4 369.3 L 694.6 369.3" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 576.4 364.9 L 576.4 360.5 L 694.6 360.5" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 690.8 347.3 L 690.8 351.7 L 694.6 351.7" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 690.8 347.3 L 690.8 342.9 L 694.6 342.9" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 694.0 329.6 L 694.0 334.0 L 694.6 334.0" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 694.0 329.6 L 694.0 325.2 L 694.6 325.2" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 662.0 323.0 L 662.0 316.4 L 694.6 316.4" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 632.4 303.1 L 632.4 307.5 L 694.6 307.5" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 632.4 303.1 L 632.4 298.7 L 694.6 298.7" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 480.9 296.5 L 480.9 289.9 L 694.6 289.9" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 433.6 273.3 L 433.6 281.1 L 694.6 281.1" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 686.4 265.6 L 686.4 272.2 L 694.6 272.2" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 692.3 259.0 L 692.3 263.4 L 694.6 263.4" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 692.3 259.0 L 692.3 254.6 L 694.6 254.6" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 314.0 233.1 L 314.0 245.7 L 694.6 245.7" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 597.3 230.3 L 597.3 236.9 L 694.6 236.9" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 670.3 223.7 L 670.3 228.1 L 694.6 228.1" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 670.3 223.7 L 670.3 219.3 L 694.6 219.3" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 515.6 220.4 L 515.6 210.4 L 694.6 210.4" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 399.7 187.8 L 399.7 201.6 L 694.6 201.6" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 657.2 188.4 L 657.2 192.8 L 694.6 192.8" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 657.2 188.4 L 657.2 183.9 L 694.6 183.9" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 564.3 181.7 L 564.3 175.1 L 694.6 175.1" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 520.8 174.0 L 520.8 166.3 L 694.6 166.3" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 485.6 153.0 L 485.6 157.5 L 694.6 157.5" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 485.6 153.0 L 485.6 148.6 L 694.6 148.6" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 474.8 146.4 L 474.8 139.8 L 694.6 139.8" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.4 126.6 L 484.4 131.0 L 694.6 131.0" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 484.4 126.6 L 484.4 122.1 L 694.6 122.1" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 408.5 119.9 L 408.5 113.3 L 694.6 113.3" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 620.5 100.1 L 620.5 104.5 L 694.6 104.5" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 620.5 100.1 L 620.5 95.7 L 694.6 95.7" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 679.9 82.4 L 679.9 86.8 L 694.6 86.8" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 679.9 82.4 L 679.9 78.0 L 694.6 78.0" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 655.7 64.7 L 655.7 69.2 L 694.6 69.2" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 655.7 64.7 L 655.7 60.3 L 694.6 60.3" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 573.6 393.6 L 573.6 400.3 L 672.9 400.3" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 250.9 363.4 L 250.9 393.6 L 573.6 393.6" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 522.1 350.0 L 522.1 364.9 L 576.4 364.9" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 630.6 335.1 L 630.6 347.3 L 690.8 347.3" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 662.0 323.0 L 662.0 329.6 L 694.0 329.6" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 630.6 335.1 L 630.6 323.0 L 662.0 323.0" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 522.1 350.0 L 522.1 335.1 L 630.6 335.1" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 370.3 323.3 L 370.3 350.0 L 522.1 350.0" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 480.9 296.5 L 480.9 303.1 L 632.4 303.1" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 370.3 323.3 L 370.3 296.5 L 480.9 296.5" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 284.4 288.2 L 284.4 323.3 L 370.3 323.3" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 686.4 265.6 L 686.4 259.0 L 692.3 259.0" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 433.6 273.3 L 433.6 265.6 L 686.4 265.6" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 306.6 253.2 L 306.6 273.3 L 433.6 273.3" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 597.3 230.3 L 597.3 223.7 L 670.3 223.7" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 515.6 220.4 L 515.6 230.3 L 597.3 230.3" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 314.0 233.1 L 314.0 220.4 L 515.6 220.4" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 306.6 253.2 L 306.6 233.1 L 314.0 233.1" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 284.4 288.2 L 284.4 253.2 L 306.6 253.2" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 283.3 333.2 L 283.3 288.2 L 284.4 288.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 250.9 363.4 L 250.9 333.2 L 283.3 333.2" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 113.4 262.0 L 113.4 363.4 L 250.9 363.4" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 564.3 181.7 L 564.3 188.4 L 657.2 188.4" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 520.8 174.0 L 520.8 181.7 L 564.3 181.7" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 399.7 187.8 L 399.7 174.0 L 520.8 174.0" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 320.8 160.5 L 320.8 187.8 L 399.7 187.8" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 474.8 146.4 L 474.8 153.0 L 485.6 153.0" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 402.7 133.2 L 402.7 146.4 L 474.8 146.4" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 408.5 119.9 L 408.5 126.6 L 484.4 126.6" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 402.7 133.2 L 402.7 119.9 L 408.5 119.9" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 320.8 160.5 L 320.8 133.2 L 402.7 133.2" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 113.4 262.0 L 113.4 160.5 L 320.8 160.5" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 60.4 170.0 L 60.4 262.0 L 113.4 262.0" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 565.4 91.2 L 565.4 100.1 L 620.5 100.1" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 565.4 91.2 L 565.4 82.4 L 679.9 82.4" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 521.7 78.0 L 521.7 91.2 L 565.4 91.2" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 521.7 78.0 L 521.7 64.7 L 655.7 64.7" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 60.4 170.0 L 60.4 78.0 L 521.7 78.0" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"><g id="Node-0" style="fill:rgb(78.7%,88.2%,93.2%)" transform="translate(694.592,404.665)"><circle r="4.0"></circle></g><g id="Node-1" style="fill:rgb(57.7%,77.5%,87.2%)" transform="translate(694.592,395.836)"><circle r="4.0"></circle></g><g id="Node-2" style="fill:rgb(59.9%,78.6%,87.8%)" transform="translate(694.592,387.007)"><circle r="4.0"></circle></g><g id="Node-3" style="fill:rgb(98.0%,91.5%,87.7%)" transform="translate(694.592,378.178)"><circle r="4.0"></circle></g><g id="Node-4" style="fill:rgb(93.1%,95.1%,96.2%)" transform="translate(694.592,369.349)"><circle r="4.0"></circle></g><g id="Node-5" style="fill:rgb(93.6%,60.0%,47.4%)" transform="translate(694.592,360.52)"><circle r="4.0"></circle></g><g id="Node-6" style="fill:rgb(90.4%,93.8%,95.7%)" transform="translate(694.592,351.691)"><circle r="4.0"></circle></g><g id="Node-7" style="fill:rgb(90.5%,93.9%,95.7%)" transform="translate(694.592,342.862)"><circle r="4.0"></circle></g><g id="Node-8" style="fill:rgb(97.1%,95.8%,95.0%)" transform="translate(694.592,334.033)"><circle r="4.0"></circle></g><g id="Node-9" style="fill:rgb(97.2%,95.4%,94.4%)" transform="translate(694.592,325.204)"><circle r="4.0"></circle></g><g id="Node-10" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(694.592,316.375)"><circle r="4.0"></circle></g><g id="Node-11" style="fill:rgb(56.8%,77.0%,86.9%)" transform="translate(694.592,307.546)"><circle r="4.0"></circle></g><g id="Node-12" style="fill:rgb(2.0%,18.8%,38.0%)" transform="translate(694.592,298.717)"><circle r="4.0"></circle></g><g id="Node-13" style="fill:rgb(11.1%,36.5%,62.6%)" transform="translate(694.592,289.888)"><circle r="4.0"></circle></g><g id="Node-14" style="fill:rgb(41.5%,67.3%,81.7%)" transform="translate(694.592,281.059)"><circle r="4.0"></circle></g><g id="Node-15" style="fill:rgb(60.4%,78.9%,88.0%)" transform="translate(694.592,272.23)"><circle r="4.0"></circle></g><g id="Node-16" style="fill:rgb(27.4%,58.4%,76.9%)" transform="translate(694.592,263.401)"><circle r="4.0"></circle></g><g id="Node-17" style="fill:rgb(23.7%,54.2%,74.7%)" transform="translate(694.592,254.572)"><circle r="4.0"></circle></g><g id="Node-18" style="fill:rgb(34.1%,62.6%,79.2%)" transform="translate(694.592,245.743)"><circle r="4.0"></circle></g><g id="Node-19" style="fill:rgb(97.3%,74.4%,63.4%)" transform="translate(694.592,236.914)"><circle r="4.0"></circle></g><g id="Node-20" style="fill:rgb(97.0%,72.7%,61.2%)" transform="translate(694.592,228.086)"><circle r="4.0"></circle></g><g id="Node-21" style="fill:rgb(99.2%,86.1%,78.4%)" transform="translate(694.592,219.257)"><circle r="4.0"></circle></g><g id="Node-22" style="fill:rgb(81.3%,89.5%,93.9%)" transform="translate(694.592,210.428)"><circle r="4.0"></circle></g><g id="Node-23" style="fill:rgb(74.4%,18.5%,21.2%)" transform="translate(694.592,201.599)"><circle r="4.0"></circle></g><g id="Node-24" style="fill:rgb(83.4%,36.6%,29.7%)" transform="translate(694.592,192.77)"><circle r="4.0"></circle></g><g id="Node-25" style="fill:rgb(92.3%,56.9%,45.0%)" transform="translate(694.592,183.941)"><circle r="4.0"></circle></g><g id="Node-26" style="fill:rgb(80.4%,30.6%,26.9%)" transform="translate(694.592,175.112)"><circle r="4.0"></circle></g><g id="Node-27" style="fill:rgb(74.5%,18.8%,21.3%)" transform="translate(694.592,166.283)"><circle r="4.0"></circle></g><g id="Node-28" style="fill:rgb(40.4%,0.0%,12.2%)" transform="translate(694.592,157.454)"><circle r="4.0"></circle></g><g id="Node-29" style="fill:rgb(85.5%,41.2%,32.9%)" transform="translate(694.592,148.625)"><circle r="4.0"></circle></g><g id="Node-30" style="fill:rgb(96.7%,70.5%,58.4%)" transform="translate(694.592,139.796)"><circle r="4.0"></circle></g><g id="Node-31" style="fill:rgb(96.3%,96.6%,96.7%)" transform="translate(694.592,130.967)"><circle r="4.0"></circle></g><g id="Node-32" style="fill:rgb(98.2%,90.8%,86.4%)" transform="translate(694.592,122.138)"><circle r="4.0"></circle></g><g id="Node-33" style="fill:rgb(86.4%,43.3%,34.5%)" transform="translate(694.592,113.309)"><circle r="4.0"></circle></g><g id="Node-34" style="fill:rgb(98.8%,87.7%,81.2%)" transform="translate(694.592,104.48)"><circle r="4.0"></circle></g><g id="Node-35" style="fill:rgb(98.4%,89.9%,84.9%)" transform="translate(694.592,95.6507)"><circle r="4.0"></circle></g><g id="Node-36" style="fill:rgb(98.3%,80.3%,71.0%)" transform="translate(694.592,86.8217)"><circle r="4.0"></circle></g><g id="Node-37" style="fill:rgb(98.8%,83.3%,74.7%)" transform="translate(694.592,77.9927)"><circle r="4.0"></circle></g><g id="Node-38" style="fill:rgb(98.5%,89.1%,83.6%)" transform="translate(694.592,69.1637)"><circle r="4.0"></circle></g><g id="Node-39" style="fill:rgb(98.7%,88.4%,82.3%)" transform="translate(694.592,60.3347)"><circle r="4.0"></circle></g><g id="Node-40" style="fill:rgb(68.2%,82.8%,90.2%)" transform="translate(672.913,400.251)"><circle r="4.0"></circle></g><g id="Node-41" style="fill:rgb(68.4%,82.9%,90.2%)" transform="translate(573.643,393.629)"><circle r="4.0"></circle></g><g id="Node-42" style="fill:rgb(98.0%,91.7%,88.0%)" transform="translate(576.396,364.935)"><circle r="4.0"></circle></g><g id="Node-43" style="fill:rgb(90.6%,93.9%,95.7%)" transform="translate(690.828,347.277)"><circle r="4.0"></circle></g><g id="Node-44" style="fill:rgb(97.1%,95.6%,94.7%)" transform="translate(694.035,329.619)"><circle r="4.0"></circle></g><g id="Node-45" style="fill:rgb(97.4%,94.4%,92.7%)" transform="translate(661.991,322.997)"><circle r="4.0"></circle></g><g id="Node-46" style="fill:rgb(96.9%,96.8%,96.8%)" transform="translate(630.648,335.137)"><circle r="4.0"></circle></g><g id="Node-47" style="fill:rgb(96.9%,96.6%,96.5%)" transform="translate(522.092,350.036)"><circle r="4.0"></circle></g><g id="Node-48" style="fill:rgb(21.6%,51.5%,73.3%)" transform="translate(632.366,303.132)"><circle r="4.0"></circle></g><g id="Node-49" style="fill:rgb(39.0%,65.7%,80.8%)" transform="translate(480.934,296.51)"><circle r="4.0"></circle></g><g id="Node-50" style="fill:rgb(76.6%,87.1%,92.6%)" transform="translate(370.277,323.273)"><circle r="4.0"></circle></g><g id="Node-51" style="fill:rgb(26.8%,58.0%,76.6%)" transform="translate(692.255,258.987)"><circle r="4.0"></circle></g><g id="Node-52" style="fill:rgb(41.5%,67.3%,81.7%)" transform="translate(686.362,265.609)"><circle r="4.0"></circle></g><g id="Node-53" style="fill:rgb(63.7%,80.5%,88.9%)" transform="translate(433.608,273.334)"><circle r="4.0"></circle></g><g id="Node-54" style="fill:rgb(98.3%,80.7%,71.4%)" transform="translate(670.285,223.671)"><circle r="4.0"></circle></g><g id="Node-55" style="fill:rgb(99.0%,86.8%,79.6%)" transform="translate(597.271,230.293)"><circle r="4.0"></circle></g><g id="Node-56" style="fill:rgb(96.9%,96.5%,96.3%)" transform="translate(515.644,220.36)"><circle r="4.0"></circle></g><g id="Node-57" style="fill:rgb(82.3%,90.0%,94.2%)" transform="translate(314.027,233.052)"><circle r="4.0"></circle></g><g id="Node-58" style="fill:rgb(82.3%,89.9%,94.2%)" transform="translate(306.593,253.193)"><circle r="4.0"></circle></g><g id="Node-59" style="fill:rgb(84.1%,90.8%,94.5%)" transform="translate(284.409,288.233)"><circle r="4.0"></circle></g><g id="Node-60" style="fill:rgb(84.3%,90.9%,94.5%)" transform="translate(283.334,333.206)"><circle r="4.0"></circle></g><g id="Node-61" style="fill:rgb(87.5%,92.4%,95.1%)" transform="translate(250.922,363.417)"><circle r="4.0"></circle></g><g id="Node-62" style="fill:rgb(87.3%,45.4%,36.1%)" transform="translate(657.218,188.355)"><circle r="4.0"></circle></g><g id="Node-63" style="fill:rgb(84.2%,38.4%,30.8%)" transform="translate(564.285,181.733)"><circle r="4.0"></circle></g><g id="Node-64" style="fill:rgb(83.9%,37.6%,30.2%)" transform="translate(520.793,174.008)"><circle r="4.0"></circle></g><g id="Node-65" style="fill:rgb(88.4%,48.0%,38.1%)" transform="translate(399.687,187.803)"><circle r="4.0"></circle></g><g id="Node-66" style="fill:rgb(87.0%,44.6%,35.6%)" transform="translate(485.579,153.039)"><circle r="4.0"></circle></g><g id="Node-67" style="fill:rgb(88.4%,47.9%,38.1%)" transform="translate(474.8,146.417)"><circle r="4.0"></circle></g><g id="Node-68" style="fill:rgb(98.2%,79.6%,70.0%)" transform="translate(484.373,126.552)"><circle r="4.0"></circle></g><g id="Node-69" style="fill:rgb(95.1%,63.4%,50.0%)" transform="translate(408.529,119.93)"><circle r="4.0"></circle></g><g id="Node-70" style="fill:rgb(94.6%,62.3%,49.1%)" transform="translate(402.661,133.174)"><circle r="4.0"></circle></g><g id="Node-71" style="fill:rgb(94.7%,62.4%,49.2%)" transform="translate(320.844,160.489)"><circle r="4.0"></circle></g><g id="Node-72" style="fill:rgb(98.5%,89.4%,84.1%)" transform="translate(113.398,261.953)"><circle r="4.0"></circle></g><g id="Node-73" style="fill:rgb(98.7%,88.1%,81.9%)" transform="translate(620.473,100.065)"><circle r="4.0"></circle></g><g id="Node-74" style="fill:rgb(98.6%,82.2%,73.3%)" transform="translate(679.923,82.4072)"><circle r="4.0"></circle></g><g id="Node-75" style="fill:rgb(99.0%,87.1%,80.1%)" transform="translate(565.378,91.2362)"><circle r="4.0"></circle></g><g id="Node-76" style="fill:rgb(98.6%,88.6%,82.7%)" transform="translate(655.741,64.7492)"><circle r="4.0"></circle></g><g id="Node-77" style="fill:rgb(98.9%,87.5%,80.8%)" transform="translate(521.748,77.9927)"><circle r="4.0"></circle></g><g id="Node-78" style="fill:rgb(98.8%,87.9%,81.4%)" transform="translate(60.4078,169.973)"><circle r="4.0"></circle></g></g></g></g><g transform="translate(377.5,47.0)"><text x="-220.549" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional ancestral size under the fitted separate-rate BM model</text></g></g><g class="toyplot-coordinates-Numberline" id="t22e5fb8695204d118c0ec5680dd11b93"><clipPath id="t42bf91a79cdc4a26956536be85ea4401"><rect x="0" y="-10.0" width="240.0" height="20.0"></rect></clipPath><g clip-path="url(#t42bf91a79cdc4a26956536be85ea4401)" transform="translate(785.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="t6db56e70eb4c44529094783db8698d56"><defs><linearGradient id="t6c84e8a6be6c4a0cbfd0d21fa0aed58b" x1="22.667525659915096" x2="240.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301589"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.031746031746031765"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.047619047619047616"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.0793650793650794"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809522"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111112"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.126984126984127"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.1428571428571429"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015878"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317465"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.1904761904761904"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.2063492063492063"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222227"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523808"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.2539682539682539"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412699"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.28571428571428575"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.3015873015873015"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603174"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.39682539682539686"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984127"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.4444444444444445"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.46031746031746035"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047616"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.5079365079365079"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825395"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555555"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015874"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746031"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206351"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936508"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666666"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317462"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047619"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968254"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698413"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428572"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269843"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="22.667525659915096" y="-5.0" width="217.3324743400849" height="10" style="fill:url(#t6c84e8a6be6c4a0cbfd0d21fa0aed58b);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="t0b19e2df6b444969afad8949314b7116" transform="translate(785.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="22.667525659915096" y1="0" x2="np.float64(240.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(73.95043136735649,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(147.90086273471297,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(221.85129410206946,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(120.0,22)"><text x="-12.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t33538769148d43b88240b5ecf3bc05df";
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
        })(modules["toyplot.coordinates.Axis"],"td1a4ce3272af499795072f830bc93961",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.025581395348837525, "min": -3.025581395348838}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 645.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t0b19e2df6b444969afad8949314b7116",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.113542935529846, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 240.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
# Compare nonroot internal nodes with the truth retained from simulation.
internal = ancestral["data"].iloc[tree.ntips:-1].copy()
internal["truth"] = truth.loc[internal.index]
internal["half_width"] = 1.96 * np.sqrt(internal.size_anc_var)
canvas = toyplot.Canvas(width=760, height=360)
axes = canvas.cartesian(xlabel="Internal node index", ylabel="Size",
                        label="Conditional 95% intervals; simulated truth in salmon")
for idx, row in internal.iterrows():
    axes.plot([idx, idx], [row.size_anc-row.half_width, row.size_anc+row.half_width],
              color="darkcyan", opacity=0.65)
axes.scatterplot(internal.index, internal.size_anc, color="darkcyan", size=5)
axes.scatterplot(internal.index, internal.truth, color="salmon", size=5);
```


<div class="toyplot" id="t04927bdc19d7431faa19aeb6da02c4bb" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="760.0px" height="360.0px" viewBox="0 0 760.0 360.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t50d476d3eb464f5e83bdff4fbeec55fa"><g class="toyplot-coordinates-Cartesian" id="t313debf2ecd24dd6aba22cee3bcbba50"><clipPath id="t2f4678a988284f71b30a1f1a60c4a2a2"><rect x="40.0" y="40.0" width="680.0" height="280.0"></rect></clipPath><g clip-path="url(#t2f4678a988284f71b30a1f1a60c4a2a2)"><g class="toyplot-mark-Plot" style="fill:none" id="t8683c087a9fd43b18239a5a9d4257cee"><g class="toyplot-Series"><path d="M 52.304425780881274 217.7441165347417 L 52.304425780881274 182.775275735752" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t53744e55bb4443b99ad86cf6efccd1c1"><g class="toyplot-Series"><path d="M 68.74681513635925 238.81337737463377 L 68.74681513635925 161.498048214998" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="td12d2728b42c47d79fb0a56c0ea4c319"><g class="toyplot-Series"><path d="M 85.1892044918372 185.95334783308886 L 85.1892044918372 115.52915850819724" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb7c122baf9ef4c3789e6a13fa94e1617"><g class="toyplot-Series"><path d="M 101.63159384731517 179.8533083587311 L 101.63159384731517 165.01681401596636" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4f2318f481f54389ac52a64274654039"><g class="toyplot-Series"><path d="M 118.07398320279316 162.25446873038962 L 118.07398320279316 156.50829548905915" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t8ba8a686a89f4e459871afbf57566d3c"><g class="toyplot-Series"><path d="M 134.5163725582711 176.8126965503774 L 134.5163725582711 136.80138262115207" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t4ce938136720479ab7a73f7fd368ac9d"><g class="toyplot-Series"><path d="M 150.95876191374907 188.5641425678812 L 150.95876191374907 135.62231303799433" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tfc74e8e3878440049d7f3e209e08467f"><g class="toyplot-Series"><path d="M 167.40115126922706 199.95803786343222 L 167.40115126922706 123.53525296027645" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t63796cdfd116461f96a99478810b3038"><g class="toyplot-Series"><path d="M 183.843540624705 272.89724005570764 L 183.843540624705 215.417333258176" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="td4a6d53076624f1dae71ac016438ddbc"><g class="toyplot-Series"><path d="M 200.285929980183 269.787628826603 L 200.285929980183 181.32698888578403" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t33feb6a0275a4614b02b20242f927c36"><g class="toyplot-Series"><path d="M 216.72831933566093 234.71448155276366 L 216.72831933566093 149.34314470395674" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t8abf24e1498241f2bce1f658a83c47d1"><g class="toyplot-Series"><path d="M 233.17070869113888 240.87505424355328 L 233.17070869113888 229.53841890659947" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t147e757d186143e9800afbf42ab6035a"><g class="toyplot-Series"><path d="M 249.6130980466169 234.18711056802627 L 249.6130980466169 213.012627142746" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tf0ce4af911f84cf487b6045a231b0d68"><g class="toyplot-Series"><path d="M 266.05548740209485 252.5381454943662 L 266.05548740209485 157.05700796419057" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t457b4898bc5742e5b0fc706e82a2b729"><g class="toyplot-Series"><path d="M 282.49787675757284 150.00705553957405 L 282.49787675757284 113.52649270263356" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="te158cfb97fa54f5cb8fd315464e2d011"><g class="toyplot-Series"><path d="M 298.94026611305077 172.80618743828012 L 298.94026611305077 106.75601602793898" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="td1aa42f926b046c0be949f4882fdd365"><g class="toyplot-Series"><path d="M 315.38265546852875 203.10752493762485 L 315.38265546852875 119.938831554606" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t6c764594509a4322af28fc865c6f35b5"><g class="toyplot-Series"><path d="M 331.8250448240067 225.3260407175437 L 331.8250448240067 146.9501037401269" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7aa0de5fba3542908b238f713679bb81"><g class="toyplot-Series"><path d="M 348.26743417948467 224.27846635820057 L 348.26743417948467 148.12275483514784" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t832ad6ef2adb46b8a7372aefa55fae29"><g class="toyplot-Series"><path d="M 364.7098235349627 219.86561861096845 L 364.7098235349627 146.41284591602349" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tdff2e4ee0a64478f8bc413698a7f1d28"><g class="toyplot-Series"><path d="M 381.15221289044064 219.69322822861093 L 381.15221289044064 146.06601593624367" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t728152aea466455ea9a51d719a8e48f8"><g class="toyplot-Series"><path d="M 397.5946022459186 217.79988053788279 L 397.5946022459186 137.43995039460444" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t79fd2fa9c5c24320b08b9fc7325e4b66"><g class="toyplot-Series"><path d="M 414.03699160139655 118.20352535749967 L 414.03699160139655 73.5284414984385" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tb2f9d01dc791416a83fc1fc9144c69c4"><g class="toyplot-Series"><path d="M 430.47938095687454 125.03584424005633 L 430.47938095687454 54.04992782058843" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t094b4fcde49046ff982a9380f9e77c30"><g class="toyplot-Series"><path d="M 446.92177031235246 127.66485514435232 L 446.92177031235246 50.0" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta3f41c2a153d472e89a51d7e7ee4fc5c"><g class="toyplot-Series"><path d="M 463.36415966783045 143.3762118658994 L 463.36415966783045 53.020292154965524" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tdcfdd54428824f868b4027f190591d3e"><g class="toyplot-Series"><path d="M 479.8065490233084 133.9969748341482 L 479.8065490233084 56.35828840800472" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9074074bcb364a01912e736ff9ff89ef"><g class="toyplot-Series"><path d="M 496.2489383787864 136.64806291943134 L 496.2489383787864 59.720001209946574" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t8f8e2e899daf4c3e97a26287c23d4457"><g class="toyplot-Series"><path d="M 512.6913277342644 173.05308106364703 L 512.6913277342644 87.97495291626451" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="ta8e2a7819966498e92930a8b86b802c6"><g class="toyplot-Series"><path d="M 529.1337170897423 150.54068681765392 L 529.1337170897423 73.80360236118977" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t9a21e8699ade49229bdceebcca0af6ca"><g class="toyplot-Series"><path d="M 545.5761064452203 149.1788200018205 L 545.5761064452203 73.07311323541421" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tdcbcf1962d5f43fdb7474db821ba6672"><g class="toyplot-Series"><path d="M 562.0184958006982 154.39209078534356 L 562.0184958006982 68.04121122560862" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tcfbb6085b85d417fab4131ad509ab250"><g class="toyplot-Series"><path d="M 578.4608851561763 178.9411199791385 L 578.4608851561763 112.45862188722359" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="tc0a924ef1c574fafb6d965d715fbbb0c"><g class="toyplot-Series"><path d="M 594.9032745116543 147.58745547547647 L 594.9032745116543 137.96810216401943" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t344fb1cb810841569ed07b35d5e4fcf3"><g class="toyplot-Series"><path d="M 611.3456638671322 135.92929981197108 L 611.3456638671322 131.15266186182458" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t2243b41dfafb44ca895b2c9591fd3f85"><g class="toyplot-Series"><path d="M 627.7880532226102 146.1708255042838 L 627.7880532226102 134.86167323949047" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t7c7541855de84900a2aa8d93bf8b3092"><g class="toyplot-Series"><path d="M 644.2304425780882 147.6008755287931 L 644.2304425780882 140.00213153524268" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Plot" style="fill:none" id="t67b33b262a4247ab870fb39d978fcdb6"><g class="toyplot-Series"><path d="M 660.6728319335662 147.89874025874624 L 660.6728319335662 134.8656475596371" style="stroke:rgb(0%,54.5%,54.5%);stroke-opacity:0.65;stroke-width:2.0"></path></g></g><g class="toyplot-mark-Point" id="tf7fa128084494ef688eac3bedce6f106"><g class="toyplot-Series"><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.304425780881274, 200.25969613524686)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(68.74681513635925, 200.15571279481588)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(85.1892044918372, 150.74125317064303)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(101.63159384731517, 172.43506118734874)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(118.07398320279316, 159.3813821097244)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.5163725582711, 156.80703958576476)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.95876191374907, 162.09322780293778)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.40115126922706, 161.74664541185433)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(183.843540624705, 244.15728665694184)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(200.285929980183, 225.55730885619352)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(216.72831933566093, 192.02881312836018)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(233.17070869113888, 235.20673657507638)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(249.6130980466169, 223.59986885538615)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.05548740209485, 204.7975767292784)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.49787675757284, 131.7667741211038)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.94026611305077, 139.78110173310955)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(315.38265546852875, 161.5231782461154)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.8250448240067, 186.1380722288353)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(348.26743417948467, 186.2006105966742)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(364.7098235349627, 183.13923226349593)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(381.15221289044064, 182.8796220824273)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(397.5946022459186, 177.61991546624358)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.03699160139655, 95.86598342796908)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(430.47938095687454, 89.54288603032239)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(446.92177031235246, 88.83242757217616)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(463.36415966783045, 98.19825201043247)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.8065490233084, 95.17763162107647)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(496.2489383787864, 98.18403206468895)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.6913277342644, 130.5140169899558)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(529.1337170897423, 112.17214458942185)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.5761064452203, 111.12596661861735)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(562.0184958006982, 111.21665100547611)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.4608851561763, 145.69987093318105)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(594.9032745116543, 142.77777881974797)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(611.3456638671322, 133.54098083689783)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(627.7880532226102, 140.51624937188717)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(644.2304425780882, 143.8015035320179)"><circle r="2.5"></circle></g><g style="fill:rgb(0%,54.5%,54.5%);fill-opacity:1.0;opacity:1.0;stroke:rgb(0%,54.5%,54.5%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(660.6728319335662, 141.38219390919164)"><circle r="2.5"></circle></g></g></g><g class="toyplot-mark-Point" id="t97d27934695c488086474c97f2938ae5"><g class="toyplot-Series"><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(52.304425780881274, 186.00140171665373)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(68.74681513635925, 186.58225441930293)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(85.1892044918372, 127.11563359226876)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(101.63159384731517, 172.49326893150504)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(118.07398320279316, 160.25297948393245)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(134.5163725582711, 160.3962866069334)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(150.95876191374907, 165.4178123987411)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(167.40115126922706, 125.65889676860881)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(183.843540624705, 219.80779459608678)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(200.285929980183, 246.01446370563625)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(216.72831933566093, 213.9794232825915)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(233.17070869113888, 235.05573603594632)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(249.6130980466169, 215.39692276303742)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(266.05548740209485, 206.2185768428396)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(282.49787675757284, 123.95224888568009)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(298.94026611305077, 143.57335315540365)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(315.38265546852875, 168.4733151135227)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(331.8250448240067, 215.13630634962243)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(348.26743417948467, 206.70884297665555)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(364.7098235349627, 214.1317898967204)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(381.15221289044064, 217.5296548944749)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(397.5946022459186, 188.57012529528438)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(414.03699160139655, 87.05988897346614)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(430.47938095687454, 109.67609041458002)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(446.92177031235246, 111.23845323578439)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(463.36415966783045, 112.46759335598408)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(479.8065490233084, 86.948705029346)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(496.2489383787864, 104.65089463413118)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(512.6913277342644, 141.45074107109903)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(529.1337170897423, 113.91193616573801)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(545.5761064452203, 126.49555220343004)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(562.0184958006982, 123.06084750450916)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(578.4608851561763, 151.01700747243845)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(594.9032745116543, 142.17718263003883)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(611.3456638671322, 133.76143550486353)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(627.7880532226102, 143.96425211808148)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(644.2304425780882, 137.03933916000426)"><circle r="2.5"></circle></g><g style="fill:rgb(98%,50.2%,44.7%);fill-opacity:1.0;opacity:1.0;stroke:rgb(98%,50.2%,44.7%);stroke-opacity:1.0" class="toyplot-Datum" transform="translate(660.6728319335662, 135.1785861279468)"><circle r="2.5"></circle></g></g></g></g><g class="toyplot-coordinates-Axis" id="t458cbc77240a43b5bbe48437c22c0019" transform="translate(50.0,310.0)translate(0,10.0)"><line x1="2.3044257808812723" y1="0" x2="610.6728319335662" y2="0" style=""></line><g><g transform="translate(2.3044257808812723,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">40</text></g><g transform="translate(166.72831933566093,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">50</text></g><g transform="translate(331.1522128904406,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">60</text></g><g transform="translate(495.5761064452203,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">70</text></g><g transform="translate(660.0,6)"><text x="-5.56" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">80</text></g></g><g transform="translate(330.0,22)"><text x="-55.014" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Internal node index</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g class="toyplot-coordinates-Axis" id="t3385121dfd69470da762e4fe47023c6d" transform="translate(50.0,310.0)rotate(-90.0)translate(0,-10.0)"><line x1="37.102759944292394" y1="0" x2="np.float64(260.0)" y2="0" style=""></line><g><g transform="translate(0.0,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(83.20359585905076,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(166.40719171810153,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(249.6107875771523,-6)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(130.0,-22)"><text x="-12.006" y="0.0" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="3.0" y2="-4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="6" style="alignment-baseline:hanging;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g><g transform="translate(380.0,42.0)"><text x="-174.64999999999998" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Conditional 95% intervals; simulated truth in salmon</text></g></g></svg><div class="toyplot-behavior"><script>(function()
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
modules["toyplot/root/id"] = "t04927bdc19d7431faa19aeb6da02c4bb";
modules["toyplot/root"] = (function(root_id)
    {
        return document.querySelector("#" + root_id);
    })(modules["toyplot/root/id"]);
modules["toyplot/canvas/id"] = "t50d476d3eb464f5e83bdff4fbeec55fa";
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8683c087a9fd43b18239a5a9d4257cee","data","plot data",["x", "y0"],[[40.0, 40.0], [2.771992078970432, 3.822693086479407]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t53744e55bb4443b99ad86cf6efccd1c1","data","plot data",["x", "y0"],[[41.0, 41.0], [2.138928669199537, 4.462005225007598]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td12d2728b42c47d79fb0a56c0ea4c319","data","plot data",["x", "y0"],[[42.0, 42.0], [3.7272022586935334, 5.84322226353179]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb7c122baf9ef4c3789e6a13fa94e1617","data","plot data",["x", "y0"],[[43.0, 43.0], [3.9104887925078695, 4.356277649034522]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4f2318f481f54389ac52a64274654039","data","plot data",["x", "y0"],[[44.0, 44.0], [4.439277225466777, 4.611931219023277]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8ba8a686a89f4e459871afbf57566d3c","data","plot data",["x", "y0"],[[45.0, 45.0], [4.001849381463201, 5.204060461288574]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t4ce938136720479ab7a73f7fd368ac9d","data","plot data",["x", "y0"],[[46.0, 46.0], [3.648756288064597, 5.239487703674682]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tfc74e8e3878440049d7f3e209e08467f","data","plot data",["x", "y0"],[[47.0, 47.0], [3.3064064419457893, 5.602664918340791]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t63796cdfd116461f96a99478810b3038","data","plot data",["x", "y0"],[[48.0, 48.0], [1.1148184030154633, 2.8419044202743855]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td4a6d53076624f1dae71ac016438ddbc","data","plot data",["x", "y0"],[[49.0, 49.0], [1.2082522022701367, 3.8662094404006186]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t33feb6a0275a4614b02b20242f927c36","data","plot data",["x", "y0"],[[50.0, 50.0], [2.2620872833060046, 4.827220916275075]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8abf24e1498241f2bce1f658a83c47d1","data","plot data",["x", "y0"],[[51.0, 51.0], [2.0769819213566896, 2.417611290193057]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t147e757d186143e9800afbf42ab6035a","data","plot data",["x", "y0"],[[52.0, 52.0], [2.2779330823755157, 2.914158091843571]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf0ce4af911f84cf487b6045a231b0d68","data","plot data",["x", "y0"],[[53.0, 53.0], [1.7265436040461464, 4.595444176922928]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t457b4898bc5742e5b0fc706e82a2b729","data","plot data",["x", "y0"],[[54.0, 54.0], [4.807272534574662, 5.9033959190357015]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"te158cfb97fa54f5cb8fd315464e2d011","data","plot data",["x", "y0"],[[55.0, 55.0], [4.122232072581636, 6.1068269307844]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"td1aa42f926b046c0be949f4882fdd365","data","plot data",["x", "y0"],[[56.0, 56.0], [3.211774502013531, 5.710725795053467]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t6c764594509a4322af28fc865c6f35b5","data","plot data",["x", "y0"],[[57.0, 57.0], [2.544179683829301, 4.899124087620089]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7aa0de5fba3542908b238f713679bb81","data","plot data",["x", "y0"],[[58.0, 58.0], [2.575655918375635, 4.863889700124162]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t832ad6ef2adb46b8a7372aefa55fae29","data","plot data",["x", "y0"],[[59.0, 59.0], [2.7082477763858224, 4.915266954360295]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdff2e4ee0a64478f8bc413698a7f1d28","data","plot data",["x", "y0"],[[60.0, 60.0], [2.713427551988596, 4.92568807787662]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t728152aea466455ea9a51d719a8e48f8","data","plot data",["x", "y0"],[[61.0, 61.0], [2.7703165503299525, 5.184873556958919]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t79fd2fa9c5c24320b08b9fc7325e4b66","data","plot data",["x", "y0"],[[62.0, 62.0], [5.762866155670992, 7.105208496702203]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tb2f9d01dc791416a83fc1fc9144c69c4","data","plot data",["x", "y0"],[[63.0, 63.0], [5.557576984811995, 7.690475079135949]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t094b4fcde49046ff982a9380f9e77c30","data","plot data",["x", "y0"],[[64.0, 64.0], [5.478583676976189, 7.812162362563251]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta3f41c2a153d472e89a51d7e7ee4fc5c","data","plot data",["x", "y0"],[[65.0, 65.0], [5.0065080244959, 7.721412313728764]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdcfdd54428824f868b4027f190591d3e","data","plot data",["x", "y0"],[[66.0, 66.0], [5.2883238803766925, 7.621116280288879]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9074074bcb364a01912e736ff9ff89ef","data","plot data",["x", "y0"],[[67.0, 67.0], [5.20866722437789, 7.520107640961659]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t8f8e2e899daf4c3e97a26287c23d4457","data","plot data",["x", "y0"],[[68.0, 68.0], [4.114813714552221, 6.6711373706688155]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"ta8e2a7819966498e92930a8b86b802c6","data","plot data",["x", "y0"],[[69.0, 69.0], [4.791238633858885, 7.09694079925745]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t9a21e8699ade49229bdceebcca0af6ca","data","plot data",["x", "y0"],[[70.0, 70.0], [4.832158344172261, 7.118889644083009]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tdcbcf1962d5f43fdb7474db821ba6672","data","plot data",["x", "y0"],[[71.0, 71.0], [4.675516352630378, 7.2700820882872765]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tcfbb6085b85d417fab4131ad509ab250","data","plot data",["x", "y0"],[[72.0, 72.0], [3.937897114533335, 5.935481996698107]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tc0a924ef1c574fafb6d965d715fbbb0c","data","plot data",["x", "y0"],[[73.0, 73.0], [4.879973721317734, 5.169004297825284]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t344fb1cb810841569ed07b35d5e4fcf3","data","plot data",["x", "y0"],[[74.0, 74.0], [5.2302637401305825, 5.373786321721835]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t2243b41dfafb44ca895b2c9591fd3f85","data","plot data",["x", "y0"],[[75.0, 75.0], [4.922538888020158, 5.262342479079834]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t7c7541855de84900a2aa8d93bf8b3092","data","plot data",["x", "y0"],[[76.0, 76.0], [4.8795704919507195, 5.107888268216751]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t67b33b262a4247ab870fb39d978fcdb6","data","plot data",["x", "y0"],[[77.0, 77.0], [4.870620616441201, 5.262223063563425]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"tf7fa128084494ef688eac3bedce6f106","data","point",["x", "y0"],[[40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0], [3.2973425827249194, 3.3004669471035677, 4.785212261112662, 4.133383220771195, 4.525604222245027, 4.602954921375887, 4.444121995869639, 4.45453568014329, 1.9783614116449244, 2.5372308213353776, 3.54465409979054, 2.2472966057748733, 2.5960455871095434, 3.1609938904845376, 5.355334226805182, 5.114529501683018, 4.461250148533499, 3.7216518857246954, 3.719772809249898, 3.8117573653730585, 3.819557814932608, 3.9775950536444356, 6.434037326186598, 6.624026031973972, 6.64537301976972, 6.363960169112332, 6.454720080332786, 6.3643874326697745, 5.392975542610518, 5.944089716558167, 5.975523994127635, 5.972799220458827, 4.936689555615721, 5.024489009571509, 5.302025030926209, 5.092440683549996, 4.993729380083735, 5.066421840002313]],"toyplot");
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
        })(modules["toyplot/tables"],modules["toyplot/menus/context"],modules["toyplot/io"],"t97d27934695c488086474c97f2938ae5","data","point",["x", "y0"],[[40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0], [3.725758394306761, 3.708305641915111, 5.495086015198865, 4.131634265586166, 4.499415529160038, 4.495109611803904, 4.344228939521592, 5.538856263606389, 2.709985201742403, 1.922559224566359, 2.885108982551368, 2.251833685499945, 2.842517689897167, 3.1182974150831497, 5.590135534210866, 5.00058456387293, 4.252420926801875, 2.8503483734969617, 3.1035664972437784, 2.880530856673642, 2.778435960333147, 3.6485765263805794, 6.698632094104462, 6.0190881030182375, 5.972144133677926, 5.935212432965078, 6.701972813425911, 6.170079046635676, 5.064362218624185, 5.891814584745853, 5.513717463228142, 5.616919273902868, 4.776926732736504, 5.042534990142065, 5.295401078388775, 4.988839309396789, 5.196910633916471, 5.252820267774412]],"toyplot");
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t458cbc77240a43b5bbe48437c22c0019",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 80.0, "min": 39.85984848484849}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 660.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t3385121dfd69470da762e4fe47023c6d",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 7.812162362563251, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 260.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


These normal intervals describe the conditional Gaussian distribution **at the fitted rates and root**. They exclude uncertainty in those estimates, in the regime history, and in the phylogeny. Consequently, repeated-data coverage can be lower than 95%, even when the conditional equations are correct. The validation section below measures that distinction rather than treating every missed simulated ancestor as a numerical defect.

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


<div class="toyplot" id="tce87337dd22d47579c0c57a8a87fdf01" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="450.0px" viewBox="0 0 820.0 450.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tb7d52173c5aa46edb3d244c46ee79a3c"><g class="toyplot-coordinates-Cartesian" id="t65d7db4d960b4ba79140c52e5ebdef0e"><clipPath id="t5af2163c8dd24923a28f708600b07a67"><rect x="55.0" y="69.02083333333331" width="645.0" height="335.0"></rect></clipPath><g clip-path="url(#t5af2163c8dd24923a28f708600b07a67)"></g><g class="toyplot-coordinates-Axis" id="t8a690f161cfa4a21a0dc3fa28bf6228b" transform="translate(55.0,404.0208333333333)"><line x1="0.9918948530901136" y1="0" x2="585.4863088145923" y2="0" style=""></line><g><line x1="0.9918948530901136" y1="0" x2="0.9918948530901136" y2="-5.0" style=""></line><line x1="98.4076305133405" y1="0" x2="98.4076305133405" y2="-5.0" style=""></line><line x1="195.82336617359084" y1="0" x2="195.82336617359084" y2="-5.0" style=""></line><line x1="293.23910183384123" y1="0" x2="293.23910183384123" y2="-5.0" style=""></line><line x1="390.6548374940916" y1="0" x2="390.6548374940916" y2="-5.0" style=""></line><line x1="488.07057315434196" y1="0" x2="488.07057315434196" y2="-5.0" style=""></line><line x1="585.4863088145923" y1="0" x2="585.4863088145923" y2="-5.0" style=""></line></g><g><g transform="translate(0.9918948530901136,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(98.4076305133405,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2.5</text></g><g transform="translate(195.82336617359084,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(293.23910183384123,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1.5</text></g><g transform="translate(390.6548374940916,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(488.07057315434196,6.0)"><text x="-6.95" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0.5</text></g><g transform="translate(585.4863088145923,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t130f340a43314c1090281f877ba94e1d"><clipPath id="t9f871d12593f418697fb3ea7c6b7b187"><rect x="45.0" y="45.0" width="665.0" height="355.0"></rect></clipPath><g clip-path="url(#t9f871d12593f418697fb3ea7c6b7b187)"><g class="toytree-Annotation-TipTiles" id="t1ee974d5fd9848b48dc1a528260ca05c" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 678.48631 376.04167 L 700.48631 376.04167 L 700.48631 390 L 678.48631 390 Z" style="fill:rgb(96.4%,68.8%,56.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 678.48631 362.08333 L 700.48631 362.08333 L 700.48631 376.04167 L 678.48631 376.04167 Z" style="fill:rgb(64.4%,80.9%,89.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 678.48631 348.125 L 700.48631 348.125 L 700.48631 362.08333 L 678.48631 362.08333 Z" style="fill:rgb(38.0%,65.1%,80.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 678.48631 334.16667 L 700.48631 334.16667 L 700.48631 348.125 L 678.48631 348.125 Z" style="fill:rgb(79.6%,29.0%,26.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 678.48631 320.20833 L 700.48631 320.20833 L 700.48631 334.16667 L 678.48631 334.16667 Z" style="fill:rgb(20.0%,49.4%,72.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 678.48631 306.25 L 700.48631 306.25 L 700.48631 320.20833 L 678.48631 320.20833 Z" style="fill:rgb(2.7%,20.3%,40.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 678.48631 292.29167 L 700.48631 292.29167 L 700.48631 306.25 L 678.48631 306.25 Z" style="fill:rgb(98.7%,88.2%,82.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 678.48631 278.33333 L 700.48631 278.33333 L 700.48631 292.29167 L 678.48631 292.29167 Z" style="fill:rgb(42.2%,67.7%,81.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 678.48631 264.375 L 700.48631 264.375 L 700.48631 278.33333 L 678.48631 278.33333 Z" style="fill:rgb(28.4%,59.0%,77.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 678.48631 250.41667 L 700.48631 250.41667 L 700.48631 264.375 L 678.48631 264.375 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 678.48631 236.45833 L 700.48631 236.45833 L 700.48631 250.41667 L 678.48631 250.41667 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 678.48631 222.5 L 700.48631 222.5 L 700.48631 236.45833 L 678.48631 236.45833 Z" style="fill:rgb(45.7%,69.9%,83.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 678.48631 208.54167 L 700.48631 208.54167 L 700.48631 222.5 L 678.48631 222.5 Z" style="fill:rgb(61.1%,6.6%,15.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 678.48631 194.58333 L 700.48631 194.58333 L 700.48631 208.54167 L 678.48631 208.54167 Z" style="fill:rgb(97.7%,76.6%,66.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 678.48631 180.625 L 700.48631 180.625 L 700.48631 194.58333 L 678.48631 194.58333 Z" style="fill:rgb(24.3%,55.0%,75.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 678.48631 166.66667 L 700.48631 166.66667 L 700.48631 180.625 L 678.48631 180.625 Z" style="fill:rgb(81.0%,89.3%,93.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 678.48631 152.70833 L 700.48631 152.70833 L 700.48631 166.66667 L 678.48631 166.66667 Z" style="fill:rgb(66.7%,82.0%,89.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 678.48631 138.75 L 700.48631 138.75 L 700.48631 152.70833 L 678.48631 152.70833 Z" style="fill:rgb(57.0%,77.1%,87.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 678.48631 124.79167 L 700.48631 124.79167 L 700.48631 138.75 L 678.48631 138.75 Z" style="fill:rgb(99.1%,85.1%,77.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 678.48631 110.83333 L 700.48631 110.83333 L 700.48631 124.79167 L 678.48631 124.79167 Z" style="fill:rgb(10.5%,35.3%,60.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 678.48631 96.875 L 700.48631 96.875 L 700.48631 110.83333 L 678.48631 110.83333 Z" style="fill:rgb(15.7%,43.6%,69.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 678.48631 82.916667 L 700.48631 82.916667 L 700.48631 96.875 L 678.48631 96.875 Z" style="fill:rgb(96.7%,70.6%,58.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 678.48631 68.958333 L 700.48631 68.958333 L 700.48631 82.916667 L 678.48631 82.916667 Z" style="fill:rgb(18.1%,46.9%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 678.48631 55 L 700.48631 55 L 700.48631 68.958333 L 678.48631 68.958333 Z" style="fill:rgb(19.3%,48.4%,71.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="ta3469f0076ab4d89873c8713dbe66c9a"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 223.0 370.8 L 223.0 383.0 L 640.5 383.0" id="26,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 306.5 358.6 L 306.5 369.1 L 640.5 369.1" id="25,1" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 348.1 L 390.0 355.1 L 640.5 355.1" id="24,2" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 348.1 L 390.0 341.1 L 640.5 341.1" id="24,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 139.5 349.0 L 139.5 327.2 L 640.5 327.2" id="27,4" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 293.2 L 306.5 313.2 L 640.5 313.2" id="31,5" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 288.8 L 473.5 299.3 L 640.5 299.3" id="29,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 557.0 278.3 L 557.0 285.3 L 640.5 285.3" id="28,7" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 278.3 L 557.0 271.4 L 640.5 271.4" id="28,8" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 273.1 L 390.0 257.4 L 640.5 257.4" id="30,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 390.0 236.5 L 390.0 243.4 L 640.5 243.4" id="32,10" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 236.5 L 390.0 229.5 L 640.5 229.5" id="32,11" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 208.5 L 557.0 215.5 L 640.5 215.5" id="33,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 557.0 208.5 L 557.0 201.6 L 640.5 201.6" id="33,13" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 180.6 L 557.0 187.6 L 640.5 187.6" id="34,14" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 180.6 L 557.0 173.6 L 640.5 173.6" id="34,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 557.0 152.7 L 557.0 159.7 L 640.5 159.7" id="36,16" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 557.0 152.7 L 557.0 145.7 L 640.5 145.7" id="36,17" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 142.2 L 473.5 131.8 L 640.5 131.8" id="37,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 390.0 110.8 L 390.0 117.8 L 640.5 117.8" id="41,19" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 110.8 L 390.0 103.9 L 640.5 103.9" id="41,20" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 100.4 L 306.5 89.9 L 640.5 89.9" id="42,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 306.5 69.0 L 306.5 75.9 L 640.5 75.9" id="43,22" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 69.0 L 306.5 62.0 L 640.5 62.0" id="43,23" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 358.6 L 306.5 348.1 L 390.0 348.1" id="25,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.0 370.8 L 223.0 358.6 L 306.5 358.6" id="26,25" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 139.5 349.0 L 139.5 370.8 L 223.0 370.8" id="27,26" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 56.0 257.6 L 56.0 349.0 L 139.5 349.0" id="46,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 473.5 288.8 L 473.5 278.3 L 557.0 278.3" id="29,28" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 273.1 L 390.0 288.8 L 473.5 288.8" id="30,29" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 293.2 L 306.5 273.1 L 390.0 273.1" id="31,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.0 247.8 L 223.0 293.2 L 306.5 293.2" id="40,31" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 202.4 L 306.5 236.5 L 390.0 236.5" id="39,32" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 194.6 L 473.5 208.5 L 557.0 208.5" id="35,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 473.5 194.6 L 473.5 180.6 L 557.0 180.6" id="35,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 390.0 168.4 L 390.0 194.6 L 473.5 194.6" id="38,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 473.5 142.2 L 473.5 152.7 L 557.0 152.7" id="37,36" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 390.0 168.4 L 390.0 142.2 L 473.5 142.2" id="38,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 202.4 L 306.5 168.4 L 390.0 168.4" id="39,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 223.0 247.8 L 223.0 202.4 L 306.5 202.4" id="40,39" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 139.5 166.2 L 139.5 247.8 L 223.0 247.8" id="45,40" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 306.5 100.4 L 306.5 110.8 L 390.0 110.8" id="42,41" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 223.0 84.7 L 223.0 100.4 L 306.5 100.4" id="44,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.0 84.7 L 223.0 69.0 L 306.5 69.0" id="44,43" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 139.5 166.2 L 139.5 84.7 L 223.0 84.7" id="45,44" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 56.0 257.6 L 56.0 166.2 L 139.5 166.2" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:10px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(640.486,383.021)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(640.486,369.062)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(640.486,355.104)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(640.486,341.146)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(640.486,327.188)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g><g class="toytree-TipLabel" transform="translate(640.486,313.229)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r5</text></g><g class="toytree-TipLabel" transform="translate(640.486,299.271)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r6</text></g><g class="toytree-TipLabel" transform="translate(640.486,285.312)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r7</text></g><g class="toytree-TipLabel" transform="translate(640.486,271.354)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r8</text></g><g class="toytree-TipLabel" transform="translate(640.486,257.396)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r9</text></g><g class="toytree-TipLabel" transform="translate(640.486,243.438)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r10</text></g><g class="toytree-TipLabel" transform="translate(640.486,229.479)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r11</text></g><g class="toytree-TipLabel" transform="translate(640.486,215.521)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r12</text></g><g class="toytree-TipLabel" transform="translate(640.486,201.562)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r13</text></g><g class="toytree-TipLabel" transform="translate(640.486,187.604)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r14</text></g><g class="toytree-TipLabel" transform="translate(640.486,173.646)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r15</text></g><g class="toytree-TipLabel" transform="translate(640.486,159.688)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r16</text></g><g class="toytree-TipLabel" transform="translate(640.486,145.729)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r17</text></g><g class="toytree-TipLabel" transform="translate(640.486,131.771)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r18</text></g><g class="toytree-TipLabel" transform="translate(640.486,117.812)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r19</text></g><g class="toytree-TipLabel" transform="translate(640.486,103.854)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r20</text></g><g class="toytree-TipLabel" transform="translate(640.486,89.8958)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r21</text></g><g class="toytree-TipLabel" transform="translate(640.486,75.9375)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r22</text></g><g class="toytree-TipLabel" transform="translate(640.486,61.9792)"><text x="15.0" y="2.5549999999999997" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:10.0px;font-weight:300;vertical-align:baseline;white-space:pre">r23</text></g></g></g></g><g transform="translate(377.5,47.0)"><text x="-174.64300000000003" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">OU observations; high-optimum branches in salmon</text></g></g><g class="toyplot-coordinates-Numberline" id="tfcb66503c37b4e6c9cc1a5fc35e00eeb"><clipPath id="tab178ca47a5c4646b246dce049e47401"><rect x="0" y="-10.0" width="210.0" height="20.0"></rect></clipPath><g clip-path="url(#tab178ca47a5c4646b246dce049e47401)" transform="translate(785.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="t73dc9f5668034feca3e4cfdb8e72765d"><defs><linearGradient id="tbba3d1d311f541728b4e59a54fde44fb" x1="0.0" x2="210.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.01587301587301585"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.0317460317460317"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904768"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206353"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507937"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809523"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.11111111111111108"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412695"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.1428571428571428"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015875"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317462"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619047"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.20634920634920634"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222215"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523814"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412698"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142857"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.3174603174603175"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333326"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634924"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.36507936507936506"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.38095238095238093"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.4126984126984127"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142855"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444453"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174603"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.47619047619047605"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.49206349206349204"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095237"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825397"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555557"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285714"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015871"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746034"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476191"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206349"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936507"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666669"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396824"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126985"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857144"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587301"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.7460317460317459"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.7619047619047619"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507936"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238095"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698413"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.857142857142857"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158729"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.888888888888889"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619047"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349206"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079366"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.968253968253968"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269844"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="0.0" y="-5.0" width="210.0" height="10" style="fill:url(#tbba3d1d311f541728b4e59a54fde44fb);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="tcca98328cae7404e9d8ea655ed8860f4" transform="translate(785.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="0" y1="0" x2="np.float64(210.0)" y2="0" style=""></line><g><g transform="translate(22.25834911331112,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(80.16619050559036,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(138.07403189786962,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(195.98187329014885,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">6</text></g></g><g transform="translate(105.0,22)"><text x="-18.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Shape</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "tb7d52173c5aa46edb3d244c46ee79a3c";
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
        })(modules["toyplot.coordinates.Axis"],"t8a690f161cfa4a21a0dc3fa28bf6228b",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3054624121146564, "min": -3.005091040201911}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 645.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tcca98328cae7404e9d8ea655ed8860f4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 6.2420764852015385, "min": 2.6156246101019613}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 210.0, "min": 0.0}, "scale": "linear"}]);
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
     'params': {'high': (np.float64(0.4894516543221626),
       np.float64(1.2518038590143745)),
      'low': (np.float64(0.4894516543221626), np.float64(1.2518038590143745))},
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


<div class="toyplot" id="tae06794823034191884ccb26e1cf8b7f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="820.0px" height="410.0px" viewBox="0 0 820.0 410.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t96c763321b234f6192137f6ad26b171c"><g class="toyplot-coordinates-Cartesian" id="t4f4fb39ca52c453a873679198201a06a"><clipPath id="t738388afafe946d58ce515fda691451c"><rect x="61.875" y="50.0" width="630.0" height="300.0"></rect></clipPath><g clip-path="url(#t738388afafe946d58ce515fda691451c)"></g><g class="toyplot-coordinates-Axis" id="t2dc0c64c7725431b936826ef49879f27" transform="translate(61.875,350.0)rotate(-90.0)"><line x1="57.64505077655837" y1="0" x2="299.00611981419723" y2="0" style=""></line><g><line x1="57.64505077655837" y1="0" x2="57.64505077655837" y2="5.0" style=""></line><line x1="138.09874045577132" y1="0" x2="138.09874045577132" y2="5.0" style=""></line><line x1="218.5524301349843" y1="0" x2="218.5524301349843" y2="5.0" style=""></line><line x1="299.00611981419723" y1="0" x2="299.00611981419723" y2="5.0" style=""></line></g><g><g transform="translate(57.64505077655837,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(138.09874045577132,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(218.5524301349843,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(299.00611981419723,-6.0)"><text x="-2.78" y="-4.440892098500626e-16" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t23dee40f1af24d498da99f2fb5386b2d"><clipPath id="tae158383343742d9835e3959bc72a36f"><rect x="60.0" y="40.0" width="650.0" height="320.0"></rect></clipPath><g clip-path="url(#tae158383343742d9835e3959bc72a36f)"><g class="toytree-Annotation-TipTiles" id="t5541533c1e0b4c0095b1299829d44c46" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 70 307.35495 L 85.75 307.35495 L 85.75 325.35495 L 70 325.35495 Z" style="fill:rgb(78.7%,88.2%,93.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 85.75 307.35495 L 101.5 307.35495 L 101.5 325.35495 L 85.75 325.35495 Z" style="fill:rgb(57.7%,77.5%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 101.5 307.35495 L 117.25 307.35495 L 117.25 325.35495 L 101.5 325.35495 Z" style="fill:rgb(59.9%,78.6%,87.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 117.25 307.35495 L 133 307.35495 L 133 325.35495 L 117.25 325.35495 Z" style="fill:rgb(98.0%,91.5%,87.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 133 307.35495 L 148.75 307.35495 L 148.75 325.35495 L 133 325.35495 Z" style="fill:rgb(93.1%,95.1%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 148.75 307.35495 L 164.5 307.35495 L 164.5 325.35495 L 148.75 325.35495 Z" style="fill:rgb(93.6%,60.0%,47.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 164.5 307.35495 L 180.25 307.35495 L 180.25 325.35495 L 164.5 325.35495 Z" style="fill:rgb(90.4%,93.8%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 180.25 307.35495 L 196 307.35495 L 196 325.35495 L 180.25 325.35495 Z" style="fill:rgb(90.5%,93.9%,95.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 196 307.35495 L 211.75 307.35495 L 211.75 325.35495 L 196 325.35495 Z" style="fill:rgb(97.1%,95.8%,95.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 211.75 307.35495 L 227.5 307.35495 L 227.5 325.35495 L 211.75 325.35495 Z" style="fill:rgb(97.2%,95.4%,94.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 227.5 307.35495 L 243.25 307.35495 L 243.25 325.35495 L 227.5 325.35495 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 243.25 307.35495 L 259 307.35495 L 259 325.35495 L 243.25 325.35495 Z" style="fill:rgb(56.8%,77.0%,86.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 259 307.35495 L 274.75 307.35495 L 274.75 325.35495 L 259 325.35495 Z" style="fill:rgb(2.0%,18.8%,38.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 274.75 307.35495 L 290.5 307.35495 L 290.5 325.35495 L 274.75 325.35495 Z" style="fill:rgb(11.1%,36.5%,62.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 290.5 307.35495 L 306.25 307.35495 L 306.25 325.35495 L 290.5 325.35495 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 306.25 307.35495 L 322 307.35495 L 322 325.35495 L 306.25 325.35495 Z" style="fill:rgb(60.4%,78.9%,88.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 322 307.35495 L 337.75 307.35495 L 337.75 325.35495 L 322 325.35495 Z" style="fill:rgb(27.4%,58.4%,76.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 337.75 307.35495 L 353.5 307.35495 L 353.5 325.35495 L 337.75 325.35495 Z" style="fill:rgb(23.7%,54.2%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 353.5 307.35495 L 369.25 307.35495 L 369.25 325.35495 L 353.5 325.35495 Z" style="fill:rgb(34.1%,62.6%,79.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 369.25 307.35495 L 385 307.35495 L 385 325.35495 L 369.25 325.35495 Z" style="fill:rgb(97.3%,74.4%,63.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 385 307.35495 L 400.75 307.35495 L 400.75 325.35495 L 385 325.35495 Z" style="fill:rgb(97.0%,72.7%,61.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 400.75 307.35495 L 416.5 307.35495 L 416.5 325.35495 L 400.75 325.35495 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 416.5 307.35495 L 432.25 307.35495 L 432.25 325.35495 L 416.5 325.35495 Z" style="fill:rgb(81.3%,89.5%,93.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 432.25 307.35495 L 448 307.35495 L 448 325.35495 L 432.25 325.35495 Z" style="fill:rgb(74.4%,18.5%,21.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 448 307.35495 L 463.75 307.35495 L 463.75 325.35495 L 448 325.35495 Z" style="fill:rgb(83.4%,36.6%,29.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 463.75 307.35495 L 479.5 307.35495 L 479.5 325.35495 L 463.75 325.35495 Z" style="fill:rgb(92.3%,56.9%,45.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 479.5 307.35495 L 495.25 307.35495 L 495.25 325.35495 L 479.5 325.35495 Z" style="fill:rgb(80.4%,30.6%,26.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 495.25 307.35495 L 511 307.35495 L 511 325.35495 L 495.25 325.35495 Z" style="fill:rgb(74.5%,18.8%,21.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 511 307.35495 L 526.75 307.35495 L 526.75 325.35495 L 511 325.35495 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 526.75 307.35495 L 542.5 307.35495 L 542.5 325.35495 L 526.75 325.35495 Z" style="fill:rgb(85.5%,41.2%,32.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 542.5 307.35495 L 558.25 307.35495 L 558.25 325.35495 L 542.5 325.35495 Z" style="fill:rgb(96.7%,70.5%,58.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.25 307.35495 L 574 307.35495 L 574 325.35495 L 558.25 325.35495 Z" style="fill:rgb(96.3%,96.6%,96.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 574 307.35495 L 589.75 307.35495 L 589.75 325.35495 L 574 325.35495 Z" style="fill:rgb(98.2%,90.8%,86.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 589.75 307.35495 L 605.5 307.35495 L 605.5 325.35495 L 589.75 325.35495 Z" style="fill:rgb(86.4%,43.3%,34.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 605.5 307.35495 L 621.25 307.35495 L 621.25 325.35495 L 605.5 325.35495 Z" style="fill:rgb(98.8%,87.7%,81.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 621.25 307.35495 L 637 307.35495 L 637 325.35495 L 621.25 325.35495 Z" style="fill:rgb(98.4%,89.9%,84.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 637 307.35495 L 652.75 307.35495 L 652.75 325.35495 L 637 325.35495 Z" style="fill:rgb(98.3%,80.3%,71.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 652.75 307.35495 L 668.5 307.35495 L 668.5 325.35495 L 652.75 325.35495 Z" style="fill:rgb(98.8%,83.3%,74.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 668.5 307.35495 L 684.25 307.35495 L 684.25 325.35495 L 668.5 325.35495 Z" style="fill:rgb(98.5%,89.1%,83.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 684.25 307.35495 L 700 307.35495 L 700 325.35495 L 684.25 325.35495 Z" style="fill:rgb(98.7%,88.4%,82.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-Annotation-TipTiles" id="t5a3506537cef4ef2997af17d776f2eec" style="stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"><path id="TipTile-0" d="M 70 332.35495 L 85.75 332.35495 L 85.75 350.35495 L 70 350.35495 Z" style="fill:rgb(82.4%,90.0%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-1" d="M 85.75 332.35495 L 101.5 332.35495 L 101.5 350.35495 L 85.75 350.35495 Z" style="fill:rgb(58.0%,77.6%,87.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-2" d="M 101.5 332.35495 L 117.25 332.35495 L 117.25 350.35495 L 101.5 350.35495 Z" style="fill:rgb(73.9%,85.7%,91.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-3" d="M 117.25 332.35495 L 133 332.35495 L 133 350.35495 L 117.25 350.35495 Z" style="fill:rgb(98.5%,89.2%,83.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-4" d="M 133 332.35495 L 148.75 332.35495 L 148.75 350.35495 L 133 350.35495 Z" style="fill:rgb(93.3%,95.2%,96.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-5" d="M 148.75 332.35495 L 164.5 332.35495 L 164.5 350.35495 L 148.75 350.35495 Z" style="fill:rgb(97.7%,76.7%,66.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-6" d="M 164.5 332.35495 L 180.25 332.35495 L 180.25 350.35495 L 164.5 350.35495 Z" style="fill:rgb(82.8%,90.2%,94.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-7" d="M 180.25 332.35495 L 196 332.35495 L 196 350.35495 L 180.25 350.35495 Z" style="fill:rgb(89.8%,93.5%,95.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-8" d="M 196 332.35495 L 211.75 332.35495 L 211.75 350.35495 L 196 350.35495 Z" style="fill:rgb(96.9%,96.6%,96.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-9" d="M 211.75 332.35495 L 227.5 332.35495 L 227.5 350.35495 L 211.75 350.35495 Z" style="fill:rgb(98.1%,91.2%,87.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-10" d="M 227.5 332.35495 L 243.25 332.35495 L 243.25 350.35495 L 227.5 350.35495 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-11" d="M 243.25 332.35495 L 259 332.35495 L 259 350.35495 L 243.25 350.35495 Z" style="fill:rgb(70.5%,84.0%,90.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-12" d="M 259 332.35495 L 274.75 332.35495 L 274.75 350.35495 L 259 350.35495 Z" style="fill:rgb(8.2%,31.0%,54.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-13" d="M 274.75 332.35495 L 290.5 332.35495 L 290.5 350.35495 L 274.75 350.35495 Z" style="fill:rgb(11.8%,37.7%,64.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-14" d="M 290.5 332.35495 L 306.25 332.35495 L 306.25 350.35495 L 290.5 350.35495 Z" style="fill:rgb(34.7%,63.0%,79.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-15" d="M 306.25 332.35495 L 322 332.35495 L 322 350.35495 L 306.25 350.35495 Z" style="fill:rgb(76.5%,87.0%,92.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-16" d="M 322 332.35495 L 337.75 332.35495 L 337.75 350.35495 L 322 350.35495 Z" style="fill:rgb(41.5%,67.3%,81.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-17" d="M 337.75 332.35495 L 353.5 332.35495 L 353.5 350.35495 L 337.75 350.35495 Z" style="fill:rgb(29.6%,59.8%,77.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-18" d="M 353.5 332.35495 L 369.25 332.35495 L 369.25 350.35495 L 353.5 350.35495 Z" style="fill:rgb(34.0%,62.5%,79.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-19" d="M 369.25 332.35495 L 385 332.35495 L 385 350.35495 L 369.25 350.35495 Z" style="fill:rgb(98.6%,88.6%,82.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-20" d="M 385 332.35495 L 400.75 332.35495 L 400.75 350.35495 L 385 350.35495 Z" style="fill:rgb(97.8%,77.3%,67.1%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-21" d="M 400.75 332.35495 L 416.5 332.35495 L 416.5 350.35495 L 400.75 350.35495 Z" style="fill:rgb(99.2%,86.1%,78.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-22" d="M 416.5 332.35495 L 432.25 332.35495 L 432.25 350.35495 L 416.5 350.35495 Z" style="fill:rgb(85.3%,91.4%,94.7%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-23" d="M 432.25 332.35495 L 448 332.35495 L 448 350.35495 L 432.25 350.35495 Z" style="fill:rgb(71.9%,13.6%,18.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-24" d="M 448 332.35495 L 463.75 332.35495 L 463.75 350.35495 L 448 350.35495 Z" style="fill:rgb(91.1%,54.2%,42.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-25" d="M 463.75 332.35495 L 479.5 332.35495 L 479.5 350.35495 L 463.75 350.35495 Z" style="fill:rgb(91.9%,56.0%,44.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-26" d="M 479.5 332.35495 L 495.25 332.35495 L 495.25 350.35495 L 479.5 350.35495 Z" style="fill:rgb(67.6%,8.7%,16.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-27" d="M 495.25 332.35495 L 511 332.35495 L 511 350.35495 L 495.25 350.35495 Z" style="fill:rgb(53.3%,4.1%,14.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-28" d="M 511 332.35495 L 526.75 332.35495 L 526.75 350.35495 L 511 350.35495 Z" style="fill:rgb(40.4%,0.0%,12.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-29" d="M 526.75 332.35495 L 542.5 332.35495 L 542.5 350.35495 L 526.75 350.35495 Z" style="fill:rgb(83.3%,36.4%,29.6%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-30" d="M 542.5 332.35495 L 558.25 332.35495 L 558.25 350.35495 L 542.5 350.35495 Z" style="fill:rgb(85.4%,41.1%,32.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-31" d="M 558.25 332.35495 L 574 332.35495 L 574 350.35495 L 558.25 350.35495 Z" style="fill:rgb(97.0%,96.4%,96.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-32" d="M 574 332.35495 L 589.75 332.35495 L 589.75 350.35495 L 574 350.35495 Z" style="fill:rgb(97.6%,93.3%,90.8%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-33" d="M 589.75 332.35495 L 605.5 332.35495 L 605.5 350.35495 L 589.75 350.35495 Z" style="fill:rgb(85.7%,41.7%,33.3%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-34" d="M 605.5 332.35495 L 621.25 332.35495 L 621.25 350.35495 L 605.5 350.35495 Z" style="fill:rgb(97.2%,95.3%,94.2%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-35" d="M 621.25 332.35495 L 637 332.35495 L 637 350.35495 L 621.25 350.35495 Z" style="fill:rgb(88.7%,93.0%,95.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-36" d="M 637 332.35495 L 652.75 332.35495 L 652.75 350.35495 L 637 350.35495 Z" style="fill:rgb(99.0%,84.3%,76.0%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-37" d="M 652.75 332.35495 L 668.5 332.35495 L 668.5 350.35495 L 652.75 350.35495 Z" style="fill:rgb(97.9%,92.2%,88.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-38" d="M 668.5 332.35495 L 684.25 332.35495 L 684.25 350.35495 L 668.5 350.35495 Z" style="fill:rgb(98.4%,89.6%,84.4%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path><path id="TipTile-39" d="M 684.25 332.35495 L 700 332.35495 L 700 350.35495 L 684.25 350.35495 Z" style="fill:rgb(98.8%,83.4%,74.9%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0"></path></g><g class="toytree-mark-Toytree" id="t47f2ba5cc5424165842a51bf6f3bc320"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 85.8 284.1 L 77.9 284.1 L 77.9 292.4" id="40,0" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 85.8 284.1 L 93.6 284.1 L 93.6 292.4" id="40,1" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 97.6 246.3 L 109.4 246.3 L 109.4 292.4" id="41,2" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 205.4 135.8 L 125.1 135.8 L 125.1 292.4" id="60,3" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 148.8 247.4 L 140.9 247.4 L 140.9 292.4" id="42,4" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 148.8 247.4 L 156.6 247.4 L 156.6 292.4" id="42,5" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 180.2 290.9 L 172.4 290.9 L 172.4 292.4" id="43,6" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 180.2 290.9 L 188.1 290.9 L 188.1 292.4" id="43,7" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 211.8 292.1 L 203.9 292.1 L 203.9 292.4" id="44,8" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 211.8 292.1 L 219.6 292.1 L 219.6 292.4" id="44,9" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.6 279.9 L 235.4 279.9 L 235.4 292.4" id="45,10" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 259.0 268.7 L 251.1 268.7 L 251.1 292.4" id="48,11" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 259.0 268.7 L 266.9 268.7 L 266.9 292.4" id="48,12" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 270.8 211.0 L 282.6 211.0 L 282.6 292.4" id="49,13" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 312.2 193.0 L 298.4 193.0 L 298.4 292.4" id="53,14" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.9 289.2 L 314.1 289.2 L 314.1 292.4" id="52,15" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 337.8 291.5 L 329.9 291.5 L 329.9 292.4" id="51,16" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 337.8 291.5 L 345.6 291.5 L 345.6 292.4" id="51,17" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 384.0 147.5 L 361.4 147.5 L 361.4 292.4" id="57,18" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 388.9 255.3 L 377.1 255.3 L 377.1 292.4" id="55,19" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 400.8 283.1 L 392.9 283.1 L 392.9 292.4" id="54,20" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 400.8 283.1 L 408.6 283.1 L 408.6 292.4" id="54,21" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 406.7 224.2 L 424.4 224.2 L 424.4 292.4" id="56,22" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 464.7 180.1 L 440.1 180.1 L 440.1 292.4" id="65,23" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 463.8 278.1 L 455.9 278.1 L 455.9 292.4" id="62,24" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 463.8 278.1 L 471.6 278.1 L 471.6 292.4" id="62,25" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 475.6 242.8 L 487.4 242.8 L 487.4 292.4" id="63,26" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 489.3 226.2 L 503.1 226.2 L 503.1 292.4" id="64,27" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 526.8 212.8 L 518.9 212.8 L 518.9 292.4" id="66,28" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 526.8 212.8 L 534.6 212.8 L 534.6 292.4" id="66,29" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 538.6 208.7 L 550.4 208.7 L 550.4 292.4" id="67,30" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 574.0 212.3 L 566.1 212.3 L 566.1 292.4" id="68,31" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 574.0 212.3 L 581.9 212.3 L 581.9 292.4" id="68,32" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.8 183.5 L 597.6 183.5 L 597.6 292.4" id="69,33" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 621.2 264.1 L 613.4 264.1 L 613.4 292.4" id="73,34" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 621.2 264.1 L 629.1 264.1 L 629.1 292.4" id="73,35" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 652.8 286.8 L 644.9 286.8 L 644.9 292.4" id="74,36" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 652.8 286.8 L 660.6 286.8 L 660.6 292.4" id="74,37" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 684.2 277.6 L 676.4 277.6 L 676.4 292.4" id="76,38" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 684.2 277.6 L 692.1 277.6 L 692.1 292.4" id="76,39" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 97.6 246.3 L 85.8 246.3 L 85.8 284.1" id="41,40" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 151.5 123.5 L 97.6 123.5 L 97.6 246.3" id="61,41" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 175.3 226.7 L 148.8 226.7 L 148.8 247.4" id="47,42" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 201.9 268.0 L 180.2 268.0 L 180.2 290.9" id="46,43" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.6 279.9 L 211.8 279.9 L 211.8 292.1" id="45,44" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 201.9 268.0 L 223.6 268.0 L 223.6 279.9" id="46,45" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 175.3 226.7 L 201.9 226.7 L 201.9 268.0" id="47,46" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.1 168.9 L 175.3 168.9 L 175.3 226.7" id="50,47" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 270.8 211.0 L 259.0 211.0 L 259.0 268.7" id="49,48" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 223.1 168.9 L 270.8 168.9 L 270.8 211.0" id="50,49" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 285.6 136.2 L 223.1 136.2 L 223.1 168.9" id="59,50" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 325.9 289.2 L 337.8 289.2 L 337.8 291.5" id="52,51" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 312.2 193.0 L 325.9 193.0 L 325.9 289.2" id="53,52" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 348.1 144.7 L 312.2 144.7 L 312.2 193.0" id="58,53" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 388.9 255.3 L 400.8 255.3 L 400.8 283.1" id="55,54" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 406.7 224.2 L 388.9 224.2 L 388.9 255.3" id="56,55" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 384.0 147.5 L 406.7 147.5 L 406.7 224.2" id="57,56" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 348.1 144.7 L 384.0 144.7 L 384.0 147.5" id="58,57" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 285.6 136.2 L 348.1 136.2 L 348.1 144.7" id="59,58" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 205.4 135.8 L 285.6 135.8 L 285.6 136.2" id="60,59" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 151.5 123.5 L 205.4 123.5 L 205.4 135.8" id="61,60" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.5 71.2 L 151.5 71.2 L 151.5 123.5" id="72,61" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 475.6 242.8 L 463.8 242.8 L 463.8 278.1" id="63,62" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 489.3 226.2 L 475.6 226.2 L 475.6 242.8" id="64,63" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 464.7 180.1 L 489.3 180.1 L 489.3 226.2" id="65,64" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 513.5 150.1 L 464.7 150.1 L 464.7 180.1" id="71,65" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 538.6 208.7 L 526.8 208.7 L 526.8 212.8" id="67,66" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 562.2 181.3 L 538.6 181.3 L 538.6 208.7" id="70,67" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 585.8 183.5 L 574.0 183.5 L 574.0 212.3" id="69,68" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 562.2 181.3 L 585.8 181.3 L 585.8 183.5" id="70,69" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 513.5 150.1 L 562.2 150.1 L 562.2 181.3" id="71,70" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 332.5 71.2 L 513.5 71.2 L 513.5 150.1" id="72,71" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 496.5 51.0 L 332.5 51.0 L 332.5 71.2" id="78,72" style="stroke:rgb(98.0%,50.2%,44.7%);stroke-opacity:1.0"></path><path d="M 637.0 243.2 L 621.2 243.2 L 621.2 264.1" id="75,73" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 637.0 243.2 L 652.8 243.2 L 652.8 286.8" id="75,74" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 660.6 226.6 L 637.0 226.6 L 637.0 243.2" id="77,75" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 660.6 226.6 L 684.2 226.6 L 684.2 277.6" id="77,76" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path><path d="M 496.5 51.0 L 660.6 51.0 L 660.6 226.6" id="78,77" style="stroke:rgb(0.0%,54.5%,54.5%);stroke-opacity:1.0"></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g></g></g><g transform="translate(385.0,42.0)"><text x="-198.77200000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Exact tips (upper row) and noisy measurements (lower row)</text></g></g><g class="toyplot-coordinates-Numberline" id="t9b8bb58ac2f845ebab09d3a01ecd1bff"><clipPath id="te3001f32f68b4a118c35bfbf8d2a596a"><rect x="0" y="-10.0" width="200.0" height="20.0"></rect></clipPath><g clip-path="url(#te3001f32f68b4a118c35bfbf8d2a596a)" transform="translate(785.0,90.0)rotate(90.0)"><g class="toyplot-color-Map" id="t44719e8252e347798e06e50827438126"><defs><linearGradient id="t026f0eca8bf64187ba42a7c826bf9bd3" x1="18.889604716595915" x2="200.0" y1="0" y2="0" gradientUnits="userSpaceOnUse"><stop stop-color="rgb(1.96%,18.8%,38%)" stop-opacity="1.0" offset="0.0"></stop><stop stop-color="rgb(3.7%,22.2%,42.7%)" stop-opacity="1.0" offset="0.015873015873015865"></stop><stop stop-color="rgb(5.45%,25.5%,47.4%)" stop-opacity="1.0" offset="0.03174603174603175"></stop><stop stop-color="rgb(7.19%,28.9%,52%)" stop-opacity="1.0" offset="0.04761904761904761"></stop><stop stop-color="rgb(8.93%,32.3%,56.7%)" stop-opacity="1.0" offset="0.06349206349206347"></stop><stop stop-color="rgb(10.7%,35.6%,61.4%)" stop-opacity="1.0" offset="0.07936507936507937"></stop><stop stop-color="rgb(12.4%,39%,66.1%)" stop-opacity="1.0" offset="0.09523809523809525"></stop><stop stop-color="rgb(14.4%,42%,68.5%)" stop-opacity="1.0" offset="0.1111111111111111"></stop><stop stop-color="rgb(16.5%,44.8%,69.9%)" stop-opacity="1.0" offset="0.12698412698412698"></stop><stop stop-color="rgb(18.7%,47.6%,71.3%)" stop-opacity="1.0" offset="0.14285714285714288"></stop><stop stop-color="rgb(20.8%,50.4%,72.7%)" stop-opacity="1.0" offset="0.15873015873015875"></stop><stop stop-color="rgb(22.9%,53.2%,74.2%)" stop-opacity="1.0" offset="0.17460317460317465"></stop><stop stop-color="rgb(25%,56%,75.6%)" stop-opacity="1.0" offset="0.19047619047619044"></stop><stop stop-color="rgb(28.2%,58.9%,77.1%)" stop-opacity="1.0" offset="0.2063492063492064"></stop><stop stop-color="rgb(33.2%,62%,78.8%)" stop-opacity="1.0" offset="0.22222222222222227"></stop><stop stop-color="rgb(38.1%,65.1%,80.5%)" stop-opacity="1.0" offset="0.23809523809523805"></stop><stop stop-color="rgb(43%,68.2%,82.2%)" stop-opacity="1.0" offset="0.253968253968254"></stop><stop stop-color="rgb(47.9%,71.3%,83.9%)" stop-opacity="1.0" offset="0.2698412698412698"></stop><stop stop-color="rgb(52.8%,74.5%,85.5%)" stop-opacity="1.0" offset="0.2857142857142858"></stop><stop stop-color="rgb(57.6%,77.5%,87.2%)" stop-opacity="1.0" offset="0.30158730158730157"></stop><stop stop-color="rgb(61.6%,79.4%,88.3%)" stop-opacity="1.0" offset="0.31746031746031744"></stop><stop stop-color="rgb(65.5%,81.4%,89.4%)" stop-opacity="1.0" offset="0.33333333333333337"></stop><stop stop-color="rgb(69.4%,83.4%,90.5%)" stop-opacity="1.0" offset="0.34920634920634935"></stop><stop stop-color="rgb(73.3%,85.4%,91.7%)" stop-opacity="1.0" offset="0.3650793650793651"></stop><stop stop-color="rgb(77.3%,87.4%,92.8%)" stop-opacity="1.0" offset="0.380952380952381"></stop><stop stop-color="rgb(81.2%,89.4%,93.9%)" stop-opacity="1.0" offset="0.3968253968253969"></stop><stop stop-color="rgb(83.9%,90.7%,94.5%)" stop-opacity="1.0" offset="0.41269841269841273"></stop><stop stop-color="rgb(86.2%,91.8%,94.9%)" stop-opacity="1.0" offset="0.42857142857142866"></stop><stop stop-color="rgb(88.6%,92.9%,95.3%)" stop-opacity="1.0" offset="0.44444444444444453"></stop><stop stop-color="rgb(90.9%,94.1%,95.8%)" stop-opacity="1.0" offset="0.4603174603174604"></stop><stop stop-color="rgb(93.3%,95.2%,96.2%)" stop-opacity="1.0" offset="0.4761904761904762"></stop><stop stop-color="rgb(95.7%,96.3%,96.6%)" stop-opacity="1.0" offset="0.4920634920634921"></stop><stop stop-color="rgb(97%,96%,95.4%)" stop-opacity="1.0" offset="0.507936507936508"></stop><stop stop-color="rgb(97.4%,94.2%,92.4%)" stop-opacity="1.0" offset="0.5238095238095238"></stop><stop stop-color="rgb(97.8%,92.5%,89.4%)" stop-opacity="1.0" offset="0.5396825396825397"></stop><stop stop-color="rgb(98.2%,90.8%,86.4%)" stop-opacity="1.0" offset="0.5555555555555556"></stop><stop stop-color="rgb(98.5%,89%,83.4%)" stop-opacity="1.0" offset="0.5714285714285715"></stop><stop stop-color="rgb(98.9%,87.3%,80.4%)" stop-opacity="1.0" offset="0.5873015873015874"></stop><stop stop-color="rgb(99.1%,85.2%,77.2%)" stop-opacity="1.0" offset="0.6031746031746033"></stop><stop stop-color="rgb(98.5%,81.8%,72.9%)" stop-opacity="1.0" offset="0.6190476190476192"></stop><stop stop-color="rgb(98%,78.5%,68.6%)" stop-opacity="1.0" offset="0.6349206349206351"></stop><stop stop-color="rgb(97.4%,75.1%,64.3%)" stop-opacity="1.0" offset="0.6507936507936509"></stop><stop stop-color="rgb(96.9%,71.8%,60%)" stop-opacity="1.0" offset="0.6666666666666667"></stop><stop stop-color="rgb(96.3%,68.4%,55.7%)" stop-opacity="1.0" offset="0.6825396825396827"></stop><stop stop-color="rgb(95.7%,65%,51.4%)" stop-opacity="1.0" offset="0.6984126984126986"></stop><stop stop-color="rgb(94%,60.8%,48%)" stop-opacity="1.0" offset="0.7142857142857143"></stop><stop stop-color="rgb(92.1%,56.5%,44.7%)" stop-opacity="1.0" offset="0.7301587301587302"></stop><stop stop-color="rgb(90.3%,52.3%,41.4%)" stop-opacity="1.0" offset="0.746031746031746"></stop><stop stop-color="rgb(88.4%,48%,38.1%)" stop-opacity="1.0" offset="0.761904761904762"></stop><stop stop-color="rgb(86.5%,43.7%,34.8%)" stop-opacity="1.0" offset="0.7777777777777778"></stop><stop stop-color="rgb(84.7%,39.4%,31.5%)" stop-opacity="1.0" offset="0.7936507936507937"></stop><stop stop-color="rgb(82.6%,35%,28.9%)" stop-opacity="1.0" offset="0.8095238095238094"></stop><stop stop-color="rgb(80.3%,30.5%,26.8%)" stop-opacity="1.0" offset="0.8253968253968255"></stop><stop stop-color="rgb(78.1%,26%,24.7%)" stop-opacity="1.0" offset="0.8412698412698412"></stop><stop stop-color="rgb(75.9%,21.5%,22.6%)" stop-opacity="1.0" offset="0.8571428571428571"></stop><stop stop-color="rgb(73.6%,17%,20.5%)" stop-opacity="1.0" offset="0.8730158730158731"></stop><stop stop-color="rgb(71.4%,12.5%,18.3%)" stop-opacity="1.0" offset="0.8888888888888888"></stop><stop stop-color="rgb(68.4%,8.96%,16.6%)" stop-opacity="1.0" offset="0.9047619047619048"></stop><stop stop-color="rgb(63.7%,7.47%,15.9%)" stop-opacity="1.0" offset="0.9206349206349208"></stop><stop stop-color="rgb(59.1%,5.98%,15.1%)" stop-opacity="1.0" offset="0.9365079365079364"></stop><stop stop-color="rgb(54.4%,4.48%,14.4%)" stop-opacity="1.0" offset="0.9523809523809523"></stop><stop stop-color="rgb(49.7%,2.99%,13.7%)" stop-opacity="1.0" offset="0.9682539682539683"></stop><stop stop-color="rgb(45.1%,1.49%,12.9%)" stop-opacity="1.0" offset="0.9841269841269842"></stop><stop stop-color="rgb(40.4%,0%,12.2%)" stop-opacity="1.0" offset="1.0"></stop></linearGradient></defs><rect x="18.889604716595915" y="-5.0" width="181.11039528340407" height="10" style="fill:url(#t026f0eca8bf64187ba42a7c826bf9bd3);stroke:none;stroke-width:1.0"></rect></g></g><g class="toyplot-coordinates-Axis" id="tdec08b3acc3646179f93f40317a9ce66" transform="translate(785.0,90.0)rotate(90.0)translate(0,10.0)"><line x1="18.889604716595915" y1="0" x2="np.float64(200.0)" y2="0" style=""></line><g><g transform="translate(0.0,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g transform="translate(61.62535947279707,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(123.25071894559414,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g transform="translate(184.87607841839122,6)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">8</text></g></g><g transform="translate(100.0,22)"><text x="-12.006" y="10.265999999999998" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:12.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Size</text></g><g class="toyplot-coordinates-Axis-coordinates" style="visibility:hidden" transform=""><line x1="0" x2="0" y1="-3.0" y2="4.5" style="stroke:rgb(43.9%,50.2%,56.5%);stroke-opacity:1.0;stroke-width:1.0"></line><text x="0" y="-6" style="alignment-baseline:alphabetic;fill:rgb(43.9%,50.2%,56.5%);fill-opacity:1.0;font-size:10px;font-weight:normal;stroke:none;text-anchor:middle"></text></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t96c763321b234f6192137f6ad26b171c";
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
        })(modules["toyplot.coordinates.Axis"],"t2dc0c64c7725431b936826ef49879f27",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 3.0123534444444453, "min": -0.7164997777777777}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 300.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"tdec08b3acc3646179f93f40317a9ce66",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 8.113542935529846, "min": 0.0}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 200.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>



```python
noisy_rec = tree.pcm.infer_ancestral_states_continuous_regime_ml(
    noisy, "regime", model="BM", y_stderr=error, root_state=5.0,
    nstarts=10, seed=622,
)
tip_check = noisy_rec["data"].iloc[:tree.ntips].copy()
tip_check["measurement"] = noisy
tip_check.head(8)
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
      <th>noisy_anc</th>
      <th>noisy_anc_var</th>
      <th>measurement</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>3.551040</td>
      <td>0.087802</td>
      <td>3.725239</td>
    </tr>
    <tr>
      <th>1</th>
      <td>3.195763</td>
      <td>0.087802</td>
      <td>2.991828</td>
    </tr>
    <tr>
      <th>2</th>
      <td>3.474358</td>
      <td>0.110551</td>
      <td>3.466548</td>
    </tr>
    <tr>
      <th>3</th>
      <td>4.895818</td>
      <td>0.116688</td>
      <td>4.952862</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4.315822</td>
      <td>0.109185</td>
      <td>4.262741</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5.344286</td>
      <td>0.109185</td>
      <td>5.491977</td>
    </tr>
    <tr>
      <th>6</th>
      <td>3.979406</td>
      <td>0.063791</td>
      <td>3.747558</td>
    </tr>
    <tr>
      <th>7</th>
      <td>4.027573</td>
      <td>0.063791</td>
      <td>4.090980</td>
    </tr>
  </tbody>
</table>
</div>



The latent tip means can differ from their measurements, and their conditional variances can be positive. Related species help interpret a noisy observation through the evolutionary covariance. Exact observations, by contrast, are conditioned without this measurement uncertainty. Known measurement variance can also permit a valid zero-diffusion boundary; it is not silently added when covariance would otherwise be singular.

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
